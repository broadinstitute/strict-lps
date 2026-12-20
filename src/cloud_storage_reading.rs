//! Reading a gs:// (Google Cloud Storage) or s3:// (Amazon S3) object as a stream of bytes.
//!
//! object_store finds credentials on its own. For gs://, it uses the key file named by GOOGLE_SERVICE_ACCOUNT, else
//! the file named by GOOGLE_APPLICATION_CREDENTIALS or written by `gcloud auth application-default login`, else the
//! metadata server of a Google Cloud machine. For s3://, it uses AWS_ACCESS_KEY_ID and AWS_SECRET_ACCESS_KEY (plus
//! AWS_SESSION_TOKEN), else the role of an AWS machine or container; it doesn't read the profiles in ~/.aws. Setting
//! GOOGLE_SKIP_SIGNATURE or AWS_SKIP_SIGNATURE to true reads public buckets without credentials.

use std::io::{self, Read};
use std::sync::mpsc::{self, Receiver, TryRecvError};
use std::time::Duration;

use bytes::Bytes;
use futures::stream::{BoxStream, StreamExt};
use object_store::aws::{resolve_bucket_region, AmazonS3Builder, AmazonS3ConfigKey};
use object_store::gcp::GoogleCloudStorageBuilder;
use object_store::path::Path as ObjectPath;
use object_store::{ClientOptions, ObjectStore, ObjectStoreExt};

/// Number of HTTP/TLS chunks prefetched asynchronously ahead of the synchronous consumer.
/// At typical 16-64 KB chunk sizes this holds roughly 8-32 MB in flight so network I/O and TLS decryption
/// overlap completely with decompression, LPS computation, and output writing.
const PREFETCH_CHUNK_CHANNEL_CAPACITY: usize = 512;

/// The longest the download may wait for the next chunk of an object before it is reported as stalled.
const MAXIMUM_WAIT_FOR_CLOUD_STORAGE_DATA: Duration = Duration::from_secs(60);

/// The longest to wait for the response to the request for an object. It is longer than object_store's retries of the
/// request last (3 minutes by default), so that they still end with the server's own error.
const MAXIMUM_WAIT_FOR_CLOUD_STORAGE_RESPONSE: Duration = Duration::from_secs(5 * 60);

/// Returns whether the text is a gs:// or s3:// URL.
///
/// Args:
///     text: the command-line argument
///
/// Returns:
///     true if it starts with gs:// or s3://
pub fn is_cloud_storage_url(text: &str) -> bool {
    text.starts_with("gs://") || text.starts_with("s3://")
}

/// Splits a gs:// or s3:// URL into its scheme, bucket name and object key.
///
/// Args:
///     url: the URL, e.g. `gs://my-bucket/folder/calls.vcf.gz`
///
/// Returns:
///     (scheme, bucket, key), e.g. ("gs", "my-bucket", "folder/calls.vcf.gz"), or an error message if the URL has no
///     bucket or no key
pub fn split_cloud_storage_url(url: &str) -> Result<(&str, &str, &str), String> {
    let (scheme, bucket_and_key) =
        url.split_once("://").ok_or_else(|| format!("'{}' is not a gs:// or s3:// URL", url))?;
    match bucket_and_key.split_once('/') {
        Some((bucket, key)) if !bucket.is_empty() && !key.is_empty() => Ok((scheme, bucket, key)),
        _ => Err(format!("'{}' should be {}://<bucket>/<path of the file>", url, scheme)),
    }
}

/// Reads an object's bytes, which object_store delivers as an asynchronous stream of chunks, through the synchronous
/// `Read` interface. A background thread continuously drives the Tokio runtime and prefetches chunks into a bounded
/// channel so network download and TLS decryption run concurrently with decompression and processing.
pub struct CloudStorageObjectReader {
    chunk_receiver: Receiver<io::Result<Bytes>>,
    current_chunk: Bytes,
    pending_error: Option<io::Error>,
    reached_end_of_stream: bool,
}

impl CloudStorageObjectReader {
    /// Creates a reader over a stream of chunks, prefetching them on a dedicated background thread.
    ///
    /// Args:
    ///     runtime: the runtime that drives the stream
    ///     chunk_stream: the object's bytes, in order
    ///     maximum_wait_for_data: how long to wait for the next chunk before reading fails with a TimedOut error.
    ///         Only the wait for the stream counts, not the time the background thread spends waiting for room in the
    ///         prefetch channel while the reader is busy.
    pub fn new(
        runtime: tokio::runtime::Runtime,
        mut chunk_stream: BoxStream<'static, object_store::Result<Bytes>>,
        maximum_wait_for_data: Duration,
    ) -> Self {
        let (chunk_sender, chunk_receiver) = mpsc::sync_channel(PREFETCH_CHUNK_CHANNEL_CAPACITY);
        std::thread::spawn(move || {
            runtime.block_on(async move {
                loop {
                    match tokio::time::timeout(maximum_wait_for_data, chunk_stream.next()).await {
                        Ok(None) => break,
                        Ok(Some(Ok(chunk))) if chunk.is_empty() => continue,
                        Ok(Some(Ok(chunk))) => {
                            if chunk_sender.send(Ok(chunk)).is_err() {
                                break;
                            }
                        }
                        Ok(Some(Err(error))) => {
                            let _ = chunk_sender.send(Err(io::Error::other(error)));
                            break;
                        }
                        Err(_) => {
                            let _ = chunk_sender.send(Err(io::Error::new(
                                io::ErrorKind::TimedOut,
                                format!(
                                    "no data arrived for {:?}, so the download looks stalled",
                                    maximum_wait_for_data
                                ),
                            )));
                            break;
                        }
                    }
                }
            });
        });
        CloudStorageObjectReader {
            chunk_receiver,
            current_chunk: Bytes::new(),
            pending_error: None,
            reached_end_of_stream: false,
        }
    }
}

impl Read for CloudStorageObjectReader {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        if buffer.is_empty() {
            return Ok(0);
        }
        if let Some(error) = self.pending_error.take() {
            return Err(error);
        }
        if self.current_chunk.is_empty() {
            if self.reached_end_of_stream {
                return Ok(0);
            }
            match self.chunk_receiver.recv() {
                Ok(Ok(chunk)) => self.current_chunk = chunk,
                Ok(Err(error)) => {
                    self.reached_end_of_stream = true;
                    return Err(error);
                }
                Err(_) => {
                    self.reached_end_of_stream = true;
                    return Ok(0);
                }
            }
        }

        let mut total_copied = 0usize;
        loop {
            let remaining_space = buffer.len() - total_copied;
            let bytes_to_copy = remaining_space.min(self.current_chunk.len());
            buffer[total_copied..total_copied + bytes_to_copy].copy_from_slice(&self.current_chunk[..bytes_to_copy]);
            self.current_chunk = self.current_chunk.slice(bytes_to_copy..);
            total_copied += bytes_to_copy;

            if total_copied == buffer.len() || !self.current_chunk.is_empty() {
                break;
            }
            // Drain any already-prefetched chunks without blocking so a 1 MB BufReader fills in one read() call
            match self.chunk_receiver.try_recv() {
                Ok(Ok(chunk)) => self.current_chunk = chunk,
                Ok(Err(error)) => {
                    self.reached_end_of_stream = true;
                    self.pending_error = Some(error);
                    break;
                }
                Err(TryRecvError::Empty) => break,
                Err(TryRecvError::Disconnected) => {
                    self.reached_end_of_stream = true;
                    break;
                }
            }
        }
        Ok(total_copied)
    }
}

/// Returns the environment variables whose names start with the prefix, with lowercase names, which is the form
/// object_store parses into configuration keys. Variables whose name or value isn't valid UTF-8 are skipped.
///
/// Args:
///     prefix: the name prefix, e.g. "AWS_"
///
/// Returns:
///     (lowercase name, value) pairs
fn read_environment_variables_starting_with(prefix: &str) -> Vec<(String, String)> {
    std::env::vars_os()
        .filter_map(|(name, value)| Some((name.into_string().ok()?, value.into_string().ok()?)))
        .filter(|(name, _)| name.starts_with(prefix))
        .map(|(name, value)| (name.to_ascii_lowercase(), value))
        .collect()
}

/// Opens a gs:// or s3:// object for reading from start to end.
///
/// Args:
///     url: the object's URL
///
/// Returns:
///     a reader over the object's bytes, or an error message (for example if the credentials are missing or the
///     object doesn't exist)
pub fn open_cloud_storage_object_for_reading(url: &str) -> Result<CloudStorageObjectReader, String> {
    let (scheme, bucket, key) = split_cloud_storage_url(url)?;
    let object_path = ObjectPath::parse(key).map_err(|error| format!("'{}' has an invalid path: {}", url, error))?;
    let runtime = tokio::runtime::Builder::new_current_thread()
        .enable_all()
        .build()
        .map_err(|error| format!("could not start the runtime for reading {}: {}", url, error))?;
    // object_store's default 30-second request timeout lasts until the whole response has been read, and the object is
    // read in one request for as long as processing it takes, so that timeout is turned off (the 5-second timeout for
    // connecting stays). CloudStorageObjectReader limits the wait for each chunk instead. object_store's read timeout
    // isn't used for that, because its clock keeps running while strict-lps is busy and not reading. The AWS_* or
    // GOOGLE_* variables are applied after it, as object_store's from_env would apply them, so that client settings
    // such as AWS_ALLOW_HTTP still take effect.
    let client_options = ClientOptions::new().with_timeout_disabled();
    let object_store: Box<dyn ObjectStore> = match scheme {
        "gs" => {
            let mut builder = GoogleCloudStorageBuilder::new().with_client_options(client_options);
            for (lowercase_name, value) in read_environment_variables_starting_with("GOOGLE_") {
                if let Ok(config_key) = lowercase_name.parse() {
                    builder = builder.with_config(config_key, value);
                }
            }
            Box::new(
                builder
                    .with_bucket_name(bucket)
                    .build()
                    .map_err(|error| format!("could not set up reading {}: {}", url, error))?,
            )
        }
        "s3" => {
            let mut builder = AmazonS3Builder::new().with_client_options(client_options);
            for (lowercase_name, value) in read_environment_variables_starting_with("AWS_") {
                if let Ok(config_key) = lowercase_name.parse() {
                    builder = builder.with_config(config_key, value);
                }
            }
            builder = builder.with_bucket_name(bucket);
            // object_store doesn't follow S3's redirect to the region of the bucket, so look the region up first,
            // unless an endpoint other than AWS's is configured. If the lookup fails, the configured region is used.
            let uses_endpoint_other_than_aws = [AmazonS3ConfigKey::Endpoint, AmazonS3ConfigKey::S3Endpoint]
                .iter()
                .any(|endpoint_key| builder.get_config_value(endpoint_key).is_some());
            if !uses_endpoint_other_than_aws {
                if let Ok(region) = runtime.block_on(resolve_bucket_region(bucket, &ClientOptions::new())) {
                    builder = builder.with_region(region);
                }
            }
            Box::new(builder.build().map_err(|error| format!("could not set up reading {}: {}", url, error))?)
        }
        _ => return Err(format!("'{}' is not a gs:// or s3:// URL", url)),
    };
    // Without credentials, object_store's errors name only the last place it looked (for s3://, the address where an
    // AWS machine gets its role), so the message says where credentials come from
    let where_credentials_come_from = if scheme == "gs" {
        "gs:// credentials come from GOOGLE_SERVICE_ACCOUNT, GOOGLE_APPLICATION_CREDENTIALS, `gcloud auth \
         application-default login` or a Google Cloud machine, and GOOGLE_SKIP_SIGNATURE=true reads a public bucket \
         without them"
    } else {
        "s3:// credentials come from AWS_ACCESS_KEY_ID and AWS_SECRET_ACCESS_KEY or an AWS machine's role (not from \
         ~/.aws), and AWS_SKIP_SIGNATURE=true reads a public bucket without them"
    };
    // With the request timeout turned off, a request whose response never comes would be waited on forever
    let get_result = runtime
        .block_on(async {
            tokio::time::timeout(MAXIMUM_WAIT_FOR_CLOUD_STORAGE_RESPONSE, object_store.get(&object_path)).await
        })
        .map_err(|_| {
            format!(
                "could not read {}: no response within {} minutes",
                url,
                MAXIMUM_WAIT_FOR_CLOUD_STORAGE_RESPONSE.as_secs() / 60
            )
        })?
        .map_err(|error| format!("could not read {}: {}\n({})", url, error, where_credentials_come_from))?;
    Ok(CloudStorageObjectReader::new(runtime, get_result.into_stream(), MAXIMUM_WAIT_FOR_CLOUD_STORAGE_DATA))
}

#[cfg(test)]
mod tests {
    use super::*;
    use object_store::memory::InMemory;

    #[test]
    fn cloud_storage_urls_are_recognized_by_their_scheme() {
        assert!(is_cloud_storage_url("gs://bucket/calls.vcf.gz"));
        assert!(is_cloud_storage_url("s3://bucket/calls.vcf.gz"));
        assert!(!is_cloud_storage_url("calls.vcf.gz"));
        assert!(!is_cloud_storage_url("/data/gs://calls.vcf.gz"));
        assert!(!is_cloud_storage_url("https://bucket/calls.vcf.gz"));
    }

    #[test]
    fn urls_are_split_into_scheme_bucket_and_key() {
        assert_eq!(
            split_cloud_storage_url("gs://bucket/folder/calls.vcf.gz"),
            Ok(("gs", "bucket", "folder/calls.vcf.gz"))
        );
        assert_eq!(split_cloud_storage_url("s3://bucket/calls.vcf"), Ok(("s3", "bucket", "calls.vcf")));
        assert!(split_cloud_storage_url("gs://bucket").is_err());
        assert!(split_cloud_storage_url("gs://bucket/").is_err());
        assert!(split_cloud_storage_url("gs:///calls.vcf").is_err());
    }

    #[test]
    fn the_reader_returns_the_object_bytes_in_order_whatever_the_read_size() {
        let runtime = tokio::runtime::Builder::new_current_thread().enable_all().build().unwrap();
        let object_bytes: Vec<u8> = (0..100_000u32).map(|number| (number % 251) as u8).collect();
        let object_path = ObjectPath::from("calls.vcf.gz");
        let in_memory_store = InMemory::new();
        runtime.block_on(in_memory_store.put(&object_path, object_bytes.clone().into())).unwrap();
        for read_size in [1, 7, 4096, 1_000_000] {
            let get_result = runtime.block_on(in_memory_store.get(&object_path)).unwrap();
            let runtime_for_reader = tokio::runtime::Builder::new_current_thread().enable_all().build().unwrap();
            let mut reader = CloudStorageObjectReader::new(
                runtime_for_reader,
                get_result.into_stream(),
                MAXIMUM_WAIT_FOR_CLOUD_STORAGE_DATA,
            );
            let mut bytes_read = Vec::new();
            let mut buffer = vec![0u8; read_size];
            loop {
                let number_of_bytes = reader.read(&mut buffer).unwrap();
                if number_of_bytes == 0 {
                    break;
                }
                bytes_read.extend_from_slice(&buffer[..number_of_bytes]);
            }
            assert_eq!(bytes_read, object_bytes, "read size {}", read_size);
        }
    }

    #[test]
    fn empty_chunks_are_skipped_and_errors_are_passed_on() {
        let runtime = tokio::runtime::Builder::new_current_thread().enable_all().build().unwrap();
        let chunks: Vec<object_store::Result<Bytes>> =
            vec![Ok(Bytes::new()), Ok(Bytes::from_static(b"AC")), Ok(Bytes::new()), Ok(Bytes::from_static(b"GT"))];
        let mut reader = CloudStorageObjectReader::new(
            runtime,
            futures::stream::iter(chunks).boxed(),
            MAXIMUM_WAIT_FOR_CLOUD_STORAGE_DATA,
        );
        let mut text = String::new();
        reader.read_to_string(&mut text).unwrap();
        assert_eq!(text, "ACGT");

        let runtime = tokio::runtime::Builder::new_current_thread().enable_all().build().unwrap();
        let chunks: Vec<object_store::Result<Bytes>> = vec![
            Ok(Bytes::from_static(b"AC")),
            Err(object_store::Error::Generic { store: "test", source: "connection reset".into() }),
        ];
        let mut reader = CloudStorageObjectReader::new(
            runtime,
            futures::stream::iter(chunks).boxed(),
            MAXIMUM_WAIT_FOR_CLOUD_STORAGE_DATA,
        );
        let mut text = String::new();
        let error = reader.read_to_string(&mut text).unwrap_err();
        assert!(error.to_string().contains("connection reset"), "{}", error);
    }

    #[test]
    fn a_download_that_stops_sending_data_is_reported_as_stalled_after_the_bytes_before_it() {
        let runtime = tokio::runtime::Builder::new_current_thread().enable_all().build().unwrap();
        let chunks = futures::stream::iter(vec![Ok(Bytes::from_static(b"AC"))])
            .chain(futures::stream::pending::<object_store::Result<Bytes>>());
        let mut reader = CloudStorageObjectReader::new(runtime, chunks.boxed(), Duration::from_millis(50));
        let mut bytes_read = Vec::new();
        let error = reader.read_to_end(&mut bytes_read).unwrap_err();
        assert_eq!(bytes_read, b"AC");
        assert_eq!(error.kind(), io::ErrorKind::TimedOut);
        assert!(error.to_string().contains("no data arrived for 50ms"), "{}", error);
    }
}
