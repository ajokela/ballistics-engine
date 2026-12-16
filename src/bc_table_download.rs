//! BC5D Table Auto-Download Module
//!
//! This module provides automatic downloading and caching of BC5D correction tables
//! from a remote server. Tables are cached locally to avoid repeated downloads.
//!
//! # Example
//!
//! ```no_run
//! use ballistics_engine::bc_table_download::Bc5dDownloader;
//!
//! let mut downloader = Bc5dDownloader::new(
//!     "https://ballistics.tools/downloads/bc5d",
//!     false
//! ).unwrap();
//!
//! // Download table for .308 caliber
//! let table_path = downloader.ensure_table(0.308).unwrap();
//! ```

use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::PathBuf;
use std::time::Duration;

/// Default URL for BC5D table downloads
pub const DEFAULT_BC5D_URL: &str = "https://ballistics.tools/downloads/bc5d";

/// Download timeout in seconds
const DOWNLOAD_TIMEOUT_SECS: u64 = 60;

/// Manifest file name
const MANIFEST_FILE: &str = "manifest.json";

/// Error type for BC5D table download operations
#[derive(Debug)]
pub enum Bc5dDownloadError {
    /// Network error during download
    NetworkError(String),
    /// The server answered with an HTTP status other than success: the status, and the URL
    /// that was asked for
    ServerError { status: u16, url: String },
    /// Request timed out
    Timeout,
    /// IO error reading/writing files
    IoError(std::io::Error),
    /// CRC32 checksum mismatch after download
    ChecksumMismatch { expected: String, actual: String },
    /// Requested caliber not available
    CaliberNotAvailable { requested: f64, available: Vec<f64> },
    /// Failed to parse manifest
    ManifestParseError(String),
    /// Cache directory could not be created
    CacheDirectoryError(String),
}

impl std::fmt::Display for Bc5dDownloadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Bc5dDownloadError::NetworkError(msg) => write!(f, "Network error: {}", msg),
            Bc5dDownloadError::ServerError { status, url } => {
                write!(f, "Server error {} for {}", status, url)
            }
            Bc5dDownloadError::Timeout => write!(f, "Download timed out"),
            Bc5dDownloadError::IoError(e) => write!(f, "IO error: {}", e),
            Bc5dDownloadError::ChecksumMismatch { expected, actual } => {
                write!(
                    f,
                    "Checksum mismatch: expected {}, got {}",
                    expected, actual
                )
            }
            Bc5dDownloadError::CaliberNotAvailable {
                requested,
                available,
            } => {
                let available_str: Vec<String> = available
                    .iter()
                    .map(|c| format!(".{}", (c * 1000.0) as i32))
                    .collect();
                write!(
                    f,
                    "No BC5D table available for caliber {:.3} ({:.1}mm)\nAvailable calibers: {}",
                    requested,
                    requested * 25.4,
                    available_str.join(", ")
                )
            }
            Bc5dDownloadError::ManifestParseError(msg) => {
                write!(f, "Manifest parse error: {}", msg)
            }
            Bc5dDownloadError::CacheDirectoryError(msg) => {
                write!(f, "Cache directory error: {}", msg)
            }
        }
    }
}

impl std::error::Error for Bc5dDownloadError {}

impl From<std::io::Error> for Bc5dDownloadError {
    fn from(e: std::io::Error) -> Self {
        Bc5dDownloadError::IoError(e)
    }
}

/// Manifest entry for a BC5D table
#[derive(Debug, Clone)]
pub struct TableEntry {
    /// Filename
    pub file: String,
    /// File size in bytes
    pub size: u64,
    /// CRC32 checksum (hex string)
    pub crc32: String,
}

/// Manifest describing available BC5D tables
#[derive(Debug, Clone)]
pub struct Bc5dManifest {
    /// Manifest version
    pub version: String,
    /// When the manifest was generated
    pub generated: String,
    /// Map of caliber (as string like "308") to table entry
    pub tables: std::collections::HashMap<String, TableEntry>,
}

/// BC5D table downloader with caching
pub struct Bc5dDownloader {
    /// Base URL for downloads
    base_url: String,
    /// Local cache directory
    cache_dir: PathBuf,
    /// Force re-download even if cached
    force_refresh: bool,
    /// Cached manifest
    manifest: Option<Bc5dManifest>,
    /// Limit on each request, connection to last body byte
    timeout: Duration,
}

impl Bc5dDownloader {
    /// Create a new downloader
    ///
    /// # Arguments
    /// * `base_url` - Base URL for BC5D table downloads
    /// * `force_refresh` - If true, always re-download even if cached
    ///
    /// # Returns
    /// A new downloader, or an error if the cache directory cannot be created
    pub fn new(base_url: &str, force_refresh: bool) -> Result<Self, Bc5dDownloadError> {
        let cache_dir = get_cache_directory()?;

        // Create cache directory if it doesn't exist
        if !cache_dir.exists() {
            fs::create_dir_all(&cache_dir).map_err(|e| {
                Bc5dDownloadError::CacheDirectoryError(format!(
                    "Failed to create cache directory {}: {}",
                    cache_dir.display(),
                    e
                ))
            })?;
        }

        Ok(Bc5dDownloader {
            base_url: base_url.trim_end_matches('/').to_string(),
            cache_dir,
            force_refresh,
            manifest: None,
            timeout: Duration::from_secs(DOWNLOAD_TIMEOUT_SECS),
        })
    }

    /// Ensure a BC5D table is available for the given caliber
    ///
    /// Downloads the table if not cached or if force_refresh is true.
    ///
    /// # Arguments
    /// * `caliber` - Bullet caliber in inches (e.g., 0.308)
    ///
    /// # Returns
    /// Path to the cached table file
    pub fn ensure_table(&mut self, caliber: f64) -> Result<PathBuf, Bc5dDownloadError> {
        // Load manifest if not already loaded
        if self.manifest.is_none() {
            self.manifest = Some(self.fetch_manifest()?);
        }
        let manifest = self.manifest.as_ref().unwrap();

        // Convert caliber to key (e.g., 0.308 -> "308")
        let caliber_key = format!("{}", (caliber * 1000.0).round() as i32);

        // Check if caliber is available
        let entry = manifest.tables.get(&caliber_key).ok_or_else(|| {
            Bc5dDownloadError::CaliberNotAvailable {
                requested: caliber,
                available: self.available_calibers_from_manifest(manifest),
            }
        })?;

        // Check if already cached and valid
        let cached_path = self.cache_dir.join(&entry.file);
        if !self.force_refresh && cached_path.exists() {
            // Verify checksum
            if let Ok(actual_crc) = calculate_file_crc32(&cached_path) {
                if actual_crc == entry.crc32 {
                    return Ok(cached_path);
                }
                // Checksum mismatch - re-download
                eprintln!("Warning: Cached table checksum mismatch, re-downloading...");
            }
        }

        // Download the table
        self.download_table(&entry.file, &cached_path, &entry.crc32)?;

        Ok(cached_path)
    }

    /// Get list of available calibers from the server
    pub fn available_calibers(&mut self) -> Result<Vec<f64>, Bc5dDownloadError> {
        if self.manifest.is_none() {
            self.manifest = Some(self.fetch_manifest()?);
        }
        Ok(self.available_calibers_from_manifest(self.manifest.as_ref().unwrap()))
    }

    /// Get the cache directory path
    pub fn cache_dir(&self) -> &PathBuf {
        &self.cache_dir
    }

    /// Check if a table is cached for the given caliber
    pub fn is_cached(&self, caliber: f64) -> bool {
        let caliber_key = format!("{}", (caliber * 1000.0).round() as i32);
        // Resolve the filename the same way ensure_table does — prefer the manifest
        // entry's `file` when a manifest is loaded — so is_cached and the real cache
        // path cannot disagree. Falls back to the default name when no manifest is present.
        let filename = self
            .manifest
            .as_ref()
            .and_then(|m| m.tables.get(&caliber_key))
            .map(|entry| entry.file.clone())
            .unwrap_or_else(|| format!("bc5d_{}.bin", caliber_key));
        self.cache_dir.join(&filename).exists()
    }

    /// Get available calibers from a manifest
    fn available_calibers_from_manifest(&self, manifest: &Bc5dManifest) -> Vec<f64> {
        let mut calibers: Vec<f64> = manifest
            .tables
            .keys()
            .filter_map(|k| k.parse::<i32>().ok())
            .map(|k| k as f64 / 1000.0)
            .collect();
        calibers.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
        calibers
    }

    /// Fetch the manifest from the server
    #[cfg(feature = "online")]
    fn fetch_manifest(&self) -> Result<Bc5dManifest, Bc5dDownloadError> {
        let url = format!("{}/{}", self.base_url, MANIFEST_FILE);
        crate::harness_guard::check_url(&url).map_err(Bc5dDownloadError::NetworkError)?;

        let mut response = ureq::get(&url)
            .config()
            .timeout_global(Some(self.timeout))
            .build()
            .call()
            .map_err(|e| download_error(e, &url))?;

        let json: serde_json::Value =
            response
                .body_mut()
                .read_json()
                .map_err(|e| match download_error(e, &url) {
                    Bc5dDownloadError::Timeout => Bc5dDownloadError::Timeout,
                    Bc5dDownloadError::NetworkError(msg) => Bc5dDownloadError::ManifestParseError(
                        format!("Failed to parse JSON: {}", msg),
                    ),
                    other => other,
                })?;

        // Parse manifest
        let version = json["version"].as_str().unwrap_or("unknown").to_string();
        let generated = json["generated"].as_str().unwrap_or("unknown").to_string();

        let tables_obj = json["tables"].as_object().ok_or_else(|| {
            Bc5dDownloadError::ManifestParseError("Missing 'tables' field".to_string())
        })?;

        let mut tables = std::collections::HashMap::new();
        for (caliber, entry) in tables_obj {
            let file = entry["file"]
                .as_str()
                .ok_or_else(|| {
                    Bc5dDownloadError::ManifestParseError(format!(
                        "Missing 'file' for caliber {}",
                        caliber
                    ))
                })?
                .to_string();
            let size = entry["size"].as_u64().ok_or_else(|| {
                Bc5dDownloadError::ManifestParseError(format!(
                    "Missing 'size' for caliber {}",
                    caliber
                ))
            })?;
            let crc32 = entry["crc32"]
                .as_str()
                .ok_or_else(|| {
                    Bc5dDownloadError::ManifestParseError(format!(
                        "Missing 'crc32' for caliber {}",
                        caliber
                    ))
                })?
                .to_string();

            tables.insert(caliber.clone(), TableEntry { file, size, crc32 });
        }

        Ok(Bc5dManifest {
            version,
            generated,
            tables,
        })
    }

    /// Stub for non-online builds
    #[cfg(not(feature = "online"))]
    fn fetch_manifest(&self) -> Result<Bc5dManifest, Bc5dDownloadError> {
        Err(Bc5dDownloadError::NetworkError(
            "Online features not enabled. Build with --features online".to_string(),
        ))
    }

    /// Download a table file
    #[cfg(feature = "online")]
    fn download_table(
        &self,
        filename: &str,
        dest_path: &PathBuf,
        expected_crc: &str,
    ) -> Result<(), Bc5dDownloadError> {
        let url = format!("{}/{}", self.base_url, filename);

        crate::harness_guard::check_url(&url).map_err(Bc5dDownloadError::NetworkError)?;
        eprintln!("Downloading BC5D table: {}...", filename);

        let response = ureq::get(&url)
            .config()
            .timeout_global(Some(self.timeout))
            .build()
            .call()
            .map_err(|e| download_error(e, &url))?;

        // Read response body. `into_body().into_reader()` reads without the 10MB limit
        // imposed by the convenience `read_to_*` helpers, matching the prior behavior.
        let mut data = Vec::new();
        response
            .into_body()
            .into_reader()
            .read_to_end(&mut data)
            .map_err(|e| match download_error(ureq::Error::from(e), &url) {
                Bc5dDownloadError::NetworkError(msg) => {
                    Bc5dDownloadError::NetworkError(format!("Failed to read response: {}", msg))
                }
                other => other,
            })?;

        // Verify checksum
        let actual_crc = calculate_crc32(&data);
        if actual_crc != expected_crc {
            return Err(Bc5dDownloadError::ChecksumMismatch {
                expected: expected_crc.to_string(),
                actual: actual_crc,
            });
        }

        // Write to file
        let mut file = File::create(dest_path)?;
        file.write_all(&data)?;

        eprintln!("Downloaded {} ({} bytes)", filename, data.len());

        Ok(())
    }

    /// Stub for non-online builds
    #[cfg(not(feature = "online"))]
    fn download_table(
        &self,
        _filename: &str,
        _dest_path: &PathBuf,
        _expected_crc: &str,
    ) -> Result<(), Bc5dDownloadError> {
        Err(Bc5dDownloadError::NetworkError(
            "Online features not enabled. Build with --features online".to_string(),
        ))
    }
}

/// The download error for a failed request or body read: an HTTP status the server answered
/// with is that status (ureq's default `http_status_as_error` makes it an `Err`), never a
/// network failure; a request that ran out of time (ureq's own timeout, or a socket read that
/// timed out) is [`Bc5dDownloadError::Timeout`]; anything else is a
/// [`Bc5dDownloadError::NetworkError`] naming the cause.
#[cfg(feature = "online")]
fn download_error(error: ureq::Error, url: &str) -> Bc5dDownloadError {
    match error {
        ureq::Error::StatusCode(status) => Bc5dDownloadError::ServerError {
            status,
            url: url.to_string(),
        },
        ureq::Error::Timeout(_) => Bc5dDownloadError::Timeout,
        ureq::Error::Io(io_err) if io_err.kind() == std::io::ErrorKind::TimedOut => {
            Bc5dDownloadError::Timeout
        }
        ureq::Error::Io(io_err) => {
            Bc5dDownloadError::NetworkError(format!("Connection failed: {}", io_err))
        }
        other => Bc5dDownloadError::NetworkError(format!("{}", other)),
    }
}

/// Get the platform-specific cache directory for BC5D tables. Under this package's test
/// harness, only a private temporary cache or home counts ([`crate::harness_guard`]).
pub fn get_cache_directory() -> Result<PathBuf, Bc5dDownloadError> {
    cache_directory_in(
        crate::harness_guard::cache_dir(),
        crate::harness_guard::home_dir(),
    )
}

/// The BC5D cache directory inside the user's `cache` directory, or else inside `home`.
fn cache_directory_in(
    cache: Option<PathBuf>,
    home: Option<PathBuf>,
) -> Result<PathBuf, Bc5dDownloadError> {
    // Try to use the dirs crate for platform-specific directories
    if let Some(cache_dir) = cache {
        return Ok(cache_dir.join("ballistics-engine").join("bc5d"));
    }

    // Fallback to home directory
    if let Some(home) = home {
        #[cfg(target_os = "macos")]
        return Ok(home
            .join("Library")
            .join("Caches")
            .join("ballistics-engine")
            .join("bc5d"));

        #[cfg(target_os = "windows")]
        return Ok(home
            .join("AppData")
            .join("Local")
            .join("ballistics-engine")
            .join("cache")
            .join("bc5d"));

        #[cfg(not(any(target_os = "macos", target_os = "windows")))]
        return Ok(home.join(".cache").join("ballistics-engine").join("bc5d"));
    }

    Err(Bc5dDownloadError::CacheDirectoryError(
        "Could not determine cache directory".to_string(),
    ))
}

/// Calculate CRC32 of a byte slice
fn calculate_crc32(data: &[u8]) -> String {
    const TABLE: [u32; 256] = make_crc32_table();
    let mut crc = 0xFFFFFFFFu32;
    for &byte in data {
        let idx = ((crc ^ byte as u32) & 0xFF) as usize;
        crc = (crc >> 8) ^ TABLE[idx];
    }
    format!("{:08x}", !crc)
}

/// Calculate CRC32 of a file
fn calculate_file_crc32(path: &PathBuf) -> Result<String, std::io::Error> {
    let mut file = File::open(path)?;
    let mut data = Vec::new();
    file.read_to_end(&mut data)?;
    Ok(calculate_crc32(&data))
}

/// Generate CRC32 lookup table (IEEE polynomial)
const fn make_crc32_table() -> [u32; 256] {
    const POLY: u32 = 0xEDB88320;
    let mut table = [0u32; 256];
    let mut i = 0;
    while i < 256 {
        let mut crc = i as u32;
        let mut j = 0;
        while j < 8 {
            if crc & 1 != 0 {
                crc = (crc >> 1) ^ POLY;
            } else {
                crc >>= 1;
            }
            j += 1;
        }
        table[i] = crc;
        i += 1;
    }
    table
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_crc32_calculation() {
        // Test with known value
        let data = b"123456789";
        let crc = calculate_crc32(data);
        assert_eq!(crc, "cbf43926");
    }

    #[test]
    fn test_cache_directory() {
        let temp = std::env::temp_dir();
        let path = cache_directory_in(Some(temp.join("cache")), None).unwrap();
        assert_eq!(
            path,
            temp.join("cache").join("ballistics-engine").join("bc5d")
        );
        let path = cache_directory_in(None, Some(temp.join("home"))).unwrap();
        assert!(path.starts_with(temp.join("home")) && path.ends_with("bc5d"));
        assert!(cache_directory_in(None, None).is_err());
    }

    #[test]
    fn test_caliber_key_conversion() {
        // Test caliber to key conversion
        let caliber: f64 = 0.308;
        let key = format!("{}", (caliber * 1000.0).round() as i32);
        assert_eq!(key, "308");

        let caliber: f64 = 0.224;
        let key = format!("{}", (caliber * 1000.0).round() as i32);
        assert_eq!(key, "224");
    }

    /// A loopback server that answers every request with `status` and an empty body, for
    /// `requests` requests.
    #[cfg(feature = "online")]
    fn answering(status: u16, requests: usize) -> (String, std::thread::JoinHandle<()>) {
        use std::io::{Read, Write};
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}", listener.local_addr().unwrap());
        let server = std::thread::spawn(move || {
            for stream in listener.incoming().take(requests) {
                let mut stream = stream.unwrap();
                let mut request = Vec::new();
                let mut buffer = [0_u8; 1024];
                while !request.windows(4).any(|w| w == b"\r\n\r\n") {
                    match stream.read(&mut buffer) {
                        Ok(0) | Err(_) => break,
                        Ok(read) => request.extend_from_slice(&buffer[..read]),
                    }
                }
                let _ = write!(
                    stream,
                    "HTTP/1.1 {status} Status\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
                );
            }
        });
        (url, server)
    }

    /// An HTTP status from the table server, for the manifest or for a table, is reported as
    /// that status and the URL asked for. It was filed as a network error ("Network error: http
    /// status: 404"), which sent users looking for a connection problem.
    #[cfg(feature = "online")]
    #[test]
    fn a_status_from_the_table_server_is_reported_as_that_status() {
        for status in [403_u16, 404, 500] {
            let (url, server) = answering(status, 2);
            let mut downloader = Bc5dDownloader {
                base_url: url.clone(),
                cache_dir: std::env::temp_dir(),
                force_refresh: true,
                manifest: None,
                timeout: Duration::from_secs(DOWNLOAD_TIMEOUT_SECS),
            };
            let manifest = downloader.available_calibers().unwrap_err();
            let manifest_url = format!("{url}/{MANIFEST_FILE}");
            assert!(
                matches!(&manifest, Bc5dDownloadError::ServerError { status: s, url: u }
                    if *s == status && *u == manifest_url),
                "{manifest:?}"
            );
            assert_eq!(
                manifest.to_string(),
                format!("Server error {status} for {manifest_url}")
            );

            let table = downloader
                .download_table(
                    "bc5d_308.bin",
                    &std::env::temp_dir().join("never-written.bin"),
                    "00000000",
                )
                .unwrap_err();
            assert!(
                matches!(&table, Bc5dDownloadError::ServerError { status: s, url: u }
                    if *s == status && *u == format!("{url}/bc5d_308.bin")),
                "{table:?}"
            );
            server.join().unwrap();
        }
    }

    #[test]
    fn test_error_display() {
        let err = Bc5dDownloadError::CaliberNotAvailable {
            requested: 0.375,
            available: vec![0.224, 0.308, 0.338],
        };
        let msg = format!("{}", err);
        assert!(msg.contains("0.375"));
        assert!(msg.contains("9.5mm"));
        assert!(msg.contains(".224"));
        assert!(msg.contains(".308"));
        assert!(msg.contains(".338"));
    }

    /// A loopback server that answers each connection, in order, with the given bytes
    /// and then holds the connection open without sending more, so the client's
    /// timeout is what ends the request.
    #[cfg(feature = "online")]
    fn stalling_server(responses: Vec<&'static [u8]>) -> String {
        use std::io::{BufRead, BufReader};
        let listener = std::net::TcpListener::bind("127.0.0.1:0").unwrap();
        let url = format!("http://{}", listener.local_addr().unwrap());
        std::thread::spawn(move || {
            let mut held = Vec::new();
            for response in responses {
                let Ok((mut stream, _)) = listener.accept() else {
                    return;
                };
                // Read the request head before answering.
                let mut reader = BufReader::new(stream.try_clone().unwrap());
                let mut line = String::new();
                while reader.read_line(&mut line).is_ok_and(|n| n > 0) && line != "\r\n" {
                    line.clear();
                }
                let _ = stream.write_all(response);
                let _ = stream.flush();
                held.push(stream);
            }
            std::thread::sleep(Duration::from_secs(10));
        });
        url
    }

    #[cfg(feature = "online")]
    fn downloader_with_timeout(base_url: &str, timeout: Duration) -> Bc5dDownloader {
        let cache_dir = std::env::temp_dir().join(format!(
            "bc5d-timeout-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::create_dir_all(&cache_dir).unwrap();
        Bc5dDownloader {
            base_url: base_url.to_string(),
            cache_dir,
            force_refresh: true,
            manifest: None,
            timeout,
        }
    }

    /// A server that never answers the manifest request is a `Timeout`, not a
    /// `NetworkError("Connection failed: timed out")`.
    #[cfg(feature = "online")]
    #[test]
    fn manifest_request_that_gets_no_answer_is_a_timeout() {
        let url = stalling_server(vec![b""]);
        let mut downloader = downloader_with_timeout(&url, Duration::from_millis(300));
        let err = downloader.available_calibers().unwrap_err();
        assert!(matches!(err, Bc5dDownloadError::Timeout), "{err:?}");
        assert_eq!(err.to_string(), "Download timed out");
    }

    /// A manifest body that stops arriving is a `Timeout`, not a parse error.
    #[cfg(feature = "online")]
    #[test]
    fn manifest_body_that_stops_arriving_is_a_timeout() {
        let url = stalling_server(vec![
            b"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: 500\r\n\r\n{\"version\"",
        ]);
        let mut downloader = downloader_with_timeout(&url, Duration::from_millis(300));
        let err = downloader.available_calibers().unwrap_err();
        assert!(matches!(err, Bc5dDownloadError::Timeout), "{err:?}");
    }

    /// A table body that stops arriving is a `Timeout`, not a read error.
    #[cfg(feature = "online")]
    #[test]
    fn table_body_that_stops_arriving_is_a_timeout() {
        const MANIFEST: &[u8] = b"HTTP/1.1 200 OK\r\nContent-Type: application/json\r\nContent-Length: 103\r\nConnection: close\r\n\r\n{\"version\":\"1\",\"generated\":\"t\",\"tables\":{\"308\":{\"file\":\"bc5d_308.bin\",\"size\":1000,\"crc32\":\"00000000\"}}}";
        let url = stalling_server(vec![
            MANIFEST,
            b"HTTP/1.1 200 OK\r\nContent-Length: 1000\r\n\r\nBC5D",
        ]);
        let mut downloader = downloader_with_timeout(&url, Duration::from_millis(300));
        let err = downloader.ensure_table(0.308).unwrap_err();
        assert!(matches!(err, Bc5dDownloadError::Timeout), "{err:?}");
    }
}
