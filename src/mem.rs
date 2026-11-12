//! Process memory reporting — peak (high-water) and current resident set size.
//!
//! Reads Linux `/proc/self/status` (`VmHWM` = peak RSS, `VmRSS` = current RSS). Pure
//! file parsing — no `unsafe`, no extra dependencies. On platforms without procfs
//! (e.g. macOS) both functions return `None` and reporting is silently skipped; Terra
//! runs on Linux, which is where these numbers matter.
//!
//! Two complementary numbers:
//!   * [`peak_rss_mb`] — high-water mark, logged once at job end by [`log_peak`] (wired
//!     in `main`, so every subcommand reports it). Size a Terra/WDL `memory_gb` from this.
//!   * [`current_rss_mb`] — instantaneous RSS, folded into the long-running tools'
//!     progress lines so memory can be watched as a job runs.

use tracing::info;

/// Parse a `/proc/self/status` line like `VmHWM:\t  123456 kB` → the kB value.
fn read_status_kb(field: &str) -> Option<u64> {
    let status = std::fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix(field) {
            return rest.split_whitespace().next()?.parse().ok();
        }
    }
    None
}

/// Peak resident set size (high-water mark) in MiB, or `None` off-Linux.
pub fn peak_rss_mb() -> Option<u64> {
    read_status_kb("VmHWM:").map(|kb| kb / 1024)
}

/// Current resident set size in MiB, or `None` off-Linux.
pub fn current_rss_mb() -> Option<u64> {
    read_status_kb("VmRSS:").map(|kb| kb / 1024)
}

/// Current RSS in MiB for inline progress fields, falling back to 0 when unavailable
/// (e.g. non-Linux). Use in `info!`/`eprintln!` progress lines.
pub fn current_rss_mb_or_zero() -> u64 {
    current_rss_mb().unwrap_or(0)
}

/// Log peak (and current, when available) resident memory. Called once at job end.
pub fn log_peak() {
    match (peak_rss_mb(), current_rss_mb()) {
        (Some(peak), Some(cur)) => {
            info!(
                peak_rss_mb = peak,
                current_rss_mb = cur,
                "peak resident memory"
            )
        }
        (Some(peak), None) => info!(peak_rss_mb = peak, "peak resident memory"),
        _ => {}
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rss_readable_on_linux_and_safe_elsewhere() {
        if cfg!(target_os = "linux") {
            // Terra/CI platform: both must be readable from procfs.
            assert!(peak_rss_mb().is_some(), "VmHWM should be readable on Linux");
            assert!(
                current_rss_mb().is_some(),
                "VmRSS should be readable on Linux"
            );
        }
        // Must never panic on any platform (macOS dev returns None).
        let _ = (peak_rss_mb(), current_rss_mb(), current_rss_mb_or_zero());
    }
}
