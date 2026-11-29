//! Process memory probe (Linux `/proc/self/status`): resident set size now
//! (`VmRSS`) and its high-water mark (`VmHWM`). Elsewhere, or when procfs is
//! unreadable, both return `None` (reported as unmeasured, never `0`).

/// Resident set size of this process in bytes (`VmRSS`).
#[must_use]
pub fn rss_bytes() -> Option<u64> {
    field("VmRSS:")
}

/// Peak resident set size of this process in bytes (`VmHWM`).
#[must_use]
pub fn peak_rss_bytes() -> Option<u64> {
    field("VmHWM:")
}

/// Current resident plus swapped footprint from one procfs sample.
#[must_use]
pub fn live_bytes() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    live_from_status(&text)
}

fn live_from_status(text: &str) -> Option<u64> {
    parse(text, "VmRSS:")?.checked_add(parse(text, "VmSwap:")?)
}

fn field(key: &str) -> Option<u64> {
    let text = std::fs::read_to_string("/proc/self/status").ok()?;
    parse(&text, key)
}

fn parse(text: &str, key: &str) -> Option<u64> {
    let line = text.lines().find(|l| l.starts_with(key))?;
    let mut parts = line[key.len()..].split_whitespace();
    let value: u64 = parts.next()?.parse().ok()?;
    match parts.next() {
        Some("kB") => value.checked_mul(1024),
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_kib_fields_and_rejects_other_units() {
        let text = "Name:\tx\nVmHWM:\t  2048 kB\nVmRSS:\t1024 kB\nVmSwap:\t3 MB\n";
        assert_eq!(parse(text, "VmRSS:"), Some(1024 * 1024));
        assert_eq!(parse(text, "VmHWM:"), Some(2048 * 1024));
        assert_eq!(parse(text, "VmSwap:"), None);
        assert_eq!(parse(text, "VmData:"), None);
        assert_eq!(live_from_status(text), None);
        assert_eq!(
            live_from_status("VmRSS: 1024 kB\nVmSwap: 512 kB\n"),
            Some(1536 * 1024)
        );
    }
}
