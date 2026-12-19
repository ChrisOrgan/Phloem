//! Asks GitHub whether a newer version of Phloem has been released. Nothing is
//! downloaded or installed, and nothing about the user or their files is sent.

use std::process::Command;
use std::sync::atomic::AtomicBool;

use regex::Regex;

use crate::programs::{curl, run, Work};

pub const VERSION: &str = env!("CARGO_PKG_VERSION");
/// Where releases are published, with tags such as `v1.0.0`.
pub const RELEASES: &str = "https://github.com/ChrisOrgan/Phloem/releases";
const LATEST: &str = "https://api.github.com/repos/ChrisOrgan/Phloem/releases/latest";

#[derive(Clone, Debug, PartialEq)]
pub enum Answer {
    /// This version is out.
    Newer(String),
    UpToDate,
    /// The page has no releases, or cannot be seen by everyone.
    NoRelease,
}

/// The numbers of a version such as `v1.2.3` or `1.2`.
fn numbers(v: &str) -> Option<[u64; 3]> {
    let v = v.trim().trim_start_matches(['v', 'V']);
    let v = v.split(['-', '+']).next()?;
    let mut out = [0; 3];
    for (i, p) in v.split('.').enumerate() {
        *out.get_mut(i)? = p.parse().ok()?;
    }
    Some(out)
}

/// Reads GitHub's answer: the page, then its HTTP status on the last line.
fn read(page: &str, own: &str) -> Result<Answer, String> {
    let (body, status) = page.trim_end().rsplit_once('\n').unwrap_or(("", page.trim()));
    match status.trim() {
        "200" => {}
        "404" => return Ok(Answer::NoRelease),
        "403" | "429" => return Err("GitHub gets too many requests from this network. Try again in an hour.".into()),
        s => return Err(format!("GitHub answered with an error ({})", s)),
    }
    let tag = Regex::new(r#""tag_name"\s*:\s*"([^"]+)""#).unwrap().captures(body).map(|m| m[1].to_string());
    let new = tag.as_deref().and_then(numbers).ok_or("GitHub's answer has no version number")?;
    Ok(if Some(new) > numbers(own) { Answer::Newer(format!("{}.{}.{}", new[0], new[1], new[2])) } else { Answer::UpToDate })
}

pub fn check() -> Result<Answer, String> {
    let mut c: Command = curl();
    c.args(["-q", "-sS", "--max-time", "20", "--proto", "=https", "-A", "Phloem", "-H", "Accept: application/vnd.github+json", "-w", "\n%{http_code}", LATEST]);
    let out = run(c, "The connection to GitHub", &Work::new()?, "", &AtomicBool::new(false))?;
    read(&String::from_utf8_lossy(&out), VERSION)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn versions() {
        let page = |v: &str| format!("{{\n \"url\": \"x\",\n \"tag_name\": \"{}\",\n \"name\": \"n\"}}\n200", v);
        assert_eq!(read(&page("v1.0.1"), "1.0.0"), Ok(Answer::Newer("1.0.1".into())));
        assert_eq!(read(&page("1.10"), "1.9.3"), Ok(Answer::Newer("1.10.0".into())));
        assert_eq!(read(&page("v1.0.0"), "1.0.0"), Ok(Answer::UpToDate));
        assert_eq!(read(&page("v0.9.0"), "1.0.0"), Ok(Answer::UpToDate));
        assert!(read(&page("nightly"), "1.0.0").is_err());
        assert_eq!(read("{\"message\": \"Not Found\"}\n404", "1.0.0"), Ok(Answer::NoRelease));
        assert!(read("{}\n403", "1.0.0").unwrap_err().contains("hour"));
        assert!(read("", "1.0.0").is_err());
        assert!(numbers(VERSION).is_some());
    }

    /// Asks GitHub: `cargo test -- --ignored live_update`.
    #[test]
    #[ignore]
    fn live_update() {
        println!("{:?}", check());
        assert!(check().is_ok());
    }
}
