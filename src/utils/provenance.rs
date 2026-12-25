//! Best-effort provenance for newly written output files.
//!
//! Git and toolchain commands are captured once at runtime and never make a calculation fail.
//! The capture mode is explicit: these fields describe the execution-time source tree and
//! toolchain, not proof of the tree from which an older binary was built. Clean, pinned CI
//! builds make those trees identical. Historical files without the schema marker have unknown
//! provenance and must not be backfilled from the current checkout.

use std::io::Write;
use std::process::{Command, Stdio};

pub const PROVENANCE_SCHEMA: &str = "marxus-provenance: 1";
pub const CAPTURE_MODE: &str = "runtime-execution-tree-and-toolchain";

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CodeProvenance {
    pub revision: Option<String>,
    pub dirty: Option<bool>,
    pub package_version: &'static str,
    pub toolchain: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunProvenance {
    pub code: CodeProvenance,
    pub settings: Vec<(String, String)>,
}

fn command_output(program: &str, args: &[&str]) -> Option<String> {
    let output = Command::new(program).args(args).output().ok()?;
    if !output.status.success() {
        return None;
    }
    String::from_utf8(output.stdout).ok()
}

fn parse_revision(output: &str) -> Option<String> {
    let revision = output.trim();
    if (revision.len() == 40 || revision.len() == 64)
        && revision.bytes().all(|byte| byte.is_ascii_hexdigit())
    {
        Some(revision.to_string())
    } else {
        None
    }
}

fn parse_toolchain(output: &str) -> Option<String> {
    let toolchain = output.trim();
    if toolchain.starts_with("rustc ")
        && toolchain.len() > "rustc ".len()
        && !toolchain.contains(['\n', '\r'])
    {
        Some(toolchain.to_string())
    } else {
        None
    }
}

fn parse_sha256(output: &str) -> Option<String> {
    let digest = output.split_whitespace().next()?;
    if digest.len() == 64 && digest.bytes().all(|byte| byte.is_ascii_hexdigit()) {
        Some(digest.to_string())
    } else {
        None
    }
}

impl CodeProvenance {
    fn from_outputs(revision: Option<String>, status: Option<String>, toolchain: Option<String>) -> Self {
        Self {
            revision: revision.as_deref().and_then(parse_revision),
            dirty: status.map(|status| !status.trim().is_empty()),
            package_version: env!("CARGO_PKG_VERSION"),
            toolchain: toolchain.as_deref().and_then(parse_toolchain),
        }
    }

    /// Capture the execution-time source tree and toolchain without panicking or propagating
    /// command errors. Revision and dirty state are independent and can separately be unknown.
    pub fn capture_from(manifest_dir: &str) -> Self {
        let revision = command_output("git", &["-C", manifest_dir, "rev-parse", "--verify", "HEAD"]);
        let status = command_output(
            "git",
            &["-C", manifest_dir, "status", "--porcelain=v1", "--untracked-files=all"],
        );
        let toolchain = command_output("rustc", &["--version"]);
        Self::from_outputs(revision, status, toolchain)
    }

    pub fn capture() -> Self {
        Self::capture_from(env!("CARGO_MANIFEST_DIR"))
    }
}

impl RunProvenance {
    pub fn capture() -> Self {
        Self { code: CodeProvenance::capture(), settings: Vec::new() }
    }

    pub fn set(&mut self, key: impl Into<String>, value: impl Into<String>) {
        self.settings.push((key.into(), value.into()));
    }
}

/// SHA-256 of bytes when the system `sha256sum` is available; otherwise `None`.
/// The bytes are sent over stdin, so hashing does not require a second read of a path.
/// This is best-effort metadata and is never a reason to reject a run.
pub fn bytes_sha256(bytes: &[u8]) -> Option<String> {
    let mut child = Command::new("sha256sum")
        .arg("-")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .ok()?;
    let Some(mut stdin) = child.stdin.take() else {
        let _ = child.kill();
        let _ = child.wait();
        return None;
    };
    if stdin.write_all(bytes).is_err() {
        let _ = child.kill();
        let _ = child.wait();
        return None;
    }
    drop(stdin);
    let output = child.wait_with_output().ok()?;
    if !output.status.success() {
        return None;
    }
    String::from_utf8(output.stdout).ok().as_deref().and_then(parse_sha256)
}

/// SHA-256 of an input file when the system `sha256sum` is available; otherwise `None`.
/// This is best-effort metadata and is never a reason to reject a run.
// The explicit legacy demo compiles this module too; retain the helper for its duplicate utility modules.
#[allow(dead_code)]
pub fn file_sha256(path: &str) -> Option<String> {
    bytes_sha256(&std::fs::read(path).ok()?)
}

fn clean_key(key: &str) -> String {
    key.chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '.' | '_' | '-') {
                character
            } else {
                '_'
            }
        })
        .collect()
}

fn clean_value(value: &str) -> String {
    value
        .chars()
        .map(|character| if matches!(character, '\n' | '\r' | '\t') { ' ' } else { character })
        .collect::<String>()
        .trim()
        .to_string()
}

/// Write one versioned comment header. Both human reports and the deck's established CSV
/// files already use `#` comments, so the same representation is safe for those three outputs.
/// Raw CSV formats without a comment contract are deliberately not changed by this function.
pub fn write_header<W: Write>(out: &mut W, provenance: &RunProvenance) -> std::io::Result<()> {
    writeln!(out, "# {PROVENANCE_SCHEMA}")?;
    writeln!(out, "# capture-mode: {CAPTURE_MODE}")?;
    writeln!(out, "# package-version: {}", provenance.code.package_version)?;
    writeln!(
        out,
        "# source-revision: {}",
        provenance.code.revision.as_deref().unwrap_or("unknown")
    )?;
    writeln!(
        out,
        "# source-dirty: {}",
        match provenance.code.dirty {
            Some(true) => "true",
            Some(false) => "false",
            None => "unknown",
        }
    )?;
    writeln!(
        out,
        "# execution-toolchain: {}",
        provenance.code.toolchain.as_deref().unwrap_or("unknown")
    )?;
    for (key, value) in &provenance.settings {
        writeln!(out, "# setting.{}: {}", clean_key(key), clean_value(value))?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const REVISION: &str = "0123456789abcdef0123456789abcdef01234567";

    #[test]
    fn command_results_cover_known_unknown_and_all_dirty_states() {
        let clean = CodeProvenance::from_outputs(
            Some(format!("{REVISION}\n")),
            Some(String::new()),
            Some("rustc 1.98.0 (88d9e12ae 2026-08-18)\n".into()),
        );
        assert_eq!(clean.revision.as_deref(), Some(REVISION));
        assert_eq!(clean.dirty, Some(false));
        assert!(clean.toolchain.as_deref().unwrap().starts_with("rustc 1.98.0"));

        let dirty = CodeProvenance::from_outputs(
            Some(REVISION.into()),
            Some(" M Cargo.toml\n?? new-file\n".into()),
            None,
        );
        assert_eq!(dirty.dirty, Some(true));
        assert_eq!(dirty.toolchain, None);

        let unknown = CodeProvenance::from_outputs(None, None, None);
        assert_eq!(unknown.revision, None);
        assert_eq!(unknown.dirty, None);
        assert_eq!(unknown.toolchain, None);

        // Malformed revision output does not erase an independently valid dirty result.
        let malformed = CodeProvenance::from_outputs(Some("not-a-revision\n".into()), Some(String::new()), None);
        assert_eq!(malformed.revision, None);
        assert_eq!(malformed.dirty, Some(false));
        assert!(command_output("/definitely/not/a/program", &[]).is_none());
    }

    #[test]
    fn sha256_parser_requires_one_full_hex_digest() {
        let digest = "a".repeat(64);
        assert_eq!(parse_sha256(&format!("{digest}  deck.inp\n")).as_deref(), Some(digest.as_str()));
        assert_eq!(parse_sha256("abc  deck.inp"), None);
        assert_eq!(parse_sha256(""), None);
    }

    #[test]
    fn byte_hasher_matches_standard_vectors_when_sha256sum_is_available() {
        if command_output("sha256sum", &["--version"]).is_some() {
            assert_eq!(
                bytes_sha256(b"abc").as_deref(),
                Some("ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad")
            );
            assert_eq!(
                bytes_sha256(b"").as_deref(),
                Some("e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855")
            );
        }
    }

    #[test]
    fn header_is_versioned_sanitized_and_explicit_about_unknowns() {
        let mut provenance = RunProvenance {
            code: CodeProvenance::from_outputs(
                Some(REVISION.into()),
                Some(String::new()),
                Some("rustc 1.98.0\n".into()),
            ),
            settings: vec![("bad key\n".into(), "first\nsecond\tthird".into())],
        };
        let mut bytes = Vec::new();
        write_header(&mut bytes, &provenance).unwrap();
        let text = String::from_utf8(bytes).unwrap();
        assert_eq!(text.matches(PROVENANCE_SCHEMA).count(), 1);
        assert!(text.contains(&format!("# source-revision: {REVISION}\n")));
        assert!(text.contains("# source-dirty: false\n"));
        assert!(text.contains("# setting.bad_key_: first second third\n"));
        assert!(text.lines().all(|line| line.starts_with('#')));

        provenance.code = CodeProvenance::from_outputs(None, None, None);
        provenance.settings.clear();
        let mut bytes = Vec::new();
        write_header(&mut bytes, &provenance).unwrap();
        let text = String::from_utf8(bytes).unwrap();
        assert!(text.contains("# source-revision: unknown\n"));
        assert!(text.contains("# source-dirty: unknown\n"));
        assert!(text.contains("# execution-toolchain: unknown\n"));
    }
}
