//! Persistent Workbench catalog. The run root is already a per-project
//! setting. Subdirectories of Systems contain editable projects. Each
//! run_* directory contains a frozen execution snapshot. The catalog is
//! reconstructed from those files, so it needs no central database, lock
//! file, application account, or write access to the original input.
use super::project::{self, Project};
use super::runner::{RunOutcome, RunStatus};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::{Path, PathBuf};

pub(super) const PROJECT: &str = "project.marxus.json";
const RECORD: &str = "workbench.json";
const SYSTEMS: &str = "Systems";

/// A directory name is a single component, never an arbitrary path.
/// Reject control characters and special names that cannot travel safely
/// with a project between Linux, macOS and Windows filesystems.
pub(super) fn system_name(name: &str) -> Result<&str, String> {
    let s = name.trim();
    if s.is_empty()
        || s.starts_with('.')
        || s.ends_with('.')
        || s.len() > 150
        || s.chars()
            .any(|c| c.is_control() || r#"<>:"/\|?*"#.contains(c))
    {
        return Err(
            "Choose a short system name without path separators, special file characters, or leading or trailing dots."
                .into(),
        );
    }
    Ok(s)
}

/// Derive the human name only for a managed project. Opening a standalone
/// JSON project elsewhere retains its own file name.
pub(super) fn system_title(path: &Path) -> Option<&str> {
    if path.file_name()? != PROJECT {
        return None;
    }
    let dir = path.parent()?;
    if dir.parent()?.file_name()? != SYSTEMS {
        return None;
    }
    dir.file_name()?.to_str()
}

/// Resolve the run root once, independently of any later input changes.
/// Opening the library never creates files until Save or Run is chosen.
pub(super) fn absolute(path: &Path) -> PathBuf {
    path.canonicalize()
        .unwrap_or_else(|_| std::path::absolute(path).unwrap_or_else(|_| path.to_owned()))
}

/// Create one independently editable project. Each tabulated preparation is
/// copied using exactly the runner's byte-preserving snapshot procedure.
/// Publish JSON last so an interrupted copy cannot be listed as a system.
/// The exclusive directory creation closes the name-collision race between
/// two windows. No existing project, run or source file is overwritten.
pub(super) fn save_system(project: &Project, root: &Path, name: &str) -> Result<PathBuf, String> {
    let name = system_name(name)?;
    if project.deck_text.trim().is_empty() {
        return Err("Open an input first.".into());
    }
    project.settings.validate()?;
    let snapshot = project::snapshot_deck(&project.deck_text, &project.base_dir())?;
    let json = project.project_json_for(&snapshot.deck_text, &project.settings)?;
    let parent = root.join(SYSTEMS);
    fs::create_dir_all(&parent).map_err(|e| format!("Cannot create {}. {e}", parent.display()))?;
    let dir = parent.join(name);
    fs::create_dir(&dir).map_err(|e| {
        if e.kind() == std::io::ErrorKind::AlreadyExists {
            format!("“{name}” already exists. Choose another name for the copy.")
        } else {
            format!("Cannot create {}. {e}", dir.display())
        }
    })?;
    snapshot.materialize_files(&dir)?;
    let path = dir.join(PROJECT);
    project::atomic_write(&path, json.as_bytes())?;
    Ok(path)
}

/// Recognize run files through the runner's own directory convention and
/// command log. Save As and table exports must preserve previous inputs
/// and results even when a user opens a run snapshot directly from disk.
pub(super) fn protect_snapshot(path: &Path) -> Result<(), String> {
    let checked = path.canonicalize().unwrap_or_else(|_| path.to_path_buf());
    let Some(parent) = checked.parent() else {
        return Ok(());
    };
    let aux = parent.file_name().is_some_and(|s| s == "marxus_inputs");
    let dir = if aux {
        parent.parent().unwrap_or(parent)
    } else {
        parent
    };
    let reserved = matches!(
        checked.file_name().and_then(|s| s.to_str()),
        Some(
            "input.inp"
                | "project.marxus.json"
                | "report.txt"
                | "console.log"
                | "results.csv"
                | "results_tables.csv"
                | "snapshot-inputs.txt"
                | "command.txt"
                | "workbench.json"
        )
    );
    if (aux || reserved) && run_id(dir).is_some() && dir.join("command.txt").is_file() {
        return Err(
            "That file belongs to a frozen run. Duplicate the run in Systems & runs or choose another file name.".into(),
        );
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub(super) enum State {
    Pending,
    Complete,
    Review,
    BalanceFailed,
    Failed,
    Stopped,
    Legacy,
    Incomplete,
    /// Reference data live in the binary. Never persist them or accept
    /// an archived status claiming this origin.
    #[serde(skip)]
    Example,
}

impl State {
    /// Legacy results still pass through CSV and partial-output checks
    /// before presentation. They lack the newer recorded process status.
    pub fn readable(self) -> bool {
        matches!(
            self,
            Self::Complete | Self::Review | Self::BalanceFailed | Self::Legacy
        )
    }

    /// A known balance failure can still be opened for diagnosis.
    /// The plot reader screens legacy results again from the CSVs.
    pub fn plottable(self) -> bool {
        self.readable() && self != Self::BalanceFailed
    }

    /// Distinguish an interrupted or still-active calculation from failure.
    pub fn label(self) -> &'static str {
        match self {
            Self::Pending => "Pending",
            Self::Complete => "Completed",
            Self::Review => "Completed with issues",
            Self::BalanceFailed => "Balance failed",
            Self::Failed => "Failed",
            Self::Stopped => "Stopped",
            Self::Legacy => "Earlier run",
            Self::Incomplete => "Incomplete",
            Self::Example => "Stored example",
        }
    }
}

/// Presentation metadata lives beside the run and never changes solver
/// inputs, provenance records, print files or the execution command.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct Record {
    pub system: String,
    pub note: String,
    pub method: String,
    pub bath: String,
    pub state: State,
}

impl Record {
    /// Replace the small status file atomically on launch and completion.
    /// Caller reports errors independently from the process exit status.
    pub fn write(&self, dir: &Path) -> Result<(), String> {
        let bytes = serde_json::to_vec_pretty(self).map_err(|e| e.to_string())?;
        project::atomic_write(&dir.join(RECORD), &bytes)
    }

    /// The immutable name and optional note are both part of legends.
    pub fn label(&self) -> String {
        if self.note.is_empty() {
            self.system.clone()
        } else {
            format!("{} · {}", self.system, self.note)
        }
    }

    /// Recover the original deck filename for pre-catalog runs. Such data
    /// are marked explicitly, and still require all result files.
    fn read(path: &Path) -> Self {
        let file = path.join(RECORD);
        let mut state = State::Legacy;
        if file.exists() {
            if fs::metadata(&file).is_ok_and(|m| m.len() <= 65_536) {
                if let Some(record) = fs::read(&file)
                    .ok()
                    .and_then(|bytes| serde_json::from_slice(&bytes).ok())
                {
                    return record;
                }
            }
            // A corrupt status file must never promote a failed run to usable.
            state = State::Incomplete;
        }
        let name = bounded_log(&path.join("command.txt"), 8192)
            .lines()
            .find_map(|l| l.strip_prefix("deck_file_name="))
            .and_then(|s| serde_json::from_str::<String>(s).ok())
            .unwrap_or_else(|| "Earlier input".into());
        Self {
            system: name,
            note: String::new(),
            method: String::new(),
            bath: String::new(),
            state,
        }
    }
}

/// Read only a bounded prefix. Old console files can be very large and
/// the complete text remains accessible from the run directory.
pub(super) fn bounded_log(path: &Path, limit: u64) -> String {
    use std::io::Read;
    let mut bytes = Vec::new();
    if let Ok(file) = fs::File::open(path) {
        let _ = file.take(limit).read_to_end(&mut bytes);
    }
    String::from_utf8_lossy(&bytes).into_owned()
}

/// Sort timestamps numerically. Nanoseconds written by the runner have no
/// leading zeros. Lexical order would scramble runs within the same second.
fn run_id(path: &Path) -> Option<(u64, u32)> {
    let mut parts = path.file_name()?.to_str()?.strip_prefix("run_")?.split('_');
    let t = parts.next()?.parse().ok()?;
    let ns = parts.next()?.parse().ok()?;
    parts.next()?.strip_prefix("pid")?.parse::<u32>().ok()?;
    parts.next()?.parse::<u64>().ok()?;
    Some((t, ns))
}

#[derive(Clone, Debug)]
pub(super) struct Run {
    pub directory: PathBuf,
    pub record: Record,
    pub index: usize,
}

impl Run {
    /// The path is the identity. The ordinal is for concise, unambiguous
    /// display even when the user has repeated an unchanged parameter set.
    pub fn label(&self) -> String {
        if self.record.state == State::Example {
            return format!("Stored · {}", self.record.system);
        }
        format!("#{}  {}", self.index, self.record.label())
    }

    /// Reconstruct standard output paths from the actual run directory,
    /// never from user-editable JSON. Reading results cannot run a binary.
    pub fn outcome(&self) -> RunOutcome {
        let dir = &self.directory;
        RunOutcome {
            status: match self.record.state {
                State::Complete | State::Review | State::BalanceFailed | State::Legacy => {
                    RunStatus::Success
                }
                State::Stopped => RunStatus::Stopped,
                _ => RunStatus::Failed,
            },
            exit_code: None,
            run_dir: dir.clone(),
            report_path: dir.join("report.txt"),
            console_path: dir.join("console.log"),
            csv_path: dir.join("results.csv"),
            tables_csv_path: dir.join("results_tables.csv"),
        }
    }
}

#[derive(Clone, Debug)]
pub(super) struct System {
    pub name: String,
    pub path: PathBuf,
}

#[derive(Default)]
pub(super) struct Catalog {
    pub systems: Vec<System>,
    pub runs: Vec<Run>,
}

/// Enumerate actual directories only. Do not follow links to unrelated
/// trees while indexing. A missing root is the ordinary first-launch case.
fn folders(root: &Path) -> Result<Vec<PathBuf>, String> {
    let entries = match fs::read_dir(root) {
        Ok(e) => e,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Vec::new()),
        Err(e) => return Err(format!("Cannot list {}. {e}", root.display())),
    };
    Ok(entries
        .flatten()
        .filter(|x| x.file_type().is_ok_and(|t| t.is_dir()))
        .map(|x| x.path())
        .collect())
}

impl Catalog {
    /// Only small metadata are inspected here, no full CSVs, scientific
    /// validation, network construction or dependencies on a live session.
    pub fn read(root: &Path) -> Result<Self, String> {
        let mut catalog = Self::default();
        for dir in folders(&root.join(SYSTEMS))? {
            let path = dir.join(PROJECT);
            if let Some(name) = system_title(&path).filter(|_| path.is_file()) {
                catalog.systems.push(System {
                    name: name.to_owned(),
                    path,
                });
            }
        }
        catalog
            .systems
            .sort_by_cached_key(|s| s.name.to_lowercase());
        let mut dirs = folders(root)?;
        dirs.retain(|d| {
            run_id(d).is_some() && d.join(PROJECT).is_file() && d.join("command.txt").is_file()
        });
        dirs.sort_by_cached_key(|d| (run_id(d), d.clone()));
        for (i, directory) in dirs.into_iter().enumerate().rev() {
            let mut record = Record::read(&directory);
            if record.state.readable()
                && ["results.csv", "results_tables.csv", "report.txt"]
                    .iter()
                    .any(|file| !directory.join(file).is_file())
            {
                record.state = State::Incomplete;
            }
            catalog.runs.push(Run {
                directory,
                record,
                index: i + 1,
            });
        }
        Ok(catalog)
    }
}

#[cfg(test)]
mod tests {
    use super::super::examples::Example;
    use super::*;

    /// A unique catalog per test. It is the only subtree these tests own.
    fn temp() -> PathBuf {
        let ns = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let d = std::env::temp_dir().join(format!("marxus-shelf-{}-{ns}", std::process::id()));
        fs::create_dir(&d).unwrap();
        d
    }

    /// The original, duplicate and run are three independent sources.
    /// No name or repeated Save as action may overwrite another system.
    #[test]
    fn changing_barrier_in_duplicate_keeps_original_and_settings() {
        let dir = temp();
        let mut p = Example::Thermal.open().unwrap();
        p.settings.run_root = dir.display().to_string();
        p.settings.cores = 2;
        let a = save_system(&p, &dir, "Reference").unwrap();
        let original = Project::open_project(&a).unwrap();
        let b = save_system(&original, &dir, "Higher barrier").unwrap();
        let mut copy = Project::open_project(&b).unwrap();
        copy.deck_text = copy.deck_text.replace("4.42", "5.42");
        copy.save_project(&b).unwrap();
        let new = Project::open_project(&b).unwrap();
        assert_eq!(new.settings.cores, 2);
        let energy = |p: &Project| p.summary.as_ref().unwrap().barriers[0].zero_energy_kcal_mol;
        assert!((energy(&new) - energy(&Project::open_project(&a).unwrap()) - 1.).abs() < 1e-8);
        for bad in ["", "..", "/a", "a/b", "a\\b", "Reference"] {
            assert!(save_system(&p, &dir, bad).is_err());
        }
        assert_eq!(Catalog::read(&dir).unwrap().systems.len(), 2);
        fs::remove_dir_all(dir).unwrap();
    }

    /// File-backed sources have to survive moves and changes to their
    /// upstream copy. This exercises the snapshot path rewriter twice.
    #[test]
    fn tabulated_pulse_files_stay_with_each_copy() {
        let dir = temp();
        let mut p = Example::Shock.open().unwrap();
        p.deck_path = Some(dir.join("model.inp"));
        p.deck_text =
            "Preparation\n  Source beam\n    Profile Tabulated\n      File pulse.csv\n    End\n  End\nEnd\n"
                .into();
        fs::write(dir.join("pulse.csv"), "0,1\n1,0\n").unwrap();
        let first = save_system(&p, &dir, "Pulse").unwrap();
        let source = Project::open_project(&first).unwrap();
        fs::write(dir.join("pulse.csv"), "changed").unwrap();
        let second = save_system(&source, &dir, "Copy").unwrap();
        let file = second.parent().unwrap().join("marxus_inputs/input_000.csv");
        assert_eq!(fs::read_to_string(file).unwrap(), "0,1\n1,0\n");
        fs::remove_dir_all(dir).unwrap();
    }

    /// Discover a fresh catalog without session state. Failed, pending or
    /// partially copied results must never appear as complete curves.
    #[test]
    fn persistence_excludes_partial_runs_and_preserves_run_files() {
        let dir = temp();
        for (i, state) in [
            State::Complete,
            State::Stopped,
            State::Failed,
            State::Pending,
            State::BalanceFailed,
            State::Review,
            State::Complete,
        ]
        .into_iter()
        .enumerate()
        {
            let run = dir.join(format!("run_100_{}_pid55_1", i + 8));
            fs::create_dir(&run).unwrap();
            for f in [
                PROJECT,
                "command.txt",
                "results.csv",
                "results_tables.csv",
                "report.txt",
            ] {
                if i == 6 && f == "report.txt" {
                    continue;
                }
                fs::write(run.join(f), "file").unwrap();
            }
            Record {
                system: "W1".into(),
                note: i.to_string(),
                method: "CSE".into(),
                bath: "1000 K".into(),
                state,
            }
            .write(&run)
            .unwrap();
            assert!(protect_snapshot(&run.join("results.csv")).is_err());
            assert!(protect_snapshot(&run.join("overlay.csv")).is_ok());
            let mut p = Example::Thermal.open().unwrap();
            assert!(p.save_project(&run.join(PROJECT)).is_err());
            assert_eq!(fs::read_to_string(run.join(PROJECT)).unwrap(), "file");
        }
        let catalog = Catalog::read(&dir).unwrap();
        assert_eq!(catalog.runs.len(), 7);
        assert_eq!(catalog.runs[0].record.state, State::Incomplete);
        assert_eq!(catalog.runs[6].record.note, "0");
        assert_eq!(catalog.runs[1].record.state, State::Review);
        assert!(catalog.runs[1].record.state.plottable());
        assert_eq!(catalog.runs[2].record.state, State::BalanceFailed);
        assert!(!catalog.runs[2].record.state.plottable());
        assert_eq!(
            catalog
                .runs
                .iter()
                .filter(|r| r.record.state.readable())
                .count(),
            3
        );
        fs::remove_dir_all(dir).unwrap();
    }
}
