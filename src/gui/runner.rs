//! Isolated, monitored execution of the MarXus command-line binary.
//!
//! Each run gets a fresh directory and immutable input snapshots. The child is
//! executed directly, without a shell, and its output is streamed both to the
//! GUI and to files in the run directory.

use std::fs::{self, File, OpenOptions};
use std::io::{self, Read, Write};
#[cfg(unix)]
use std::os::unix::process::CommandExt;
use std::path::{Path, PathBuf};
use std::process::{Child, Command, ExitStatus, Stdio};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::mpsc::{self, Receiver, SyncSender, TryRecvError};
use std::sync::Arc;
use std::thread::{self, JoinHandle};
use std::time::{Duration, SystemTime, UNIX_EPOCH};

use super::project::{SnapshotFile, SolverBinary};

const EVENT_CHANNEL_CAPACITY: usize = 1024;
const MAX_EVENTS_PER_POLL: usize = 120;
const MONITOR_INTERVAL: Duration = Duration::from_millis(50);
const READ_CHUNK_SIZE: usize = 8 * 1024;
#[cfg(unix)]
const STOP_TERM_GRACE: Duration = Duration::from_millis(200);

static NEXT_RUN_DIRECTORY_ID: AtomicU64 = AtomicU64::new(0);

/// Everything needed to snapshot and execute one run.
#[derive(Debug, Clone)]
pub struct RunRequest {
    pub binary: SolverBinary,
    pub run_root: PathBuf,
    pub deck_file_name: String,
    pub deck_text: String,
    pub project_json: String,
    /// Arguments after `--input <deck>` and before the runner-supplied `--csv` path.
    pub arguments: Vec<String>,
    /// External Preparation input snapshots written into the isolated run directory.
    pub auxiliary_files: Vec<SnapshotFile>,
}

/// Launch the same image that performed preflight. On Linux the child
/// inherits the Workbench image until exec, so /proc/self/exe still names
/// that image if a rebuild removed or replaced the original file. Keep the
/// human-readable path as argv[0]. Explicit solvers always use their own
/// path, as does the Workbench on platforms without Linux procfs.
fn solver_command(binary: &SolverBinary) -> Command {
    #[cfg(target_os = "linux")]
    if let SolverBinary::Workbench(path) = binary {
        let mut command = Command::new("/proc/self/exe");
        command.arg0(path);
        return command;
    }
    Command::new(binary.path())
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RunEvent {
    Output { stderr: bool, text: String },
    Finished { outcome: RunOutcome },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunStatus {
    Success,
    Failed,
    Stopped,
}

impl RunStatus {
    pub fn label(self) -> &'static str {
        match self {
            Self::Success => "completed successfully",
            Self::Failed => "failed",
            Self::Stopped => "was stopped",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RunOutcome {
    pub status: RunStatus,
    pub exit_code: Option<i32>,
    pub run_dir: PathBuf,
    pub report_path: PathBuf,
    pub console_path: PathBuf,
    pub csv_path: PathBuf,
    pub tables_csv_path: PathBuf,
}

/// A running child and its event stream.
///
/// The worker and reader threads are detached from the UI thread. Dropping the
/// handle requests cancellation and does not delete any files.
pub struct RunHandle {
    receiver: Receiver<RunEvent>,
    stop_requested: Arc<AtomicBool>,
    finished: Arc<AtomicBool>,
    run_dir: PathBuf,
}

impl RunHandle {
    /// Create the run directory and snapshots synchronously, then spawn the child.
    pub fn start(request: RunRequest) -> Result<RunHandle, String> {
        if request.run_root.as_os_str().is_empty() {
            return Err("run root must not be empty".into());
        }
        fs::create_dir_all(&request.run_root).map_err(|error| {
            format!(
                "cannot create run root {}: {error}",
                request.run_root.display()
            )
        })?;
        // Absolute paths remain valid after Command::current_dir(run_dir).
        let run_root = fs::canonicalize(&request.run_root).map_err(|error| {
            format!(
                "cannot resolve run root {}: {error}",
                request.run_root.display()
            )
        })?;
        let run_dir = create_run_directory(&run_root)?;

        let deck_path = run_dir.join("input.inp");
        let project_path = run_dir.join("project.marxus.json");
        let command_path = run_dir.join("command.txt");
        let report_path = run_dir.join("report.txt");
        let console_path = run_dir.join("console.log");
        let csv_path = run_dir.join("results.csv");

        write_new_file(&deck_path, request.deck_text.as_bytes())?;
        write_new_file(&project_path, request.project_json.as_bytes())?;
        write_auxiliary_files(&run_dir, &request.auxiliary_files)?;

        let cores = option_value(&request.arguments, "--ncore")
            .and_then(|value| value.parse::<usize>().ok())
            .unwrap_or(4)
            .clamp(1, 4);
        let mut command = solver_command(&request.binary);
        command
            .arg("--input")
            .arg(&deck_path)
            .args(&request.arguments)
            .arg("--csv")
            .arg(&csv_path)
            .current_dir(&run_dir)
            .env("RAYON_NUM_THREADS", cores.to_string())
            .env("OPENBLAS_NUM_THREADS", "1")
            .env("OMP_NUM_THREADS", "1")
            .stdin(Stdio::null())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        #[cfg(unix)]
        command.process_group(0);

        // Debug formatting records exact argument boundaries without inventing
        // shell quoting or executing any part of the command line.
        let command_record =
            command_record(&command, &request.binary, &request.deck_file_name, &run_dir);
        write_new_file(&command_path, command_record.as_bytes())?;
        let report_file = create_new_file(&report_path)?;
        let console_file = create_new_file(&console_path)?;

        let mut child = command.spawn().map_err(|error| {
            format!(
                "failed to start MarXus executable {}: {error}",
                request.binary.path().display()
            )
        })?;
        let (sender, receiver) = mpsc::sync_channel(EVENT_CHANNEL_CAPACITY);
        let stdout = child.stdout.take();
        let stderr = child.stderr.take();
        let (stdout, stderr) = match (stdout, stderr) {
            (Some(stdout), Some(stderr)) => (stdout, stderr),
            _ => {
                let _ = kill_and_wait(&mut child, &sender);
                return Err("MarXus child did not provide both piped output streams".into());
            }
        };

        let stop_requested = Arc::new(AtomicBool::new(false));
        let finished = Arc::new(AtomicBool::new(false));

        let stdout_sender = sender.clone();
        let stdout_reader = thread::spawn(move || {
            read_stream(
                stdout,
                report_file,
                false,
                "report.txt",
                stdout_sender,
            );
        });
        let stderr_sender = sender.clone();
        let stderr_reader = thread::spawn(move || {
            read_stream(
                stderr,
                console_file,
                true,
                "console.log",
                stderr_sender,
            );
        });

        let worker_stop = Arc::clone(&stop_requested);
        let worker_finished = Arc::clone(&finished);
        let worker_run_dir = run_dir.clone();
        thread::spawn(move || {
            monitor_child(
                child,
                worker_run_dir,
                worker_stop,
                worker_finished,
                sender,
                stdout_reader,
                stderr_reader,
            );
        });

        Ok(RunHandle {
            receiver,
            stop_requested,
            finished,
            run_dir,
        })
    }

    pub fn run_dir(&self) -> &Path {
        &self.run_dir
    }

    /// Drain at most 120 pending events without blocking the UI thread.
    pub fn poll(&mut self) -> Vec<RunEvent> {
        let mut events = Vec::with_capacity(MAX_EVENTS_PER_POLL);
        while events.len() < MAX_EVENTS_PER_POLL {
            match self.receiver.try_recv() {
                Ok(event) => events.push(event),
                Err(TryRecvError::Empty | TryRecvError::Disconnected) => break,
            }
        }
        events
    }

    /// Ask the monitor thread to terminate the child and its process group on Unix.
    /// The resulting outcome is `Stopped`.
    pub fn request_stop(&self) {
        self.stop_requested.store(true, Ordering::Release);
    }

    pub fn is_finished(&self) -> bool {
        self.finished.load(Ordering::Acquire)
    }
}

impl Drop for RunHandle {
    fn drop(&mut self) {
        self.request_stop();
    }
}

fn option_value<'a>(arguments: &'a [String], option: &str) -> Option<&'a str> {
    arguments
        .iter()
        .position(|argument| argument == option)
        .and_then(|index| arguments.get(index + 1))
        .map(String::as_str)
}

fn write_auxiliary_files(run_dir: &Path, files: &[SnapshotFile]) -> Result<(), String> {
    let mut manifest = String::from("Original Preparation File reference -> run-local snapshot\n");
    if files.is_empty() {
        manifest.push_str("(no external Preparation files)\n");
    }
    for file in files {
        let relative = &file.relative_path;
        if relative.is_absolute()
            || relative.components().any(|component| {
                !matches!(component, std::path::Component::Normal(_) | std::path::Component::CurDir)
            })
        {
            return Err(format!("unsafe auxiliary snapshot path '{}'", relative.display()));
        }
        let destination = run_dir.join(relative);
        let parent = destination
            .parent()
            .ok_or_else(|| format!("auxiliary path '{}' has no parent", destination.display()))?;
        fs::create_dir_all(parent).map_err(|error| {
            format!("cannot create auxiliary directory {}: {error}", parent.display())
        })?;
        write_new_file(&destination, &file.contents).map_err(|error| {
            format!(
                "cannot write Preparation input snapshot to {}: {error}",
                destination.display()
            )
        })?;
        manifest.push_str(&format!(
            "{} -> {} (source: {})\n",
            file.original_reference,
            relative.display(),
            file.source_path.display()
        ));
    }
    write_new_file(&run_dir.join("snapshot-inputs.txt"), manifest.as_bytes())
}

fn create_run_directory(run_root: &Path) -> Result<PathBuf, String> {
    loop {
        let timestamp = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_err(|error| format!("cannot timestamp run directory: {error}"))?;
        let sequence = NEXT_RUN_DIRECTORY_ID.fetch_add(1, Ordering::Relaxed);
        let name = format!(
            "run_{}_{}_pid{}_{}",
            timestamp.as_secs(),
            timestamp.subsec_nanos(),
            std::process::id(),
            sequence
        );
        let path = run_root.join(name);
        match fs::create_dir(&path) {
            Ok(()) => return Ok(path),
            Err(error) if error.kind() == io::ErrorKind::AlreadyExists => continue,
            Err(error) => {
                return Err(format!(
                    "cannot create run directory {}: {error}",
                    path.display()
                ));
            }
        }
    }
}

fn create_new_file(path: &Path) -> Result<File, String> {
    OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)
        .map_err(|error| format!("cannot create {}: {error}", path.display()))
}

fn write_new_file(path: &Path, contents: &[u8]) -> Result<(), String> {
    let mut file = create_new_file(path)?;
    file.write_all(contents)
        .map_err(|error| format!("cannot write {}: {error}", path.display()))?;
    file.flush()
        .map_err(|error| format!("cannot flush {}: {error}", path.display()))
}

fn sanitize_deck_file_name(name: &str) -> String {
    if name.is_empty() {
        return "unnamed-deck".into();
    }
    name.chars()
        .map(|character| {
            if character.is_ascii_alphanumeric() || matches!(character, '.' | '_' | '-') {
                character
            } else {
                '_'
            }
        })
        .collect()
}

/// Record the selected executable and exact arguments for this snapshot.
/// Identify a launch from the running Workbench separately, since a
/// process-local executable link would mean something else in a terminal.
fn command_record(
    command: &Command,
    binary: &SolverBinary,
    deck_file_name: &str,
    run_dir: &Path,
) -> String {
    let mut record = String::from(
        "# MarXus GUI run command; one argument per line. This is metadata, not a shell script.\n",
    );
    record.push_str(&format!(
        "deck_file_name={:?}\n",
        sanitize_deck_file_name(deck_file_name)
    ));
    record.push_str(&format!("working_directory={:?}\n", run_dir.as_os_str()));
    record.push_str(&format!("executable={:?}\n", binary.path().as_os_str()));
    if matches!(binary, SolverBinary::Workbench(_)) {
        record.push_str("solver_source=\"running Workbench\"\n");
    }
    for argument in command.get_args() {
        record.push_str(&format!("argument={argument:?}\n"));
    }
    record
}

fn read_stream<R: Read>(
    mut reader: R,
    mut file: File,
    stderr: bool,
    stream_name: &'static str,
    sender: SyncSender<RunEvent>,
) {
    let mut buffer = [0_u8; READ_CHUNK_SIZE];
    let mut file_writable = true;
    loop {
        match reader.read(&mut buffer) {
            Ok(0) => break,
            Ok(count) => {
                let bytes = &buffer[..count];
                if file_writable {
                    if let Err(error) = file.write_all(bytes) {
                        file_writable = false;
                        send_diagnostic(
                            &sender,
                            format!("cannot write {stream_name}: {error}"),
                        );
                    }
                }
                let _ = sender.send(RunEvent::Output {
                    stderr,
                    text: String::from_utf8_lossy(bytes).into_owned(),
                });
            }
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => {
                send_diagnostic(&sender, format!("cannot read {stream_name}: {error}"));
                break;
            }
        }
    }
    if file_writable {
        if let Err(error) = file.flush() {
            send_diagnostic(&sender, format!("cannot flush {stream_name}: {error}"));
        }
    }
}

fn send_diagnostic(sender: &SyncSender<RunEvent>, message: String) {
    let _ = sender.send(RunEvent::Output {
        stderr: true,
        text: format!("[runner] {message}\n"),
    });
}

#[cfg(unix)]
extern "C" {
    #[link_name = "kill"]
    fn c_kill(pid: i32, signal: i32) -> i32;
}

#[cfg(unix)]
fn signal_process_group(child: &Child, signal: i32) -> io::Result<()> {
    const ESRCH: i32 = 3;

    let process_group = i32::try_from(child.id()).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            "child process ID cannot be represented as a process group ID",
        )
    })?;
    // SAFETY: the negative PID selects only the new process group created for
    // this child by CommandExt::process_group(0); kill has no memory-safety
    // preconditions.
    if unsafe { c_kill(-process_group, signal) } == 0 {
        return Ok(());
    }
    let error = io::Error::last_os_error();
    if error.raw_os_error() == Some(ESRCH) {
        // The whole group exited between try_wait and this signal.
        Ok(())
    } else {
        Err(error)
    }
}

#[cfg(unix)]
fn kill_and_wait(child: &mut Child, sender: &SyncSender<RunEvent>) -> Option<ExitStatus> {
    const SIGKILL: i32 = 9;
    const SIGTERM: i32 = 15;

    if let Err(error) = signal_process_group(child, SIGTERM) {
        send_diagnostic(
            sender,
            format!("cannot send TERM to MarXus process group: {error}"),
        );
    }
    // Do not reap the direct child during the grace period. When it has not
    // already been reaped, a TERM exit leaves a zombie that keeps its PID (and
    // process-group ID) from being recycled before the final KILL.
    thread::sleep(STOP_TERM_GRACE);
    if let Err(error) = signal_process_group(child, SIGKILL) {
        send_diagnostic(
            sender,
            format!("cannot send KILL to MarXus process group: {error}"),
        );
    }
    // Also cover a direct child that changed its own process group.
    if let Err(error) = child.kill() {
        if error.kind() != io::ErrorKind::InvalidInput {
            send_diagnostic(sender, format!("cannot kill MarXus child: {error}"));
        }
    }
    wait_for_child(child, sender)
}

#[cfg(not(unix))]
fn kill_and_wait(child: &mut Child, sender: &SyncSender<RunEvent>) -> Option<ExitStatus> {
    if let Err(error) = child.kill() {
        // InvalidInput means the child exited between try_wait and kill.
        if error.kind() != io::ErrorKind::InvalidInput {
            send_diagnostic(sender, format!("cannot kill MarXus child: {error}"));
        }
    }
    wait_for_child(child, sender)
}

fn wait_for_child(child: &mut Child, sender: &SyncSender<RunEvent>) -> Option<ExitStatus> {
    match child.wait() {
        Ok(status) => Some(status),
        Err(error) => {
            send_diagnostic(sender, format!("cannot wait for MarXus child: {error}"));
            None
        }
    }
}

fn monitor_child(
    mut child: Child,
    run_dir: PathBuf,
    stop_requested: Arc<AtomicBool>,
    finished: Arc<AtomicBool>,
    sender: SyncSender<RunEvent>,
    stdout_reader: JoinHandle<()>,
    stderr_reader: JoinHandle<()>,
) {
    let mut stopped = false;
    let mut monitor_failed = false;
    let mut exit_status = loop {
        // Give an already-requested cancellation deterministic precedence over
        // a simultaneous natural exit; otherwise Stop could be reported as a
        // failed calculation depending on thread scheduling.
        if stop_requested.load(Ordering::Acquire) {
            stopped = true;
            break kill_and_wait(&mut child, &sender);
        }
        match child.try_wait() {
            Ok(Some(status)) => break Some(status),
            Ok(None) => {}
            Err(error) => {
                monitor_failed = true;
                send_diagnostic(&sender, format!("cannot monitor MarXus child: {error}"));
                break kill_and_wait(&mut child, &sender);
            }
        }

        thread::sleep(MONITOR_INTERVAL);
    };

    // Do not emit Finished until both streams have reached EOF and all partial
    // output has been written. Poll reader completion so cancellation can still
    // kill the group if the direct child exited but a grandchild inherited a pipe.
    while !stdout_reader.is_finished() || !stderr_reader.is_finished() {
        if !stopped && stop_requested.load(Ordering::Acquire) {
            stopped = true;
            exit_status = kill_and_wait(&mut child, &sender);
        }
        thread::sleep(MONITOR_INTERVAL);
    }
    // Joining also reaps every reader thread.
    if stdout_reader.join().is_err() {
        send_diagnostic(&sender, "stdout reader thread panicked".into());
    }
    if stderr_reader.join().is_err() {
        send_diagnostic(&sender, "stderr reader thread panicked".into());
    }

    let exit_code = exit_status.as_ref().and_then(|status| status.code());
    let status = if stopped {
        RunStatus::Stopped
    } else if monitor_failed {
        RunStatus::Failed
    } else if exit_status
        .as_ref()
        .is_some_and(|status| status.success())
    {
        RunStatus::Success
    } else {
        RunStatus::Failed
    };
    let outcome = RunOutcome {
        status,
        exit_code,
        report_path: run_dir.join("report.txt"),
        console_path: run_dir.join("console.log"),
        csv_path: run_dir.join("results.csv"),
        tables_csv_path: run_dir.join("results_tables.csv"),
        run_dir,
    };
    let _ = sender.send(RunEvent::Finished { outcome });
    finished.store(true, Ordering::Release);
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::ffi::OsStr;
    use std::time::Instant;

    static NEXT_TEST_DIRECTORY_ID: AtomicU64 = AtomicU64::new(0);

    struct TestDirectory {
        path: PathBuf,
    }

    impl TestDirectory {
        fn new(label: &str) -> Self {
            let nonce = SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap()
                .as_nanos();
            let sequence = NEXT_TEST_DIRECTORY_ID.fetch_add(1, Ordering::Relaxed);
            let path = std::env::temp_dir().join(format!(
                ".marxus-runner-{label}-{}-{nonce}-{sequence}",
                std::process::id()
            ));
            fs::create_dir(&path).unwrap();
            let path = fs::canonicalize(path).unwrap();
            Self { path }
        }
    }

    impl Drop for TestDirectory {
        fn drop(&mut self) {
            let _ = fs::remove_dir_all(&self.path);
        }
    }

    fn request(binary: &Path, run_root: &Path) -> RunRequest {
        RunRequest {
            binary: SolverBinary::External(binary.to_path_buf()),
            run_root: run_root.to_path_buf(),
            deck_file_name: "deck.inp".into(),
            deck_text: "deck snapshot\n".into(),
            project_json: "{\"project\":true}\n".into(),
            arguments: Vec::new(),
            auxiliary_files: Vec::new(),
        }
    }

    /// Simulate a launcher that disappeared after preflight. Re-executing
    /// this test binary with --list proves the child still uses our image
    /// without running any tests recursively or starting a calculation.
    #[cfg(target_os = "linux")]
    #[test]
    fn workbench_launch_survives_a_missing_executable_file() {
        let temporary = TestDirectory::new("rebuild");
        let missing = temporary.path.join("marxus");
        let binary = SolverBinary::Workbench(missing.clone());
        let mut command = solver_command(&binary);
        command.arg("--list").current_dir(&temporary.path);
        let record = command_record(&command, &binary, "deck.inp", &temporary.path);
        assert!(record.contains(&format!("executable={:?}\n", missing.as_os_str())));
        assert!(record.contains("solver_source=\"running Workbench\""));
        assert!(!record.contains("/proc/self/exe"));
        let output = command.output().unwrap();
        assert!(output.status.success());
        assert!(String::from_utf8_lossy(&output.stdout).contains("gui::runner::tests::"));

        // A missing user override must fail, never silently change solvers.
        let external = SolverBinary::External(missing);
        assert_eq!(
            solver_command(&external).output().unwrap_err().kind(),
            io::ErrorKind::NotFound
        );
    }

    fn start_error(request: RunRequest) -> String {
        match RunHandle::start(request) {
            Ok(_) => panic!("the intentionally missing helper unexpectedly started"),
            Err(error) => error,
        }
    }

    fn collect_events(handle: &mut RunHandle) -> Vec<RunEvent> {
        let deadline = Instant::now() + Duration::from_secs(15);
        let mut events = Vec::new();
        loop {
            let batch = handle.poll();
            assert!(batch.len() <= MAX_EVENTS_PER_POLL);
            let done = batch
                .iter()
                .any(|event| matches!(event, RunEvent::Finished { .. }));
            events.extend(batch);
            if done {
                assert!(
                    handle.poll().is_empty(),
                    "no event may follow the single Finished event"
                );
                assert_eq!(
                    events
                        .iter()
                        .filter(|event| matches!(event, RunEvent::Finished { .. }))
                        .count(),
                    1
                );
                let flag_deadline = Instant::now() + Duration::from_secs(1);
                while !handle.is_finished() {
                    assert!(Instant::now() < flag_deadline);
                    thread::sleep(Duration::from_millis(1));
                }
                return events;
            }
            if Instant::now() >= deadline {
                handle.request_stop();
                panic!("helper did not finish before the test deadline");
            }
            thread::sleep(Duration::from_millis(5));
        }
    }

    fn finished_outcome(events: &[RunEvent]) -> RunOutcome {
        events
            .iter()
            .find_map(|event| match event {
                RunEvent::Finished { outcome } => Some(outcome.clone()),
                RunEvent::Output { .. } => None,
            })
            .expect("missing Finished event")
    }

    fn output_text(events: &[RunEvent], stderr: bool) -> String {
        events
            .iter()
            .filter_map(|event| match event {
                RunEvent::Output {
                    stderr: event_stderr,
                    text,
                } if *event_stderr == stderr => Some(text.as_str()),
                _ => None,
            })
            .collect()
    }

    #[cfg(unix)]
    fn unix_program(name: &str) -> PathBuf {
        for directory in ["/bin", "/usr/bin", "/usr/local/bin"] {
            let candidate = Path::new(directory).join(name);
            if candidate.is_file() {
                return candidate;
            }
        }
        PathBuf::from(name)
    }

    #[test]
    fn start_creates_unique_directories_snapshots_and_exact_argument_records() {
        let temporary = TestDirectory::new("snapshots");
        let run_root = temporary.path.join("runs");
        let missing_binary = temporary.path.join("missing-marxus-binary");
        let mut request = request(&missing_binary, &run_root);
        request.deck_file_name = "../deck name\n.inp".into();
        request.deck_text = "snapshot: α and β\n".into();
        request.project_json = "{\"snapshot\":\"project\"}\n".into();
        request.arguments = vec![
            "--reactant".into(),
            "Reactant A".into(),
            "--method".into(),
            "time-integration".into(),
            "--ncore".into(),
            "4".into(),
        ];
        let expected_arguments = request.arguments.clone();
        let expected_deck = request.deck_text.clone();
        let expected_project = request.project_json.clone();

        start_error(request.clone());
        start_error(request);

        let mut run_directories = fs::read_dir(&run_root)
            .unwrap()
            .map(|entry| entry.unwrap().path())
            .collect::<Vec<_>>();
        run_directories.sort();
        assert_eq!(run_directories.len(), 2);
        assert_ne!(run_directories[0], run_directories[1]);

        for run_dir in run_directories {
            let directory_name = run_dir.file_name().unwrap().to_string_lossy();
            let pid_marker = format!("pid{}", std::process::id());
            assert!(directory_name.starts_with("run_"));
            assert!(directory_name.contains(pid_marker.as_str()));
            assert_eq!(
                fs::read_to_string(run_dir.join("input.inp")).unwrap(),
                expected_deck
            );
            assert_eq!(
                fs::read_to_string(run_dir.join("project.marxus.json")).unwrap(),
                expected_project
            );

            let mut entries = fs::read_dir(&run_dir)
                .unwrap()
                .map(|entry| entry.unwrap().file_name().to_string_lossy().into_owned())
                .collect::<Vec<_>>();
            entries.sort();
            assert_eq!(
                entries,
                [
                    "command.txt",
                    "console.log",
                    "input.inp",
                    "project.marxus.json",
                    "report.txt",
                    "snapshot-inputs.txt",
                ]
            );

            let command = fs::read_to_string(run_dir.join("command.txt")).unwrap();
            assert!(command.contains("deck_file_name=\".._deck_name_.inp\""));
            assert!(!command.contains("../deck name"));
            let recorded = command
                .lines()
                .filter_map(|line| line.strip_prefix("argument="))
                .map(str::to_owned)
                .collect::<Vec<_>>();
            let mut expected = vec![
                "\"--input\"".to_string(),
                format!("{:?}", run_dir.join("input.inp").as_os_str()),
            ];
            expected.extend(
                expected_arguments
                    .iter()
                    .map(|argument| format!("{:?}", OsStr::new(argument))),
            );
            expected.push("\"--csv\"".into());
            expected.push(format!("{:?}", run_dir.join("results.csv").as_os_str()));
            assert_eq!(recorded, expected);
        }
    }

    #[cfg(unix)]
    #[test]
    fn auxiliary_inputs_are_snapshotted_and_unsafe_paths_are_rejected() {
        let temporary = TestDirectory::new("auxiliary");
        let source = temporary.path.join("profile.txt");
        fs::write(&source, "0 1\n1 0\n").unwrap();
        let run_root = temporary.path.join("runs");
        let mut valid_request = request(&unix_program("echo"), &run_root);
        valid_request.auxiliary_files = vec![SnapshotFile {
            source_path: source,
            relative_path: PathBuf::from("marxus_inputs/input_000.txt"),
            original_reference: "profile.txt".into(),
            contents: b"0 1\n1 0\n".to_vec(),
        }];
        let mut handle = RunHandle::start(valid_request).unwrap();
        let run_dir = handle.run_dir().to_path_buf();
        assert_eq!(
            fs::read_to_string(run_dir.join("marxus_inputs/input_000.txt")).unwrap(),
            "0 1\n1 0\n"
        );
        let manifest = fs::read_to_string(run_dir.join("snapshot-inputs.txt")).unwrap();
        assert!(manifest.contains("profile.txt -> marxus_inputs/input_000.txt"));
        let _ = collect_events(&mut handle);

        let mut unsafe_request = request(&unix_program("echo"), &run_root);
        unsafe_request.auxiliary_files = vec![SnapshotFile {
            source_path: temporary.path.join("profile.txt"),
            relative_path: PathBuf::from("../escape.txt"),
            original_reference: "profile.txt".into(),
            contents: b"0 1\n1 0\n".to_vec(),
        }];
        assert!(RunHandle::start(unsafe_request)
            .err()
            .unwrap_or_else(|| panic!("unsafe auxiliary path was accepted"))
            .contains("unsafe auxiliary snapshot path"));
    }

    #[test]
    fn auxiliary_run_bytes_are_immutable_after_source_changes() {
        let temporary = TestDirectory::new("auxiliary-snapshot-contents");
        let source = temporary.path.join("profile.txt");
        let snapshot_contents = b"snapshot\0bytes\xff\n".to_vec();
        fs::write(&source, &snapshot_contents).unwrap();
        let run_root = temporary.path.join("runs");
        let missing_binary = temporary.path.join("missing-marxus-binary");
        let relative_path = PathBuf::from("marxus_inputs/input_000.txt");
        let mut request = request(&missing_binary, &run_root);
        request.auxiliary_files = vec![SnapshotFile {
            source_path: source.clone(),
            relative_path: relative_path.clone(),
            original_reference: "profile.txt".into(),
            contents: snapshot_contents.clone(),
        }];
        fs::write(&source, b"changed after snapshot\n").unwrap();

        start_error(request);

        let mut run_directories = fs::read_dir(&run_root).unwrap();
        let run_dir = run_directories.next().unwrap().unwrap().path();
        assert!(run_directories.next().is_none());
        assert_eq!(
            fs::read(run_dir.join(relative_path)).unwrap(),
            snapshot_contents
        );
    }

    #[test]
    fn poll_returns_at_most_120_events() {
        let (sender, receiver) = mpsc::sync_channel(EVENT_CHANNEL_CAPACITY);
        for index in 0..130 {
            sender
                .send(RunEvent::Output {
                    stderr: false,
                    text: index.to_string(),
                })
                .unwrap();
        }
        drop(sender);
        let mut handle = RunHandle {
            receiver,
            stop_requested: Arc::new(AtomicBool::new(false)),
            finished: Arc::new(AtomicBool::new(false)),
            run_dir: PathBuf::from("unused"),
        };

        assert_eq!(handle.poll().len(), 120);
        assert_eq!(handle.poll().len(), 10);
        assert!(handle.poll().is_empty());
    }

    #[cfg(unix)]
    #[test]
    fn monitored_success_streams_stdout_and_does_not_use_a_shell() {
        let temporary = TestDirectory::new("success");
        let run_root = temporary.path.join("runs");
        let marker = temporary.path.join("shell-was-used");
        let literal = format!(
            "; touch {} ; $(touch {})",
            marker.display(),
            marker.display()
        );
        let mut request = request(&unix_program("echo"), &run_root);
        request.arguments = vec![
            "--reactant".into(),
            "Reactant A".into(),
            "--method".into(),
            "time-integration".into(),
            literal.clone(),
        ];
        let mut handle = RunHandle::start(request).unwrap();
        let events = collect_events(&mut handle);
        let outcome = finished_outcome(&events);

        assert_eq!(outcome.status, RunStatus::Success);
        assert_eq!(outcome.exit_code, Some(0));
        assert_eq!(outcome.report_path, outcome.run_dir.join("report.txt"));
        assert_eq!(outcome.console_path, outcome.run_dir.join("console.log"));
        assert_eq!(outcome.csv_path, outcome.run_dir.join("results.csv"));
        assert_eq!(
            outcome.tables_csv_path,
            outcome.run_dir.join("results_tables.csv")
        );
        let expected = format!(
            "--input {} --reactant Reactant A --method time-integration {} --csv {}\n",
            outcome.run_dir.join("input.inp").display(),
            literal,
            outcome.csv_path.display()
        );
        assert_eq!(output_text(&events, false), expected);
        assert_eq!(fs::read_to_string(&outcome.report_path).unwrap(), expected);
        assert_eq!(fs::read_to_string(&outcome.console_path).unwrap(), "");
        assert!(!marker.exists());
    }

    #[cfg(unix)]
    #[test]
    fn monitored_nonzero_exit_is_failed_and_stderr_is_retained() {
        let temporary = TestDirectory::new("failure");
        let run_root = temporary.path.join("runs");
        let mut request = request(&unix_program("ls"), &run_root);
        request.arguments = vec!["--marxus-runner-definitely-invalid-option".into()];
        let mut handle = RunHandle::start(request).unwrap();
        let events = collect_events(&mut handle);
        let outcome = finished_outcome(&events);

        assert_eq!(outcome.status, RunStatus::Failed);
        assert!(matches!(outcome.exit_code, Some(code) if code != 0));
        assert!(!fs::read_to_string(&outcome.console_path)
            .unwrap()
            .trim()
            .is_empty());
        assert!(!output_text(&events, true).trim().is_empty());
        assert_eq!(
            fs::read_to_string(outcome.run_dir.join("input.inp")).unwrap(),
            "deck snapshot\n"
        );
    }

    #[cfg(unix)]
    #[test]
    fn monitored_cancellation_kills_the_helper_and_retains_partial_files() {
        let temporary = TestDirectory::new("cancellation");
        let run_root = temporary.path.join("runs");
        let request = request(&unix_program("yes"), &run_root);
        let mut handle = RunHandle::start(request).unwrap();
        handle.request_stop();
        let events = collect_events(&mut handle);
        let outcome = finished_outcome(&events);

        assert_eq!(outcome.status, RunStatus::Stopped);
        assert!(outcome.run_dir.join("input.inp").is_file());
        assert!(outcome.run_dir.join("project.marxus.json").is_file());
        assert!(outcome.run_dir.join("command.txt").is_file());
        assert!(outcome.report_path.is_file());
        assert!(outcome.console_path.is_file());
    }
}
