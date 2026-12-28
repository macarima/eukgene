//! Runs one program with everything it starts, so that Stop and closing the
//! window leave nothing behind.
use std::io::{BufRead, BufReader, Read};
use std::process::{Child, Command, Stdio};
use std::sync::mpsc;

pub struct Tree {
    #[cfg(windows)]
    _job: win32job::Job, // closing it ends every process in it
    #[cfg(unix)]
    group: i32,
}

#[cfg(unix)]
impl Drop for Tree {
    fn drop(&mut self) {
        let _ = Command::new("kill").args(["-KILL", "--", &format!("-{}", self.group)]).stderr(Stdio::null()).status();
    }
}

/// `threads` limits the processors that the program and all it starts may use.
pub fn spawn(command: &mut Command, threads: Option<usize>) -> Result<(Child, Tree), String> {
    command.stdin(Stdio::null()).stdout(Stdio::piped()).stderr(Stdio::piped());
    #[cfg(windows)]
    {
        use std::os::windows::{io::AsRawHandle, process::CommandExt};
        // No console window; below normal priority, so the computer stays usable.
        command.creation_flags(0x0800_0000 | 0x0000_4000);
        let mut info = win32job::ExtendedLimitInfo::new();
        info.limit_kill_on_job_close();
        if let Some(mask) = threads.and_then(mask) {
            info.limit_affinity(mask);
        }
        let job = win32job::Job::create_with_limit_info(&info).map_err(|e| e.to_string())?;
        let mut child = command.spawn().map_err(|e| e.to_string())?;
        if let Err(e) = job.assign_process(child.as_raw_handle() as isize) {
            let _ = child.kill();
            return Err(e.to_string());
        }
        Ok((child, Tree { _job: job }))
    }
    #[cfg(unix)]
    {
        use std::os::unix::process::CommandExt;
        let _ = threads.and_then(mask); // only Windows has the limit
        let child = command.process_group(0).spawn().map_err(|e| e.to_string())?;
        let group = child.id() as i32;
        Ok((child, Tree { group }))
    }
}

/// The first `threads` processors as bits. None when that is all a mask can name.
fn mask(threads: usize) -> Option<usize> {
    (1..usize::BITS as usize).contains(&threads).then(|| (1 << threads) - 1)
}

/// Calls `on_line` for each line of both outputs, then returns the exit code.
pub fn follow(mut child: Child, mut on_line: impl FnMut(String)) -> i32 {
    let (tx, rx) = mpsc::channel();
    let read = |stream: Option<Box<dyn Read + Send>>, tx: mpsc::Sender<String>| {
        std::thread::spawn(move || {
            let Some(stream) = stream else { return };
            let mut input = BufReader::new(stream);
            let mut line = Vec::new();
            while matches!(input.read_until(b'\n', &mut line), Ok(n) if n > 0) {
                let _ = tx.send(String::from_utf8_lossy(&line).trim_end().to_string());
                line.clear();
            }
        });
    };
    read(child.stdout.take().map(|s| Box::new(s) as _), tx.clone());
    read(child.stderr.take().map(|s| Box::new(s) as _), tx);
    for line in rx {
        on_line(line);
    }
    child.wait().ok().and_then(|s| s.code()).unwrap_or(-1)
}

/// Keeps the computer from sleeping while `on`. Call from the thread that waits.
pub fn keep_awake(on: bool) {
    #[cfg(windows)]
    unsafe {
        use windows_sys::Win32::System::Power::{SetThreadExecutionState, ES_CONTINUOUS, ES_SYSTEM_REQUIRED};
        SetThreadExecutionState(if on { ES_CONTINUOUS | ES_SYSTEM_REQUIRED } else { ES_CONTINUOUS });
    }
    #[cfg(not(windows))]
    let _ = on;
}

#[cfg(test)]
mod tests {
    #[test]
    fn mask_has_one_bit_for_each_thread() {
        assert_eq!(super::mask(1), Some(1));
        assert_eq!(super::mask(8), Some(255));
        assert_eq!(super::mask(0), None);
        assert_eq!(super::mask(64), None);
    }
}
