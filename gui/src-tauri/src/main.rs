#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]

mod genome;
mod process;
mod run;

use run::Settings;
use serde_json::{json, Value};
use std::io::{Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::Mutex;
use tauri::http::{header, Request, Response};
use tauri::{AppHandle, Emitter, Manager, State};

#[derive(Default)]
struct App {
    /// The running installation or analysis. Dropping it stops everything.
    task: Mutex<Option<process::Tree>>,
    /// The analysis whose files the genome browser may read.
    shown: Mutex<Option<Settings>>,
}

type Answer<T> = Result<T, String>;

/// Where setup.ps1 puts the engine; the same default as the scripts.
fn engine() -> PathBuf {
    std::env::var_os("EUKGENE_DIR").map(PathBuf::from).unwrap_or_else(|| {
        PathBuf::from(std::env::var_os("LOCALAPPDATA").unwrap_or_default()).join("eukgene")
    })
}

/// Files inside the installed app. Without the \\?\ prefix, which many tools reject.
fn shipped(app: &AppHandle, name: &str) -> Answer<PathBuf> {
    let dir = match std::env::var_os("EUKGENE_BUNDLE") {
        Some(dir) => PathBuf::from(dir),
        None => app.path().resource_dir().map_err(|e| e.to_string())?,
    };
    let text = dir.join(name).to_string_lossy().into_owned();
    Ok(PathBuf::from(text.strip_prefix(r"\\?\").unwrap_or(&text)))
}

/// Changes when a new version of the app needs a different engine.
fn engine_stamp(app: &AppHandle) -> Answer<String> {
    use std::hash::{Hash, Hasher};
    #[allow(deprecated)] // unlike DefaultHasher, the same in every Rust version
    let mut hash = std::hash::SipHasher::new();
    for name in ["windows/setup.ps1", "windows/requirements.txt", "windows/requirements-vipsania.txt", "config/fork.yaml"] {
        let path = shipped(app, "pipeline")?.join(name);
        std::fs::read(&path).map_err(|e| format!("{}: {e}", path.display()))?.hash(&mut hash);
    }
    env!("CARGO_PKG_VERSION").hash(&mut hash); // the tools change only with the app
    Ok(format!("{:016x}", hash.finish()))
}

fn memory_mb() -> u64 {
    let mut system = sysinfo::System::new();
    system.refresh_memory();
    system.total_memory() / (1 << 20)
}

fn cores() -> usize {
    std::thread::available_parallelism().map_or(4, |n| n.get())
}

#[tauri::command]
fn status(app: AppHandle) -> Answer<Value> {
    let stamp = std::fs::read_to_string(engine().join("studio.txt")).unwrap_or_default();
    let ready = engine().join("tiberius.txt").is_file() && stamp == engine_stamp(&app)?;
    let home = app.path().document_dir().or_else(|_| app.path().home_dir()).unwrap_or_default();
    Ok(json!({
        "ready": ready, "engine": engine(), "memory_mb": memory_mb(), "cores": cores(),
        "documents": home, "version": env!("CARGO_PKG_VERSION"),
    }))
}

/// Starts `command` and reports it to the window as `line` and `done` events.
fn start(app: &AppHandle, mut command: Command, threads: Option<usize>, log: Option<PathBuf>,
         finish: impl FnOnce(i32) -> i32 + Send + 'static) -> Answer<()> {
    let state = app.state::<App>();
    let mut task = state.task.lock().unwrap();
    if task.is_some() {
        return Err("busy".into());
    }
    let mut log = match log {
        Some(path) => Some(std::fs::OpenOptions::new().create(true).append(true).open(path).map_err(|e| format!("write:{e}"))?),
        None => None,
    };
    let (child, tree) = process::spawn(&mut command, threads)?;
    *task = Some(tree);
    let app = app.clone();
    std::thread::spawn(move || {
        process::keep_awake(true);
        let code = process::follow(child, |line| {
            if let Some(log) = &mut log {
                let _ = writeln!(log, "{line}");
            }
            let _ = app.emit("line", line);
        });
        process::keep_awake(false);
        let code = finish(code);
        // Empty when the user pressed Stop.
        let stopped = app.state::<App>().task.lock().unwrap().take().is_none();
        let _ = app.emit("done", json!({"code": code, "stopped": stopped}));
    });
    Ok(())
}

#[tauri::command]
fn install(app: AppHandle) -> Answer<()> {
    let stamp = engine_stamp(&app)?;
    let mut command = Command::new("powershell.exe");
    command.args(["-NoProfile", "-ExecutionPolicy", "Bypass", "-File"])
        .arg(shipped(&app, "pipeline")?.join("windows").join("setup.ps1"))
        .arg("-Tools").arg(shipped(&app, "tools")?)
        .arg("-Dir").arg(engine())
        // PowerShell 7 sets it to its own modules, which break Windows PowerShell.
        .env_remove("PSModulePath");
    start(&app, command, None, None, move |code| {
        if code == 0 && std::fs::write(engine().join("studio.txt"), stamp).is_err() {
            return 1;
        }
        code
    })
}

#[tauri::command(async)]
fn scan_genome(path: PathBuf) -> Answer<genome::Summary> {
    genome::scan(&path).map(|s| s.summary)
}

#[tauri::command(async)]
fn check_proteins(path: PathBuf) -> Answer<()> {
    genome::check_proteins(&path)
}

fn snakemake(app: &AppHandle) -> Answer<Command> {
    let engine = engine();
    let scripts = engine.join("env").join(if cfg!(windows) { "Scripts" } else { "bin" });
    let tiberius = std::fs::read_to_string(engine.join("tiberius.txt")).map_err(|_| "engine")?;
    let vipsania = engine.join("vipsania");
    let mut path = vec![engine.join("bin"), scripts.clone(), vipsania.join(scripts.file_name().unwrap())];
    path.extend(std::env::split_paths(&std::env::var_os("PATH").unwrap_or_default()));
    let mut command = Command::new(scripts.join(if cfg!(windows) { "python.exe" } else { "python" }));
    command.args(["-u", "-m", "snakemake"])
        .env("PATH", std::env::join_paths(path).map_err(|e| e.to_string())?)
        .env("PYTHONUTF8", "1")
        .env("TIBERIUS_HOME", tiberius.trim())
        .env("VIPSANIA_CACHE", vipsania)
        .current_dir(shipped(app, "pipeline")?);
    if cfg!(windows) && std::env::var_os("SSL_CERT_FILE").is_none() {
        // Python only knows the certificate authorities that this Windows has met
        // before, and the server of the Vipsania models may not be among them.
        // These come on top; without the second one OpenSSL garbles the path.
        command.env("SSL_CERT_FILE", engine.join("env/Lib/site-packages/certifi/cacert.pem")).env("OPENSSL_WIN32_UTF8", "1");
    }
    Ok(command)
}

/// Starts an analysis, or continues it when its folder already holds the same one.
/// `threads` is the most to use; without it, all of them. It is not one of the
/// settings, because it does not change the result and may differ when continuing.
#[tauri::command(async)]
fn analyze(app: AppHandle, settings: Settings, threads: Option<usize>) -> Answer<()> {
    let threads = threads.map(|n| n.clamp(1, cores()));
    settings.check()?;
    if app.state::<App>().task.lock().unwrap().is_some() {
        return Err("busy".into());
    }
    let dir = settings.dir();
    let saved = dir.join("eukgene.json");
    let text = serde_json::to_string_pretty(&settings).map_err(|e| e.to_string())?;
    let same = |old: String| serde_json::from_str::<Settings>(&old).is_ok_and(|old| old == settings);
    if dir.exists() && !std::fs::read_to_string(&saved).is_ok_and(same) {
        return Err("exists".into());
    }
    let new = !dir.exists();
    let work = dir.join("work").join(&settings.name);
    std::fs::create_dir_all(&work).map_err(|e| format!("write:{e}"))?;
    let (fasta, summary) = genome::prepare(&settings.genome, &dir.join("genome.fa"), &work.join("genome.fa.fai"))
        .inspect_err(|_| if new { let _ = std::fs::remove_dir_all(&dir); })?;
    run::write_config(&settings, &fasta, summary.bases).map_err(|e| format!("write:{e}"))?;
    std::fs::write(&saved, text).map_err(|e| format!("write:{e}"))?;

    let target = run::target(&settings);
    let config = run::posix(&dir.join("config.yaml"));
    // A run that was stopped leaves its lock. Only this window starts runs.
    let (child, _tree) = process::spawn(snakemake(&app)?.args(["--unlock", "--configfile", &config, "--", &target]), None)?;
    process::follow(child, |_| {});

    let mut command = snakemake(&app)?;
    if let Some(n) = threads {
        // Snakemake cannot limit TensorFlow. The job object does; this keeps
        // TensorFlow from starting more threads than it may use.
        command.env("TF_NUM_INTRAOP_THREADS", n.to_string()).env("TF_NUM_INTEROP_THREADS", n.to_string());
    }
    command.args(["--cores", &threads.unwrap_or_else(cores).to_string(), "--rerun-incomplete", "--nocolor", "--resources", "peak_mem=1", "gpu=1",
                  &format!("mem_mb={}", memory_mb() * 3 / 4), "--configfile", &config, "--", &target]);
    let log = dir.join("run.log");
    *app.state::<App>().shown.lock().unwrap() = Some(settings);
    start(&app, command, threads, Some(log), |code| code)
}

#[tauri::command]
fn stop(state: State<App>) {
    state.task.lock().unwrap().take();
}

#[tauri::command]
fn chunks(state: State<App>) -> Option<(usize, usize)> {
    run::chunks(state.shown.lock().unwrap().as_ref()?)
}

/// Opens the folder of an earlier analysis.
#[tauri::command(async)]
fn open_analysis(state: State<App>, dir: PathBuf) -> Answer<Value> {
    let text = std::fs::read_to_string(dir.join("eukgene.json")).map_err(|_| "not_analysis")?;
    let mut settings: Settings = serde_json::from_str(&text).map_err(|_| "not_analysis")?;
    let gff = dir.join("final.gff3");
    let done = dir.join("work").join(&settings.name).join("exported.txt").is_file() && gff.is_file();
    let results = if done { Some(run::results(&gff).map_err(|e| format!("read:{e}"))?) } else { None };
    let moved = settings.dir() != dir;
    if moved {
        // The folder was moved: show it from where it is now.
        if dir.file_name().is_none_or(|n| n.to_string_lossy() != settings.name) {
            return Err("renamed".into());
        }
        settings.output = dir.parent().unwrap_or(&dir).into();
    }
    let work = dir.join("work").join(&settings.name);
    let answer = json!({
        "settings": settings, "results": results, "dir": dir, "moved": moved,
        "reads": work.join("rna/aligned.bam.bai").is_file(),
        "rna": std::fs::read(work.join("combine_summary.json")).ok()
            .and_then(|b| serde_json::from_slice::<Value>(&b).ok()).filter(|v| v["rnaseq"] == true),
        "citations": std::fs::read_to_string(dir.join("citations.txt")).ok(),
    });
    *state.shown.lock().unwrap() = Some(settings);
    Ok(answer)
}

#[tauri::command]
fn show_folder(app: AppHandle, state: State<App>) -> Answer<()> {
    use tauri_plugin_opener::OpenerExt;
    let dir = state.shown.lock().unwrap().as_ref().ok_or("not_analysis")?.dir();
    app.opener().open_path(dir.to_string_lossy(), None::<&str>).map_err(|e| e.to_string())
}

#[tauri::command]
fn show_licenses(app: AppHandle) -> Answer<()> {
    use tauri_plugin_opener::OpenerExt;
    app.opener().open_path(shipped(&app, "licenses")?.to_string_lossy(), None::<&str>).map_err(|e| e.to_string())
}

/// result://localhost/NAME: the files of the shown analysis, for the genome browser.
fn serve(shown: Option<Settings>, request: &Request<Vec<u8>>) -> std::io::Result<Response<Vec<u8>>> {
    let answer = Response::builder()
        .header(header::ACCESS_CONTROL_ALLOW_ORIGIN, "*")
        .header(header::ACCESS_CONTROL_ALLOW_HEADERS, "*")
        .header(header::ACCESS_CONTROL_EXPOSE_HEADERS, "*")
        .header(header::CACHE_CONTROL, "no-store");
    if request.method() == "OPTIONS" {
        return Ok(answer.status(204).body(vec![]).unwrap());
    }
    let Some(path) = shown.and_then(|s| {
        let work = s.dir().join("work").join(&s.name);
        match request.uri().path() {
            "/genome.fa" => Some(work.join("genome.fa")),
            "/genome.fa.fai" => Some(work.join("genome.fa.fai")),
            "/genes.gff3" => Some(s.dir().join("final.gff3")),
            "/reads.bam" => Some(work.join("rna/aligned.bam")),
            "/reads.bam.bai" => Some(work.join("rna/aligned.bam.bai")),
            _ => None,
        }
    }) else {
        return Ok(answer.status(404).body(vec![]).unwrap());
    };
    let range = request.headers().get(header::RANGE).and_then(|v| v.to_str().ok()).map(str::to_string);
    let (status, range, body) = read_range(&path, range.as_deref())?;
    let answer = answer.status(status).header(header::ACCEPT_RANGES, "bytes");
    let answer = if let Some(r) = range { answer.header(header::CONTENT_RANGE, r) } else { answer };
    Ok(answer.body(body).unwrap())
}

fn read_range(path: &Path, range: Option<&str>) -> std::io::Result<(u16, Option<String>, Vec<u8>)> {
    let mut file = std::fs::File::open(path)?;
    let size = file.metadata()?.len();
    let wanted = range.and_then(|r| r.strip_prefix("bytes=")).and_then(|r| r.split_once('-'))
        .and_then(|(a, b)| Some((a.parse::<u64>().ok()?, b.parse::<u64>().unwrap_or(u64::MAX))));
    let Some((from, to)) = wanted else {
        let mut body = Vec::new();
        file.read_to_end(&mut body)?;
        return Ok((200, None, body));
    };
    if from >= size || to < from {
        return Ok((416, Some(format!("bytes */{size}")), vec![]));
    }
    let to = to.min(size - 1);
    let mut body = Vec::new();
    file.seek(SeekFrom::Start(from))?;
    file.take(to - from + 1).read_to_end(&mut body)?;
    Ok((206, Some(format!("bytes {from}-{to}/{size}")), body))
}

fn main() {
    tauri::Builder::default()
        .plugin(tauri_plugin_single_instance::init(|app, _, _| {
            if let Some(w) = app.get_webview_window("main") {
                let _ = w.unminimize();
                let _ = w.set_focus();
            }
        }))
        .plugin(tauri_plugin_dialog::init())
        .plugin(tauri_plugin_opener::init())
        .manage(App::default())
        .register_asynchronous_uri_scheme_protocol("result", |context, request, responder| {
            let shown = context.app_handle().state::<App>().shown.lock().unwrap().clone();
            std::thread::spawn(move || {
                responder.respond(serve(shown, &request).unwrap_or_else(|_| {
                    Response::builder().status(404).header(header::ACCESS_CONTROL_ALLOW_ORIGIN, "*").body(vec![]).unwrap()
                }));
            });
        })
        .setup(|app| {
            let window = tauri::WebviewWindowBuilder::from_config(app.handle(), &app.config().app.windows[0])?;
            // WebView2 ignores its own variable because Tauri passes arguments too.
            // The automatic test needs it to open the debugging port.
            #[cfg(windows)]
            let window = match std::env::var("WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS") {
                Ok(arguments) => window.additional_browser_args(&arguments),
                Err(_) => window,
            };
            window.build()?;
            Ok(())
        })
        .invoke_handler(tauri::generate_handler![
            status, install, scan_genome, check_proteins, analyze, stop, chunks, open_analysis, show_folder,
            show_licenses
        ])
        .run(tauri::generate_context!())
        .expect("the window could not be opened");
}

#[cfg(test)]
mod tests {
    use super::read_range;

    #[test]
    fn ranges() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("f");
        std::fs::write(&p, "0123456789").unwrap();
        let get = |r| { let (s, h, b) = read_range(&p, r).unwrap(); (s, h.unwrap_or_default(), String::from_utf8(b).unwrap()) };
        assert_eq!(get(Some("bytes=2-4")), (206, "bytes 2-4/10".into(), "234".into()));
        assert_eq!(get(Some("bytes=8-99")), (206, "bytes 8-9/10".into(), "89".into()));
        assert_eq!(get(Some("bytes=10-12")).0, 416);
        assert_eq!(get(None).0, 200);
    }
}
