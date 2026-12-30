import { TEXT } from "./text.js";
import { Progress } from "./progress.js";

const { core: { invoke }, event: { listen }, dialog, window: win } = window.__TAURI__;
const $ = (id) => document.getElementById(id);
// Each group with the Tiberius and the Vipsania model that fit it. Without a
// fitting Tiberius model it starts switched off: a wrong one adds wrong genes.
const GROUPS = {
  fungi: ["fungi", "Fungi"], insecta: ["insecta", "Insecta"], arthropoda: ["", "Arthropoda"], nematoda: ["", "Nematoda"], spiralia: ["", "Spiralia"],
  mammalia: ["mammalia_nosofttmasking_v2", "Vertebrata"], vertebrates: ["vertebrates", "Vertebrata"], tunicata: ["", "Tunicata"],
  echinodermata: ["", "Echinodermata"], cnidaria: ["", "Cnidaria"], porifera: ["", "Porifera"],
  angiosperms: ["angiosperms", "Streptophyta"], streptophyta: ["", "Streptophyta"], chlorophyta: ["chlorophyta", "Chlorophyta"], rhodophyta: ["", "Rhodophyta"],
  diatoms: ["diatoms", "Stramenopiles"], stramenopiles: ["", "Stramenopiles"], alveolata: ["", "Alveolata"], amoebozoa: ["", "Amoebozoa"], discoba: ["", "Discoba"],
  other: ["", "Other"],
};
const TIBERIUS = Object.keys(GROUPS).filter((g) => GROUPS[g][0]);
// Three of its models are for more than one group here.
const VIPSANIA = { ...Object.fromEntries(Object.entries(GROUPS).map(([g, [, m]]) => [m, "g_" + g])), Vertebrata: "v_Vertebrata", Streptophyta: "v_Streptophyta", Stramenopiles: "v_Stramenopiles" };
const base = (path) => path.split(/[\\/]/).pop();

let lang = localStorage.lang || (navigator.language.startsWith("ko") ? "ko" : "en");
let info, busy = null; // "install" or "run"
let reads = [], proteins = [], shown = null, progress = null, parts = null, began = 0, browser = null, named = false, scans = 0;

const number = (n, digits = 0) => n.toLocaleString(lang, { maximumFractionDigits: digits });
const t = (key, ...values) => (TEXT[lang][key] ?? key).replace(/\{(\d)\}/g, (_, i) => values[i]);
function problem(error) {
  const text = String(error);
  const cut = text.indexOf(":");
  const code = cut < 0 ? text : text.slice(0, cut);
  return TEXT.en["e_" + code] ? t("e_" + code, text.slice(cut + 1)) : text;
}
function fail(error) { $("error").textContent = error ? problem(error) : ""; $("error").hidden = !error; }
function show(id) {
  for (const s of ["setup", "new", "progress", "result"]) $(s).hidden = s !== id;
  fail();
}

function options(id, list) {
  const value = $(id).value;
  $(id).replaceChildren(...list.map(([v, text]) => new Option(text, v)));
  $(id).value = value;
}
function translate() {
  document.documentElement.lang = $("lang").value = lang;
  for (const e of document.querySelectorAll("[data-t]")) e.textContent = t(e.dataset.t);
  options("group", [["", t("choose")], ...Object.keys(GROUPS).map((g) => [g, t("g_" + g)])]);
  options("model", [["", t("off")], ...TIBERIUS.map((g) => [GROUPS[g][0], t("g_" + g)])]);
  options("vipsania", Object.entries(VIPSANIA).map(([m, text]) => [m, t(text)]));
  drawThreads();
  $("setup-memory").textContent = t("setup_memory", number(info.memory_mb / 1024));
  if (busy === "install") $("setup-now").textContent = t("installing");
  drawReads();
  drawProteins();
  drawProgress();
  if (shown?.results) drawResult();
  if (!$("new").hidden && $("genome").value) scan();
}

// ---- installation

async function begin() {
  info = await invoke("status");
  $("engine").textContent = info.engine;
  $("output").value ||= localStorage.output || info.documents;
  // Windows reports a little less than is built in.
  $("setup-memory").hidden = info.memory_mb >= 15000;
  translate();
  $("nav-new").disabled = !info.ready;
  show(info.ready ? "new" : "setup");
}
$("install").onclick = async () => {
  fail();
  $("setup-log").textContent = "";
  try { await invoke("install"); } catch (e) { return fail(e); }
  setBusy("install");
  $("setup-log").hidden = false;
  $("setup-now").textContent = t("installing");
};
$("install-stop").onclick = $("stop").onclick = () => invoke("stop");

function setBusy(what) {
  busy = what;
  $("install").hidden = $("nav-open").disabled = $("nav-new").disabled = Boolean(what);
  $("install-stop").hidden = what !== "install";
}

// ---- new analysis

async function scan() {
  const mine = ++scans;
  const path = $("genome").value.trim();
  const box = $("genome-info");
  $("genome").setCustomValidity("");
  box.className = "hint";
  box.textContent = path ? t("checking") : t("genome_hint");
  if (!path) return;
  if (!named) $("name").value = base(path).replace(/(\.(fa|fasta|fna|fas|txt|gz))+$/i, "").replace(/[^A-Za-z0-9]+/g, "_").replace(/^_+|_+$/g, "").slice(0, 60);
  try {
    const s = await invoke("scan_genome", { path });
    if (mine !== scans) return;
    box.textContent = t("genome_ok", number(s.bases / 1e6, 1), number(s.sequences), number(s.longest / 1e6, 1));
    // A 20 Mb sequence was measured to fit in 16 GB. Beyond that this is a guess: 100 Mb per 64 GB.
    if (s.longest / 1e6 > Math.max(20, info.memory_mb / 640)) {
      box.className = "hint warn";
      box.textContent += " " + t("genome_long", number(info.memory_mb / 1024));
    }
  } catch (e) {
    if (mine !== scans) return;
    box.className = "hint warn";
    box.textContent = problem(e);
    $("genome").setCustomValidity(problem(e));
  }
}
$("genome").onchange = scan;
$("group").onchange = () => {
  const group = GROUPS[$("group").value];
  $("models").hidden = !group;
  if (group) [$("model").value, $("vipsania").value] = group;
  checkModel();
};
$("model").onchange = checkModel;
function checkModel() {
  const missing = !$("models").hidden && !$("model").value && !reads.length;
  $("needs-reads").hidden = !missing;
  $("augustus").disabled = !reads.length;
  $("model").setCustomValidity(missing ? t("needs_reads") : "");
}
$("name").oninput = () => { named = $("name").value !== ""; };
$("genome-pick").onclick = async () => {
  const path = await dialog.open({ filters: [{ name: "FASTA", extensions: ["fa", "fasta", "fna", "fas", "gz"] }, { name: "*", extensions: ["*"] }] });
  if (path) { $("genome").value = path; scan(); }
};
$("output-pick").onclick = async () => {
  const path = await dialog.open({ directory: true, defaultPath: $("output").value });
  if (path) $("output").value = path;
};
$("reads-pick").onclick = async () => {
  const paths = await dialog.open({ multiple: true, filters: [{ name: "FASTQ", extensions: ["fq", "fastq", "gz"] }] });
  if (paths) addReads(paths);
};
function addReads(paths) {
  // Sorted, so that sample_1 and sample_2 stand together.
  reads = [...new Set([...reads, ...paths])].sort((a, b) => (a < b ? -1 : 1));
  drawReads();
}
// About the computer, not the analysis, so it is remembered here. null: automatic.
function threads() {
  const n = Number(localStorage.threads);
  return n >= 1 && n <= info.cores ? n : null;
}
function drawThreads() {
  for (const select of document.querySelectorAll(".threads")) {
    select.replaceChildren(new Option(t("threads_auto", info.cores), ""),
      ...Array.from({ length: info.cores }, (_, i) => new Option(i + 1, i + 1)));
    select.value = threads() ?? "";
    select.onchange = () => { localStorage.threads = select.value; drawThreads(); };
  }
}
const kind = () => document.querySelector("[name=kind]:checked").value;
for (const r of document.querySelectorAll("[name=kind]")) r.onchange = drawReads;
function drawFiles(id, files, remove) {
  $(id).replaceChildren(...files.map((path) => {
    const li = document.createElement("li");
    const button = document.createElement("button");
    li.textContent = base(path);
    li.title = path;
    button.type = "button";
    button.textContent = t("remove");
    button.onclick = () => remove(path);
    li.append(button);
    return li;
  }));
}
function drawReads() {
  drawFiles("reads", reads, (path) => { reads = reads.filter((r) => r !== path); drawReads(); });
  $("reads-options").hidden = !reads.length;
  checkModel();
  $("proteins-alone").hidden = !proteins.length || reads.length > 0;
  const odd = reads.length % 2 === 1;
  $("pairs").className = odd ? "hint warn" : "hint";
  $("pairs").style.whiteSpace = "pre-line";
  $("pairs").textContent = kind() !== "paired" ? "" : odd ? t("odd")
    : reads.filter((_, i) => i % 2 === 0).map((r, i) => t("pair", i + 1, base(r), base(reads[2 * i + 1]))).join("\n");
}

$("proteins-pick").onclick = async () => {
  const paths = await dialog.open({ multiple: true, filters: [{ name: "FASTA", extensions: ["fa", "fasta", "faa", "pep", "gz"] }, { name: "*", extensions: ["*"] }] });
  if (paths) addProteins(paths);
};
async function addProteins(paths) {
  fail();
  for (const path of paths) {
    try {
      await invoke("check_proteins", { path });
      if (!proteins.includes(path)) proteins.push(path);
    } catch (e) { fail(e === "not_protein" ? `${e}:${base(path)}` : e); }
  }
  drawProteins();
}
function drawProteins() {
  drawFiles("proteins", proteins, (path) => { proteins = proteins.filter((p) => p !== path); drawProteins(); });
  $("proteins-alone").hidden = !proteins.length || reads.length > 0;
}

$("new").onsubmit = (event) => {
  event.preventDefault();
  const output = $("output").value.trim();
  localStorage.output = output;
  start({
    name: $("name").value.trim(), output, genome: $("genome").value.trim(), model: $("model").value,
    vipsania: reads.length ? $("vipsania").value : "", augustus: reads.length > 0 && $("augustus").checked,
    reads, long_reads: kind() === "long", paired: reads.length > 0 && kind() === "paired", proteins,
  });
};

/** So that no file of one analysis slips into the next. Only the output folder stays. */
function clearForm() {
  $("new").reset();
  $("output").value = localStorage.output;
  $("group").value = "";
  $("models").hidden = true;
  reads = [];
  proteins = [];
  named = false;
  scan();
  drawThreads();
  drawReads();
  drawProteins();
}

// ---- running

const progressOf = (s) => new Progress(s.reads.length > 0, s.long_reads, s.proteins.length > 0, [s.model, s.reads.length, s.augustus].filter(Boolean).length);

async function start(settings) {
  if (busy) return;
  const from = $("new").hidden ? "progress" : "new";
  fail();
  setBusy("run");
  $("start").disabled = true;
  $("start").textContent = t("preparing");
  // Before the call: its first lines can arrive before it returns.
  progress = progressOf(settings);
  shown = { settings };
  parts = null;
  began = Date.now();
  $("log").textContent = "";
  try {
    await invoke("analyze", { settings, threads: threads() });
    if (from === "new") clearForm();
    if (busy) { show("progress"); drawProgress(); }
  } catch (e) {
    setBusy(null);
    show(from);
    fail(e);
  }
  $("start").disabled = false;
  $("start").textContent = t("start");
}
$("resume").onclick = () => start(shown.settings);

function drawProgress(ended) {
  if (!progress || !shown) return;
  $("progress-title").textContent = t(busy === "run" ? "running" : "interrupted", shown.settings.name);
  $("progress-now").textContent = busy === "run" ? t("first_download") : ended ? t(ended) : "";
  $("cause").textContent = ended === "failed" && progress.error ? progress.error : "";
  $("steps").replaceChildren(...progress.steps.map((s) => {
    const li = document.createElement("li");
    li.className = progress.state[s];
    li.textContent = t("step_" + s) + (s === "predict" && progress.state[s] === "run" && parts ? ` (${t("parts", progress.partsDone(parts), parts[1])})` : "");
    return li;
  }));
  $("bar").value = progress.fraction(parts);
  $("stop").hidden = busy !== "run";
  $("resume-options").hidden = busy === "run";
}
setInterval(() => {
  if (busy !== "run") return;
  const s = Math.floor((Date.now() - began) / 1000);
  $("elapsed").textContent = t("elapsed", [s / 3600, (s / 60) % 60, s % 60].map((n) => String(Math.floor(n)).padStart(2, "0")).join(":"));
}, 1000);

function append(box, line) {
  const end = box.scrollHeight - box.scrollTop - box.clientHeight < 30;
  box.append(line + "\n");
  while (box.childNodes.length > 2000) box.firstChild.remove();
  if (end) box.scrollTop = box.scrollHeight;
}

// ---- results

async function openAnalysis(dir) {
  const found = await invoke("open_analysis", { dir });
  shown = found;
  if (found.results) {
    show("result");
    drawResult();
    drawBrowser();
  } else {
    progress = progressOf(found.settings);
    parts = await invoke("chunks");
    $("log").textContent = $("elapsed").textContent = "";
    show("progress");
    drawProgress();
  }
}
function drawResult() {
  const { results: r, rna } = shown;
  $("result-title").textContent = t("finished", shown.settings.name);
  const rows = [["genes", r.genes], ["transcripts", r.transcripts], ["single_exon", r.single_exon], ["mean_cds", r.mean_cds]];
  if (rna) rows.push(["rna_full", rna.support?.full], ["rna_replaced", rna.genes_replaced], ["rna_added", rna.genes_added]);
  const trained = rna?.augustus;
  if (trained?.used) rows.push(["trained", trained.training_genes]);
  $("untrained").hidden = !trained || trained.used;
  if (trained) $("untrained").textContent = t("untrained", number(trained.training_genes));
  $("numbers").replaceChildren(...rows.filter(([, v]) => v != null).map(([key, value]) => {
    const div = document.createElement("div");
    const [dt, dd] = [document.createElement("dt"), document.createElement("dd")];
    dt.textContent = t(key);
    dd.textContent = number(value);
    div.append(dt, dd);
    return div;
  }));
  $("cite").hidden = !shown.citations;
}
async function drawBrowser() {
  if (browser) { igv.removeBrowser(browser); browser = null; }
  const url = window.__TAURI__.core.convertFileSrc("", "result");
  const tracks = [{ name: t("track_genes"), type: "annotation", format: "gff3", url: url + "genes.gff3", displayMode: "EXPANDED", searchable: true, color: "#125e59", height: 160 }];
  if (shown.reads) tracks.push({ name: t("track_reads"), type: "alignment", format: "bam", url: url + "reads.bam", indexURL: url + "reads.bam.bai", height: 260 });
  try {
    browser = await igv.createBrowser($("igv"), {
      reference: { id: shown.settings.name, name: shown.settings.name, fastaURL: url + "genome.fa", indexURL: url + "genome.fa.fai" },
      locus: shown.results.first ?? undefined, tracks, loadDefaultGenomes: false,
    });
    document.body.dataset.browser = "ready";
  } catch (e) { fail(e.message ?? e); }
}
$("cite").onclick = async () => {
  await navigator.clipboard.writeText(shown.citations);
  $("cite").textContent = t("copied");
  setTimeout(() => { $("cite").textContent = t("cite"); }, 1500);
};
for (const b of document.querySelectorAll(".folder")) b.onclick = () => invoke("show_folder").catch(fail);

// ---- window

$("licenses").onclick = () => invoke("show_licenses").catch(fail);
$("nav-new").onclick = () => show("new");
$("nav-open").onclick = async () => {
  const dir = await dialog.open({ directory: true, defaultPath: localStorage.output || info.documents });
  if (dir) openAnalysis(dir).catch(fail);
};
$("lang").onchange = () => { lang = localStorage.lang = $("lang").value; translate(); };

listen("line", async ({ payload }) => {
  append($(busy === "install" ? "setup-log" : "log"), payload);
  if (busy === "run" && progress.line(payload)) {
    parts = await invoke("chunks");
    drawProgress();
  }
});
listen("done", async ({ payload: { code, stopped } }) => {
  const what = busy;
  setBusy(null);
  if (what === "install") {
    $("setup-now").textContent = "";
    await begin();
    if (code !== 0 && !stopped) fail(t("setup_failed"));
  } else if (code === 0 && !stopped) {
    const s = shown.settings;
    await openAnalysis(s.output.replace(/[\\/]+$/, "") + (s.output.includes("\\") ? "\\" : "/") + s.name).catch(fail);
  } else {
    show("progress");
    drawProgress(stopped ? "stopped" : "failed");
    if (!stopped) document.querySelector("details").open = true;
  }
});
win.getCurrentWindow().onCloseRequested(async (event) => {
  if (busy && !(await dialog.ask(t("close"), { kind: "warning" }))) event.preventDefault();
});
window.eukgene = { addReads, addProteins, openAnalysis }; // for the automatic test, which cannot use file dialogs

begin().catch(fail);
