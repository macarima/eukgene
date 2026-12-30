// Drives the installed app through its debugging port. The folder has Korean
// letters, a space and a comma, because real ones do.
import { spawn, spawnSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import zlib from "node:zlib";
import { chromium } from "playwright-core";

const out = path.resolve(import.meta.dirname, "out");
const work = path.join(process.env.TEMP, "효모 게놈, 시험");
fs.mkdirSync(out, { recursive: true });
fs.mkdirSync(work, { recursive: true });
async function download(what) {
  const answer = await fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&" + what);
  const text = await answer.text();
  if (!answer.ok || !text.startsWith(">")) throw new Error("no sequence: " + text.slice(0, 200));
  return text;
}
const fasta = await download("id=NC_001133.9&rettype=fasta");
fs.writeFileSync(path.join(work, "chr1.fa.gz"), zlib.gzipSync(fasta));

const exe = path.join(process.env.LOCALAPPDATA, "Eukgene Studio", "eukgene-studio.exe");
// The engine too: many Windows user names, and so the default folder, are Korean.
const engine = path.join(process.env.TEMP, "엔진");
const app = spawn(exe, { env: { ...process.env, EUKGENE_DIR: engine, WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS: "--remote-debugging-port=9222" }, stdio: "inherit" });
app.on("exit", (code) => console.log("the app ended with", code));
let browser;
for (let i = 0; !browser; i++) {
  try { browser = await chromium.connectOverCDP("http://127.0.0.1:9222"); }
  catch (e) { if (i > 60) throw e; await new Promise((r) => setTimeout(r, 1000)); }
}
// The port opens before the window has its page.
const context = browser.contexts()[0];
const page = context.pages()[0] ?? await context.waitForEvent("page");
page.on("console", (m) => console.log("window:", m.text()));
page.on("pageerror", (e) => console.log("window error:", e.message));
const picture = (name) => page.screenshot({ path: path.join(out, name + ".png") });
const minutes = (n) => ({ timeout: n * 60000 });
async function either(good, n) {
  await page.waitForSelector(`${good}, #error:not([hidden])`, minutes(n));
  if (await page.isVisible("#error")) throw new Error(await page.textContent("#error"));
}

async function checkResult(name) {
  const genes = Number(await page.textContent("#numbers dd"));
  const files = fs.readdirSync(path.join(work, name));
  console.log(name, genes, "genes;", files.join(", "));
  if (!(genes > 30)) throw new Error("too few genes");
  for (const f of ["final.gff3", "proteins.fa", "citations.bib"]) if (!files.includes(f)) throw new Error("missing " + f);
  if (await page.isVisible("#error")) throw new Error(await page.textContent("#error"));
}

/** Notes the processors and the CPU time of each prediction program. */
function watch(seen) {
  const found = spawnSync("powershell.exe", ["-NoProfile", "-Command", `Get-CimInstance Win32_Process | Where-Object { $_.CommandLine -match 'tiberius\\.py|vipsania.* annotate ' -and $_.Name -match 'python|vipsania' } | ForEach-Object {
    $p = Get-Process -Id $_.ProcessId -ErrorAction SilentlyContinue
    if ($p) { "$($_.ProcessId) $($_.CommandLine -match 'vipsania.* annotate ') $([int64]$p.ProcessorAffinity) $($p.TotalProcessorTime.TotalSeconds) $(((Get-Date) - $p.StartTime).TotalSeconds)" } }`], { encoding: "utf8" });
  for (const line of found.stdout.trim().split(/\r?\n/).filter(Boolean)) {
    const [id, vipsania, affinity, cpu, age] = line.split(" ");
    if (affinity === "0") continue; // it ended while it was being read; the earlier reading stays
    seen[id] = { tool: vipsania === "True" ? "vipsania" : "tiberius", affinity: Number(affinity), cpu: Number(cpu), age: Number(age) };
  }
}
function checkOneThread(seen) {
  const all = Object.values(seen);
  console.log("one thread:", JSON.stringify(all));
  for (const tool of ["tiberius", "vipsania"]) {
    const mine = all.filter((p) => p.tool === tool);
    if (!mine.length) throw new Error(tool + " was not seen running");
    if (mine.some((p) => p.affinity !== 1 || p.cpu > p.age * 1.05 + 1)) throw new Error(tool + " used more than one thread");
  }
}

const other = { A: "T", C: "G", G: "C", T: "A", N: "N" };
const reverse = (s) => [...s].reverse().map((c) => other[c] ?? "N").join("");
/** The coding sequences of a GFF3 file, without introns. */
function codingSequences(gff, genome) {
  const parts = {};
  for (const f of fs.readFileSync(gff, "utf8").split("\n").map((l) => l.split("\t")))
    if (f[2] === "CDS") (parts[/Parent=([^;]+)/.exec(f[8])[1]] ??= []).push([Number(f[3]), Number(f[4])]);
  return Object.values(parts).map((cds) => cds.sort((a, b) => a[0] - b[0]).map(([from, to]) => genome.slice(from - 1, to)).join(""));
}
/** Read pairs of 2 x 100 bases, evenly along each sequence, to a depth of about 20. */
function makeReads(sequences, name) {
  const pairs = [[], []];
  let n = 0;
  for (const s of sequences) {
    const length = Math.min(250, s.length);
    for (let i = 0; ; i += 10) {
      const at = Math.min(i, s.length - length);
      const piece = s.slice(at, at + length);
      const ends = [piece.slice(0, 100), reverse(piece).slice(0, 100)];
      if (n++ % 2) ends.reverse(); // reads come from both strands
      ends.forEach((r, k) => pairs[k].push(`@r${n}/${k + 1}\n${r}\n+\n${"I".repeat(r.length)}\n`));
      if (at < i || at === s.length - length) break;
    }
  }
  pairs.forEach((p, k) => fs.writeFileSync(path.join(work, `${name}_${k + 1}.fq.gz`), zlib.gzipSync(p.join(""))));
}

try {
  await page.waitForSelector("#setup:not([hidden])");
  await page.selectOption("#lang", "ko");
  await page.click("#install");
  await page.waitForTimeout(15000);
  await picture("1-setup");
  await either("#new:not([hidden])", 20);

  await page.fill("#genome", path.join(work, "chr1.fa.gz"));
  await page.dispatchEvent("#genome", "change");
  await page.waitForFunction(() => document.querySelector("#genome-info").textContent.includes("0.2 Mb"));
  await page.selectOption("#group", "fungi");
  await page.fill("#name", "yeast");
  await page.fill("#output", work);
  await picture("2-new");

  // Stop during the prediction, then continue.
  await page.click("#start");
  await either("#steps .run:nth-child(2)", 5);
  await page.waitForTimeout(8000);
  await picture("3-progress");
  await page.click("#stop");
  await page.waitForSelector("#resume-options:not([hidden])");
  await page.click("#resume");
  await page.waitForSelector("#stop:not([hidden])", minutes(2));
  await page.waitForSelector("#result:not([hidden]), #resume-options:not([hidden])", minutes(15));
  if (await page.isVisible("#resume")) throw new Error("the run failed");

  await page.waitForSelector("body[data-browser]", minutes(1));
  await page.waitForTimeout(3000);
  await picture("4-result");
  await checkResult("yeast");

  // Again with evidence: reads and proteins made from the genes just found.
  makeReads(codingSequences(path.join(work, "yeast", "final.gff3"), fasta.replace(/^>.*$/m, "").replace(/\s/g, "").toUpperCase()), "rna");
  await page.click("#nav-new");
  if (await page.inputValue("#genome") || await page.inputValue("#group")) throw new Error("the last analysis is still in the form");
  await page.selectOption("#group", "fungi");
  await page.fill("#name", "yeast_rna");
  // This time saved with Windows line ends, which once shifted every gene.
  fs.writeFileSync(path.join(work, "chr1.fa"), fasta.trim().replace(/\r?\n/g, "\r\n") + "\r\n");
  await page.fill("#genome", path.join(work, "chr1.fa"));
  await page.dispatchEvent("#genome", "change");
  await page.waitForFunction(() => document.querySelector("#genome-info").textContent.includes("0.2 Mb"));
  await page.evaluate(([reads, proteins]) => { window.eukgene.addReads(reads); return window.eukgene.addProteins([proteins]); },
    [[path.join(work, "rna_2.fq.gz"), path.join(work, "rna_1.fq.gz")], path.join(work, "yeast", "proteins.fa")]);
  await page.check("#augustus");
  await page.selectOption("#threads", "1");
  await picture("5-evidence");
  await page.click("#start");
  await page.waitForSelector("#progress:not([hidden])", minutes(1));
  const ended = page.waitForSelector("#result:not([hidden]), #resume-options:not([hidden])", minutes(60)).then(() => true);
  const seen = {};
  while (!await Promise.race([ended, new Promise((r) => setTimeout(r, 5000, false))])) watch(seen);
  if (await page.isVisible("#resume")) throw new Error("the run with evidence failed");
  checkOneThread(seen);
  await page.waitForTimeout(5000);
  await picture("6-evidence-result");
  await checkResult("yeast_rna");
  if (await page.locator("#reads li, #proteins li").count()) throw new Error("the last files are still in the form");
  const summary = JSON.parse(fs.readFileSync(path.join(work, "yeast_rna", "work", "yeast_rna", "combine_summary.json"), "utf8"));
  console.log(JSON.stringify(summary));
  if (!summary.rnaseq || !(summary.support.full + summary.support.single_exon > 30)) throw new Error("the reads were not used");
  const cited = fs.readFileSync(path.join(work, "yeast_rna", "citations.bib"), "utf8").toLowerCase();
  for (const tool of ["vipsania", "diamond"]) if (!cited.includes(tool)) throw new Error(tool + " did not run");
  if (cited.includes("augustus")) throw new Error("AUGUSTUS is cited but was not used");

  // Baker's yeast has too few introns to train AUGUSTUS; the result has to say so.
  console.log(await page.textContent("#untrained"));
  if (summary.augustus?.used !== false || !await page.isVisible("#untrained")) throw new Error("the result does not say that AUGUSTUS was not used");

  // A group without a Tiberius model: only Vipsania, and only with reads.
  // Half of the genes of fission yeast have introns, enough to train AUGUSTUS.
  const pombe = "id=NC_003421.2&seq_start=100001&seq_stop=1300000&rettype=";
  fs.writeFileSync(path.join(work, "pombe.fa"), await download(pombe + "fasta"));
  makeReads((await download(pombe + "fasta_cds_na")).split(/^>.*$/m).map((s) => s.replace(/\s/g, "").toUpperCase()).filter((s) => s.length >= 100), "pombe");
  await page.click("#nav-new");
  await page.fill("#genome", path.join(work, "pombe.fa"));
  await page.dispatchEvent("#genome", "change");
  await page.waitForFunction(() => document.querySelector("#genome-info").textContent.includes("1.2 Mb"));
  await page.selectOption("#group", "nematoda");
  if (await page.inputValue("#model") || !await page.isVisible("#needs-reads")) throw new Error("Tiberius is not off for nematodes");
  await page.selectOption("#vipsania", "Fungi");
  await page.fill("#name", "pombe");
  await page.evaluate((reads) => window.eukgene.addReads(reads), [path.join(work, "pombe_1.fq.gz"), path.join(work, "pombe_2.fq.gz")]);
  if (await page.isVisible("#needs-reads")) throw new Error("still asks for reads");
  await page.check("#augustus");
  await page.selectOption("#threads", "");
  await page.click("#start");
  await page.waitForSelector("#progress:not([hidden])", minutes(1));
  await page.waitForSelector("#result:not([hidden]), #resume-options:not([hidden])", minutes(60));
  if (await page.isVisible("#resume")) throw new Error("the run without Tiberius failed");
  await page.waitForTimeout(5000);
  await picture("7-without-tiberius");
  await checkResult("pombe");
  if (fs.existsSync(path.join(work, "pombe", "work", "pombe", "predict", "tiberius"))) throw new Error("Tiberius ran");
  const { augustus } = JSON.parse(fs.readFileSync(path.join(work, "pombe", "work", "pombe", "combine_summary.json"), "utf8"));
  const found = fs.readFileSync(path.join(work, "pombe", "work", "pombe", "predict", "augustus", "prediction.gff3"), "utf8").split("\tgene\t").length - 1;
  console.log("AUGUSTUS:", JSON.stringify(augustus), found, "genes predicted");
  if (!augustus?.used || !(found > 100) || await page.isVisible("#untrained")) throw new Error("AUGUSTUS was not used");
  if (!fs.readFileSync(path.join(work, "pombe", "citations.bib"), "utf8").toLowerCase().includes("augustus")) throw new Error("AUGUSTUS is not cited");
} catch (e) {
  await picture("failed").catch(() => {});
  console.log(await page.evaluate(() => document.querySelector("#setup-log").textContent.slice(-3000) + "\n----\n" + document.querySelector("#log").textContent.slice(-6000)));
  console.error(e);
  process.exitCode = 1;
}
app.kill();
process.exit();
