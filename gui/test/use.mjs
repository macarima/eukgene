// Drives the installed app through its debugging port. The folder has Korean
// letters, a space and a comma, because real ones do.
import { spawn } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import zlib from "node:zlib";
import { chromium } from "playwright-core";

const out = path.resolve(import.meta.dirname, "out");
const work = path.join(process.env.TEMP, "효모 게놈, 시험");
fs.mkdirSync(out, { recursive: true });
fs.mkdirSync(work, { recursive: true });
const answer = await fetch("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001133.9&rettype=fasta");
const fasta = await answer.text();
if (!fasta.startsWith(">NC_001133")) throw new Error("no genome: " + fasta.slice(0, 200));
fs.writeFileSync(path.join(work, "chr1.fa.gz"), zlib.gzipSync(fasta));

const exe = path.join(process.env.LOCALAPPDATA, "Eukgene Studio", "eukgene-studio.exe");
const app = spawn(exe, { env: { ...process.env, WEBVIEW2_ADDITIONAL_BROWSER_ARGUMENTS: "--remote-debugging-port=9222" }, stdio: "inherit" });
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
  await page.selectOption("#model", "fungi");
  await page.fill("#name", "yeast");
  await page.fill("#output", work);
  await picture("2-new");

  // Stop during the prediction, then continue.
  await page.click("#start");
  await either("#steps .run:nth-child(2)", 5);
  await page.waitForTimeout(8000);
  await picture("3-progress");
  await page.click("#stop");
  await page.waitForSelector("#resume:not([hidden])");
  await page.click("#resume");
  await page.waitForSelector("#stop:not([hidden])", minutes(2));
  await page.waitForSelector("#result:not([hidden]), #resume:not([hidden])", minutes(15));
  if (await page.isVisible("#resume")) throw new Error("the run failed");

  await page.waitForSelector("body[data-browser]", minutes(1));
  await page.waitForTimeout(3000);
  await picture("4-result");
  const genes = Number(await page.textContent("#numbers dd"));
  const files = fs.readdirSync(path.join(work, "yeast"));
  console.log(genes, "genes;", files.join(", "));
  if (!(genes > 30)) throw new Error("too few genes");
  for (const f of ["final.gff3", "proteins.fa", "citations.bib"]) if (!files.includes(f)) throw new Error("missing " + f);
  if (await page.isVisible("#error")) throw new Error(await page.textContent("#error"));
} catch (e) {
  await picture("failed").catch(() => {});
  console.log(await page.evaluate(() => document.querySelector("#setup-log").textContent.slice(-3000) + "\n----\n" + document.querySelector("#log").textContent.slice(-6000)));
  console.error(e);
  process.exitCode = 1;
}
app.kill();
process.exit();
