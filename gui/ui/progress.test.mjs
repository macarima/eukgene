import test from "node:test";
import assert from "node:assert";
import { Progress } from "./progress.js";
import { TEXT } from "./text.js";

test("follows Snakemake's output", () => {
  const p = new Progress(false, false);
  p.line("localrule import_genome:");
  assert.equal(p.state.import, "run");
  p.line("Finished jobid: 4 (Rule: import_genome)");
  p.line("checkpoint split_genome:");
  p.line("rule predict_chunk:");
  assert.deepEqual(p.state, { import: "ok", predict: "run", combine: "wait", export: "wait" });
  assert.equal(p.partsDone([4, 4]), 3);
  p.line("Finished jobid: 5 (Rule: predict_chunk)");
  p.line("Finished jobid: 6 (Rule: predict_gather)");
  p.line("rule combine:");
  p.line("Finished jobid: 1 (Rule: combine)");
  p.line("Finished jobid: 0 (Rule: export_results)");
  assert.equal(p.fraction([4, 4]), 1);
});

test("a continued run shows what was already done", () => {
  const p = new Progress(true, false);
  p.line("rule combine:");
  assert.deepEqual(Object.values(p.state), ["ok", "ok", "ok", "ok", "ok", "run", "wait"]);
});

test("proteins have a step only together with RNA-seq", () => {
  assert.ok(!new Progress(false, false, true).steps.includes("protein"));
  for (const rule of ["prot_align", "candidate_proteins", "diamond_db", "diamond_search"]) {
    const p = new Progress(true, false, true);
    p.line(`rule ${rule}:`);
    assert.equal(p.state.protein, "run", rule);
  }
});

test("with RNA-seq the prediction ends after both predictors", () => {
  const p = new Progress(true, false);
  p.line("rule predict_chunk:");
  p.line("Finished jobid: 6 (Rule: predict_gather)");
  assert.equal(p.state.predict, "run");
  p.line("Finished jobid: 7 (Rule: predict_gather)");
  assert.equal(p.state.predict, "ok");
});

test("without Tiberius the prediction ends after Vipsania", () => {
  const p = new Progress(true, false, false, 1);
  p.line("Finished jobid: 6 (Rule: predict_gather)");
  assert.equal(p.state.predict, "ok");
});

test("AUGUSTUS is a third predictor", () => {
  const p = new Progress(true, false, false, 3);
  p.line("rule augustus_chunk:");
  assert.equal(p.partsDone([5, 5]), 4);
  p.line("Finished jobid: 9 (Rule: augustus_chunk)");
  for (const expected of ["run", "run", "ok"]) {
    p.line("Finished jobid: 6 (Rule: predict_gather)");
    assert.equal(p.state.predict, expected);
  }
});

test("the first error message is the cause", () => {
  const p = new Progress(true, false);
  assert.equal(p.error, undefined);
  for (const l of ["Traceback (most recent call last):", "ssl.SSLCertVerificationError: [SSL: CERTIFICATE_VERIFY_FAILED] certificate verify failed",
    "RuntimeError: vipsania failed", "Error in rule predict_chunk:"]) p.line(l);
  assert.match(p.error, /^ssl\.SSLCertVerificationError: /);
});

test("every language has the same texts", () => {
  assert.deepEqual(Object.keys(TEXT.ko), Object.keys(TEXT.en));
});
