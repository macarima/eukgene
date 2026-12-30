// What a run is doing, read from Snakemake's own output.
const STEP_OF = {
  import_genome: "import", split_genome: "predict", predict_chunk: "predict", predict_gather: "predict", augustus_chunk: "predict",
  rna_trim_pe: "trim", rna_trim_se: "trim", rna_align: "align", rna_align_part: "align", rna_assemble: "assemble",
  combine: "combine", extract_proteins: "export", export_results: "export",
};
const CHUNK = new Set(["predict_chunk", "augustus_chunk"]);
// The rule that ends each step.
const LAST = { import_genome: "import", rna_align: "align", rna_assemble: "assemble", combine: "combine", export_results: "export" };

export class Progress {
  constructor(reads, longReads, proteins, predictors = reads ? 2 : 1) {
    this.steps = ["import", ...(reads ? [...(longReads ? [] : ["trim"]), "align", "assemble"] : []), "predict", ...(proteins && reads ? ["protein"] : []), "combine", "export"];
    this.state = Object.fromEntries(this.steps.map((s) => [s, "wait"]));
    this.predicting = 0;
    this.predictors = predictors;
  }
  line(text) {
    // The first one is the cause: what follows only reports that a step failed.
    this.error ??= text.match(/^\s*[\w.]*(?:Error|Exception): .+/)?.[0].trim();
    const start = text.match(/^(?:local)?(?:rule|checkpoint) (\w+):$/);
    if (start) {
      const step = /^(prot_|diamond_|candidate_proteins$)/.test(start[1]) ? "protein" : STEP_OF[start[1]];
      if (CHUNK.has(start[1])) this.predicting++;
      // A rule that starts means that Snakemake found its inputs done.
      if (step === "align") this.finish("trim");
      if (step === "assemble") this.finish("align");
      if (step === "combine") ["import", "trim", "align", "assemble", "protein", "predict"].forEach((s) => this.finish(s));
      if (step in this.state && this.state[step] !== "ok") this.state[step] = "run";
    }
    const end = text.match(/^Finished jobid: \d+ \(Rule: (\w+)\)/);
    if (end) {
      if (CHUNK.has(end[1])) this.predicting--;
      if (end[1] === "predict_gather" && --this.predictors === 0) this.finish("predict");
      if (LAST[end[1]]) this.finish(LAST[end[1]]);
    }
    return Boolean(start || end);
  }
  finish(step) { if (step in this.state) this.state[step] = "ok"; }
  /** 0 to 1. `parts` is [with a file, all]; a part being written is not done yet. */
  fraction(parts) {
    const weight = (s) => (s === "predict" ? 12 : s === "align" ? 4 : 1);
    const total = this.steps.reduce((n, s) => n + weight(s), 0);
    const done = this.steps.reduce((n, s) => n + weight(s) * (this.state[s] === "ok" ? 1 : s === "predict" && parts ? this.partsDone(parts) / parts[1] : 0), 0);
    return done / total;
  }
  partsDone(parts) { return Math.min(parts[0], parts[1] - this.predicting); }
}
