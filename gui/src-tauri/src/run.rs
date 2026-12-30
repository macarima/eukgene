//! The files that describe one analysis, and what its results contain.
use serde::{Deserialize, Serialize};
use serde_json::json;
use std::collections::HashMap;
use std::io::{BufRead, BufReader};
use std::path::{Path, PathBuf};

#[derive(Serialize, Deserialize, Clone, Debug, PartialEq)]
pub struct Settings {
    pub name: String,
    pub output: PathBuf,
    pub genome: PathBuf,
    /// Of Tiberius; empty to leave Tiberius out.
    pub model: String,
    /// Of Vipsania, which runs only with reads.
    #[serde(default)]
    pub vipsania: String,
    /// Whether AUGUSTUS is trained on this genome and used too; only with reads.
    #[serde(default)]
    pub augustus: bool,
    #[serde(default)]
    pub reads: Vec<PathBuf>,
    #[serde(default)]
    pub long_reads: bool,
    #[serde(default)]
    pub paired: bool,
    #[serde(default)]
    pub proteins: Vec<PathBuf>,
}

impl Settings {
    pub fn dir(&self) -> PathBuf {
        self.output.join(&self.name)
    }

    /// In the workflow's order: the first is the one the others are compared with.
    pub fn predictors(&self) -> Vec<&'static str> {
        let reads = !self.reads.is_empty();
        [("tiberius", !self.model.is_empty()), ("vipsania", reads), ("augustus", reads && self.augustus)]
            .into_iter().filter(|p| p.1).map(|p| p.0).collect()
    }

    pub fn uses_proteins(&self) -> bool {
        !self.proteins.is_empty() && !self.reads.is_empty()
    }

    /// The name becomes a folder and the prefix of every gene ID.
    pub fn check(&self) -> Result<(), String> {
        if self.name.is_empty() || !self.name.chars().all(|c| c.is_ascii_alphanumeric() || c == '_') {
            return Err("name".into());
        }
        if !self.output.is_absolute() || !self.output.is_dir() {
            return Err("output".into());
        }
        // Vipsania alone was only measured together with reads.
        if self.reads.is_empty() && self.model.is_empty() {
            return Err("needs_reads".into());
        }
        if self.paired && self.reads.len() % 2 != 0 {
            return Err("pairs".into());
        }
        if let Some(missing) = self.reads.iter().chain(&self.proteins).find(|r| !r.is_file()) {
            return Err(format!("reads:{}", missing.display()));
        }
        Ok(())
    }
}

/// Forward slashes: Snakemake does not find paths with backslashes.
pub fn posix(path: &Path) -> String {
    let text = path.to_string_lossy();
    if cfg!(windows) { text.replace('\\', "/") } else { text.into_owned() }
}

pub fn target(s: &Settings) -> String {
    format!("{}/work/{}/exported.txt", posix(&s.dir()), s.name)
}

/// Writes samples.tsv and config.yaml. JSON is valid YAML and needs no quoting rules.
pub fn write_config(s: &Settings, genome: &Path, bases: u64) -> std::io::Result<()> {
    // Windows does not allow "|" in a path. One after every file, the last too:
    // the workflow splits a cell without any "|" at its commas.
    let list = |files: &[PathBuf]| files.iter().map(|p| posix(p) + "|").collect::<String>();
    std::fs::write(
        s.dir().join("samples.tsv"),
        format!(
            "sample\tspecies\tclade\tmodel_cfg\tgenome_mb\tfasta\trnaseq\tproteins\n{0}\t{0}\t\t{1}\t{2:.3}\t{3}\t{4}\t{5}\n",
            s.name, s.model, bases as f64 / 1e6, posix(genome), list(&s.reads), list(&s.proteins),
        ),
    )?;
    let off = json!({"gffcompare": false, "compleasm": false, "omark": false});
    let config = json!({
        "test_set": posix(&s.dir().join("samples.tsv")),
        "workdir": posix(&s.dir().join("work")),
        // The export rule adds the sample name, which gives the analysis folder itself.
        "io": {"export_dir": posix(&s.output)},
        "hardware": {"gpu": false},
        "evaluate": off,
        // How the combine step chooses is the workflow's default, so "selector" is not set here.
        // RNA-seq changes the genes only when the combine step is on, and that step needs Vipsania's prediction too.
        "predictors": {"active": s.predictors(), "vipsania": {"model": s.vipsania}},
        // Proteins only act on candidates that RNA-seq brings. DIAMOND is GPL-3, so it runs only when it has a use.
        "combine": {"enabled": !s.reads.is_empty(), "protein_evidence": if s.uses_proteins() { "diamond" } else { "none" }},
        "rna": {"read_type": if s.long_reads { "long" } else { "short" }, "paired": s.paired},
    });
    std::fs::write(s.dir().join("config.yaml"), serde_json::to_string_pretty(&config)?)
}

/// (chunks with a prediction, all chunks), once the genome has been split.
pub fn chunks(s: &Settings) -> Option<(usize, usize)> {
    s.predictors().iter().filter_map(|p| chunks_of(&s.dir().join("work").join(&s.name).join("predict").join(p)))
        .reduce(|a, b| (a.0 + b.0, a.1 + b.1))
}

fn chunks_of(dir: &Path) -> Option<(usize, usize)> {
    let manifest: serde_json::Value =
        serde_json::from_slice(&std::fs::read(dir.join("chunks/manifest.json")).ok()?).ok()?;
    let all = manifest["chunks"].as_array()?;
    let done = all.iter()
        .filter(|c| c["chunk"].as_str().is_some_and(|id| dir.join(format!("parts/{id}.gff3")).exists()))
        .count();
    Some((done, all.len()))
}

#[derive(Serialize, Default, Debug, PartialEq)]
pub struct Results {
    pub genes: usize,
    pub transcripts: usize,
    pub single_exon: usize,
    pub mean_cds: u64,
    /// The start of the first gene, where the genome browser opens.
    pub first: Option<String>,
}

pub fn results(gff: &Path) -> std::io::Result<Results> {
    let mut out = Results::default();
    let mut cds: HashMap<String, (usize, u64)> = HashMap::new();
    for line in BufReader::new(std::fs::File::open(gff)?).lines() {
        let line = line?;
        let f: Vec<&str> = line.split('\t').collect();
        if line.starts_with('#') || f.len() < 9 {
            continue;
        }
        let (start, end): (u64, u64) = (f[3].parse().unwrap_or(0), f[4].parse().unwrap_or(0));
        match f[2] {
            "gene" => {
                out.genes += 1;
                out.first.get_or_insert_with(|| format!("{}:{}-{}", f[0], start.saturating_sub(5000).max(1), end + 20000));
            }
            "mRNA" | "transcript" => out.transcripts += 1,
            "CDS" => {
                if let Some(parent) = f[8].split(';').find_map(|a| a.trim().strip_prefix("Parent=")) {
                    let e = cds.entry(parent.to_string()).or_default();
                    e.0 += 1;
                    e.1 += end + 1 - start.min(end);
                }
            }
            _ => {}
        }
    }
    out.single_exon = cds.values().filter(|c| c.0 == 1).count();
    if !cds.is_empty() {
        out.mean_cds = cds.values().map(|c| c.1).sum::<u64>() / cds.len() as u64;
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn settings(output: &Path) -> Settings {
        Settings { name: "yeast_1".into(), output: output.into(), genome: "g.fa".into(), model: "fungi".into(), vipsania: "Fungi".into(), augustus: false,
                   reads: vec![], long_reads: false, paired: false, proteins: vec![] }
    }

    #[test]
    fn names_that_break_the_workflow_are_refused() {
        let d = tempfile::tempdir().unwrap();
        let mut s = settings(d.path());
        assert!(s.check().is_ok());
        for bad in ["", "a b", "../x", "효모", "a-b"] {
            s.name = bad.into();
            assert_eq!(s.check().unwrap_err(), "name");
        }
    }

    #[test]
    fn config_is_readable_and_reads_keep_their_order() {
        let d = tempfile::tempdir().unwrap();
        let mut s = settings(d.path());
        s.reads = vec!["/x/a, b_1.fq".into(), "/x/a, b_2.fq".into()];
        s.paired = true;
        s.proteins = vec!["/x/a, b/up.fa.gz".into()];
        std::fs::create_dir(s.dir()).unwrap();
        write_config(&s, Path::new("/x/g.fa"), 1_500_000).unwrap();
        let tsv = std::fs::read_to_string(s.dir().join("samples.tsv")).unwrap();
        assert!(tsv.ends_with("fungi\t1.500\t/x/g.fa\t/x/a, b_1.fq|/x/a, b_2.fq|\t/x/a, b/up.fa.gz|\n"), "{tsv}");
        let c: serde_json::Value = serde_json::from_slice(&std::fs::read(s.dir().join("config.yaml")).unwrap()).unwrap();
        assert_eq!(c["rna"]["paired"], true);
        assert_eq!(c["combine"]["protein_evidence"], "diamond");
        assert_eq!(c["combine"]["enabled"], true);
        assert_eq!(c["predictors"]["active"], json!(["tiberius", "vipsania"]));
        assert_eq!(c["predictors"]["vipsania"]["model"], "Fungi");
        (s.model, s.vipsania, s.augustus) = (String::new(), "Nematoda".into(), true);
        write_config(&s, Path::new("/x/g.fa"), 1_500_000).unwrap();
        let c: serde_json::Value = serde_json::from_slice(&std::fs::read(s.dir().join("config.yaml")).unwrap()).unwrap();
        assert_eq!(c["predictors"], json!({"active": ["vipsania", "augustus"], "vipsania": {"model": "Nematoda"}}));
        s.reads.clear();
        assert_eq!(s.check().unwrap_err(), "needs_reads");
        s.model = "fungi".into();
        assert_eq!(s.predictors(), ["tiberius"]);
        assert!(!s.uses_proteins());
    }

    #[test]
    fn counts_genes() {
        let d = tempfile::tempdir().unwrap();
        let p = d.path().join("x.gff3");
        std::fs::write(&p, "##gff-version 3\nc\tT\tgene\t9\t30\t.\t+\t.\tID=g\nc\tT\tmRNA\t9\t30\t.\t+\t.\tID=t;Parent=g\n\
            c\tT\tCDS\t9\t11\t.\t+\t0\tID=x;Parent=t\nc\tT\tCDS\t25\t30\t.\t+\t0\tID=y;Parent=t\n").unwrap();
        let r = results(&p).unwrap();
        assert_eq!((r.genes, r.transcripts, r.single_exon, r.mean_cds), (1, 1, 0, 9));
        assert_eq!(r.first.unwrap(), "c:1-20030");
    }
}
