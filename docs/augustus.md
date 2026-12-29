# AUGUSTUS: what training a new species needs

Checked on 2026-12-29 with AUGUSTUS 3.6.0. Nothing here is part of the pipeline.
The two programs run natively on Windows (`windows/native/README.md`). Upstream's
training steps around them are Perl scripts that also call `cp`, `cat`, `rm` and
`nice`, so they do not run on a Windows PC as it comes.

| Step | Upstream script | What it does | To replace it |
|---|---|---|---|
| Training genes | `autoAugTrain.pl` and others | complete genes with their coding exons, without near-duplicates | ours to design, from RNA-seq; `workflow/scripts/transcript_orfs.py` already finds the reading frames |
| GenBank file | `gff2gbSmallDNA.pl` (605 lines) | cuts each gene with its flanks out of the genome and writes one record per region | a small writer |
| Species folder | `new_species.pl` (194) | copies the `generic` files under the new name | a few lines, done in `windows/native/run_augustus.sh` |
| Bad genes | `filterGenes.pl` (39) | drops the genes that `etraining` complains about | a few lines |
| Test set | `randomSplit.pl` (82) | sets some genes aside to measure accuracy | a few lines |
| Training | none, `etraining` itself | writes the exon, intron and intergenic parameters | nothing |
| Stop codons | inside `autoAugTrain.pl` | copies the stop codon frequencies that `etraining` prints into the species settings | a few lines |
| Tuning | `optimize_augustus.pl` (2275) | changes 28 settings one at a time, each time training and predicting by cross-validation, and keeps what helps | the largest piece; its comparative and transition-matrix modes are not needed |

Only the tuning is slow, and it can be left out: `autoAug.pl --opt=0` does the
same upstream. The author of `retraining.html` had not tried it
with fewer than 200 genes, and says that many of them need introns.

## Measured

* Training on 392 fly genes takes less than a second.
* Prediction takes 75 to 95 seconds per Mb on one core, and about five times as
  long with hints from RNA-seq (one 0.1 Mb piece of the fly genome, on a slow
  cloud machine). `--cpus` does nothing on Windows, so the sequences or pieces of
  them have to be run as separate processes.

Not tested: `--CRF=1` training, untranslated regions of a new species, accuracy
on a real new species.
