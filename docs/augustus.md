# AUGUSTUS: training a new species

Checked on 2026-12-30 with AUGUSTUS 3.6.0.
The two programs run natively on Windows (`windows/native/README.md`). Upstream's
training steps around them are Perl scripts that also call `cp`, `cat`, `rm` and
`nice`, so they do not run on a Windows PC as it comes.
`workflow/scripts/train_augustus.py` does the needed part of them:

```
python workflow/scripts/train_augustus.py --genes GFF3 --genome FASTA --out FOLDER
                                          [--neighbours GFF3] [--threads N] [--rounds N]
augustus --AUGUSTUS_CONFIG_PATH=FOLDER --species=target piece.fa
```

* `--genes`: the CDS lines are read and grouped by `Parent` (or `transcript_id`).
  Incomplete genes and all but one of overlapping ones are left out. Choosing
  trustworthy genes and removing near-duplicates is up to the caller.
* `--neighbours`: other likely genes. The sequence cut out around a training gene
  stops halfway to the next one, so their exons are not learnt as intergenic.
* `--rounds`: rounds of tuning. 0, the default, trains without it.
* `FOLDER/training.json`: the number of genes used and left out, the settings that
  were changed, and the accuracy on a fifth of the genes (200 at most) that took
  part in neither training nor tuning. The parameters delivered are then trained
  on all genes. Fewer than 50 genes is an error, fewer than 200 a warning.

| Step | Upstream script | Here |
|---|---|---|
| GenBank file | `gff2gbSmallDNA.pl` | same records on upstream's worm example, apart from which transcript of a gene is taken |
| Species folder | `new_species.pl` | same files, and the same trained parameters from the same genes |
| Bad genes | `filterGenes.pl` | same: what `etraining` complains about |
| Test set | `randomSplit.pl` | the same genes in every run |
| Stop codons | inside `autoAugTrain.pl` | as upstream, but a codon that was not seen keeps a small frequency, because AUGUSTUS takes 0 to mean an amino acid |
| Tuning | `optimize_augustus.pl` | the same 28 settings and ranges, 8-fold cross-validation, one setting at a time. The score leaves out the distance to transcript ends. At most 200 genes, and it stops when a round changes nothing |

Not ported: untranslated regions, `--CRF=1`, comparative prediction, transition
matrices, prokaryotes.

## Measured

* Training on 392 fly genes takes less than a second.
* Tuning on upstream's fly example, one round with 200 genes, judged on 98 genes
  that took no part in it: complete genes found went from 53% to 63%, correct ones
  among the predicted from 37% to 43% (exons 76% to 80% and 63% to 65%). It took
  15 minutes on a cloud machine with four slow cores.
* Prediction takes 75 to 95 seconds per Mb on one core, and about five times as
  long with hints from RNA-seq (one 0.1 Mb piece of the fly genome, on a slow
  cloud machine). `--cpus` does nothing on Windows, so the sequences or pieces of
  them have to be run as separate processes.
* A whole genome is much faster than that piece suggests: a copepod of 191 Mb took
  10 minutes on an i9-14900K with hints, training included. That is one run. The
  longest chromosome (18.1 Mb) took 9 min 20 s on its core and set the total; 13
  processes together used at most 7.7 GB.

Not tested: `--CRF=1` training, untranslated regions of a new species, accuracy
on a real new species.
