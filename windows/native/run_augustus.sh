#!/bin/bash
# Trains AUGUSTUS for a new species and predicts genes, on the examples that come
# with its source. Like run_tools.sh: do it once with the Linux build and once
# with ours, then compare the two folders with `diff -rq`.
#
#   run_augustus.sh BIN AUGUSTUS_SOURCE OUT
set -euo pipefail
BIN=$(cd "$1" && pwd) SRC=$(cd "$2" && pwd)
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")/../../workflow/scripts" && pwd)
PYTHON=$(command -v python3 || command -v python)
mkdir -p "$3"; cd "$3"
RUN=${RUN:-}; X=; [ ! -f "$BIN/augustus.exe" ] || X=.exe
# 0/0 is printed as -nan by Linux and nan by Windows.
# Times, the program and its folder differ between the two runs too.
run() { local t=$1; shift; $RUN "$BIN/$t$X" --AUGUSTUS_CONFIG_PATH=config "$@"; }
clean() { grep -vE '^# (total time|.*(AUGUSTUS_CONFIG_PATH|/config/|[/\\]augustus(\.exe)? ))' | sed 's/-nan/ nan/g' || true; }

# In a folder with a space and Korean in it.
mkdir -p "한글 폴더/config/species"; cd "한글 폴더"
cp -r "$SRC"/config/{extrinsic,model,parameters,profile} config/
cp -r "$SRC"/config/species/{generic,human,fly,caenorhabditis} config/species/
cp -r "$SRC"/examples/autoAug .
cp "$SRC"/examples/{example.fa,profile/HsDHC.prfl} "$SRC"/examples/chr2L/genes.gb.{train,test} .
gzip -dc "$SRC/examples/chr2L/chr2L.sm.fa.gz" > chr2L.fa; head -c 60000 chr2L.fa > fly.fa; echo >> fly.fa; rm chr2L.fa
awk '$5 < 55000' "$SRC/examples/chr2L/hints.gff" > fly.hints

head -c 300000 autoAug/genome.fa > worm.fa; echo >> worm.fa
awk '/^LOCUS/ && ++n > 40 {exit} {print}' genes.gb.test > test.gb

echo "predict"
run augustus --species=human --UTR=on --gff3=on example.fa | clean > human.gff &
run augustus --species=human --sample=200 --alternatives-from-sampling=true example.fa | clean > sampled.gff &
run augustus --species=human --proteinprofile=HsDHC.prfl example.fa | clean > profile.gff &
run augustus --species=fly --softmasking=1 --hintsfile=fly.hints --allow_hinted_splicesites=atac \
  --alternatives-from-evidence=true --extrinsicCfgFile=extrinsic.M.RM.E.W.cfg fly.fa | clean > hints.gff &
wait

# What new_species.pl does.
new_species() {
  mkdir "config/species/$1"
  for f in weightmatrix.txt metapars.cfg metapars.utr.cfg; do
    cp "config/species/generic/generic_$f" "config/species/$1/$1_$f"
  done
  sed "s/generic/$1/g" config/species/generic/generic_parameters.cfg > "config/species/$1/$1_parameters.cfg"
}
train() { # NAME TRAINING-GENES TEST-GENES
  new_species "$1"
  run etraining --species="$1" "$2" 2>&1 | clean > "$1.train.txt"
  run augustus --species="$1" "$3" | clean > "$1.test.gff"
  grep -q 'gene level' "$1.test.gff"
}
echo "train new species"
train newworm autoAug/traingenes.gb autoAug/traingenes.gb &
train newfly genes.gb.train test.gb &
wait
run augustus --species=newworm --gff3=on worm.fa | clean > newworm.gff &

# What optimize_augustus.pl runs many times: train with a changed setting into
# files of its own, then predict with these.
echo "optimise"
out= in=
for m in Exon Intron IGenic; do
  f=$(echo "$m" | tr '[:upper:]' '[:lower:]')-tmp1.pbl
  out="$out --/${m}Model/outfile=$f" in="$in --/${m}Model/infile=$f"
done
run etraining --species=newworm --/ExonModel/minPatSum=300 $out autoAug/traingenes.gb > /dev/null
run augustus --species=newworm --/ExonModel/minPatSum=300 $in autoAug/traingenes.gb | clean > optimise.gff
wait

# The same without Perl or a shell, as the pipeline does it. Tuning tries only a
# few settings here: all of them would take many minutes.
echo "train_augustus.py"
cp -r config small
grep -E '^/(Constant/dss_end|ExonModel/patpseudocount)[[:space:]]' \
  config/species/generic/generic_metapars.cfg > small/species/generic/generic_metapars.cfg
PATH="$BIN:$PATH" PYTHONUTF8=1 "$PYTHON" "$SCRIPTS/train_augustus.py" --genes autoAug/traingenes.gff \
  --genome autoAug/genome.fa --config small --out trained --rounds 1 2>&1 | tr -d '\r' > trained.txt
rm -r small
$RUN "$BIN/augustus$X" --AUGUSTUS_CONFIG_PATH=trained --species=target worm.fa | clean > trained.gff

ls config/species/newworm/exon-tmp1.pbl > /dev/null

for f in *.gff; do grep -q $'\tCDS\t' "$f" || { echo "$f has no gene" >&2; exit 1; }; done
echo "done"
