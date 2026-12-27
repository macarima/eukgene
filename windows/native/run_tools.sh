#!/bin/bash
# Runs every tool on the test data and leaves the results in OUT. Do it once with
# the Linux builds and once with ours, then compare the two folders with
# `diff -rq`: they must be identical.
#
#   run_tools.sh BIN DATA STRINGTIE_TESTS OUT
#
# BIN holds either Linux programs or .exe files. RUN is a prefix for launching
# them, for example "wine". Works in Git Bash on Windows.
set -euo pipefail
BIN=$(cd "$1" && pwd) DATA=$(cd "$2" && pwd) ST=$(cd "$3" && pwd)
mkdir -p "$4"; cd "$4"
RUN=${RUN:-}; X=; [ ! -f "$BIN/minimap2.exe" ] || X=.exe
run() { local t=$1; shift; $RUN "$BIN/$t$X" "$@"; }
cp "$DATA"/{genome.fa,reads.fq,prot.fa} .

echo "minimap2, miniprot"
run minimap2 -ax splice -t 4 genome.fa reads.fq 2>/dev/null | grep -v '^@PG' > aln.sam
run miniprot -t 4 --gff genome.fa prot.fa 2>/dev/null > prot.gff

# On a pipe, because that is how the workflow uses it.
echo "samtools"
run samtools sort --no-PG -@ 2 - < aln.sam > aln.bam 2>/dev/null
run samtools index aln.bam
run samtools view --no-PG -h aln.bam > sorted.sam
run samtools view -c aln.bam chr2:100000-300000 > region.txt

# One thread: with more, StringTie numbers genes in completion order, which
# varies between runs on Linux too.
echo "stringtie"
run stringtie -L aln.bam | grep -v '^#' > st.gtf

echo "gffread, gffcompare"
grep -E $'\t(mRNA|CDS|stop_codon)\t' prot.gff > ref.gff
run gffread -g genome.fa -y pep.fa -w tx.fa -T -o ref.gtf ref.gff 2>/dev/null
run gffcompare -r ref.gff -o cmp st.gtf 2>/dev/null
sed -i '/^#/d' cmp.stats

echo "red"
mkdir -p red_in red_msk red_rpt; cp genome.fa red_in/
run Red -gnm red_in -msk red_msk -rpt red_rpt > /dev/null

echo "stringtie's own regression set"
while IFS='|' read -r out args; do
  (cd "$ST" && run stringtie $args < /dev/null) | grep -v '^#' > "$out.gtf"
  grep -v '^#' "$ST/$out.out_expected.gtf" | cmp - "$out.gtf"
done <<'T'
short_reads|short_reads.bam
short_reads_and_superreads|short_reads_and_superreads.bam
short_guided|-G mix_guides.gff mix_short.bam
long_reads|-L long_reads.bam
long_reads_guided|-L -G human-chr19_P.gff long_reads.bam
mix_reads|--mix mix_short.bam mix_long.bam
mix_reads_guided|--mix -G mix_guides.gff mix_short.bam mix_long.bam
T

echo "a path with a space and Korean in it"
mkdir -p "한글 폴더"; cp genome.fa ref.gff "한글 폴더/"; cp aln.bam aln.bam.bai "한글 폴더/"
run gffread -g "한글 폴더/genome.fa" -y "한글 폴더/단백질.fa" "한글 폴더/ref.gff" 2>/dev/null
cmp pep.fa "한글 폴더/단백질.fa"
run samtools view -c "한글 폴더/aln.bam" chr2:100000-300000 | cmp - region.txt
run stringtie -L "한글 폴더/aln.bam" | grep -v '^#' | cmp - st.gtf
run minimap2 -ax splice -t 4 "한글 폴더/genome.fa" reads.fq 2>/dev/null | grep -v '^@PG' | cmp - aln.sam
run stringtie -L -o "한글 폴더/st.gtf" "한글 폴더/aln.bam"
grep -v '^#' "한글 폴더/st.gtf" | cmp - st.gtf
sed -i '/^#/d' "한글 폴더/st.gtf"

echo "an error ends the program instead of waiting for a click"
code=0; run stringtie -L no-such-file.bam > /dev/null 2>&1 < /dev/null || code=$?
[ "$code" -ne 0 ]
echo "done"
