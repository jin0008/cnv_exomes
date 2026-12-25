#!/usr/bin/env bash
# Fragments per bin for one BAM. Same rules as ExomeDepth::getBamCounts: proper pairs,
# no duplicates or secondary alignments, MAPQ >= 20. usage: count_fragments.sh BAM BINS OUT
set -euo pipefail
bam=$1; bins=$2; out=$3
[ -s "$out" ] && exit 0
tmp=$(mktemp -d "${out%/*}/tmp.XXXXXX"); trap 'rm -rf "$tmp"' EXIT
samtools view -@2 --reference "$REF" -q 20 -f 66 -F 3340 "$bam" |
  awk 'BEGIN{OFS="\t"} $3 !~ /[_*:]/ {t=$9; s=$4; if (t<0) {t=-t; s=$8} if (t>0 && t<1000) print $3, s-1, s-1+t}' |
  bedtools intersect -c -a "$bins" -b stdin | awk '{print $NF}' > "$tmp/c"
[ "$(wc -l < "$tmp/c")" = "$(wc -l < "$bins")" ] || { echo "bad count file for $bam" >&2; exit 1; }
mv "$tmp/c" "$out"
