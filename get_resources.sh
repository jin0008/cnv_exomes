#!/usr/bin/env bash
# Downloads the public hg38 annotation files (about 15 MB) into resources/. Files that exist are kept.
set -euo pipefail
cd "$(dirname "$0")"; source ./config.sh
if [ -d "$CONDA/envs/$TOOLS_ENV" ]; then export PATH="$CONDA/envs/$TOOLS_ENV/bin:$PATH"; fi
mkdir -p "$REFS"; cd "$REFS"
UCSC=https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database
get() { curl -fsSL --retry 3 "$1"; }
main='^chr([0-9]+|X|Y)$'
if [ ! -s segdup.hg38.bed ]; then
  get $UCSC/genomicSuperDups.txt.gz | gzip -dc | awk -F'\t' -v m="$main" '$2 ~ m {print $2"\t"$3"\t"$4}' |
    sort -k1,1V -k2,2n | bedtools merge > t && mv t segdup.hg38.bed
fi
if [ ! -s centromere.hg38.bed ]; then
  get $UCSC/centromeres.txt.gz | gzip -dc | awk -F'\t' -v m="$main" '$2 ~ m {print $2"\t"$3"\t"$4}' |
    sort -k1,1V -k2,2n | bedtools merge > t && mv t centromere.hg38.bed
fi
if [ ! -s mappability.k100.hg38.bed.gz.tbi ]; then       # Umap k100, Hoffman lab
  get https://bismap.hoffmanlab.org/raw/hg38/k100.umap.bed.gz | gzip -dc | awk -v m="$main" '$1 ~ m {print $1"\t"$2"\t"$3}' |
    sort -k1,1V -k2,2n | bedtools merge | bgzip > t && mv t mappability.k100.hg38.bed.gz && tabix -p bed mappability.k100.hg38.bed.gz
fi
[ -s blacklist.hg38.bed.gz ] || { get https://github.com/Boyle-Lab/Blacklist/raw/master/lists/hg38-blacklist.v2.bed.gz > t; mv t blacklist.hg38.bed.gz; }
[ -s MANE.GRCh38.gtf.gz ] || { get https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.3/MANE.GRCh38.v1.3.refseq_genomic.gtf.gz > t; mv t MANE.GRCh38.gtf.gz; }
ls -l
