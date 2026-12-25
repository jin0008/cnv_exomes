#!/usr/bin/env bash
# GATK gCNV in cohort mode for one kit, batch by batch, scattered over intervals.
# usage: gcnv.sh KIT       (called by run_cnv.sh; finished steps are skipped)
set -euo pipefail
cd "$(dirname "$0")"; source ./config.sh
kit=$1; K=$WORK/$kit; O=$K/gcnv; mkdir -p "$O/counts" "$O/tmp"
source "$CONDA/etc/profile.d/conda.sh"; set +u; conda activate "$GCNV_ENV"; set -u
python -c 'import gcnvkernel' || { echo "run setup_env.sh first"; exit 1; }
gatk() { "$GATK" --java-options "-Xmx${JMEM:-8g}" "$@" --verbosity ERROR --tmp-dir "$O/tmp"; }
export -f gatk; export GATK O REF K DICT
export OMP_NUM_THREADS=$GCNV_THREADS MKL_NUM_THREADS=$GCNV_THREADS

T=$O/targets
if [ ! -s "$T.annotated.tsv" ]; then
  # tracks that were not given are left out
  gatk PreprocessIntervals -R "$REF" -L "$K/bins.bed" ${CENTROMERE:+-XL "$CENTROMERE"} \
    --bin-length 0 --padding 250 --interval-merging-rule OVERLAPPING_ONLY -O "$T.interval_list"
  gatk AnnotateIntervals -R "$REF" -L "$T.interval_list" --interval-merging-rule OVERLAPPING_ONLY \
    ${MAPPABILITY:+--mappability-track "$MAPPABILITY"} ${SEGDUP:+--segmental-duplication-track "$SEGDUP"} -O "$T.tmp.tsv"
  mv "$T.tmp.tsv" "$T.annotated.tsv"
fi

count_one() {   # sample bam
  [ -s "$O/counts/$1.hdf5" ] && return 0
  JMEM=4g gatk CollectReadCounts -R "$REF" -L "$O/targets.interval_list" --interval-merging-rule OVERLAPPING_ONLY \
    -I "$2" -O "$O/counts/$1.tmp.hdf5" && mv "$O/counts/$1.tmp.hdf5" "$O/counts/$1.hdf5"
}
export -f count_one
awk -F'\t' -v k="$kit" 'NR>1 && $2==k && $5!="no" {print $1"\t"$7}' "$WORK/samples.tsv" |
  xargs -P "$COUNT_JOBS" -L1 bash -c 'set -e; count_one "$0" "$1"'

shard_one() {   # batchdir shard
  local d=$1/shards/$2
  [ -e "$d/done" ] && return 0
  rm -rf "$d"; mkdir -p "$d/theano"
  PYTENSOR_FLAGS="base_compiledir=$d/theano" gatk GermlineCNVCaller --run-mode COHORT \
    -L "$1/scatter/$2/scattered.interval_list" --interval-merging-rule OVERLAPPING_ONLY \
    --arguments_file "$1/inputs.args" --contig-ploidy-calls "$1/ploidy-calls" \
    --annotated-intervals "$O/targets.annotated.tsv" --output "$d" --output-prefix c > "$d/log" 2>&1 ||
    { echo "gCNV shard failed, see $d/log" >&2; return 1; }
  rm -rf "$d/theano"; touch "$d/done"
}
post_one() {    # batchdir index
  local n; n=$(cat "$1/ploidy-calls/SAMPLE_$2/sample_name.txt")   # GATK's own index to name mapping
  [ -e "$1/segments/$n.done" ] && return 0
  local sh=(); for d in "$1"/shards/*/; do sh+=(--model-shard-path "${d}c-model" --calls-shard-path "${d}c-calls"); done
  JMEM=6g gatk PostprocessGermlineCNVCalls "${sh[@]}" --contig-ploidy-calls "$1/ploidy-calls" --sample-index "$2" \
    --allosomal-contig chrX --allosomal-contig chrY --sequence-dictionary "$DICT" \
    --output-genotyped-intervals "$1/segments/$n.intervals.vcf.gz" \
    --output-genotyped-segments "$1/segments/$n.segments.vcf.gz" \
    --output-denoised-copy-ratios "$1/segments/$n.ratios.tsv" > "$1/segments/$n.log" 2>&1 ||
    { echo "postprocess failed, see $1/segments/$n.log" >&2; return 1; }
  touch "$1/segments/$n.done"
}
export -f shard_one post_one

for b in $(awk 'NR>1{print $2}' "$K/batches.tsv" | sort -nu); do
  B=$O/batch$b; mkdir -p "$B/segments" "$B/shards"
  awk -v b="$b" -v o="$O" 'NR>1 && $2==b {print "-I "o"/counts/"$1".hdf5"}' "$K/batches.tsv" > "$B/inputs.args"
  # thresholds are percentages of samples, kept at 90 so that chrY survives in mostly female batches
  [ -s "$B/filtered.interval_list" ] || gatk FilterIntervals -L "$T.interval_list" --annotated-intervals "$T.annotated.tsv" \
    --arguments_file "$B/inputs.args" --interval-merging-rule OVERLAPPING_ONLY \
    --low-count-filter-count-threshold 10 --low-count-filter-percentage-of-samples 90 -O "$B/filtered.interval_list"
  if [ ! -e "$B/ploidy.done" ]; then
    rm -rf "$B"/ploidy-*
    PYTENSOR_FLAGS="base_compiledir=$B/theano" gatk DetermineGermlineContigPloidy -L "$B/filtered.interval_list" \
      --interval-merging-rule OVERLAPPING_ONLY --arguments_file "$B/inputs.args" \
      --contig-ploidy-priors "$PLOIDY_PRIORS" --output "$B" --output-prefix ploidy
    touch "$B/ploidy.done"
  fi
  if [ ! -e "$B/scatter.done" ]; then
    rm -rf "$B/scatter"; mkdir -p "$B/scatter"
    "$GATK" IntervalListTools --INPUT "$B/filtered.interval_list" --SUBDIVISION_MODE INTERVAL_COUNT \
      --SCATTER_CONTENT "$SHARD_INTERVALS" --OUTPUT "$B/scatter" --VERBOSITY ERROR
    touch "$B/scatter.done"
  fi
  ls "$B/scatter" | xargs -P "$GCNV_JOBS" -I{} bash -c 'set -e; shard_one "$0" {}' "$B"
  ls -d "$B"/ploidy-calls/SAMPLE_* | sed 's/.*SAMPLE_//' | sort -n |
    OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 xargs -P $((GCNV_JOBS * 2)) -I{} bash -c 'set -e; post_one "$0" {}' "$B"
done
