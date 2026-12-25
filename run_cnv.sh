#!/usr/bin/env bash
# CNV calling from exomes (hg38), one capture kit at a time, with ExomeDepth, GATK gCNV and cn.mops.
#
#   bash run_cnv.sh --input samples.tsv --kits kits.tsv --out results_dir --callers exomedepth,gcnv
#   bash run_cnv.sh --input bam_folder  --bed my_kit.bed --out results_dir
#
#   --input FILE|DIR   table of samples (only the column "bam" is needed) or a folder with BAM/CRAM files
#   --kits FILE        table with the columns kit and bed, one line per capture kit
#   --bed FILE         instead of --kits, if all samples were made with the same kit
#   --out DIR          output folder. Run again with the same folder to continue a stopped run
#   --callers LIST     any of exomedepth,gcnv,cnmops or "all". Without it, the pipeline asks
#   --check            stop after checking the input, kits, sexes and batches. No calling
#   --steps LIST       only some of: sheet bins count exomedepth cnmops gcnv combine
#   --allow-incomplete combine although a caller has not finished
#
# Paths of the reference files and programs: config.local.sh, see config.example.sh and README.md.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
die() { echo "$*" >&2; exit 1; }
usage() { sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'; }
abs() { [ -e "$1" ] || die "not found: $1"; echo "$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"; }

INPUT='' KITS_TSV='' BED='' OUT='' PICK='' CHECK='' STEPS="sheet bins count exomedepth cnmops gcnv combine" INCOMPLETE=''
while [ $# -gt 0 ]; do
  case $1 in
    --input|--kits|--bed|--out|--callers|--steps) [ $# -ge 2 ] || die "$1 needs a value" ;;&
    --input) INPUT=$(abs "$2"); shift 2 ;;
    --kits) KITS_TSV=$(abs "$2"); shift 2 ;;
    --bed) BED=$(abs "$2"); shift 2 ;;
    --out) mkdir -p "$2"; OUT=$(abs "$2"); shift 2 ;;
    --callers) PICK=$2; shift 2 ;;
    --steps) STEPS=${2//,/ }; shift 2 ;;
    --check) CHECK=1; shift ;;
    --allow-incomplete) INCOMPLETE=--allow-incomplete; shift ;;
    -h|--help) usage; exit 0 ;;
    *) die "unknown option: $1 (see --help)" ;;
  esac
done
[ -n "$OUT" ] || { usage; exit 1; }
cd "$HERE"; source ./config.sh
export WORK=$OUT
has() { [[ " $STEPS " == *" $1 "* ]]; }
say() { echo "[$(date '+%F %T')] $*"; }

# ---- which callers -------------------------------------------------------
if [ -z "$PICK" ] && [ -z "$CHECK" ]; then
  [ -t 0 ] || die "choose the callers with --callers, for example --callers exomedepth,gcnv"
  echo "Which callers should run?"
  echo "  1) ExomeDepth   from 5 samples per kit, fast"
  echo "  2) GATK gCNV    from $MIN_GCNV_N samples per kit, better from 30 on, slow"
  echo "  3) cn.mops      from $MIN_CNMOPS_N samples per kit, finds few one-copy changes"
  read -r -p "Numbers separated by spaces, or Enter for all: " PICK
  PICK=${PICK:-all}
fi
CALLERS=''
for x in $(echo "${PICK:-all}" | tr 'A-Z,;' 'a-z  '); do
  case $x in
    all) CALLERS="exomedepth gcnv cnmops" ;;
    1|exomedepth) CALLERS+=" exomedepth" ;;
    2|gcnv|gatk) CALLERS+=" gcnv" ;;
    3|cnmops|cn.mops) CALLERS+=" cnmops" ;;
    *) die "unknown caller: $x. Use exomedepth, gcnv, cnmops or all" ;;
  esac
done
CALLERS=$(tr ' ' '\n' <<< "$CALLERS" | grep . | sort -u | xargs)
use() { [[ " $CALLERS " == *" $1 "* ]] && has "$1"; }

# ---- programs and files --------------------------------------------------
if [ -d "$CONDA/envs/$TOOLS_ENV" ]; then export PATH="$CONDA/envs/$TOOLS_ENV/bin:$PATH"; PY=$CONDA/envs/$TOOLS_ENV/bin/python3
else PY=$CONDA/bin/python3; [ -x "$PY" ] || PY=python3; fi
RS=$CONDA/envs/$R_ENV/bin/Rscript
export R_LIBS_USER=/nonexistent; unset R_LIBS || true      # a personal R library would shadow the environment
for p in samtools bedtools; do command -v $p > /dev/null || die "$p not found, run setup_env.sh"; done
"$PY" -c 'import numpy, pandas, scipy, pysam, openpyxl' || die "Python packages are missing, run setup_env.sh"
[ -s "$REF" ] && [ -s "$REF.fai" ] || die "set REF in config.local.sh to an indexed hg38 FASTA (now: '${REF}')"
if use exomedepth || use cnmops; then [ -x "$RS" ] || die "R environment $R_ENV not found, run setup_env.sh"; fi
if use gcnv && [ -z "$CHECK" ]; then
  command -v "$GATK" > /dev/null || die "set GATK in config.local.sh to the gatk launcher"
  [ -s "$DICT" ] || die "sequence dictionary not found: $DICT"
  [ -d "$CONDA/envs/$GCNV_ENV" ] || die "environment $GCNV_ENV not found, run setup_env.sh"
fi
for v in MAPPABILITY SEGDUP CENTROMERE BLACKLIST MANE DGV GENE_PANEL_BED; do
  if [ -n "${!v}" ] && [ ! -s "${!v}" ]; then echo "WARNING: $v not found (${!v}), its filter or annotation is skipped"; declare "$v="; fi
  export "${v?}"
done
export REF DICT GATK

# ---- samples and kits ----------------------------------------------------
if has sheet; then
  [ -n "$INPUT" ] || die "--input is needed"
  if [ -n "$BED" ]; then
    KITS_TSV=$WORK/kits.tsv; printf 'kit\tbed\nexome\t%s\n' "$BED" > "$KITS_TSV"
  elif [ -n "$KITS_TSV" ]; then
    # relative BED paths are relative to the kit table
    awk -F'\t' -v OFS='\t' -v d="$(dirname "$KITS_TSV")" '
      {sub(/\r$/, "")} NF && NR==1 {for (i=1; i<=NF; i++) c[$i]=i; if (!c["kit"] || !c["bed"]) exit 1; print "kit", "bed"; next}
      NF {b=$c["bed"]; if (b !~ /^\//) b=d"/"b; print $c["kit"], b}' "$KITS_TSV" > "$WORK/kits.tmp" ||
      die "$KITS_TSV needs the tab-separated columns kit and bed"
    mv "$WORK/kits.tmp" "$WORK/kits.tsv"; KITS_TSV=$WORK/kits.tsv
  else die "--kits or --bed is needed"; fi
  while IFS=$'\t' read -r k b; do
    [[ $k =~ ^[A-Za-z0-9._-]+$ ]] || die "kit name '$k': use only letters, digits, . _ -"
    [ -s "$b" ] || die "BED file not found: $b"
    grep -qE $'^chr1[[:space:]]' "$b" || die "$b has no chr1 lines. An hg38 BED with chr names is needed"
  done < <(tail -n +2 "$KITS_TSV")
  "$PY" prepare_samples.py --input "$INPUT" --kits "$KITS_TSV" --ref "$REF" --work "$WORK" --min-kit-n "$MIN_KIT_N" --jobs "$COUNT_JOBS"
fi
[ -s "$WORK/samples.tsv" ] || die "no samples.tsv in $WORK, run the step 'sheet' first"
KITS=${KITS:-$(awk -F'\t' 'NR>1 && $5!="no"{print $2}' "$WORK/samples.tsv" | sort -u)}
size() { awk -F'\t' -v k="$1" 'NR>1 && $2==k && $5!="no"' "$WORK/samples.tsv" | wc -l; }

# ---- bins, counts, sex, batches ------------------------------------------
for kit in $KITS; do
  K=$WORK/$kit; mkdir -p "$K/counts" "$K/exomedepth" "$K/cnmops"
  if has bins && [ ! -s "$K/bins.bed" ]; then
    # one bin set for ExomeDepth and cn.mops, without the pseudoautosomal regions
    bed=$(awk -F'\t' -v k="$kit" 'NR>1 && $1==k{print $2}' "$WORK/kits.tsv")
    printf 'chrX\t10000\t2781479\nchrX\t155701382\t156030895\nchrY\t10000\t2781479\nchrY\t56887902\t57217415\n' > "$K/par.bed"
    grep -E '^chr([0-9]+|X|Y)[[:space:]]' "$bed" | tr -d '\r' | cut -f1-3 | sort -k1,1V -k2,2n | bedtools merge -d "$BIN_MERGE" |
      bedtools intersect -v -a - -b "$K/par.bed" > "$K/bins.tmp"
    mv "$K/bins.tmp" "$K/bins.bed"; say "$kit: $(wc -l < "$K/bins.bed") bins"
  fi
  if has count; then
    say "$kit: counting fragments"
    awk -F'\t' -v k="$kit" 'NR>1 && $2==k && $5!="no" {print $1"\t"$7}' "$WORK/samples.tsv" |
      xargs -P "$COUNT_JOBS" -L1 bash -c './count_fragments.sh "$3" "$0" "$1/$2.txt"' "$K/bins.bed" "$K/counts"
    [ -s "$K/sex.tsv" ] || "$PY" infer_sex.py --samples "$WORK/samples.tsv" --kit "$kit" --bins "$K/bins.bed" --counts "$K/counts" --out "$K/sex.tsv"
    [ -s "$K/batches.tsv" ] || "$PY" make_batches.py --samples "$WORK/samples.tsv" --kit "$kit" --bins "$K/bins.bed" --counts "$K/counts" \
      --size "$BATCH_SIZE" --out "$K/batches.tsv"
  fi
done

declare -A RUN
echo; echo "Plan"
for kit in $KITS; do
  n=$(size "$kit"); RUN[$kit]=''; skip=''
  for c in $CALLERS; do
    min=$MIN_KIT_N; [ "$c" = gcnv ] && min=$MIN_GCNV_N; [ "$c" = cnmops ] && min=$MIN_CNMOPS_N
    if [ "$n" -ge "$min" ]; then RUN[$kit]+=" $c"; else skip+=" $c(needs $min)"; fi
  done
  awk -F'\t' -v k="$kit" 'NR>1 && $2==k && $5!="no" {n[$3]++} END {printf "  %s: %d samples (%d female, %d male, %d autosomes only)", k, n["F"]+n["M"]+n["NA"], n["F"], n["M"], n["NA"]}' "$WORK/samples.tsv"
  [ -s "$WORK/$kit/batches.tsv" ] && printf ', %s batch(es)' "$(tail -n +2 "$WORK/$kit/batches.tsv" | cut -f2 | sort -u | wc -l)"
  echo; echo "    runs:${RUN[$kit]:- nothing}${skip:+   skipped:$skip}"
  for x in F M; do
    m=$(awk -F'\t' -v k="$kit" -v x=$x 'NR>1 && $2==k && $5!="no" && $3==x' "$WORK/samples.tsv" | wc -l)
    if [ "$m" -gt 0 ] && [ "$m" -lt 5 ]; then echo "    only $m of sex $x: ExomeDepth makes no chrX/chrY calls for them, it needs 5"; fi
  done
  if [[ ${RUN[$kit]} == *gcnv* ]] && [ "$n" -lt 30 ]; then echo "    gCNV with fewer than 30 samples misses more and is less certain"; fi
done; echo
if [ -n "$CHECK" ]; then say "check finished, nothing was called"; exit 0; fi

# ---- callers -------------------------------------------------------------
for kit in $KITS; do
  K=$WORK/$kit; r=" ${RUN[$kit]} "
  if use exomedepth && [[ $r == *" exomedepth "* ]]; then
    say "$kit: ExomeDepth"
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
      "$RS" --no-environ exomedepth.R "$WORK/samples.tsv" "$kit" "$K/bins.bed" "$K/counts" "$K/exomedepth" "$CPU_JOBS"
  fi
  if use cnmops && [[ $r == *" cnmops "* ]]; then
    say "$kit: cn.mops"
    "$RS" --no-environ cnmops.R "$WORK/samples.tsv" "$kit" "$K/bins.bed" "$K/counts" "$K/batches.tsv" "$K/cnmops"
  fi
  if use gcnv && [[ $r == *" gcnv "* ]]; then 
    say "$kit: GATK gCNV, this can take hours. Log: $K/gcnv.log"
    bash gcnv.sh "$kit" > "$K/gcnv.log" 2>&1 || { tail -n 15 "$K/gcnv.log" >&2; die "gCNV failed, see $K/gcnv.log"; }
  fi
done

if has combine; then
  say "combining: $CALLERS"
  opt=(); for v in segdup:SEGDUP mappability:MAPPABILITY blacklist:BLACKLIST centromere:CENTROMERE dgv:DGV mane:MANE panel:GENE_PANEL_BED; do
    n=${v#*:}; [ -z "${!n}" ] || opt+=("--${v%:*}" "${!n}"); done
  "$PY" combine_calls.py --work "$WORK" --callers $CALLERS --min-gcnv-n "$MIN_GCNV_N" --min-cnmops-n "$MIN_CNMOPS_N" "${opt[@]}" $INCOMPLETE
  opt=(); for v in mane:MANE gnomad:GNOMAD_SV annotsv:ANNOTSV; do n=${v#*:}; [ -z "${!n}" ] || opt+=("--${v%:*}" "${!n}"); done
  "$PY" annotate_calls.py --work "$WORK" "${opt[@]}"
  "$PY" export_xlsx.py "$WORK"
fi
say "finished"
