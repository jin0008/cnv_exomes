#!/usr/bin/env bash
# Creates the conda environments. Existing ones are not touched. usage: bash setup_env.sh [tools r gcnv]
#   tools  samtools, bedtools, Python packages     always needed
#   r      ExomeDepth and cn.mops
#   gcnv   Python side of GATK gCNV. Needs an unpacked GATK release and GATK set in config.local.sh
set -euo pipefail
cd "$(dirname "$0")"; source ./config.sh
[ -f "$CONDA/etc/profile.d/conda.sh" ] || { echo "conda not found, set CONDA in config.local.sh" >&2; exit 1; }
source "$CONDA/etc/profile.d/conda.sh"
what=${*:-tools r gcnv}
for w in $what; do
  case $w in
    tools) [ -d "$CONDA/envs/$TOOLS_ENV" ] ||
      conda create -y -n "$TOOLS_ENV" -c conda-forge -c bioconda python=3.12 pandas numpy scipy pysam openpyxl samtools bedtools
      "$CONDA/envs/$TOOLS_ENV/bin/python" -c 'import pandas, pysam; print("tools ready")' ;;
    r) [ -d "$CONDA/envs/$R_ENV" ] ||
      conda create -y -n "$R_ENV" -c conda-forge -c bioconda bioconductor-cn.mops=1.52.0 r-exomedepth=1.1.18
      # --no-environ: a personal ~/.Renviron could put packages of another R version first
      R_LIBS_USER=/nonexistent "$CONDA/envs/$R_ENV/bin/Rscript" --no-environ -e 'for (p in c("ExomeDepth","cn.mops")) cat(p, as.character(packageVersion(p)), "\n")' ;;
    gcnv) yml=$(dirname "$(readlink -f "$(command -v "$GATK" || echo "$GATK")")")/gatkcondaenv.yml
      [ -f "$yml" ] || { echo "gatkcondaenv.yml not found beside GATK ($GATK). Unpack a GATK release and set GATK in config.local.sh" >&2; exit 1; }
      # the yml installs gatkPythonPackageArchive.zip by relative path
      [ -d "$CONDA/envs/$GCNV_ENV" ] || (cd "$(dirname "$yml")" && conda env create -n "$GCNV_ENV" -f gatkcondaenv.yml)
      "$CONDA/envs/$GCNV_ENV/bin/python" -c 'import gcnvkernel; print("gcnvkernel", gcnvkernel.__version__)' ;;
    *) echo "unknown: $w" >&2; exit 1 ;;
  esac
done
