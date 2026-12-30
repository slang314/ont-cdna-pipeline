#!/usr/bin/env bash
# Creates the conda environments and installs dorado into tools/ (Linux x86_64).
set -uo pipefail
cd "$(dirname "$0")"
CONDA="${CONDA_EXE:-$HOME/miniforge3/bin/conda}"
fail=0
for y in envs/*.yaml; do
  n=$(basename "$y" .yaml)
  if [ -d "$($CONDA info --base)/envs/$n" ]; then echo "[ok] $n exists"; continue; fi
  echo "[create] $n"
  "$CONDA" env create -y -q -f "$y" || { echo "[FAIL] $n"; fail=1; }
done
# dorado goes into tools/ (the pipeline's own copy; any system dorado is left alone and not used)
V=2.2.0; D=dorado-$V-linux-x64
mkdir -p tools
if [ ! -d tools/$D ]; then
  echo "[download] $D"
  curl -fsSL -o tools/dorado.tar.gz https://cdn.oxfordnanoportal.com/software/analysis/$D.tar.gz \
    && tar -xzf tools/dorado.tar.gz -C tools && rm tools/dorado.tar.gz || { echo "[FAIL] dorado download"; fail=1; }
fi
[ -d tools/$D ] && ln -sfn $D/bin/dorado tools/dorado && echo "[ok] $(tools/dorado --version 2>&1 | tail -1)"
echo "setup finished, fail=$fail"; exit $fail
