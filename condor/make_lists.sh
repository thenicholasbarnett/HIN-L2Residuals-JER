#!/bin/bash
# Write a make_condor.sh filelist: every HiForest .root file under one or
# more CRAB output directories (skipping failed/ and log/), sorted, one
# absolute path per line, into data/txt/<name>.txt. Run on lxplus (EOS is
# mounted there).
#
# Usage:
#   bash condor/make_lists.sh <name> <dir> [<dir> ...]
#
# The list name must match a key in [condor.filelist_modes] of the config
# it is submitted with, or make_condor.sh skips it.

set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <name> <dir> [<dir> ...]" >&2
  exit 1
fi

name=$1
shift
repo=$(cd "$(dirname "$0")/.." && pwd)
out="${repo}/data/txt/${name}.txt"

for dir in "$@"; do
  if [[ ! -d ${dir} ]]; then
    echo "ERROR: not a directory: ${dir}" >&2
    exit 1
  fi
done

find "$@" -name '*.root' -not -path '*/failed/*' -not -path '*/log/*' |
  sort -V >"${out}"

n=$(wc -l <"${out}")
if [[ ${n} -eq 0 ]]; then
  echo "ERROR: no .root files found, ${out} is empty" >&2
  exit 1
fi
echo "${out}: ${n} files"
