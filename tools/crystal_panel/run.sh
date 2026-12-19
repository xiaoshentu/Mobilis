#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
engine=${1:-}
id=${2:-}
[[ "$engine" = gaussian || "$engine" = adf ]] && [[ "$id" =~ ^[1-9][0-9]*$ ]] || { echo 'bash run.sh gaussian|adf ID' >&2; exit 2; }
job=$(sed -n "${id}p" jobs.txt)
[[ -n "$job" && -d "$job/$engine" ]] || exit 2
cd "$job/$engine"
group=${job##*/}
if [[ "$engine" = gaussian ]]; then
    command -v g16 >/dev/null
    command -v formchk >/dev/null
else
    test -x "${AMSBIN:?Set AMSBIN}/ams"
    test -x "$AMSBIN/dmpkf"
fi
if [[ -e DONE || -e run.log ]] || ! mkdir .running; then
    echo "Existing run in $PWD. Use a fresh copy." >&2
    exit 3
fi
trap 'rmdir .running' EXIT
if [[ "$engine" = gaussian ]]; then
    bash -e run_ti.sh >run.log 2>&1
    for tag in A B AB; do
        grep -q 'Normal termination of Gaussian' "${group}_$tag.log"
        test -s "${group}_$tag.fchk"
    done
else
    bash -e "run_${group}_adf.sh" >run.log 2>&1
    test -s "${group}_full.results/adf.rkf"
fi
touch DONE
echo "$id $engine done"
