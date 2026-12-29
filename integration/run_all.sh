#!/bin/bash
# Run all Vegas integrations of the README table one after the other: both subtractions of all
# drivers with 10^7 points (Tables 1, 2) and of the RS drivers with 10^6 points (Figs. 3, 6).
# Finished runs are skipped and interrupted ones continued, so the script can be restarted.
#
# Usage: integration/run_all.sh [number of kernels]
#   default: one kernel per CPU thread, limited by the Mathematica license
set -o pipefail
trap 'echo "interrupted"; exit 130' INT TERM
cd "$( dirname "${BASH_SOURCE[0]}" )/.." || exit 1

KERNELS="${1:-$(getconf _NPROCESSORS_ONLN)}"
[[ "${KERNELS}" =~ ^[1-9][0-9]*$ ]] || { echo "invalid number of kernels: ${KERNELS}" >&2; exit 1; }
OUT=integration/output
FAILED=()

# A Vegas executable that crashes at startup would make Mathematica wait forever.
VEGAS="${WWPMC_CUBA_VEGAS:-${HOME}/local/Cuba-4.2.2/bin/Vegas}"
[ -x "${VEGAS}" ] || { echo "Vegas not found at ${VEGAS} (set WWPMC_CUBA_VEGAS)" >&2; exit 1; }
timeout -s KILL 5 "${VEGAS}" < /dev/null > /dev/null 2>&1
case $? in 132|134|136|139) echo "${VEGAS} crashes at startup" >&2; exit 1 ;; esac

finished() {  # <part> <label>: valid results (for RS including the events of the cloud plots)
  grep -q '^{{' "${OUT}/$1/$2_integration.m" 2>/dev/null &&
    { [[ "$1" != *_RS ]] || grep -q '^{{' "${OUT}/$1/$2_eventgen.m" 2>/dev/null; }
}

run() {  # <part> <subtraction> <10^6 points>
  local label="$2_$3M"
  if finished "$1" "${label}"; then echo "=== $1 ${label}: already finished"; return; fi
  echo "=== $1 ${label}: started $(date '+%F %T')"
  mkdir -p "${OUT}/$1"
  local code="LaunchKernels[Min[${KERNELS}, \$MaxLicenseSubprocesses]];"
  code+=" subtraction = \"$2\"; nVegasIntegration = $3*10^6; Get[\"integration/integrate_$1.m\"];"
  wolframscript -code "${code}" < /dev/null 2>&1 | tee -a "${OUT}/$1/${label}.log"
  if finished "$1" "${label}"; then
    echo "=== $1 ${label}: finished $(date '+%F %T')"
  else
    echo "=== $1 ${label}: FAILED, see ${OUT}/$1/${label}.log"; FAILED+=("$1 ${label}")
  fi
}

for PART in nunuWW_RS PeWnu_RS; do
  for SUBTRACTION in wBoson fermion; do run "${PART}" "${SUBTRACTION}" 1; done
done
for PART in nunuWW_I PeWnu_I PeWnu_KP nunuWW_RS PeWnu_RS; do
  for SUBTRACTION in wBoson fermion; do run "${PART}" "${SUBTRACTION}" 10; done
done

echo; python3 integration/combine-RSI.py
if [ ${#FAILED[@]} -gt 0 ]; then echo; echo "failed runs:"; printf '  %s\n' "${FAILED[@]}"; exit 1; fi
