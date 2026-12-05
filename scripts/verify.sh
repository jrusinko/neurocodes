#!/usr/bin/env bash
# Verification tiers. Run the cheapest one that covers the change; say which ones were not run.
#
#   scripts/verify.sh fast              # lint + research-record checks + bibliography (seconds)
#   scripts/verify.sh targeted PATTERN  # pytest -k PATTERN (e.g. dropout, calibrated)
#   scripts/verify.sh theory [NAME]     # theory check scripts (all, or one: e.g. checks_dropout)
#   scripts/verify.sh full              # what CI runs: ruff + whole pytest suite (minutes)
#   scripts/verify.sh records           # claim register, links, ownership notes (no tests)
#
# Output is kept short: on failure the last 40 lines of the failing step are shown,
# the full log stays in results/verify/ (git-ignored).
set -uo pipefail
cd "$(dirname "$0")/.."
mkdir -p results/verify
tier="${1:-fast}"
log="results/verify/${tier}-$(date -u +%Y%m%dT%H%M%SZ).log"

step() {  # step NAME CMD...
  local name="$1"; shift
  if "$@" >>"$log" 2>&1; then echo "ok    $name"; else echo "FAIL  $name (log: $log)"; tail -n 40 "$log"; exit 1; fi
}

case "$tier" in
  fast)
    step "ruff" ruff check src tests examples scripts
    step "claims register" python scripts/claims.py check --strict
    step "links" python scripts/links.py --strict
    if [ -f docs/manuscript/references_check.py ]; then
      step "references" python docs/manuscript/references_check.py
    fi
    ;;
  records)
    python scripts/claims.py summary
    python scripts/claims.py check
    python scripts/links.py | tail -n 5
    ;;
  targeted)
    step "pytest -k ${2:?pattern}" python -m pytest -q -k "$2"
    ;;
  theory)
    if [ -n "${2:-}" ]; then
      step "docs/theory/$2.py" python "docs/theory/${2%.py}.py"
    else
      for f in docs/theory/*check*.py; do step "$f" python "$f"; done
    fi
    ;;
  full)
    step "ruff" ruff check src tests examples scripts
    step "pytest (full)" python -m pytest -q
    ;;
  *) echo "unknown tier: $tier"; exit 2 ;;
esac
echo "log: $log"
