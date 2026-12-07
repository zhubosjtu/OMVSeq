#!/usr/bin/env bash
set -euo pipefail
if [[ $# -lt 1 ]]; then
  printf 'Usage: bash screen.sh CORE_PACKAGE_DIR --proteome input.faa --out-dir results\n' >&2
  exit 2
fi
OMVSEQ_CORE_PACKAGE="$(cd -- "$1" && pwd)"
shift
OMVSEQ_SCREEN_TOOLS="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "$OMVSEQ_CORE_PACKAGE/cache" "$OMVSEQ_CORE_PACKAGE/tmp"
export TMPDIR="$OMVSEQ_CORE_PACKAGE/tmp" TMP="$OMVSEQ_CORE_PACKAGE/tmp" TEMP="$OMVSEQ_CORE_PACKAGE/tmp"
export XDG_CACHE_HOME="$OMVSEQ_CORE_PACKAGE/cache/xdg" PYTHONPYCACHEPREFIX="$OMVSEQ_CORE_PACKAGE/cache/pycache" MPLCONFIGDIR="$OMVSEQ_CORE_PACKAGE/cache/matplotlib"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
unset PYTHONPATH PYTHONHOME VIRTUAL_ENV
exec "$OMVSEQ_CORE_PACKAGE/.venv/bin/python" -I "$OMVSEQ_SCREEN_TOOLS/omvseq_screen.py" --bundle "$OMVSEQ_CORE_PACKAGE/model" "$@"
