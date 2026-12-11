#!/bin/sh
# Run the main simulation only after a successful pilot in DATA_DIR/pilot.
set -eu
if [ "$#" -ne 1 ] || [ -z "$1" ]; then
    printf 'Usage: %s DATA_DIR\n' "$0" >&2
    exit 2
fi
DATA_DIR=$(cd -- "$1" && pwd -P)
IMAGE=${IMAGE:-openfast-alarm-study:4.2.1}
WORKERS=${WORKERS:-12}
case $WORKERS in
    ''|*[!0-9]*) printf 'WORKERS must be a positive integer.\n' >&2; exit 2;;
esac
if ! [ "$WORKERS" -gt 0 ] 2>/dev/null; then
    printf 'WORKERS must be a positive integer.\n' >&2
    exit 2
fi

python3 - "$DATA_DIR/pilot" <<'PY'
import json
from pathlib import Path
import sys

pilot = Path(sys.argv[1])
try:
    report = json.loads((pilot / 'pilot_report.json').read_text())
    progress = json.loads((pilot / 'progress.json').read_text())
except (OSError, ValueError) as exc:
    raise SystemExit(f'Pilot records are unavailable or invalid: {exc}') from None
if not (isinstance(report, dict) and report.get('pass') is True
        and isinstance(progress, dict) and progress.get('state') == 'complete'
        and progress.get('cases_done') == 34 and progress.get('errors') == []):
    raise SystemExit('Pilot must pass and complete all 34 cases without errors.')
PY

exec docker run --rm --user "$(id -u):$(id -g)" --cpus "$WORKERS" --memory 16g \
    --pids-limit 128 --read-only --network none --cap-drop ALL \
    --security-opt no-new-privileges \
    --tmpfs /tmp:rw,noexec,nosuid,nodev,size=128m \
    --log-opt max-size=10m --log-opt max-file=2 \
    --env GFORTRAN_UNBUFFERED_PRECONNECTED=1 \
    --mount "type=bind,src=$DATA_DIR,dst=/run-data" \
    "$IMAGE" main --root /run-data/main --workers "$WORKERS"
