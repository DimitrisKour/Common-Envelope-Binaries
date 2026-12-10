#!/usr/bin/env bash
# Run from a checkout with the project environment active.
set -euo pipefail
masses=(1 3 5 10)
rule=${STOP_RULE:-roche}
sound=${SOUND_SPEED:-mesa}
grid=${PROFILE_GRID:-mesa}
root=${CE_RUN_DIR:-runs/giant-endpoints}/${rule}-${sound}-${grid}
case "${1:-}" in
  orbit)
    task=${SLURM_ARRAY_TASK_ID:-${2:?supply task index 0..3}}
    [[ $task =~ ^[0-3]$ ]] || { echo "Expected task index 0..3" >&2; exit 2; }
    mass=${masses[task]}
    python examples/run_inspiral.py --case "rg${mass}-tides" --solver dp \
      --backend python --profile-grid "$grid" --stop-rule "$rule" --sound-speed "$sound" --require-endpoint \
      --output "$root/rg${mass}.npz"
    ;;
  figures)
    files=()
    for mass in "${masses[@]}"; do files+=("$root/rg${mass}.npz"); done
    python examples/analyze_orbit.py "${files[@]}" --plots sensitivity --snr-table --require-endpoint \
      --distance 7 --dt 2 --taper-cycles 3 --frequency-range 1e-5 0.2 --output "$root"
    ;;
  *) echo "Use orbit [0..3] or figures" >&2; exit 2 ;;
esac
