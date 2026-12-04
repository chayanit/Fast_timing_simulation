#!/bin/bash
# Chilean_team hex20 study: paint, sheet and Teflon edges, plus variations.
#   geant4make; thisroot
#   bash analysis/run_Chilean_team_hex20.sh [path/to/SipmScint] [output folder]
# Each case runs in its own folder, so stale per-thread files can never be
# merged into it. A case whose folder already exists is skipped.
PROJ=$(cd "$(dirname "$0")/.." && pwd)
BIN=${1:-${SIPMSCINT:-$PROJ/build/SipmScint}}
OUT=${2:-$PROJ/results_Chilean_team_hex20}
command -v hadd >/dev/null || { echo "hadd not found - run thisroot first"; exit 1; }
[ -x "$BIN" ] || { echo "no simulation program at $BIN"; exit 1; }
# each case runs inside its own folder, so both paths must be absolute
BIN=$(readlink -f "$BIN")
OUT=$(readlink -m "$OUT")
FAILED=0

# run <name> <paint|sheet|teflon> <events> [extra PreInit macro lines...]
run() {
  local name=$1 finish=$2 n=$3; shift 3
  local d=$OUT/$name
  if [ -e "$d" ]; then echo "$name: folder exists, skipped"; return; fi
  mkdir -p "$d/threads"
  cp -r "$PROJ/macros" "$d/"
  local base=$d/macros/runs/Chilean_team_hex20/Chilean_team_hex20_$finish.mac
  {
    sed '/^\/run\/initialize/,$d' "$base"
    printf '%s\n' "$@"
    sed -n '/^\/run\/initialize/,$p' "$base" | sed "s|^/run/beamOn .*|/run/beamOn $n|"
  } > "$d/run.mac"
  if ( cd "$d" && "$BIN" run.mac > log.txt 2>&1 \
       && ! grep -qE 'COMMAND NOT FOUND|Batch is interrupted|illegal' log.txt \
       && hadd -v 0 "$name.root" sipm_bar_t*.root && mv sipm_bar_t*.root threads/ ); then
    echo "$name: done ($(date +%T))"
  else
    echo "$name: FAILED, see $d/log.txt"
    FAILED=$((FAILED + 1))
  fi
}

# ---- main result (EJ-204, 10 GeV mu-, R = 0.955 on all edge finishes)
run paint paint 10000
run sheet sheet 10000
run teflon teflon 10000
# Teflon keeps its own 10 deg PTFE facets above; this shows the effect of 0
run teflon_ptfe0 teflon 2000 "/sipm/optics/teflonRoughness 0 deg"

# ---- every photon reaching the SiPM active area (detection probability 1)
for f in paint sheet teflon; do run ${f}_allphotons $f 2000 "/sipm/optics/pdeScale 100"; done

# ---- variations
for f in paint sheet teflon; do
  run ${f}_R090    $f 2000 "/sipm/det/sideReflectivity 0.90"
  run ${f}_R098    $f 2000 "/sipm/det/sideReflectivity 0.98"
  run ${f}_airgap  $f 2000 "/sipm/det/faceGap 50 um"
  run ${f}_rough   $f 2000 "/sipm/optics/faceRoughness 1.2 deg"
  run ${f}_rough345 $f 2000 "/sipm/optics/faceRoughness 3.45 deg"
done

[ "$FAILED" -eq 0 ] || { echo "$FAILED case(s) failed"; exit 1; }
echo "all cases ok"
