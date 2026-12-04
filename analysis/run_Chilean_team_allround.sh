#!/bin/bash
# ===========================================================================
#  Chilean_team 2 cm tile, ALL-ROUND reflector study (2 Dec 2026), Cherenkov off:
#    paint_all  : white diffuse paint on sides + top + bottom, R 0.955,
#                 in contact, no mirror        (macros/runs/Chilean_team_hex20/Chilean_team_hex20_allpaint.mac)
#    mirror_all : flat mirror on sides + top + bottom, R 0.80, behind 10 um
#                 of air, no Teflon            (macros/runs/Chilean_team_hex20/Chilean_team_hex20_allmirror.mac)
#    mirror_all_R0955 : as mirror_all but R 0.955 (macros/runs/Chilean_team_hex20/Chilean_team_hex20_allmirror_R0955.mac)
#  Then TOFHIR: createWaveformsFromNtuple.py (SiPM_25um_OV4, DLED 0.58 ns)
#  and DeltaT_timing_resolution.py --thrDAC 5 --walkFunc twfit.
#    geant4make; thisroot; ML_env
#    bash analysis/run_Chilean_team_allround.sh [output folder]
#  Layout: <out>/<case>/{simulation,timing}. Existing case folders are skipped.
# ===========================================================================
PROJ=$(cd "$(dirname "$0")/.." && pwd)
OUT=$(readlink -m "${1:-$PROJ/results_Chilean_team_hex20_allround}")
BIN=${SIPMSCINT:-$PROJ/build/SipmScint}
TOFHIR=${TOFHIR_DIR:-$HOME/TOFHIR_code}
TEMPLATE=$TOFHIR/cfg/createWaveformsFromNtuple.cfg
DLED=0.58; NEV=10000; FAILED=0
command -v hadd >/dev/null || { echo "hadd not found - run thisroot first"; exit 1; }
python3 -c "import numpy, uproot" 2>/dev/null || { echo "python needs numpy+uproot - run ML_env first"; exit 1; }

run_case() {
  local name=$1 macro=$2 d=$OUT/$1
  if [ -e "$d" ]; then echo "$name: folder exists, skipped"; return; fi
  mkdir -p "$d/simulation/threads" "$d/timing"
  cp -r "$PROJ/macros" "$d/simulation/"
  cp "$PROJ/macros/$macro" "$d/simulation/run.mac"
  if ! ( cd "$d/simulation" && "$BIN" run.mac > log.txt 2>&1 \
         && ! grep -qE 'COMMAND NOT FOUND|Batch is interrupted|illegal' log.txt \
         && hadd -v 0 "$name.root" sipm_bar_t*.root && mv sipm_bar_t*.root threads/ ); then
    echo "$name: SIMULATION FAILED, see $d/simulation/log.txt"; FAILED=$((FAILED+1)); return
  fi
  local label="Chilean_team_hex20_cherenkov_off_${name}_DLED${DLED}ns"
  python3 "$PROJ/analysis/make_tofhir_cfg.py" "$TEMPLATE" "$d/timing/tofhir.cfg" \
      "$label" "$d/simulation/$name.root" 0 "$NEV" "$d/timing" "$DLED" || { FAILED=$((FAILED+1)); return; }
  if ! ( cd "$TOFHIR" && python3 createWaveformsFromNtuple.py "$d/timing/tofhir.cfg" -j 0 \
           && python3 DeltaT_timing_resolution.py "$d/timing/waveforms_${label}.root" --thrDAC 5 --walkFunc twfit \
                -o "$d/timing" ) > "$d/timing/timing.log" 2>&1; then
    echo "$name: TIMING FAILED, see $d/timing/timing.log"; FAILED=$((FAILED+1)); return
  fi
  echo "$name: done ($(date +%T))"
}
run_case paint_all  runs/Chilean_team_hex20/Chilean_team_hex20_allpaint.mac
run_case mirror_all runs/Chilean_team_hex20/Chilean_team_hex20_allmirror.mac
run_case mirror_all_R0955 runs/Chilean_team_hex20/Chilean_team_hex20_allmirror_R0955.mac
[ "$FAILED" -eq 0 ] && echo "all cases ok" || { echo "$FAILED case(s) failed"; exit 1; }
