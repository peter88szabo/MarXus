#!/usr/bin/env bash
# Rebuild the comparison in an isolated calculation directory. Run from
# the designated MarXus working directory with a fresh G. Archive files
# are read only. The GUI only offers the November five-well Case 2.
set -euo pipefail
: "${G:?Set G to an empty, absolute calculation directory}"
: "${GAMMA:?Path to Gamma_channel_2025}"
: "${MESS:?Path to the compiled Argon MESS executable}"
: "${SOLVER:?Path to the MarXus release executable}"
PY="${PY:-python3}"
here="$(cd "$(dirname "$0")" && pwd)"
export SRC="$(cd "$here/../.." && pwd)"
export M1="$GAMMA/Case-1_from_ZZ-allyl+O2" M2="$GAMMA/Case-2_from_ZZ-allyl+O2"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export RAYON_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
[[ "$G" == /* && -x "$SOLVER" && -x "$MESS" ]]
mkdir -p "$G"
mkdir "$G/final" "$G/mess20" "$G/pulse"
"$PY" "$here/originals.py"
"$PY" "$here/adapt.py"
"$PY" "$here/extend.py"
ex="$SRC/examples/workbench"
for file in "$ex"/zz_case*.inp; do
  name="$(basename "$file")"
  case "$name" in
    zz_case1*) cmp "$G/model/$name" "$file" ;;
    zz_case2*) cmp "$G/extended/$name" "$file" ;;
  esac
done
# This also checks the regression fixtures for all other example families.
"$PY" "$ex/verify.py" --solver "$SOLVER"

# Single-bath control and September controls are strictly for the audit.
for deck in "$G/model"/zz_{case2*,ring*}.inp; do
  stem="$G/final/$(basename "$deck" .inp)"
  "$SOLVER" --input "$deck" --ncore 2 --csv "$stem.csv" > "$stem.log" 2> "$stem.err"
done

# The reference reader requires species before barriers. Move entire
# records intact, then compare the multisets of lines before solving.
cp "$G/extended/"zz_case2{,_low,_high}.inp "$G/mess20/"
awk '/^MicroRateOutput/{skip=1} /^Model$/{skip=0;print "Reactant R"} skip!=1 {print}' "$M1/Case1_ZZ_allyl+O2_2026_04_19_barrier-11.5.inp" > "$G/mess20/zz_case1.inp";
"$PY" - <<'PY'
"""Place whole species blocks before barriers for the local MESS reader.
Preserve every source line in the model, including signed energies.
"""
from pathlib import Path
import re,os
folder=Path(os.environ['G'])/'mess20'
for stem in ['zz_case2','zz_case2_low','zz_case2_high','zz_case1']:
    data=(folder/(stem+'.inp')).read_text()
    head, *blocks=re.split(r'(?m)(?=^[ \t]*(?:Barrier|Bimolecular|Well)\s+)',data)
    assert len(blocks)==18 and blocks[-1].strip().startswith('Barrier')
    species=[b for b in blocks if not b.strip().startswith('Barrier')]
    barriers=[b for b in blocks if b.strip().startswith('Barrier')]
    assert len(species)==len(barriers)==9
    prepared=head+''.join(species+barriers)
    assert sorted(prepared.splitlines())==sorted(data.splitlines())
    (folder/(stem+'_mess.inp')).write_text(prepared)
PY

for f in zz_case2_mess zz_case1_mess zz_case2_low_mess zz_case2_high_mess; do
  LD_LIBRARY_PATH=/usr/lib/x86_64-linux-gnu OMP_NUM_THREADS=3 /usr/bin/time -f "%e s, %M KiB" "$MESS" "$G/mess20/$f.inp" \
    > "$G/mess20/$f.stdout" 2> "$G/mess20/$f.err"
done
"$PY" "$here/references.py" --replay
"$PY" "$here/compare.py" --complete
"$PY" "$here/energy_review.py"
"$PY" "$here/grid_study.py"
"$PY" "$ex/results/plot_products.py" --root "$ex" --output "$G/comparison"

# Integrating the unreduced equations is the longest part of the check.
for tag in zz_case1 zz_case2; do
  stem="$G/pulse/grid_$tag"
  "$SOLVER" --input "$ex/${tag}_steady.inp" --method time-integration \
    --initial pulse --integrator rodas4 --time-range 1e-12 1e4 --times-per-decade 4 \
    --integration-tolerance 1e-6 --ncore 2 --csv "$stem.csv" > "$stem.log" 2> "$stem.err"
done
"$PY" "$here/verify_pulse.py"
"$PY" "$here/plot_pulse.py" "$G/comparison"
