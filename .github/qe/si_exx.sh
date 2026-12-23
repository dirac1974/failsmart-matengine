# Silicon hybrid gap against the exchange mesh and the treatment of its q=0 term.
set -uo pipefail
kit="python -m failsmart_matengine.dft_slice"
$kit prepare mp-149 --level hse_nosoc --out results/ref6 --k 6 6 6 --nq 1 1 1
$kit prepare mp-149 --level hse_nosoc --out results/ref8 --k 8 8 8 --nq 1 1 1
export ESPRESSO_PSEUDO="$PSEUDO_ROOT/pbe_sr" OMP_NUM_THREADS=1
one() { # k nq name extra-system-lines
  d="results/k$1_q$2_$3"; mkdir -p "$d"
  sed -e "s/  nqx1 = .*/  nqx1 = $2, nqx2 = $2, nqx3 = $2\n$4/" "results/ref$1/mp-149_hse_nosoc/hse_nosoc.scf.in" > "$d/hse_nosoc.scf.in"
  (cd "$d"; timeout 600 $MPIRUN -np 4 pw.x -nk 4 -in hse_nosoc.scf.in > hse_nosoc.scf.out 2> err.txt
   echo "$d $(grep 'highest occ' hse_nosoc.scf.out | tail -1) $(grep 'PWSCF  *:' hse_nosoc.scf.out)" | tee -a ../scan.txt)
}
for x in "xgT:" "xgF:  x_gamma_extrapolation = .false." "none:  x_gamma_extrapolation = .false.\n  exxdiv_treatment = 'none'"; do
  for q in 1 2 3 6; do one 6 $q "${x%%:*}" "${x#*:}"; done
  for q in 4; do one 8 $q "${x%%:*}" "${x#*:}"; done
done
one 8 8 xgF "  x_gamma_extrapolation = .false."
one 6 6 xgF_fock1 "  x_gamma_extrapolation = .false."
cat results/scan.txt
