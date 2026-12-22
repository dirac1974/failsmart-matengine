# Hybrid shift against meshes and exchange cutoff: silicon and ZnS. Each folder also has the PBEsol run on the same mesh.
set -uo pipefail
kit="python -m failsmart_matengine.dft_slice"
export OMP_NUM_THREADS=1
one() { # id k nq fockfactor
  o="results/$1_k$2_q$3_f$4"
  $kit prepare "$1" --level hse_nosoc --out "$o" --k $2 $2 $2 --nq $3 $3 $3
  f="$o/$1_hse_nosoc/hse_nosoc.scf.in"
  [ "$4" = 1 ] && sed -i "s/ecutfock = .*/ecutfock = $(grep ecutwfc "$f" | grep -o '[0-9.]*')/" "$f"
  timeout 1500 bash "$o/$1_hse_nosoc/run.sh" --start || echo "FAILED $o"
  echo "$o $(grep -h 'highest occ' "$o"/*/pbesol*.out | tail -1) $(grep -h 'highest occ' "$o"/*/hse*.out | tail -1) $(grep -h 'PWSCF  *:' "$o"/*/hse*.out)" | tee -a results/scan.txt
}
one mp-149 4 4 2; one mp-149 4 4 1; one mp-149 8 4 2; one mp-149 6 6 1
one mp-10695 4 4 2; one mp-10695 4 4 1; one mp-10695 6 6 1
