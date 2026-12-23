# CdTe with the fully relativistic PBEsol files gave wrong bands and a total energy 12.7 Ry below the scalar run.
# Find the file responsible: swap one element at a time, and try the PseudoDojo PBE fully relativistic files.
set -uo pipefail
python -m failsmart_matengine.dft_slice prepare mp-406 --level pbesol_soc --out results/ref --k 4 4 4 --k-dense 4 4 4
curl -sfL --retry 5 --retry-all-errors -m 120 -o fr_pbe.tgz https://www.pseudo-dojo.org/pseudos/nc-fr-04_pbe_standard_upf.tgz
sha256sum fr_pbe.tgz | tee results/pbe_fr_sha256.txt; mkdir -p pbe_fr; tar xzf fr_pbe.tgz -C pbe_fr
P="$PSEUDO_ROOT"; export OMP_NUM_THREADS=1
go() { # name Cd-file Te-file
  d=results/$1; mkdir -p $d/pp; cp "$2" $d/pp/Cd.upf; cp "$3" $d/pp/Te.upf
  cp results/ref/mp-406_pbesol_soc/pbesol_soc.scf.in $d/
  (cd $d; ESPRESSO_PSEUDO=$PWD/pp timeout 500 $MPIRUN -np 4 pw.x -nk 4 -in pbesol_soc.scf.in > pbesol_soc.scf.out 2> err.txt; rm -rf pp)
  echo "$1 $(grep '^!' $d/pbesol_soc.scf.out) $(grep 'highest occ' $d/pbesol_soc.scf.out)" | tee -a results/scan.txt
}
go fr_fr "$P/pbesol_fr/Cd.upf" "$P/pbesol_fr/Te.upf"
go frCd_srTe "$P/pbesol_fr/Cd.upf" "$P/pbesol_sr/Te.upf"
go srCd_frTe "$P/pbesol_sr/Cd.upf" "$P/pbesol_fr/Te.upf"
go pbe_fr_fr pbe_fr/Cd.upf pbe_fr/Te.upf
cat results/scan.txt
