# The committed hybrid+SOC deck of the smallest queued candidate, through pw.x (one k-point pool,
# because pw.x refuses the stress of a hybrid functional with pools):
#  a) exactly as generated, with the newest files the deck's pseudopotential source really offers;
#  b) as generated, with those files put under the names the deck asks for;
#  c) as b, but 2x2x2 k-points, one exchange point and 40 Ry, to reach the end of the run;
#  d) as c, with PseudoDojo fully relativistic PBEsol files under those names.
set -uo pipefail
deck="$PWD/outputs/mp_live_qe_decks/mp-1218912_SnSSe_hse06_soc.in"
src=http://www.quantum-simulation.org/potentials/sg15_oncv/upf
for v in a b c d; do mkdir -p results/$v/pseudo_oncv_fr; done
for e in Sn S Se; do
  curl -s -o /dev/null -w "$e 1.2: HTTP %{http_code}\n" $src/${e}_ONCV_PBE_FR-1.2.upf | tee -a results/names.txt
  curl -sfL -o results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf $src/${e}_ONCV_PBE_FR-1.1.upf
  sha256sum results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf | tee -a results/names.txt
  for v in b c; do cp results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf results/$v/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.2.upf; done
  cp "$PSEUDO_ROOT/pbesol_fr/$e.upf" results/d/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.2.upf
done
cp "$deck" results/a/deck.in; cp "$deck" results/b/deck.in
sed -e 's/ecutwfc = 70.0/ecutwfc = 40.0/; s/ecutfock = 140.0/ecutfock = 80.0/; s/nqx1 = 2, nqx2 = 2, nqx3 = 2/nqx1 = 1, nqx2 = 1, nqx3 = 1/; s/^  6 6 4 0 0 0/  2 2 2 0 0 0/' "$deck" > results/c/deck.in
cp results/c/deck.in results/d/deck.in
diff "$deck" results/c/deck.in
export OMP_NUM_THREADS=1
run() { # variant seconds
  cd "results/$1"
  timeout "$2" $MPIRUN -np 4 pw.x -nk 1 -in deck.in > deck.out 2> deck.err
  echo "$1 exit $?" | tee exit.txt
  tail -n 25 deck.out; tail -n 5 deck.err
  cd ../..
}
run a 300; run c 700; run d 700; run b 1000
