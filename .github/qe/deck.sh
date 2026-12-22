# The committed hybrid+SOC deck of the smallest queued candidate, through pw.x:
#  a) exactly as generated, with every file the deck's pseudopotential source really offers;
#  b) as generated, with the source's newest existing files put under the names the deck asks for;
#  c) as b, but 2x2x2 k-points, one exchange point and 40 Ry, to reach the end of an SCF run.
# One k-point pool: pw.x refuses the stress of a hybrid functional with pools.
set -uo pipefail
deck="$PWD/outputs/mp_live_qe_decks/mp-1218912_SnSSe_hse06_soc.in"
src=http://www.quantum-simulation.org/potentials/sg15_oncv/upf
for v in a b c; do mkdir -p results/$v/pseudo_oncv_fr; done
for e in Sn S Se; do
  curl -s -o /dev/null -w "$e 1.2: HTTP %{http_code}\n" $src/${e}_ONCV_PBE_FR-1.2.upf | tee -a results/names.txt
  curl -sfL -o results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf $src/${e}_ONCV_PBE_FR-1.1.upf
  sha256sum results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf | tee -a results/names.txt
  for v in b c; do cp results/a/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.1.upf results/$v/pseudo_oncv_fr/${e}_ONCV_PBE_FR-1.2.upf; done
done
cp "$deck" results/a/deck.in; cp "$deck" results/b/deck.in
sed -e 's/ecutwfc = 70.0/ecutwfc = 40.0/; s/ecutfock = 140.0/ecutfock = 80.0/; s/nqx1 = 2, nqx2 = 2, nqx3 = 2/nqx1 = 1, nqx2 = 1, nqx3 = 1/; s/^  6 6 4 0 0 0/  2 2 2 0 0 0/' "$deck" > results/c/deck.in
diff "$deck" results/c/deck.in
export OMP_NUM_THREADS=1
for v in a c b; do
  ( cd results/$v; timeout 1300 mpirun --oversubscribe -np 4 pw.x -nk 4 -in deck.in > deck.out 2> deck.err; echo "$v exit $?" | tee exit.txt; tail -25 deck.out; tail -5 deck.err )
done
