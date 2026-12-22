# mp-29678: all three components of the best-gap rule at the meshes below, each step time-limited.
set -uo pipefail
kit="python -m failsmart_matengine.dft_slice"
for l in pbesol_nosoc pbesol_soc hse_nosoc; do $kit prepare mp-29678 --level $l --out results --k 4 4 4 --k-dense 8 8 8; done
timeout 700 bash results/mp-29678_pbesol_nosoc/run.sh --start || echo "FAILED pbesol_nosoc"
timeout 900 bash results/mp-29678_pbesol_soc/run.sh --start || echo "FAILED pbesol_soc"
timeout 1500 bash results/mp-29678_hse_nosoc/run.sh --start || echo "FAILED hse_nosoc"
tail -n 40 results/*/*.out
