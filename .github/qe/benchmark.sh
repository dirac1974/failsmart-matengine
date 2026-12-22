# The kit's benchmark command: silicon, then Sb2S3 stopped after 5 minutes.
set -uo pipefail
python -m failsmart_matengine.dft_slice benchmark --pseudos "$PSEUDO_ROOT" --work results --ranks 2 4 --limit 300; rc=$?
cp runs/benchmark.json results/; exit $rc
