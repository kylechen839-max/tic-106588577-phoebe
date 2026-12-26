#!/bin/bash
# chi2 jitter of the J2312 per-sector fit from the PHOEBE mesh: 1-D scans about the _s16fit optimum.
cd "$(dirname "$0")/../.." || exit 1
N=J231201.40+532028.6; D=outputs/candidates/$N
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
one() { # param halfwidth npoints ntri
  .venv-phoebe/bin/python src/pipeline/fit_per_sector_dilution.py --designation $N --raw $D/ffi/${N}_raw.txt \
    --start-from $D/${N}_persector_s16fit.json --teff 9932 --q 0.6 --ntri $4 --distortion roche --eccentric --fit-q \
    --no-smear --period 6.8494934 --ld-func quadratic --ld 0.10,0.30 --sector-dt 16=-4.0 \
    --scan $1:$2:$3 --tag _s16scan_$1_n$4 2>&1 | grep -E "scan|Error"; date -u +%T
}
if [ $# -gt 0 ]; then one "$@"; else
  one incl 0.05 21 1500 & one rsum 0.0005 21 1500 & one incl 0.05 21 5000 & one rsum 0.0005 21 5000 & wait
fi
