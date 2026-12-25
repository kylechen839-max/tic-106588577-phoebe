#!/bin/bash
# J2312 response surface at a fine mesh: 4 processes of random models around the _s16fit optimum, stopped at a deadline.
# usage: j2312_design.sh NTRI SECONDS
cd "$(dirname "$0")/../.." || exit 1
N=J231201.40+532028.6; D=outputs/candidates/$N
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for i in 1 2 3 4; do
  timeout "$2" .venv-phoebe/bin/python src/pipeline/fit_per_sector_dilution.py --designation $N --raw $D/ffi/${N}_raw.txt \
    --start-from $D/${N}_persector_s16fit.json --teff 9932 --q 0.6 --ntri "$1" --distortion roche --eccentric --fit-q \
    --no-smear --period 6.8494934 --ld-func quadratic --ld 0.10,0.30 --sector-dt 16=-4.0 \
    --design 1000:$((100 + i)):incl=0.15,dt0=0.0004,rsum=0.0015,k=0.008,teffratio=0.004,ecosw=0.0003,esinw=0.004,q=0.03 \
    --tag _s16rs_n$1_$i > $D/design_n$1_$i.out 2>&1 &
done; wait
