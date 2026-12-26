#!/bin/bash
# J2312 response surface at a fine mesh: 4 processes of random models around the _s16fit optimum, stopped at a deadline.
# usage: j2312_design.sh NTRI SECONDS [ROUND] [PROCESSES]
# round 1: box around _s16fit. round 2: *_design_points_r2.npy, along the incl-k-q-rsum valley found in round 1.
# round 3: four checks of the predicted optimum. round 4: incl 80.2-82.3 along the valley.
cd "$(dirname "$0")/../.." || exit 1
N=J231201.40+532028.6; D=outputs/candidates/$N
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
R=${3:-1}; P=${4:-4}
for i in $(seq $P); do
  if [ "$R" = 1 ]; then T=_s16rs_n$1_$i
    A=(--design "1000:$((100 + i)):incl=0.15,dt0=0.0004,rsum=0.0015,k=0.008,teffratio=0.004,ecosw=0.0003,esinw=0.004,q=0.03")
  else T=_s16rs_n$1_r${R}_$i; A=(--design-points "$D/${N}_design_points_r$R.npy:$((i - 1)):$P"); fi
  timeout "$2" .venv-phoebe/bin/python src/pipeline/fit_per_sector_dilution.py --designation $N --raw $D/ffi/${N}_raw.txt \
    --start-from $D/${N}_persector_s16fit.json --teff 9932 --q 0.6 --ntri "$1" --distortion roche --eccentric --fit-q \
    --no-smear --period 6.8494934 --ld-func quadratic --ld 0.10,0.30 --sector-dt 16=-4.0 \
    "${A[@]}" --tag $T > $D/design$T.out 2>&1 &
done; wait
