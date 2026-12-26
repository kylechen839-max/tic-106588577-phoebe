#!/bin/bash
# chi2 jitter from the PHOEBE mesh for the five passing tier-A stars: scan inclination +-0.1 deg (21 points) around
# each adopted fit, with that fit's own settings. usage: [ONLY=regex of designations] tierA_mesh_noise.sh [NTRI for all; default: each fit's own]
cd "$(dirname "$0")/../.." || exit 1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
run() { # designation native_ntri raw start options...
  local N=$1 n=${NT:-$2} D=outputs/candidates/$1 raw=$3 st=$4; shift 4
  [[ $N =~ ${ONLY:-.} ]] || return 0
  .venv-phoebe/bin/python src/pipeline/fit_per_sector_dilution.py --designation $N --raw $D/ffi/${N}_$raw.txt \
    --start-from $D/${N}_persector_$st.json --ntri $n --scan incl:0.1:21 --tag _meshscan_n$n "$@" 2>&1 \
    | grep -E "^  scan|Traceback|Error:" | sed "s/^/$N /"
}
NT=$1
run J073937.23-363011.8 400 raw persectorffi_gteff2 --teff 13856 --distortion roche --fit-q
run J221843.61+544715.0 400 raw persectorffi_albs_final --teff 9500 --distortion roche --fit-q --fit-alb secondary \
  --no-smear --ld 0.35 --ld1 0.35 --ld2 0.5 --sector-dt 16=11.7 --sector-dt 17=10.9
run J220912.52+582025.0 400 raw_noS17 persectorffi6_ld07_ecc_final --teff 3350 --q 0.9465 --ld 0.7 --distortion roche --eccentric
run J045912.77+165543.8 400 raw persectorffi3_ecc --teff 13966 --distortion roche --fit-q --eccentric
run J141909.42-565518.1 1500 raw_localbase3 persectorffi_lb3_pc_ld025 --teff 10875 --q 0.8 --ld 0.25 --distortion sphere \
  --eccentric --period 16.6338312
