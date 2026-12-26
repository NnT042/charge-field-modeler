#!/bin/bash
# Doc 15.82: half-scale empty open field (R_D 3, lambda 0.15: same R/lambda as the runs, 1/8 of the photons; 1 tu here = 2 tu full scale).
# Usage: half.sh exe name T [VAR=val ...]
export PATH=/usr/bin:/bin:$PATH
B=$1; n=$2; T=$3; shift 3
cd /c/Users/nnt04/Project/charge-field-modeler/reference/tc82
export CFM_C_DT=0.03 CFM_F_RD=3 CFM_C_LAMBDA=0.15 CFM_C_H=0.125 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_P_SNAP=10 CFM_C_SEED=1 CFM_P_TIME=$T
[ $# -gt 0 ] && export "$@"
$B --exact gpu::dsmc::shell_gates::report_photon_mix_profile --ignored --nocapture > half_$n.txt 2>&1
echo "== $n"; grep -hE "^order|wall|panic" half_$n.txt | sed -E 's/n [0-9]+ //g; s/flow [^s]*spin/spin/g; s/swirl [^h]*hel [^ ]+ xy [^ ]+ //g; s/order x1000 //; s/\| r 3.0-4.5.*//'
