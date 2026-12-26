#!/bin/bash
# Doc 15.82 (ESTELLE): field with no bodies, R_D 6, old and new pinned-spin rule. Usage: open_field.sh
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/reference/tc82
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm84.exe
export CFM_C_DT=0.06 CFM_F_RD=6 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_P_SNAP=10
go() { n=$1; shift; ( export "$@"; $B --exact gpu::dsmc::shell_gates::report_photon_mix_profile --ignored --nocapture > $n.txt 2>&1; echo "$n rc=$? $(date)" ); }
go open_keep_s2 CFM_C_SEED=2 CFM_P_PINSPIN=keep CFM_P_TIME=120
go open_scale_s2 CFM_C_SEED=2 CFM_P_PINSPIN=scale CFM_P_TIME=60
