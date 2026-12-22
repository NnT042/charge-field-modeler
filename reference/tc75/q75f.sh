#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-21): the free axial chain n-p-p-n, washer contact, gaps 2.05.
# Same settings as the free n-p-n runs (q75a/b.sh). The frozen screen of this chain is q75_alpha_e.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_f.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
AIM="CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1"
go q75_f_nppn_free_shape_trace CFM_F_PAIR=nppn CFM_D_LAYOUT=custom "CFM_D_POS=0,0,-3.075;0,0,-1.025;0,0,1.025;0,0,3.075" "CFM_D_AXES=0,0,1;0,0,1;0,0,1;0,0,1" CFM_D_MASS=7e6 CFM_D_STEPS=20000 CFM_D_PIPE=pn CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 $AIM CFM_D_SHAPE=trace
echo "ALL DONE $(date)" >> $P
