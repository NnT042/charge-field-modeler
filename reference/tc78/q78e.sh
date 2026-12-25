#!/bin/bash
# Doc 15.78 (ESTELLE, 2026-12-24): long lone-body self-force for the seed / PC pairs whose 100 tu readings were high.
# Respects the cfm_pause file.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm77b.exe
O=../reference/tc78
P=$O/progress_estelle.txt
echo "START $(date)" > $P
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=1 CFM_D_CALWARMT=150 CFM_D_CALT=500 CFM_D_CALBLOCKS=5 CFM_D_LOG=17 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off CFM_D_FREEZE=1 CFM_D_STEPS=17
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
go q78_e1_self_s49344_up CFM_C_SEED=49344
go q78_e2_self_s49344_down CFM_C_SEED=49344 CFM_D_LONEAXIS=0,0,-1
go q78_e3_self_s1_up CFM_C_SEED=1
echo "ALL DONE $(date)" >> $P
