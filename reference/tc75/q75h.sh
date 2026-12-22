#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-21 pm): free He4 sandwich with near-inert neutrons.
# Frozen screen q75_alpha_h (deflect 1/3, PIPE=p) pressed every body inward (protons +128/+133, neutrons +555/+534).
# Same layout and knobs, free, washer contact, 8000 steps (480 tu) so it ends before the user is back at 19:00.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_h.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
export CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_D_INTAKE_N=deflect0.3333
export CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
export CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_STEPS=8000 CFM_D_SHAPE=trace
n=q75_alpha_i_free_n033
$B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1
echo "$n done rc=$? $(date)" >> $P
echo "ALL DONE $(date)" >> $P
