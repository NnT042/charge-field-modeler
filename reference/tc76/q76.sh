#!/bin/bash
# Doc 15.76 (ESTELLE, 2026-12-22): gear contact (CFM_D_GEAR = mu, tangential friction impulse at washer contacts,
# slip includes each body's own spin). First the dsmc gates (gear off by default), then free He4 sandwiches at
# neutron opening 0.5 (intake 0.37), layout and knobs of q75_alpha_p (which tipped from ~470 tu, apart by ~1100).
# a: mu 0.5, 1200 tu; b: mu 0.2, 800 tu. Seed 49344. Respects the cfm_pause file.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm76.exe
O=../reference/tc76
P=$O/progress_estelle.txt
echo "START $(date)" > $P
$B gpu::dsmc > $O/gates_q76.txt 2>&1; echo "gates done rc=$? $(date)" >> $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
export CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom
export "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
export CFM_D_INTAKE_N=deflect0.5 CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_SHAPE=trace
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
go q76_a_free_gear05 CFM_D_GEAR=0.5 CFM_D_STEPS=20000
go q76_b_free_gear02 CFM_D_GEAR=0.2 CFM_D_STEPS=13333
echo "ALL DONE $(date)" >> $P
