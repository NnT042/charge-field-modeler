#!/bin/bash
# Doc 15.75 (ESTELLE): He4 frozen layout screens after the sandwich (q75_alpha_a) pushed both protons off the posts.
# d: inverse sandwich: neutrons hole to hole at z +-2, proton posts at x +-1 (all axes +z).
# e: axial chain n-p-p-n at z -3,-1,+1,+3 (all axes +z).
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_c.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done $(date)" >> $P ); }
FR="CFM_D_FREEZE=1 CFM_D_STEPS=1667 CFM_D_PIPE=pn CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_D_LAYOUT=custom"
go q75_alpha_d_frozen_inverse $FR CFM_F_PAIR=nppn "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" "CFM_D_AXES=0,0,1;0,0,1;0,0,1;0,0,1"
go q75_alpha_e_frozen_chain $FR CFM_F_PAIR=nppn "CFM_D_POS=0,0,-3;0,0,-1;0,0,1;0,0,3" "CFM_D_AXES=0,0,1;0,0,1;0,0,1;0,0,1"
echo "ALL DONE $(date)" >> $P
