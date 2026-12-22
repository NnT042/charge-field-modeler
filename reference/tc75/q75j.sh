#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-22): follow-ups at neutron opening 0.5 (intake 0.37 of a proton, q75_alpha_j/m).
# n: frozen, both proton axes flipped to -z: does the orbital torque about z (-228) reverse? (swapping the neutron axes did not, q75_alpha_l)
# o: free, seed 1, 480 tu (repeat of q75_alpha_m)
# p: free, seed 49344, 1200 tu (q75_alpha_m run longer)
# All frozen screens use the q75_alpha_h layout (protons z +-2 both axis +z, antiparallel neutron posts x +-1, PIPE=p).
# Respects the cfm_pause file in the project root.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_j.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
export CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
POS="CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2"; AX="CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
FR="CFM_D_FREEZE=1 CFM_D_STEPS=1667"
go q75_alpha_n_frozen_n050_pflip $FR CFM_D_INTAKE_N=deflect0.5 "$POS" "CFM_D_AXES=0,0,-1;0,0,1;0,0,-1;0,0,-1"
FREE="CFM_D_INTAKE_N=deflect0.5 CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_SHAPE=trace"
go q75_alpha_o_free_n050_s1 $FREE "$POS" "$AX" CFM_D_STEPS=8000 CFM_C_SEED=1
go q75_alpha_p_free_n050_long $FREE "$POS" "$AX" CFM_D_STEPS=20000
echo "ALL DONE $(date)" >> $P
