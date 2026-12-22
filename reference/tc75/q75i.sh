#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-21 eve): what next for the weak-neutron He4 sandwich (q75_alpha_h/i).
# All frozen screens use the q75_alpha_h layout (protons z +-2 both axis +z, antiparallel neutron posts x +-1, PIPE=p).
# j: opening 0.5 -> neutron intake nearer Mathis's ~0.34 of a proton (1/3 gave 0.16, 0.72 gave 0.93)
# k: opening 1/3, neutron pair tipped 10 deg about y (n1 down, n2 up, as in the free run): restoring or not?
# l: opening 1/3, neutron axes swapped (n1 -z, n2 +z): does the orbital torque about z (-235) reverse?
# m: free sandwich at opening 0.5 (480 tu, washer), for comparison with q75_alpha_i (1/3).
# Respects the cfm_pause file in the project root.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_i.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
export CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
POS="CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2"; AX="CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
FR="CFM_D_FREEZE=1 CFM_D_STEPS=1667"
go q75_alpha_j_frozen_n050 $FR CFM_D_INTAKE_N=deflect0.5 "$POS" "$AX"
go q75_alpha_k_frozen_n033_tip10 $FR CFM_D_INTAKE_N=deflect0.3333 "CFM_D_POS=0,0,-2;0.9848,0,-0.1736;-0.9848,0,0.1736;0,0,2" "$AX"
go q75_alpha_l_frozen_n033_nswap $FR CFM_D_INTAKE_N=deflect0.3333 "$POS" "CFM_D_AXES=0,0,1;0,0,-1;0,0,1;0,0,1"
go q75_alpha_m_free_n050 CFM_D_INTAKE_N=deflect0.5 "$POS" "$AX" CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_STEPS=8000 CFM_D_SHAPE=trace
echo "ALL DONE $(date)" >> $P
