#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-22 am): what starts the tip in the free 0.5 sandwich (q75_alpha_p tips from ~470 tu, once the pair has turned ~90 deg and p-p is ~4.07)?
# q: frozen, opening 0.5, pair turned 90 deg (n1 at -y, n2 at +y, as in the free run): does a tip couple appear?
# r: frozen, opening 0.5, pair along x, protons at z +-2.12 (p-p 4.24, as at ~520 tu): does the extra gap bring one?
# All frozen screens use the q75_alpha_h layout (protons z +-2 both axis +z, antiparallel neutron posts x +-1, PIPE=p).
# Respects the cfm_pause file in the project root.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm75s.exe
O=../reference/tc75
P=$O/progress_estelle_k.txt
echo "START $(date)" > $P
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
export CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom
go() { n=$1; shift; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
POS="CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2"; AX="CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
FR="CFM_D_FREEZE=1 CFM_D_STEPS=1667"
go q75_alpha_q_frozen_n050_rot90 $FR CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;0,-1,0;0,1,0;0,0,2" "$AX"
go q75_alpha_r_frozen_n050_pp424 $FR CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2.12;1,0,0;-1,0,0;0,0,2.12" "$AX"
echo "ALL DONE $(date)" >> $P
