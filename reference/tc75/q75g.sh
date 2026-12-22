#!/bin/bash
# Doc 15.75 (ESTELLE, 2026-12-21): Mathis's He4 sandwich with weaker neutrons, frozen, present settings.
# Same layout as q75_alpha_a (protons z +-2, antiparallel neutron posts x +-1), but the neutrons take photons
# in only through a polar opening and bat the rest off (Intake::PolarDeflect, doc 15.35):
# g: opening 0.72 (~0.3 x proton in the cluster at the old settings, near deut.pdf's ~0.34 per He4 neutron)
# h: opening 1/3 (near-inert, ~0.05 x proton; held this sandwich in doc 15.36)
# The lane and funnel stay on the protons only (PIPE=p): the deflect neutron has its own polar release.
# No job starts after 17:45 (the user is back at 19:00; a screen takes about an hour).
# "smoke" as the argument runs both for a few steps only, output to the scratchpad.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
S=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad
B=$S/cfm75s.exe
O=../reference/tc75; FIX=150; CW=150; CT=100; ST=1667
if [ "$1" = smoke ]; then O=$S; FIX=3; CW=3; CT=3; ST=50; fi
P=$O/progress_estelle_g.txt
echo "START $(date)" > $P
if [ "$1" != smoke ]; then
  # one GPU job at a time: wait for the free n-p-p-n (q75f.sh) to end
  while ! grep -q "ALL DONE" ../reference/tc75/progress_estelle_f.txt; do sleep 30; done
fi
export CFM_C_SEED=49344 CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=$FIX CFM_D_CALWARMT=$CW CFM_D_CALT=$CT CFM_D_LOG=167 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1
go() { n=$1; shift; if [ $(date +%H%M) -gt 1745 ]; then echo "$n not started, past 17:45" >> $P; return; fi; ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P ); }
FR="CFM_D_FREEZE=1 CFM_D_STEPS=$ST CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_D_LAYOUT=custom CFM_F_PAIR=pnnp"
POS="CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2"; AX="CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1"
go q75_alpha_g_frozen_n072 $FR CFM_D_INTAKE_N=deflect0.72 "$POS" "$AX"
go q75_alpha_h_frozen_n033 $FR CFM_D_INTAKE_N=deflect0.3333 "$POS" "$AX"
echo "ALL DONE $(date)" >> $P
