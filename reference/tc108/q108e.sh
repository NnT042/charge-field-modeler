#!/bin/bash
# Doc 15.95 (ESTELLE, 2026-12-29): two alphas stacked on one axis, everything held: do they draw together, and is each pressed in more or less than alone? Radius 8, density 3400 (forces 0.425 x those at 8000), seed 1, neutrons at r 1.5, push 0.21. cfm95.
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm95.exe
O=../reference/tc108
P=$O/progress_estelle_108.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
echo "START $(date)" > $P
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=300 CFM_D_LOG=833 CFM_C_LAMBDA=1.5 CFM_P_FEED=aged CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off "CFM_D_FSELF=neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_FREEZE=1
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
free() { n=$1; shift; go $n CFM_D_LOG=167 CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0" CFM_D_MASS=2.975e6 CFM_D_INERTIA=1.19e6 CFM_D_LSPIN=3.719e5 CFM_D_SHAPE=trace CFM_D_STEPS=16667 CFM_D_FREEZE=0 CFM_F_RD=8 CFM_C_NA=3400 CFM_D_INTAKE_N=deflect0.45 "$@"; }
A="0,0,1;0,0,1;0,0,-1;0,0,1"
fz() { n=$1; shift; go $n CFM_C_SEED=${SD:-1} CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0" CFM_D_INTAKE_N=deflect0.465 CFM_F_RD=8 CFM_C_NA=3400 CFM_D_SWIRL=0.21 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_STEPS=${ST:-10000} "$@"; }
# d = distance between the two facing protons (they touch at 2); lower alpha centred at -(2+d/2)
fz q108_1_single_z-3.15 "CFM_D_AXES=$A" "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15"
fz q108_2_stack_d2.3 CFM_F_PAIR=pnnppnnp "CFM_D_AXES=$A;$A" "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15;0,0,1.15;1.5,0,3.15;-1.5,0,3.15;0,0,5.15"
fz q108_3_stack_d2.3_crossed CFM_F_PAIR=pnnppnnp "CFM_D_AXES=$A;$A" "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15;0,0,1.15;0,1.5,3.15;0,-1.5,3.15;0,0,5.15"
fz q108_4_stack_d3.0 CFM_F_PAIR=pnnppnnp "CFM_D_AXES=$A;$A" "CFM_D_POS=0,0,-5.5;1.5,0,-3.5;-1.5,0,-3.5;0,0,-1.5;0,0,1.5;1.5,0,3.5;-1.5,0,3.5;0,0,5.5"
echo "ALL DONE $(date)" >> $P
