#!/bin/bash
# Doc 15.95 (ESTELLE): waits until the time given as $1 ('yyyy-mm-dd HH:MM'), then the rest of the held stack runs. Everything held, radius 8, density 3400, neutrons at r 1.5, push 0.21. cfm96.
# FIXCOM=0 keeps a lone alpha where it is put (q108_1 was moved to the middle by the default, so it was no off-centre reference).
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm96.exe
O=../reference/tc109
P=$O/progress_estelle_109.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
echo "WAITING until $1, set $(date)" > $P
from=$(date -d "$1" +%s) || exit 1
while [ $(date +%s) -lt $from ]; do sleep 20; done
echo "START $(date)" >> $P
# Second way to get ISABELLE going, if its own waiting runner was lost (a restart): does nothing when one is already there. The login is kept outside the repository, in ~/.cfm_isabelle.
ssh -o BatchMode=yes -o LogLevel=ERROR -o ConnectTimeout=15 "$(cat ~/.cfm_isabelle)" "powershell -NoProfile -ExecutionPolicy Bypass -File C:\\cfm\\start_runner.ps1" >> $P 2>&1
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=300 CFM_D_LOG=833 CFM_C_LAMBDA=1.5 CFM_P_FEED=aged CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off "CFM_D_FSELF=neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_FREEZE=1
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
free() { n=$1; shift; go $n CFM_D_LOG=167 CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0" CFM_D_MASS=2.975e6 CFM_D_INERTIA=1.19e6 CFM_D_LSPIN=3.719e5 CFM_D_SHAPE=trace CFM_D_STEPS=16667 CFM_D_FREEZE=0 CFM_F_RD=8 CFM_C_NA=3400 CFM_D_INTAKE_N=deflect0.45 "$@"; }
A="0,0,1;0,0,1;0,0,-1;0,0,1"
fz() { n=$1; shift; go $n CFM_C_SEED=${SD:-1} CFM_D_FIXCOM=0 CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0" CFM_D_INTAKE_N=deflect0.465 CFM_F_RD=8 CFM_C_NA=3400 CFM_D_SWIRL=0.21 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_STEPS=${ST:-10000} "$@"; }
two() { n=$1; shift; fz $n CFM_F_PAIR=pnnppnnp "CFM_D_AXES=$A;$A" "$@"; }
UP="0,0,1.15;1.5,0,3.15;-1.5,0,3.15;0,0,5.15"
# Off-centre references for q108_2 (d 2.3) and q109_e7 (d 3.0).
fz q109_e1_single_z-3.15 "CFM_D_AXES=$A" "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15"
two q109_e2_stack_d2.3_crossed "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15;0,0,1.15;0,1.5,3.15;0,-1.5,3.15;0,0,5.15"
# Sideways: both protons of the lower alpha moved 0.3 along y (across the line of its neutrons), with and without a neighbour.
two q109_e3_stack_d2.3_lower_shift_y0.3 "CFM_D_POS=0,0.3,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0.3,-1.15;$UP"
fz q109_e4_single_z-3.15_shift_y0.3 "CFM_D_AXES=$A" "CFM_D_POS=0,0.3,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0.3,-1.15"
SD=2 two q109_e5_stack_d2.3_s2 "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15;$UP"
SD=2 fz q109_e6_single_z-3.15_s2 "CFM_D_AXES=$A" "CFM_D_POS=0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15"
two q109_e7_stack_d3.0 "CFM_D_POS=0,0,-5.5;1.5,0,-3.5;-1.5,0,-3.5;0,0,-1.5;0,0,1.5;1.5,0,3.5;-1.5,0,3.5;0,0,5.5"
fz q109_e8_single_z-3.5 "CFM_D_AXES=$A" "CFM_D_POS=0,0,-5.5;1.5,0,-3.5;-1.5,0,-3.5;0,0,-1.5"
echo "ALL DONE $(date)" >> $P
