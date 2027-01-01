#!/bin/bash
# Doc 15.98 (ESTELLE): real spin shapes (CFM_D_SKIN=trace, CFM_D_SHAPE=real): the alpha held at closer and closer distances. cfm98.
# Usage: q112e.sh "<last start>" [trial]. Waits for the tc111 queue, then for 20 quiet minutes at this PC; each run holds on any input and for the cfm_pause file.
# trial = one 50-step run of each kind at once, no waiting, outputs in $TMPOUT.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm98.exe
O=../reference/tc112
P=$O/progress_estelle_112.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
last=$(date -d "$1" +%s) || exit 1
export CFM_GUARD_QUIET_MIN=20
export CFM_D_INTAKE="ball"
export CFM_D_COPIES="64"
export CFM_D_POLAR="through"
export CFM_D_BEAM="0.222"
export CFM_C_DT="0.06"
export CFM_F_RD="8"
export CFM_D_FIXT="300"
export CFM_D_CALWARMT="150"
export CFM_D_CALT="100"
export CFM_C_LAMBDA="1.5"
export CFM_P_FEED="aged"
export CFM_C_H="0.25"
export CFM_P_MIX="1,1,1,1"
export CFM_P_INNER="random"
export CFM_P_SIZE="1"
export CFM_P_MASS="1"
export CFM_P_PREFILL="1"
export CFM_P_NORM="masspath"
export CFM_P_CELLS="1"
export CFM_D_PIPE="p"
export CFM_D_PIPE_DEG="90"
export CFM_D_PIPE_LANE="1"
export CFM_D_PIPE_FOCUS="1"
export CFM_D_PIPE_FOCUS_EDGE="-1"
export CFM_D_LAYOUT="custom"
export CFM_D_INTAKE_N="deflect0.465"
export CFM_D_RELAY="off"
export CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0"
export CFM_D_MASS="2.975e6"
export CFM_D_INERTIA="1.19e6"
export CFM_D_LSPIN="3.719e5"
export CFM_D_SHAPE="real"
export CFM_C_NA="3400"
export CFM_D_BOUNCE="0.5"
export CFM_D_SKIN="trace"
go() {
  n=$1; shift
  if [ $(date +%s) -ge $last ]; then echo "$n not started, too late $(date)" >> $P; return; fi
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}

if [ "$2" = trial ]; then
  O=$TMPOUT; P=$O/trial.txt; : > $P; export CFM_D_FIXT=3
  TR="CFM_D_STEPS=50 CFM_D_LOG=25"
else
  echo "WAITING for the tc111 queue, set $(date), last start $1" > $P
  until grep -q "ALL DONE" ../reference/tc111/progress_estelle_111.txt; do [ $(date +%s) -ge $last ] && exit; sleep 30; done
  echo "START $(date)" >> $P
fi
A="0,0,1;0,0,1;0,0,-1;0,0,1"
# Alpha held: protons at heights +-z, neutrons carried round at radius r.
held() { n=$1; z=$2; r=$3; shift 3; go $n CFM_C_SEED=1 CFM_D_FREEZE=1 CFM_D_LOG=833 CFM_D_STEPS=5000 CFM_F_PAIR=pnnp "CFM_D_AXES=$A" "CFM_D_POS=0,0,-$z;$r,0,0;-$r,0,0;0,0,$z" CFM_D_SWIRL=0.21 CFM_D_DRIVE=0.0107 "$@" $TR; }
# Alpha free: start height z, radius r, circling speed v.
free() { n=$1; sd=$2; z=$3; r=$4; v=$5; shift 5; go $n CFM_C_SEED=$sd CFM_D_FREEZE=0 CFM_D_LOG=400 CFM_D_STEPS=50000 CFM_F_PAIR=pnnp "CFM_D_AXES=$A" "CFM_D_POS=0,0,-$z;$r,0,0;-$r,0,0;0,0,$z" "CFM_D_VEL=0,0,0;0,$v,0;0,-$v,0;0,0,0" CFM_D_SWIRL=0.21 "$@" $TR; }
if [ "$2" = trial ]; then
  held t_held 1.1 1.5 &
  free t_free 1 1.05 0.85 0.0107 &
  go t_elec CFM_C_SEED=1 CFM_D_FREEZE=0 CFM_F_PAIR=pnnpe "CFM_D_AXES=$A;0,0,1" "CFM_D_POS=0,0,-1.3;1.5,0,0;-1.5,0,0;0,0,1.3;0,0,2.0" CFM_D_RE=0.05 CFM_D_SWIRL=0.21 "CFM_D_FSELF=neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0;electron:0,0,0,0,0,0" $TR &
  wait; exit
fi
# Same place as the walled run q111_h1 (press in 42): what do the shapes alone change?
held q112_z2.0 2.0 1.5
held q112_z1.1 1.1 1.5
held q112_z1.5 1.5 1.5
held q112_z1.3 1.3 1.5 CFM_D_MAP=$O/q112_z1.3_map.json
held q112_z1.7 1.7 1.5
# The neutrons closer in, with the protons close.
held q112_z1.1_r1.0 1.1 1.0
held q112_z1.3_r1.0 1.3 1.0
held q112_z1.1_r1.25 1.1 1.25
held q112_z1.1_r0.85 1.1 0.85
echo "ALL DONE $(date)" >> $P
