#!/bin/bash
# Doc 15.98 (ESTELLE): a free electron at the pole of a real-shaped proton, at Mathis's effective sizes instead of our 0.2. cfm99.
# Usage: q112f.sh "<last start>" [trial]. Waits for q112e.sh, then for 20 quiet minutes at this PC; each run holds on any input and for the cfm_pause file.
# trial = one 50-step run of each kind at once, no waiting, outputs in $TMPOUT.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm99.exe
O=../reference/tc112
P=$O/progress_estelle_112f.txt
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
  echo "WAITING for q112e.sh, set $(date), last start $1" > $P
  until grep -q "ALL DONE" ../reference/tc112/progress_estelle_112.txt; do [ $(date +%s) -ge $last ] && exit; sleep 30; done
  echo "START $(date)" >> $P
fi
# 0.133 = 0.6 x the hole's mouth 0.222: blocks 36 % of what comes in at the pole (658/1821, per4.pdf). 0.0132 = takes in 1/1822 of what our proton does (fermi.pdf, charge3.html; proton 3373 photons per tu in q111_h1). Mass = proton / 1821.
# Start 1.5 electron radii (0.2) above the mouth (per4.pdf), a little off the axis. The electron is listed first so it can take photons in inside the hole.
elec() { n=$1; sd=$2; re=$3; steps=$4; shift 4; go $n CFM_C_SEED=$sd CFM_D_FREEZE=0 CFM_D_LOG=50 CFM_D_STEPS=$steps CFM_F_PAIR=ep "CFM_D_AXES=0,0,1;0,0,1" "CFM_D_POS=0.02,0,0.7;0,0,0" CFM_D_RE=$re CFM_D_ME=1634 CFM_D_SWIRL=0.21 CFM_D_ERETURN=1 "CFM_D_FSELF=electron:0,0,0,0,0,0;proton:0,0,0,0,0,0" "$@" $TR; }
if [ "$2" = trial ]; then
  elec t_e1 1 0.133 50 CFM_E_DISC=30 &
  elec t_e3 1 0.0132 50 &
  wait; exit
fi
elec q112_e1_stir_disc_s1 1 0.133 5000 CFM_E_DISC=30
elec q112_e2_stir_bounce_s1 1 0.133 5000
elec q112_e3_small_s1 1 0.0132 12000
elec q112_e4_stir_disc_s2 2 0.133 5000 CFM_E_DISC=30
echo "ALL DONE $(date)" >> $P
