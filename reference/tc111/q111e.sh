#!/bin/bash
# Doc 15.96 (ESTELLE): the earned proton spin (CFM_D_FAN=1), held checks, a lone proton's reach, alphas with a gap, free lone alphas. cfm97.
# Starts at $2 at the earliest, once this PC is left alone: no input for 45 min and the graphics card idle for 10 min. Holds in place on any input until 20 quiet minutes (CFM_GUARD_QUIET_MIN) and for the cfm_pause file.
# Starts no new run after the time given as $1 ('yyyy-mm-dd HH:MM'), nor if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm97.exe
O=../reference/tc111
P=$O/progress_estelle_111.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
last=$(date -d "$1" +%s) || exit 1
first=$(date -d "${2:-now}" +%s) || exit 1
echo "WAITING for this PC to be idle, set $(date), first start ${2:-now}, last start $1" > $P
quiet() { $PS -NoProfile -ExecutionPolicy Bypass -File ../reference/tc111/idle.ps1 | tr -d '\r'; }
n=0
while [ $n -lt 10 ]; do
  i=$(quiet); u=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits | tr -d ' \r')
  if [ "${i:-0}" -ge ${QUIET_MIN:-45} ] && [ "${u:-100}" -lt 15 ] && [ ! -e ../cfm_pause ] && [ $(date +%s) -ge $((first-600)) ]; then n=$((n+1)); else n=0; fi
  [ -n "$DRY" ] && { echo "idle $i min, card $u %, count $n"; exit 0; }
  sleep 60
done
echo "START $(date)" >> $P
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
export CFM_D_SHAPE="trace"
export CFM_C_NA="3400"
export CFM_D_BOUNCE="0.5"
go() {
  n=$1; shift
  if [ $(date +%s) -ge $last ]; then echo "$n not started, too late $(date)" >> $P; return; fi
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
A="0,0,1;0,0,1;0,0,-1;0,0,1"
held() { n=$1; r=$2; v=$3; shift 3; go $n CFM_C_SEED=1 CFM_D_FREEZE=1 CFM_D_LOG=833 CFM_D_STEPS=5000 CFM_F_PAIR=pnnp "CFM_D_AXES=$A" "CFM_D_POS=0,0,-2;$r,0,0;-$r,0,0;0,0,2" CFM_D_SWIRL=0.21 CFM_D_DRIVE=$v "$@"; }
# The free stacks run on ISABELLE (scripts/isabelle/queue111). Free lone alphas with the same earned spin, for comparison.
lone() { n=$1; sd=$2; shift 2; go $n CFM_C_SEED=$sd CFM_D_FREEZE=0 CFM_D_LOG=400 CFM_D_STEPS=100000 CFM_F_PAIR=pnnp "CFM_D_AXES=$A" "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2" "CFM_D_VEL=0,0,0;0,0.0107,0;0,-0.0107,0;0,0,0" CFM_D_SWIRL=1 CFM_D_FAN=1 CFM_D_FAN_S0=0.21 "$@"; }
# User 2026-12-31: how far does one proton's disc reach? A held proton and its flow map at three free paths (1.5 is ours, not sourced). The harness needs two bodies, so a tiny electron stands outside the map.
reach() { n=$1; l=$2; shift 2; go $n CFM_C_SEED=1 CFM_D_FREEZE=1 CFM_D_FIXCOM=0 CFM_D_LOG=833 CFM_D_STEPS=5000 CFM_F_PAIR=pe "CFM_D_AXES=0,0,1;0,0,1" "CFM_D_POS=0,0,0;6.5,0,0" CFM_D_RE=0.05 CFM_D_SWIRL=0.21 CFM_C_LAMBDA=$l "CFM_D_FSELF=proton:0,0,0,0,0,0;electron:0,0,0,0,0,0" CFM_D_MAP=$O/${n}_map.json "$@"; }
# User 2026-12-31: would the field hold the protons at a gap? The alpha with the protons moved out; h1 is the touching one.
gap() { n=$1; z=$2; shift 2; held $n 1.5 0.0107 "CFM_D_POS=0,0,-$z;1.5,0,0;-1.5,0,0;0,0,$z" "$@"; }
# Does what the neutrons do reach the protons' spin? Speed (0.0107 is the free one, 0.05 exaggerated), then distance.
held q111_h1_r1.5_v0.0107 1.5 0.0107
held q111_h2_r1.5_v0.05 1.5 0.05
reach q111_m1_lone_p_l1.5 1.5
reach q111_m2_lone_p_l0.75 0.75
reach q111_m3_lone_p_l3 3
gap q111_g1_gap_z2.15 2.15
gap q111_g2_gap_z2.3 2.3
gap q111_g3_gap_z2.6 2.6
held q111_h3_r1.1_v0.0107 1.1 0.0107
held q111_h4_r1.9_v0.0107 1.9 0.0107
lone q111_s1_free_alpha_fan1_s2 2
lone q111_s2_free_alpha_fan1_s3 3
echo "ALL DONE $(date)" >> $P
