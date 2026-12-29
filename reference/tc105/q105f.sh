#!/bin/bash
# Doc 15.93 (ESTELLE, 2026-12-29): is there a resting distance for an electron out near the equator, where q105_r4 hung at r 3.4-4.6? Everything held, radius 8 ball, 12 electrons (radius 0.2) at 85 deg off the outer poles, r 1.5-5.25, 60 deg apart in longitude so they do not stand in line; second run with the distances swapped round. 300 tu settled + 600 measured. Read with mapforce.py --far. cfm94.
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm94.exe
O=../reference/tc105
P=$O/progress_estelle_f.txt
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
REST="CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2"
ORB="CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2"
heavy() { n=$1; shift; free $n CFM_C_SEED=1 "$ORB" CFM_D_LOG=400 CFM_D_MASS=4.76e7 CFM_D_INERTIA=1.904e7 CFM_D_LSPIN=5.95e6 CFM_D_STEPS=50000 CFM_D_VEL="0,0,0;0,0.00279,0;0,-0.00279,0;0,0,0" "$@"; }
fz() { n=$1; shift; go $n CFM_C_SEED=1 CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0" CFM_D_INTAKE_N=deflect0.465 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2" CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_STEPS=${ST:-20000} "$@"; }
wide() { n=$1; shift; free $n CFM_D_INTAKE_N=deflect0.465 CFM_D_LOG=400 CFM_D_CALWARMT=150 CFM_D_CALT=100 CFM_D_STEPS=100000 CFM_D_SWIRL=0.21 "$ORB" "CFM_D_VEL=0,0,0;0,0.0107,0;0,-0.0107,0;0,0,0" "$@"; }
he() { n=$1; z=$2; shift 2; wide $n CFM_F_RD=6 CFM_F_PAIR=pnnpee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0,0,-$z;0,0,$z" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,-1" "CFM_D_VEL=0,0,0;0,0.0107,0;0,-0.0107,0;0,0,0;0,0,0;0,0,0" "CFM_D_FSELF=neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0;electron:0,0,0,0,0,0" CFM_D_ME=1620 CFM_D_BOUNCE=0.5 CFM_D_LOG=50 CFM_D_STEPS=${ST:-5000} "$@"; }
mp() { n=$1; shift; wide $n CFM_F_RD=6 CFM_D_FREEZE=1 "CFM_D_FSELF=neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0;electron:0,0,0,0,0,0" CFM_D_ME=1620 CFM_C_SEED=2 CFM_D_LOG=1000 CFM_D_STEPS=5000 "$@"; }
mp q105_f1_far_re0.2 CFM_F_RD=8 CFM_D_STEPS=10000 CFM_F_PAIR=pnnpeeeeeeeeeeee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;1.294,0.747,2.131;0.000,2.241,2.196;-2.588,1.494,2.261;-3.235,-1.868,2.327;-0.000,-4.483,2.392;4.529,-2.615,2.458;2.588,1.494,-2.261;0.000,3.736,-2.327;-3.882,2.241,-2.392;-4.529,-2.615,-2.458;-0.000,-1.494,-2.131;1.941,-1.121,-2.196" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.2
mp q105_f2_far_re0.2 CFM_F_RD=8 CFM_D_STEPS=10000 CFM_F_PAIR=pnnpeeeeeeeeeeee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;3.235,1.868,2.327;0.000,4.483,2.392;-4.529,2.615,2.458;-1.294,-0.747,2.131;-0.000,-2.241,2.196;2.588,-1.494,2.261;4.529,2.615,-2.458;0.000,1.494,-2.131;-1.941,1.121,-2.196;-2.588,-1.494,-2.261;-0.000,-3.736,-2.327;3.882,-2.241,-2.392" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.2
echo "ALL DONE $(date)" >> $P
