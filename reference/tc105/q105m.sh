#!/bin/bash
# Doc 15.93 (ESTELLE, 2026-12-29): force map for an electron round the outer poles: everything held, 8-12 electrons round a frozen alpha or a lone proton, 300 tu settled + 300 measured, read with mapforce.py. cfm94.
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm94.exe
O=../reference/tc105
P=$O/progress_estelle_m.txt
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
mp q105_m1_alpha_r1.2_re0.05 CFM_F_PAIR=pnnpeeeeeeeeeeee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0.000,0.000,3.200;-0.147,0.147,3.182;-0.290,-0.290,3.128;0.487,-0.487,2.983;0.388,0.833,2.771;-1.051,0.490,2.311;0.000,0.000,-3.200;-0.147,0.147,-3.182;-0.290,-0.290,-3.128;0.487,-0.487,-2.983;0.388,0.833,-2.771;-1.051,0.490,-2.311" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.05
mp q105_m2_lone_p_r1.2_re0.05 CFM_F_PAIR=peeeeeeeeeeee "CFM_D_POS=0,0,0;0.000,0.000,1.200;-0.147,0.147,1.182;-0.290,-0.290,1.128;0.487,-0.487,0.983;0.388,0.833,0.771;-1.051,0.490,0.311;0.000,0.000,-1.200;-0.147,0.147,-1.182;-0.290,-0.290,-1.128;0.487,-0.487,-0.983;0.388,0.833,-0.771;-1.051,0.490,-0.311" "CFM_D_AXES=0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.05
mp q105_m3_alpha_r1.3_re0.2 CFM_F_PAIR=pnnpeeeeeeee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0.000,0.000,3.300;-0.388,0.388,3.178;-0.650,-0.650,2.919;0.864,-0.864,2.445;0.000,0.000,-3.300;-0.388,0.388,-3.178;-0.650,-0.650,-2.919;0.864,-0.864,-2.445" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.2
mp q105_m4_lone_p_r1.3_re0.2 CFM_F_PAIR=peeeeeeee "CFM_D_POS=0,0,0;0.000,0.000,1.300;-0.388,0.388,1.178;-0.650,-0.650,0.919;0.864,-0.864,0.445;0.000,0.000,-1.300;-0.388,0.388,-1.178;-0.650,-0.650,-0.919;0.864,-0.864,-0.445" "CFM_D_AXES=0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.2
mp q105_m5_alpha_r1.6_re0.05 CFM_F_PAIR=pnnpeeeeeeeeeeee "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0.000,0.000,3.600;-0.196,0.196,3.576;-0.387,-0.387,3.504;0.649,-0.649,3.311;0.518,1.111,3.028;-1.401,0.653,2.414;0.000,0.000,-3.600;-0.196,0.196,-3.576;-0.387,-0.387,-3.504;0.649,-0.649,-3.311;0.518,1.111,-3.028;-1.401,0.653,-2.414" "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1;0,0,1" "CFM_D_VEL=0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0;0,0,0" CFM_D_RE=0.05
echo "ALL DONE $(date)" >> $P
