#!/bin/bash
# Doc 15.93 (ESTELLE, 2026-12-29): do more photons (smaller knocks) keep a radius 0.2 electron in the ring? As q105_r1, at density 8000 (radius 6) and 13800 (radius 5), every body scaled with the density, two seeds each, up to 600 tu. Read with electrons.py and ring.py. cfm94.
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm94.exe
O=../reference/tc105
P=$O/progress_estelle_s.txt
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
ST=10000 he q105_s1_he_ring58_re0.2_na13800_s1 3.3 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0,-1.060,-2.662;0,1.060,2.662" CFM_D_RE=0.2 CFM_F_RD=5 CFM_C_NA=13800 CFM_D_MASS=1.2075e7 CFM_D_INERTIA=4.83e6 CFM_D_LSPIN=1.509e6 CFM_D_ME=6555 CFM_C_SEED=1
ST=10000 he q105_s2_he_ring58_re0.2_na8000_s2 3.3 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0,-1.060,-2.662;0,1.060,2.662" CFM_D_RE=0.2 CFM_F_RD=6 CFM_C_NA=8000 CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_ME=3800 CFM_C_SEED=2
ST=10000 he q105_s3_he_ring58_re0.2_na13800_s2 3.3 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0,-1.060,-2.662;0,1.060,2.662" CFM_D_RE=0.2 CFM_F_RD=5 CFM_C_NA=13800 CFM_D_MASS=1.2075e7 CFM_D_INERTIA=4.83e6 CFM_D_LSPIN=1.509e6 CFM_D_ME=6555 CFM_C_SEED=2
ST=10000 he q105_s4_he_ring58_re0.2_na8000_s3 3.3 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2;0,-1.060,-2.662;0,1.060,2.662" CFM_D_RE=0.2 CFM_F_RD=6 CFM_C_NA=8000 CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_ME=3800 CFM_C_SEED=3
echo "ALL DONE $(date)" >> $P
