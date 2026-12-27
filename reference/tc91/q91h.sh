#!/bin/bash
# Doc 15.91 (ESTELLE, 2026-12-27): can a stream along the axis turn the neutron pair like a fan (solidlight.pdf, graphene.pdf: the ambient field spins the nucleus up)? Frozen, radius 6, neutrons at r 1.5, opening 0.465, seed 1, 1200 tu. cfm91. h1 stream 0.1 c along +z, neutrons upright; h2 neutrons pitched 30 deg like fan blades, no stream; h3 both; h4 both, stream 0.02 c.
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm91.exe
O=../reference/tc91
P=$O/progress_estelle_h.txt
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
PITCH="CFM_D_AXES=0,0,1;0,0.5,0.8660254;0,0.5,-0.8660254;0,0,1"
fz ${T}q91_h1_wind01 CFM_D_WIND=0,0,0.1
fz ${T}q91_h2_pitch30 "$PITCH"
fz ${T}q91_h3_pitch30_wind01 "$PITCH" CFM_D_WIND=0,0,0.1
fz ${T}q91_h4_pitch30_wind002 "$PITCH" CFM_D_WIND=0,0,0.02
echo "ALL DONE $(date)" >> $P
