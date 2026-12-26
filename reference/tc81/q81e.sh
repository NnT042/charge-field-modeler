#!/bin/bash
# Doc 15.80 (ESTELLE, 2026-12-26): what drives the turning torque (protons turned over, even field), and free sandwiches released from a settled field. ISABELLE has the rest (scripts/isabelle/queue81).
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm79.exe
O=../reference/tc81
P=$O/progress_estelle.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
# Wait for the q80 list to finish first.
until grep -q "ALL DONE" ../reference/tc80/progress_estelle.txt; do sleep 60; done
echo "START $(date)" > $P
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_LOG=833 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off "CFM_D_FSELF=neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_FREEZE=1
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
go q81_e1_pflip_s3 CFM_C_SEED=3 CFM_D_STEPS=10000 "CFM_D_AXES=0,0,-1;0,0,1;0,0,-1;0,0,-1"
go q81_e2_phi50_s3 CFM_C_SEED=3 CFM_D_STEPS=10000 CFM_I_PHI=0.5
unset CFM_D_FREEZE
go q81_e3_hold900_s1 CFM_C_SEED=1 CFM_D_LOG=167 CFM_D_FSELF="neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_SHAPE=trace CFM_D_FIXT=900 CFM_D_STEPS=12000
go q81_e4_hold900_s2 CFM_C_SEED=2 CFM_D_LOG=167 CFM_D_FSELF="neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_MASS=7e6 CFM_D_INERTIA=2.8e6 CFM_D_LSPIN=8.75e5 CFM_D_SHAPE=trace CFM_D_FIXT=900 CFM_D_STEPS=12000
echo "ALL DONE $(date)" >> $P
