#!/bin/bash
# Doc 15.82 (ESTELLE, 2026-12-26): frozen sandwich on the repaired field (spin and momentum kept, 300 tu to settle), seed 3, protons as before and turned over. ISABELLE has seeds 1 and 2 (scripts/isabelle/queue83).
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm86.exe
O=../reference/tc83
P=$O/progress_estelle.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
echo "START $(date)" > $P
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=300 CFM_D_LOG=833 CFM_C_LAMBDA=0.9 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off "CFM_D_FSELF=neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_FREEZE=1
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
export CFM_D_STEPS=3333 CFM_D_ORDER=833
go q83_e1_sand_s3 CFM_C_SEED=3
go q83_e2_pflip_s3 CFM_C_SEED=3 "CFM_D_AXES=0,0,-1;0,0,1;0,0,-1;0,0,-1"
echo "ALL DONE $(date)" >> $P
