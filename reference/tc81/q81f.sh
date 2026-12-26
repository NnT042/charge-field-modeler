#!/bin/bash
# Doc 15.81 (ESTELLE, 2026-12-26): inward push on the neutrons against their distance, proton output as it is now. The 30 degree runs are on ISABELLE (scripts/isabelle/queue81/q81_5*).
# Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm81.exe
O=../reference/tc81
P=$O/progress_estelle_f.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
# Wait for the q81e list to finish first.
until grep -q "ALL DONE" ../reference/tc81/progress_estelle.txt; do sleep 60; done
echo "START $(date)" > $P
export CFM_D_INTAKE=ball CFM_D_COPIES=64 CFM_D_POLAR=through CFM_D_BEAM=0.222 CFM_C_DT=0.06 CFM_F_RD=6 CFM_D_FIXT=150 CFM_D_LOG=833 CFM_C_LAMBDA=0.3 CFM_C_H=0.25 CFM_P_MIX=1,1,1,1 CFM_P_INNER=random CFM_P_SIZE=1 CFM_P_MASS=1 CFM_P_PREFILL=1 CFM_P_NORM=masspath CFM_P_CELLS=1 CFM_D_PIPE=p CFM_D_PIPE_DEG=90 CFM_D_PIPE_LANE=1 CFM_D_PIPE_FOCUS=1 CFM_D_PIPE_FOCUS_EDGE=-1 CFM_F_PAIR=pnnp CFM_D_LAYOUT=custom "CFM_D_AXES=0,0,1;0,0,1;0,0,-1;0,0,1" CFM_D_INTAKE_N=deflect0.5 "CFM_D_POS=0,0,-2;1,0,0;-1,0,0;0,0,2" CFM_D_RELAY=off "CFM_D_FSELF=neutron:0,0,82,0,0,0;proton:0,0,13,0,0,0" CFM_D_FREEZE=1
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
go q81_f1_off_r1p5 CFM_C_SEED=1 CFM_D_STEPS=3333 "CFM_D_POS=0,0,-2;1.5,0,0;-1.5,0,0;0,0,2"
go q81_f2_off_r2 CFM_C_SEED=1 CFM_D_STEPS=3333 "CFM_D_POS=0,0,-2;2,0,0;-2,0,0;0,0,2"
go q81_f3_off_r3 CFM_C_SEED=1 CFM_D_STEPS=3333 "CFM_D_POS=0,0,-2;3,0,0;-3,0,0;0,0,2"
echo "ALL DONE $(date)" >> $P
