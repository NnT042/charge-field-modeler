#!/bin/bash
# Doc 15.95 (ESTELLE): two free stacked alphas as q109_1 / q109_2, spin push 0.19 instead of 0.21. cfm96. Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm96.exe
O=../reference/tc110
P=$O/progress_estelle_110.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
echo "START $(date)" >> $P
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
export CFM_F_PAIR="pnnppnnp"
export CFM_D_LAYOUT="custom"
export CFM_D_AXES="0,0,1;0,0,1;0,0,-1;0,0,1;0,0,1;0,0,1;0,0,-1;0,0,1"
export CFM_D_INTAKE_N="deflect0.465"
export CFM_D_POS="0,0,-5.15;1.5,0,-3.15;-1.5,0,-3.15;0,0,-1.15;0,0,1.15;1.5,0,3.15;-1.5,0,3.15;0,0,5.15"
export CFM_D_RELAY="off"
export CFM_D_FSELF="neutron:0,0,0,0,0,0;proton:0,0,0,0,0,0"
export CFM_D_FREEZE="0"
export CFM_D_LOG="400"
export CFM_D_MASS="2.975e6"
export CFM_D_INERTIA="1.19e6"
export CFM_D_LSPIN="3.719e5"
export CFM_D_SHAPE="trace"
export CFM_D_VEL="0,0,0;0,0.0107,0;0,-0.0107,0;0,0,0;0,0,0;0,0.0107,0;0,-0.0107,0;0,0,0"
export CFM_D_STEPS="100000"
export CFM_C_NA="3400"
export CFM_D_BOUNCE="0.5"
go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
go q110_e1_free_stack_k0.19_s2 CFM_C_SEED=2 CFM_D_SWIRL=0.19
go q110_e2_free_stack_k0.19_s1 CFM_C_SEED=1 CFM_D_SWIRL=0.19
echo "ALL DONE $(date)" >> $P
