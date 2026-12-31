# Writes tc110/q110e.sh from an ISABELLE stack job, so the settings are the same line for line; only the spin push and the seed differ.
import re
c = open('scripts/isabelle/queue109/q109_1_free_stack_d2.3_s2.cmd').read()
kv = [m for m in re.findall(r'^set (CFM_\w+)=(.*?)\s*$', c, re.M) if m[0] not in ('CFM_PAUSE_FILE', 'CFM_C_SEED', 'CFM_D_SWIRL')]
s = '''#!/bin/bash
# Doc 15.95 (ESTELLE): two free stacked alphas as q109_1 / q109_2, spin push 0.19 instead of 0.21. cfm96. Respects the cfm_pause file. Starts no new run if Windows logged a storage error in the last 15 min.
export PATH=/usr/bin:/bin:$PATH
cd /c/Users/nnt04/Project/charge-field-modeler/rust
B=C:/Users/nnt04/AppData/Local/Temp/claude/s/567684597370/scratchpad/cfm96.exe
O=../reference/tc110
P=$O/progress_estelle_110.txt
PS=/c/Windows/System32/WindowsPowerShell/v1.0/powershell.exe
echo "START $(date)" >> $P
''' + ''.join(f'export {k}="{v}"\n' for k, v in kv) + '''go() {
  n=$1; shift
  e=$($PS -NoProfile -Command "(Get-WinEvent -FilterHashtable @{LogName='System';ProviderName='disk','UASPStor','Ntfs','Microsoft-Windows-Ntfs';Level=1,2,3;StartTime=(Get-Date).AddMinutes(-15)} -ErrorAction SilentlyContinue | Measure-Object).Count" | tr -d '\\r')
  if [ "${e:-0}" -gt 0 ]; then echo "$n SKIPPED, $e storage errors in the last 15 min $(date)" >> $P; return; fi
  ( export "$@"; $B --ignored --nocapture --exact gpu::dsmc::shell_gates::report_deuteron > $O/$n.txt 2>&1; echo "$n done rc=$? $(date)" >> $P )
}
go q110_e1_free_stack_k0.19_s2 CFM_C_SEED=2 CFM_D_SWIRL=0.19
go q110_e2_free_stack_k0.19_s1 CFM_C_SEED=1 CFM_D_SWIRL=0.19
echo "ALL DONE $(date)" >> $P
'''
import os; os.makedirs('reference/tc110', exist_ok=True)
open('reference/tc110/q110e.sh', 'w', newline='\n').write(s)
