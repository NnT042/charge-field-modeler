# CFM job runner for ISABELLE. Runs C:\cfm\queue\*.cmd in name order, one at
# a time, and stops when the queue is empty. Each job is a .cmd that sets its
# settings and runs C:\cfm\cfmNN.exe; a line "rem minutes=NN" gives its length.
# Before each job it asks cfm_guard.exe (guard_check; a copy of the newest
# engine) whether the GPU may be used: no pause file, none of the listed
# programs open (Genshin and its launcher, Final Fantasy XIV, the Second Life
# viewers), and 30 minutes without mouse or keyboard and with the screen off
# (user, 2026-12-30). The engine watches the same rules during the job: it
# sleeps in place while someone is at the desk, and gives way (exit 75, stays
# queued, runs again) when a listed program opens. Engines before cfm96 do not
# know these rules, so jobs that name one are put aside in C:\cfm\refused.
# -NotBefore 'yyyy-MM-dd HH:mm' (local time): start no job until then.
param([string]$root = 'C:\cfm', [string]$NotBefore = '')
$oldest = 96
$mutex = $null
try { $mutex = New-Object System.Threading.Mutex($false, 'Global\cfm_runner') } catch { $mutex = New-Object System.Threading.Mutex($false, 'cfm_runner') }
if (-not $mutex.WaitOne(0)) { exit 0 }   # another runner is already going
function Log($m) { Add-Content "$root\runner.log" ("{0}  {1}" -f (Get-Date -Format 'yyyy-MM-dd HH:mm:ss'), $m) }
$env:CFM_PAUSE_FILE = "$root\pause\cfm_pause"
New-Item -ItemType Directory -Force "$root\queue", "$root\done", "$root\out", "$root\refused" | Out-Null
Log "runner started"
if ($NotBefore) {
    $from = [datetime]::ParseExact($NotBefore, 'yyyy-MM-dd HH:mm', [Globalization.CultureInfo]::InvariantCulture)
    if ((Get-Date) -lt $from) {
        Log "nothing starts before $NotBefore"
        while (($left = ($from - (Get-Date)).TotalSeconds) -gt 0) { Start-Sleep -Seconds ([math]::Min(30, [math]::Ceiling($left))) }
        Log "it is $NotBefore, going on"
    }
}
$waiting = $null
while ($true) {
    $job = Get-ChildItem "$root\queue\*.cmd" | Sort-Object Name | Select-Object -First 1
    if (-not $job) { break }
    $engines = @(Select-String -Path $job.FullName -Pattern '\\cfm(\d*)[a-z]*\.exe' -AllMatches | ForEach-Object { $_.Matches } | ForEach-Object { [int]("0" + $_.Groups[1].Value) })
    if (-not $engines -or ($engines | Measure-Object -Minimum).Minimum -lt $oldest) {
        Log "refused $($job.BaseName): needs engine cfm$oldest or newer (older ones do not stand down for people at the desk)"
        Move-Item -Force $job.FullName "$root\refused\"
        continue
    }
    $need = 110
    $m = Select-String -Path $job.FullName -Pattern 'rem minutes=(\d+)' | Select-Object -First 1
    if ($m) { $need = [int]$m.Matches[0].Groups[1].Value }
    $env:CFM_GUARD_NEED_MIN = "$need"
    $chk = & "$root\cfm_guard.exe" guard_check --ignored --nocapture --exact gpu::dsmc::guard::tests::guard_check 2>$null
    $ok = ($LASTEXITCODE -eq 0)
    $env:CFM_GUARD_NEED_MIN = $null
    if (-not $ok) {
        $why = "$(($chk | Select-String '^blocked' | Select-Object -First 1).Line)"
        $kind = ($why -replace '\d+', '#')
        if ($kind -ne $waiting) { Log "waiting ($($job.BaseName)): $why"; $waiting = $kind }
        Start-Sleep -Seconds 60
        continue
    }
    $waiting = $null
    Log "start $($job.BaseName) (about $need min)"
    cmd /c "`"$($job.FullName)`""
    $code = $LASTEXITCODE
    if ($code -eq 75) {
        Log "gave way: $($job.BaseName), will run again"
        Start-Sleep -Seconds 60
        continue
    }
    Move-Item -Force $job.FullName "$root\done\"
    Log "done $($job.BaseName) exit $code"
}
Log "queue empty, runner stopped"
$mutex.ReleaseMutex()
