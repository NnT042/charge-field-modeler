# Whole minutes since the last keyboard or mouse input in this session.
Add-Type @"
using System; using System.Runtime.InteropServices;
public struct LII { public uint cbSize; public uint dwTime; }
public static class Idle { [DllImport("user32.dll")] public static extern bool GetLastInputInfo(ref LII p);
  public static uint Min() { LII p = new LII(); p.cbSize = 8; GetLastInputInfo(ref p); return unchecked((uint)Environment.TickCount - p.dwTime) / 60000; } }
"@
[Idle]::Min()
