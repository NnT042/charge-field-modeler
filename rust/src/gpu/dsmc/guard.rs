//! GPU courtesy rules: when a running simulation must leave the GPU alone.
//!
//! - Pause file: while any listed file exists the run sleeps in place and
//!   resumes when it is gone. Files: `cfm_pause` in the project root, or the
//!   `;`-separated paths in CFM_PAUSE_FILE.
//! - Programs and hours: while a listed program runs, or inside a weekly time
//!   window, the run gives up (exit code `YIELD_EXIT`, freeing the GPU
//!   memory; a runner starts it again later) or sleeps in place
//!   (CFM_GUARD_ACTION=pause). Checked every 64th step.
//! - Someone at the desk: any mouse or keyboard input, or the screen being
//!   on, makes the run sleep in place (GPU idle, memory kept, no progress
//!   lost) until the machine has been quiet for a set time. Checked before
//!   every step, so it takes hold within a fraction of a second, normally
//!   before a program that was just clicked has opened. Only the TIME of the
//!   last input is read, never what it was. The quiet time also counts from
//!   the last moment a listed program was seen (games played on a gamepad
//!   leave no input time).
//!
//! Built in for the borrowed machine ISABELLE, and not to be switched off
//! there (user, 2026-12-30): Genshin Impact and its launcher, Final Fantasy
//! XIV, the Second Life viewers, and 30 quiet minutes with the screen off.
//! Any machine can add more: CFM_GUARD_HOURS = "1-5,07:00-17:00" (days
//! 0 = Sunday .. 6, local time), CFM_GUARD_PROCS = "a.exe;b*" (a trailing *
//! matches any ending), CFM_GUARD_QUIET_MIN = minutes, CFM_GUARD_SCREEN = 1.

/// Exit code of a run that gave way to a guard (EX_TEMPFAIL).
pub const YIELD_EXIT: i32 = 75;

#[derive(Clone, Debug, PartialEq)]
pub struct Hours {
    pub day_from: u32,
    pub day_to: u32,
    pub min_from: u32,
    pub min_to: u32,
}

#[derive(Clone, Debug, Default)]
pub struct Rules {
    pub hours: Vec<Hours>,
    pub procs: Vec<String>,
    /// Seconds without input before the GPU may be used (0 = rule off).
    pub quiet_s: u32,
    /// Also wait for the screen to be off.
    pub screen: bool,
}

/// Programs that must have ISABELLE to themselves.
const ISABELLE_PROCS: [&str; 10] = [
    "GenshinImpact.exe",
    "YuanShen.exe",
    "HYP.exe",
    "ffxiv*",
    "XIVLauncher*",
    "SecondLife*",
    "Firestorm*",
    "CatznipViewer*",
    "GenesisViewer*",
    "Alchemy*",
];
const ISABELLE_QUIET_S: u32 = 30 * 60;

/// "1-5,07:00-17:00" -> days 1..=5, minutes 420..1020.
pub fn parse_hours(s: &str) -> Option<Hours> {
    let (days, times) = s.split_once(',')?;
    let (d0, d1) = days.trim().split_once('-')?;
    let (t0, t1) = times.trim().split_once('-')?;
    let hm = |t: &str| -> Option<u32> {
        let (h, m) = t.trim().split_once(':')?;
        Some(h.parse::<u32>().ok()? * 60 + m.parse::<u32>().ok()?)
    };
    Some(Hours { day_from: d0.trim().parse().ok()?, day_to: d1.trim().parse().ok()?, min_from: hm(t0)?, min_to: hm(t1)? })
}

/// The rules in force on `host` with the given extra settings.
pub fn rules_for(host: &str, extra_hours: &str, extra_procs: &str) -> Rules {
    let mut r = Rules::default();
    if host.eq_ignore_ascii_case("ISABELLE") {
        r.procs.extend(ISABELLE_PROCS.iter().map(|p| p.to_string()));
        r.quiet_s = ISABELLE_QUIET_S;
        r.screen = true;
    }
    r.hours.extend(extra_hours.split(';').filter_map(parse_hours));
    r.procs.extend(extra_procs.split(';').map(|p| p.trim().to_string()).filter(|p| !p.is_empty()));
    r
}

/// Is (weekday 0 = Sunday, minute of the day) inside a window?
pub fn in_hours(h: &[Hours], weekday: u32, minute: u32) -> bool {
    h.iter().any(|w| weekday >= w.day_from && weekday <= w.day_to && minute >= w.min_from && minute < w.min_to)
}

/// Minutes from (weekday, minute) until the next guarded window opens (0
/// when inside one); None when there are no windows.
pub fn minutes_until_hours(h: &[Hours], weekday: u32, minute: u32) -> Option<u32> {
    if h.is_empty() {
        return None;
    }
    (0..7 * 24 * 60).find(|&d| {
        let t = minute + d;
        in_hours(h, (weekday + t / (24 * 60)) % 7, t % (24 * 60))
    })
}

/// Which program in a `tasklist /FO CSV /NH` listing matches one of `procs`
/// (whole name, or the start of it for an entry ending in `*`).
pub fn proc_running(procs: &[String], tasklist_csv: &str) -> Option<String> {
    let pats: Vec<String> = procs.iter().map(|p| p.to_ascii_lowercase()).collect();
    tasklist_csv.lines().filter_map(|l| l.trim_start().strip_prefix('"')?.split('"').next()).find_map(|name| {
        let low = name.to_ascii_lowercase();
        let hit = pats.iter().any(|p| match p.strip_suffix('*') {
            Some(start) => low.starts_with(start),
            None => low == *p,
        });
        hit.then(|| name.to_string())
    })
}

/// Seconds since the last input, from two millisecond tick counts that wrap
/// at 2^32. A last input that lies "ahead" of now (read in between) is 0.
pub fn idle_seconds(now: u32, last: u32) -> u32 {
    let d = now.wrapping_sub(last);
    if d > u32::MAX / 2 {
        0
    } else {
        d / 1000
    }
}

/// Why someone counts as being at the desk, if they do. `screen_on` None =
/// could not be told, which counts as on.
pub fn at_desk(r: &Rules, idle_s: u32, screen_on: Option<bool>, busy_age_s: Option<u64>) -> Option<String> {
    if r.quiet_s == 0 {
        return None;
    }
    if idle_s < r.quiet_s {
        return Some(format!("mouse or keyboard used {} min ago", idle_s / 60));
    }
    if let Some(age) = busy_age_s.filter(|&a| a < r.quiet_s as u64) {
        return Some(format!("a listed program was open {} min ago", age / 60));
    }
    match screen_on {
        _ if !r.screen => None,
        Some(false) => None,
        Some(true) => Some("the screen is on".to_string()),
        None => Some("cannot tell whether the screen is on".to_string()),
    }
}

/// Seconds since the last mouse or keyboard input in any session. The runner
/// lives in session 0, where GetLastInputInfo sees nothing, so this reads the
/// system-wide time Windows keeps in the page it shares with every process
/// (KUSER_SHARED_DATA.LastSystemRITEventTickCount, ntddk.h, offset 0x2E4).
#[cfg(windows)]
fn input_idle_s() -> u32 {
    #[link(name = "kernel32")]
    extern "system" {
        fn GetTickCount() -> u32;
    }
    // SAFETY: the shared page is mapped readable at this fixed address in
    // every Windows process.
    unsafe {
        let last = std::ptr::read_volatile(0x7FFE_02E4 as *const u32);
        idle_seconds(GetTickCount(), last)
    }
}

#[cfg(not(windows))]
fn input_idle_s() -> u32 {
    u32::MAX
}

/// Is the screen on (or dimmed)? Windows reports it to a callback, once at
/// registration and then at every change; None until it has.
#[cfg(windows)]
fn screen_on() -> Option<bool> {
    use std::ffi::c_void;
    use std::sync::atomic::{AtomicU32, Ordering};
    static STATE: AtomicU32 = AtomicU32::new(u32::MAX);
    static START: std::sync::Once = std::sync::Once::new();
    #[repr(C)]
    struct Subscribe {
        callback: unsafe extern "system" fn(*mut c_void, u32, *mut c_void) -> u32,
        context: *mut c_void,
    }
    // GUID_CONSOLE_DISPLAY_STATE 6fe69556-704a-47a0-8f24-c28d936fda47.
    #[repr(C)]
    struct Guid(u32, u16, u16, [u8; 8]);
    static DISPLAY: Guid = Guid(0x6fe6_9556, 0x704a, 0x47a0, [0x8f, 0x24, 0xc2, 0x8d, 0x93, 0x6f, 0xda, 0x47]);
    #[link(name = "powrprof")]
    extern "system" {
        fn PowerSettingRegisterNotification(g: *const Guid, flags: u32, to: *const Subscribe, h: *mut *mut c_void) -> u32;
    }
    // POWERBROADCAST_SETTING: GUID (16 bytes), DataLength, Data[]. 0 = off,
    // 1 = on, 2 = dimmed.
    unsafe extern "system" fn changed(_: *mut c_void, _: u32, setting: *mut c_void) -> u32 {
        if !setting.is_null() {
            let v = std::ptr::read_unaligned((setting as *const u8).add(20) as *const u32);
            STATE.store(v, Ordering::Relaxed);
        }
        0
    }
    START.call_once(|| {
        let to = Subscribe { callback: changed, context: std::ptr::null_mut() };
        let mut h = std::ptr::null_mut();
        // SAFETY: valid pointers; 2 = DEVICE_NOTIFY_CALLBACK; the callback
        // lives as long as the process and is never unregistered.
        unsafe { PowerSettingRegisterNotification(&DISPLAY, 2, &to, &mut h) };
        for _ in 0..200 {
            if STATE.load(Ordering::Relaxed) != u32::MAX {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
    });
    match STATE.load(Ordering::Relaxed) {
        u32::MAX => None,
        v => Some(v != 0),
    }
}

#[cfg(not(windows))]
fn screen_on() -> Option<bool> {
    None
}

/// File whose date is the last moment a listed program was seen; next to the
/// binary, so that the runner's checks and the runs share it.
fn busy_stamp() -> Option<std::path::PathBuf> {
    Some(std::env::current_exe().ok()?.parent()?.join("guard_last_busy"))
}

fn busy_age_s() -> Option<u64> {
    let seen = std::fs::metadata(busy_stamp()?).ok()?.modified().ok()?;
    Some(seen.elapsed().map(|d| d.as_secs()).unwrap_or(0))
}

fn desk_here(r: &Rules) -> Option<String> {
    if r.quiet_s == 0 {
        return None;
    }
    at_desk(r, input_idle_s(), if r.screen { screen_on() } else { None }, busy_age_s())
}

#[cfg(windows)]
fn local_weekday_minute() -> Option<(u32, u32)> {
    #[repr(C)]
    #[derive(Default)]
    struct SystemTime {
        year: u16,
        month: u16,
        day_of_week: u16,
        day: u16,
        hour: u16,
        minute: u16,
        second: u16,
        millis: u16,
    }
    #[link(name = "kernel32")]
    extern "system" {
        fn GetLocalTime(t: *mut SystemTime);
    }
    let mut t = SystemTime::default();
    // SAFETY: GetLocalTime only writes the SYSTEMTIME it is handed.
    unsafe { GetLocalTime(&mut t) };
    Some((t.day_of_week as u32, t.hour as u32 * 60 + t.minute as u32))
}

#[cfg(not(windows))]
fn local_weekday_minute() -> Option<(u32, u32)> {
    None
}

fn tasklist() -> String {
    std::process::Command::new("tasklist")
        .args(["/FO", "CSV", "/NH"])
        .output()
        .map(|o| String::from_utf8_lossy(&o.stdout).into_owned())
        .unwrap_or_default()
}

fn pause_files() -> Vec<std::path::PathBuf> {
    match std::env::var("CFM_PAUSE_FILE") {
        Ok(s) if !s.trim().is_empty() => s.split(';').map(|p| std::path::PathBuf::from(p.trim())).collect(),
        _ => vec![std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("..").join("cfm_pause")],
    }
}

fn rules_here() -> Rules {
    let env = |k: &str| std::env::var(k).unwrap_or_default();
    let mut r = rules_for(&env("COMPUTERNAME"), &env("CFM_GUARD_HOURS"), &env("CFM_GUARD_PROCS"));
    // Settings can only make a built-in rule stricter.
    let quiet = env("CFM_GUARD_QUIET_MIN").trim().parse::<f64>().unwrap_or(0.0);
    r.quiet_s = r.quiet_s.max((quiet * 60.0) as u32);
    r.screen |= env("CFM_GUARD_SCREEN").trim() == "1";
    r
}

/// Why the GPU must be left alone right now, if it must: a pause file, the
/// time window, a guarded program, or someone at the desk.
pub fn blocked() -> Option<String> {
    if let Some(p) = pause_files().into_iter().find(|p| p.exists()) {
        return Some(format!("pause file {}", p.display()));
    }
    let rules = rules_here();
    if let Some(why) = guard_active(&rules).or_else(|| desk_here(&rules)) {
        return Some(why);
    }
    // CFM_GUARD_NEED_MIN: a run of that many minutes must end before the
    // next guarded window opens.
    let need: u32 = std::env::var("CFM_GUARD_NEED_MIN").ok().and_then(|q| q.trim().parse().ok()).unwrap_or(0);
    if need > 0 {
        if let Some((wd, min)) = local_weekday_minute() {
            if let Some(left) = minutes_until_hours(&rules.hours, wd, min) {
                if left < need {
                    return Some(format!("guarded hours start in {left} min, the run needs {need}"));
                }
            }
        }
    }
    None
}

fn guard_active(r: &Rules) -> Option<String> {
    if let Some((wd, min)) = local_weekday_minute() {
        if in_hours(&r.hours, wd, min) {
            return Some(format!("guarded hours (weekday {wd}, {:02}:{:02})", min / 60, min % 60));
        }
    }
    if !r.procs.is_empty() {
        if let Some(p) = proc_running(&r.procs, &tasklist()) {
            if r.quiet_s > 0 {
                if let Some(f) = busy_stamp() {
                    let _ = std::fs::write(f, &p);
                }
            }
            return Some(format!("{p} is running"));
        }
    }
    None
}

/// Called before each step. Someone at the desk is looked for every time
/// (two memory reads), the rest on every 64th call.
pub fn wait_while_paused() {
    use std::sync::atomic::{AtomicU32, Ordering};
    static COUNT: AtomicU32 = AtomicU32::new(0);
    static RULES: std::sync::OnceLock<Rules> = std::sync::OnceLock::new();
    let rules = RULES.get_or_init(rules_here);
    let full = COUNT.fetch_add(1, Ordering::Relaxed) % 64 == 0;
    let stirred = rules.quiet_s > 0 && (input_idle_s() < rules.quiet_s || (rules.screen && screen_on() != Some(false)));
    if !full && !stirred {
        return;
    }
    let files = pause_files();
    let yield_now = std::env::var("CFM_GUARD_ACTION").map(|a| a != "pause").unwrap_or(true);
    let mut slept = false;
    loop {
        // Programs first: a game opened while the run is held must get the
        // GPU memory back as well.
        let reason = if let Some(why) = guard_active(rules) {
            if yield_now {
                eprintln!("yielding the GPU: {why}");
                println!("yielded: {why}");
                std::process::exit(YIELD_EXIT);
            }
            why
        } else if let Some(p) = files.iter().find(|p| p.exists()) {
            format!("pause file {}", p.display())
        } else if let Some(why) = desk_here(rules) {
            why
        } else {
            break;
        };
        if !slept {
            eprintln!("paused ({reason})");
            slept = true;
        }
        std::thread::sleep(std::time::Duration::from_secs(if rules.procs.is_empty() { 2 } else { 5 }));
    }
    if slept {
        eprintln!("resumed");
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn isabelle_rules_are_built_in() {
        let r = rules_for("isabelle", "", "");
        assert!(r.hours.is_empty());
        assert!(r.procs.iter().any(|p| p == "GenshinImpact.exe"));
        assert!(r.screen && r.quiet_s == 1800);
        let other = rules_for("ESTELLE", "", "");
        assert!(other.hours.is_empty() && other.procs.is_empty() && other.quiet_s == 0 && !other.screen);
    }

    #[test]
    fn school_hours_window() {
        let r = rules_for("ESTELLE", "1-5,07:00-17:00", "");
        // Monday 06:59 free, 07:00 guarded, 16:59 guarded, 17:00 free.
        assert!(!in_hours(&r.hours, 1, 6 * 60 + 59));
        assert!(in_hours(&r.hours, 1, 7 * 60));
        assert!(in_hours(&r.hours, 5, 16 * 60 + 59));
        assert!(!in_hours(&r.hours, 5, 17 * 60));
        // Saturday and Sunday are free all day.
        assert!(!in_hours(&r.hours, 6, 12 * 60));
        assert!(!in_hours(&r.hours, 0, 12 * 60));
    }

    #[test]
    fn time_left_before_the_window() {
        let r = rules_for("ESTELLE", "1-5,07:00-17:00", "");
        // Sunday 23:00 -> Monday 07:00 is 8 h; Friday 17:00 -> Monday 07:00 is 62 h.
        assert_eq!(minutes_until_hours(&r.hours, 0, 23 * 60), Some(8 * 60));
        assert_eq!(minutes_until_hours(&r.hours, 5, 17 * 60), Some(62 * 60));
        assert_eq!(minutes_until_hours(&r.hours, 3, 12 * 60), Some(0));
        assert_eq!(minutes_until_hours(&[], 3, 12 * 60), None);
    }

    #[test]
    fn extra_rules_parse() {
        let r = rules_for("ESTELLE", "0-6,22:30-23:00", "notepad.exe; Game.exe");
        assert_eq!(r.hours, vec![Hours { day_from: 0, day_to: 6, min_from: 1350, min_to: 1380 }]);
        assert_eq!(r.procs, vec!["notepad.exe".to_string(), "Game.exe".to_string()]);
        assert!(parse_hours("nonsense").is_none());
    }

    #[test]
    fn process_match_is_exact_and_caseless() {
        let procs = vec!["GenshinImpact.exe".to_string(), "YuanShen.exe".to_string()];
        let list = "\"System\",\"4\",\"Services\",\"0\",\"144 K\"\r\n\"genshinimpact.exe\",\"9912\",\"Console\",\"1\",\"3,201,144 K\"\r\n";
        assert_eq!(proc_running(&procs, list).as_deref(), Some("genshinimpact.exe"));
        let other = "\"NotGenshinImpact.exe\",\"1\",\"Console\",\"1\",\"1 K\"\r\n\"HYP.exe\",\"2\",\"Console\",\"1\",\"1 K\"\r\n";
        assert_eq!(proc_running(&procs, other), None);
    }

    #[test]
    fn isabelle_programs_match_and_everyday_ones_do_not() {
        let r = rules_for("ISABELLE", "", "");
        let row = |n: &str| format!("\"System\",\"4\",\"Services\",\"0\",\"144 K\"\r\n\"{n}\",\"9912\",\"Console\",\"1\",\"3,144 K\"\r\n");
        for n in ["HYP.exe", "ffxiv_dx11.exe", "ffxivboot64.exe", "ffxivupdater64.exe", "XIVLauncher.exe", "SecondLifeViewer.exe", "Firestorm-Releasex64.exe", "CatznipViewer_AVX2.exe", "GenesisViewer.exe", "AlchemyBeta.exe"] {
            assert_eq!(proc_running(&r.procs, &row(n)).as_deref(), Some(n));
        }
        for n in ["steam.exe", "chrome.exe", "HYPWorker.exe", "explorer.exe", "cfm96.exe", "my ffxiv.exe"] {
            assert_eq!(proc_running(&r.procs, &row(n)), None, "{n}");
        }
    }

    #[test]
    fn idle_time_survives_the_tick_wrap() {
        assert_eq!(idle_seconds(100_000, 40_000), 60);
        assert_eq!(idle_seconds(10_000, u32::MAX - 9_999), 20);
        assert_eq!(idle_seconds(5_000, 5_016), 0);
    }

    #[test]
    fn at_desk_needs_quiet_and_a_dark_screen() {
        let r = rules_for("ISABELLE", "", "");
        let quiet = 1800;
        assert_eq!(at_desk(&r, quiet, Some(false), None), None);
        assert_eq!(at_desk(&r, quiet, Some(false), Some(1800)), None);
        assert!(at_desk(&r, 1799, Some(false), None).is_some());
        assert!(at_desk(&r, quiet, Some(true), None).is_some());
        assert!(at_desk(&r, quiet, None, None).is_some());
        assert!(at_desk(&r, quiet, Some(false), Some(1799)).is_some());
        // Off unless asked for elsewhere.
        assert_eq!(at_desk(&rules_for("ESTELLE", "", ""), 0, Some(true), Some(0)), None);
    }

    /// Runner helper (no GPU): exits 0 when the GPU may be used now (and,
    /// with CFM_GUARD_NEED_MIN, for that many minutes), or YIELD_EXIT with
    /// the reason. `<exe> guard_check --ignored --nocapture`.
    #[test]
    #[ignore]
    fn guard_check() {
        match blocked() {
            Some(why) => {
                println!("blocked: {why}");
                std::process::exit(YIELD_EXIT);
            }
            None => println!("clear"),
        }
    }

    /// Watch the rules without a GPU: calls the per-step check every 90 ms
    /// for CFM_GUARD_WATCH_S seconds (default 30), as a run would.
    #[test]
    #[ignore]
    fn guard_watch() {
        let secs: u64 = std::env::var("CFM_GUARD_WATCH_S").ok().and_then(|q| q.parse().ok()).unwrap_or(30);
        let (t0, mut steps, mut worst) = (std::time::Instant::now(), 0u32, 0.0f64);
        println!("idle {} s, screen on {:?}, busy {:?}", input_idle_s(), screen_on(), busy_age_s());
        while t0.elapsed().as_secs() < secs {
            let t = std::time::Instant::now();
            wait_while_paused();
            let dt = t.elapsed().as_secs_f64();
            if dt > 1.0 {
                println!("{:6.1} s: held for {dt:.1} s", t0.elapsed().as_secs_f64());
            } else if steps % 64 != 0 {
                worst = worst.max(dt);
            }
            steps += 1;
            std::thread::sleep(std::time::Duration::from_millis(90));
        }
        println!("{steps} steps, slowest quick check {:.3} ms", worst * 1e3);
    }
}
