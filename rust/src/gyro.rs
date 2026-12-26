//! Turning a driven spinning body (doc §15.90).
//!
//! Angular momentum L = L_s a + I w_perp: `L_s` along the body's axis a is held
//! by its driven inner spins, `I` is the inertia about any line across it.
//! With no torque L stays put and the axis circles round it at |L| / I: the
//! exact motion of a symmetric top.

use glam::{DQuat, DVec3};

/// Turn a body for `dt` with no torque (torques change `l` before the call).
/// Exact: the axis moves on its circle round L, so the wobble neither grows
/// nor dies. Returns the new pose and L (its part along the new axis set to
/// `l_spin`).
pub fn turn(q: DQuat, l: DVec3, inertia: f64, l_spin: f64, dt: f64) -> (DQuat, DVec3) {
    let a = q * DVec3::Z;
    let len = l.length();
    let perp = l - a * l.dot(a);
    if perp.length() <= 0.0 || len <= 0.0 {
        return (q, perp + a * l_spin);
    }
    let a2 = DQuat::from_axis_angle(l / len, len / inertia * dt) * a;
    // The shortest turn that takes a to a2: no roll about the body's own axis
    // (its inner spins are driven, not turned here).
    let c = a.cross(a2);
    let s = c.length();
    let q2 = if s > 0.0 { (DQuat::from_axis_angle(c / s, s.atan2(a.dot(a2))) * q).normalize() } else { q };
    let a2 = q2 * DVec3::Z;
    (q2, l - a2 * l.dot(a2) + a2 * l_spin)
}

/// The rule used until 2026-12-26 (`CFM_D_TURN=old`, to repeat old runs): a
/// plain forward step about w_perp. Each step makes the wobble bigger by
/// (1 + (L_s dt / I)^2 / 2), so it grows by itself with a time constant of
/// 2 I^2 / (L_s^2 dt): 341 time units at L_s / I = 0.3125, dt = 0.06.
pub fn turn_old(q: DQuat, l: DVec3, inertia: f64, l_spin: f64, dt: f64) -> (DQuat, DVec3) {
    let a = q * DVec3::Z;
    let w = (l - a * l.dot(a)) / inertia;
    let ang = w.length() * dt;
    let q2 = if ang > 0.0 { (DQuat::from_axis_angle(w / w.length(), ang) * q).normalize() } else { q };
    let a2 = q2 * DVec3::Z;
    (q2, l - a2 * l.dot(a2) + a2 * l_spin)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn wobble(q: DQuat, l: DVec3) -> f64 {
        let a = q * DVec3::Z;
        (l - a * l.dot(a)).length()
    }

    /// Free wobble over 1200 time units with the He4 runs' values.
    fn growth(f: fn(DQuat, DVec3, f64, f64, f64) -> (DQuat, DVec3), start: f64) -> f64 {
        let (inertia, l_s, dt) = (2.8e6, 8.75e5, 0.06);
        let mut q = DQuat::from_rotation_x(0.3);
        let mut l = q * DVec3::Z * l_s + q * DVec3::X * start;
        for _ in 0..20000 {
            (q, l) = f(q, l, inertia, l_s, dt);
        }
        wobble(q, l) / start
    }

    #[test]
    fn free_wobble_neither_grows_nor_dies() {
        for start in [1.0, 1e3, 1e5] {
            let g = growth(turn, start);
            assert!((g - 1.0).abs() < 1e-3, "start {start}: grew by {g}");
        }
    }

    #[test]
    fn the_old_rule_makes_wobble_from_nothing() {
        let g = growth(turn_old, 1e3);
        assert!((g.ln() - 1200.0 / 341.3).abs() < 0.1, "grew by {g}");
    }

    #[test]
    fn a_steady_torque_makes_the_axis_circle_at_torque_over_spin() {
        // Constant torque of fixed size, always across the axis and z (gravity
        // on a top): the axis circles z at T / (L_s sin tilt).
        let (inertia, l_s, dt, t0) = (2.8e6, 8.75e5, 0.06, 300.0);
        let tilt: f64 = 0.3;
        let mut q = DQuat::from_rotation_y(tilt);
        let mut l = q * DVec3::Z * l_s;
        let n = 20000;
        for _ in 0..n {
            let a = q * DVec3::Z;
            l += DVec3::Z.cross(a).normalize() * t0 * dt;
            (q, l) = turn(q, l, inertia, l_s, dt);
        }
        let a = q * DVec3::Z;
        let want = t0 / (l_s * tilt.sin()) * n as f64 * dt;
        let got = a.y.atan2(a.x);
        assert!((got - want).abs() < 0.05 * want, "turned {got}, want {want}");
        assert!((a.z.acos() - tilt).abs() < 0.01, "tilt {}", a.z.acos());
    }
}
