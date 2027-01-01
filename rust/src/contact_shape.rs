//! Doc §15.75 shaped hard contact (test knob `CFM_D_SHAPE=trace`, off by default).
//!
//! The deuteron harness's hard contact is a sphere of the envelope radius. A
//! contact force between spheres runs through both centres, so it can never put
//! a torque on either body. Mathis's alpha (stack.html) needs that torque: the
//! neutrons are "posts" that keep the spinning proton disks from turning, "and
//! they could not resist turning except by mechanical means".
//!
//! The body photons actually hit is the trace: the outer ball swept over its
//! inner spins. Sampled from `ShellBody` (see [`Washer::from_trace`]) it is a
//! flat washer: ball centres at r 0.347..0.688, |z| <= 0.375, ball radius
//! 0.125, so material reaches r 0.222..0.813 and |z| <= 0.5 (the 0.222 is the
//! measured clear polar hole). This module keeps the envelope's reach (1 in
//! every axis direction, so every contact distance the harness has used stays
//! the same along and across the axis) but gives the contact the trace's flat
//! faces and hole: the washer scaled radially and axially to the envelope.
//! A tilted body pressing on a flat face then bears on its rim, off its centre,
//! and the contact turns both bodies.
//!
//! Pure geometry: no constant here is chosen, all come from the trace and the
//! envelope radius.

use glam::{DQuat, DVec2, DVec3};

/// A rounded washer in its own frame (axis = local Z): the solid of revolution
/// of the rectangle r in [r_in, r_out], |z| <= half_h, with its edges rounded
/// by `round`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Washer {
    pub r_in: f64,
    pub r_out: f64,
    pub half_h: f64,
    pub round: f64,
}

/// One contact between bodies i and k.
#[derive(Clone, Copy, Debug)]
pub struct Contact {
    /// World point midway between the two surfaces.
    pub point: DVec3,
    /// Unit normal from body i toward body k (push k along +normal, i along -normal).
    pub normal: DVec3,
    /// Overlap depth (> 0).
    pub depth: f64,
}

/// The trace's swept extent: ball-centre radii, ball-centre |z| maximum, ball radius.
#[derive(Clone, Copy, Debug)]
pub struct TraceExtent {
    pub c_rmin: f64,
    pub c_rmax: f64,
    pub c_zmax: f64,
    pub ball_r: f64,
}

/// Sample a body's trace (its ball over four turns of the slowest level).
pub fn trace_extent(signs: [f64; 4], samples: usize) -> TraceExtent {
    let mut b = crate::baryon_shells::ShellBody::new(DVec3::ZERO, DQuat::IDENTITY, 1.0, signs);
    let slowest = (0..4).map(|i| b.rate(i).abs()).filter(|r| *r > 0.0).fold(f64::INFINITY, f64::min);
    let window = 4.0 * std::f64::consts::TAU / slowest;
    let step = window / samples as f64;
    let (mut rmin, mut rmax, mut zmax, mut rb) = (f64::MAX, 0.0f64, 0.0f64, 0.0);
    for _ in 0..samples {
        let s = b.ball();
        let r = DVec2::new(s.center.x, s.center.y).length();
        rmin = rmin.min(r);
        rmax = rmax.max(r);
        zmax = zmax.max(s.center.z.abs());
        rb = s.radius;
        b.advance(step);
    }
    TraceExtent { c_rmin: rmin, c_rmax: rmax, c_zmax: zmax, ball_r: rb }
}

impl Washer {
    /// The trace washer scaled to reach `envelope` along and across the axis.
    /// Radial scale s_r = envelope / (c_rmax + ball_r), axial s_z = envelope /
    /// (c_zmax + ball_r); the hole scales radially; the edge rounding is the
    /// ball radius at the smaller of the two scales.
    pub fn from_trace(t: TraceExtent, envelope: f64) -> Self {
        let s_r = envelope / (t.c_rmax + t.ball_r);
        let s_z = envelope / (t.c_zmax + t.ball_r);
        let round = t.ball_r * s_r.min(s_z);
        let r_in = ((t.c_rmin - t.ball_r) * s_r).max(0.0);
        Washer { r_in, r_out: envelope, half_h: envelope, round }
    }

    /// Doc §15.98: the trace washer at its own size (reach 0.813 across, 0.5
    /// along the axis), not stretched to the envelope.
    pub fn real_trace(t: TraceExtent) -> Self {
        Washer { r_in: (t.c_rmin - t.ball_r).max(0.0), r_out: t.c_rmax + t.ball_r, half_h: t.c_zmax + t.ball_r, round: t.ball_r }
    }

    /// Doc §15.98: signed distance to the washer with its hole closed by the
    /// flat faces: the skin photons meet (mirrors dsmc_move.wgsl `skin_sdf`).
    pub fn skin_sdf(&self, p: DVec3) -> f64 {
        let q = DVec2::new(p.x.hypot(p.y) - (self.r_out - self.round), p.z.abs() - (self.half_h - self.round));
        q.max(DVec2::ZERO).length() + q.x.max(q.y).min(0.0) - self.round
    }

    /// Distance from the centre to the skin along unit `u` (dsmc_move.wgsl
    /// `skin_reach`).
    pub fn skin_reach(&self, u: DVec3) -> f64 {
        let (c, s) = (u.z.abs(), u.x.hypot(u.y));
        let (r0, h0) = (self.r_out - self.round, self.half_h - self.round);
        let ts = self.r_out / s.max(1e-12);
        if ts * c <= h0 {
            return ts;
        }
        let tf = self.half_h / c.max(1e-12);
        if tf * s <= r0 {
            return tf;
        }
        let p = s * r0 + c * h0;
        p + (p * p - (r0 * r0 + h0 * h0 - self.round * self.round)).max(0.0).sqrt()
    }

    /// Signed distance to the core (the unrounded-by-`round` rectangle of
    /// revolution); the washer's own surface is at core distance `round`.
    pub fn core_sdf(&self, p: DVec3) -> f64 {
        let r = DVec2::new(p.x, p.y).length();
        let rc = 0.5 * (self.r_in + self.r_out);
        let w = (0.5 * (self.r_out - self.r_in) - self.round).max(0.0);
        let hz = (self.half_h - self.round).max(0.0);
        let q = DVec2::new((r - rc).abs() - w, p.z.abs() - hz);
        q.max(DVec2::ZERO).length() + q.x.max(q.y).min(0.0)
    }

    /// Points on the core boundary, local frame: the rectangle's four edges
    /// (`per_edge` points each) times `n_az` azimuths.
    fn core_boundary(&self, n_az: usize, per_edge: usize) -> Vec<DVec3> {
        let rc = 0.5 * (self.r_in + self.r_out);
        let w = (0.5 * (self.r_out - self.r_in) - self.round).max(0.0);
        let hz = (self.half_h - self.round).max(0.0);
        let (r0, r1) = (rc - w, rc + w);
        let mut rz = Vec::with_capacity(4 * per_edge);
        for j in 0..per_edge {
            let f = j as f64 / per_edge as f64;
            rz.push((r0 + (r1 - r0) * f, hz));
            rz.push((r1, hz - 2.0 * hz * f));
            rz.push((r1 - (r1 - r0) * f, -hz));
            rz.push((r0, -hz + 2.0 * hz * f));
        }
        let mut out = Vec::with_capacity(rz.len() * n_az);
        for a in 0..n_az {
            let (s, c) = (a as f64 / n_az as f64 * std::f64::consts::TAU).sin_cos();
            for &(r, z) in &rz {
                out.push(DVec3::new(r * c, r * s, z));
            }
        }
        out
    }
}

fn world_sdf(w: &Washer, x: DVec3, q: DQuat, p: DVec3) -> f64 {
    w.core_sdf(q.inverse() * (p - x))
}

fn world_grad(w: &Washer, x: DVec3, q: DQuat, p: DVec3) -> DVec3 {
    let e = 1e-5;
    let g = DVec3::new(
        world_sdf(w, x, q, p + DVec3::X * e) - world_sdf(w, x, q, p - DVec3::X * e),
        world_sdf(w, x, q, p + DVec3::Y * e) - world_sdf(w, x, q, p - DVec3::Y * e),
        world_sdf(w, x, q, p + DVec3::Z * e) - world_sdf(w, x, q, p - DVec3::Z * e),
    );
    g.normalize_or_zero()
}

/// Deepest point of `a`'s core boundary inside `b`'s rounded washer: returns
/// (point on a's core, core distance to b's core) of the minimum.
fn deepest(w: &Washer, xa: DVec3, qa: DQuat, xb: DVec3, qb: DQuat, pts: &[DVec3]) -> (DVec3, f64) {
    let mut best = (xa, f64::MAX);
    for lp in pts {
        let p = xa + qa * *lp;
        let d = world_sdf(w, xb, qb, p);
        if d < best.1 {
            best = (p, d);
        }
    }
    best
}

/// Contact between two equal washers at poses (xi, qi) and (xk, qk), or None.
/// Sampled both ways (i's boundary against k, k's against i); the deeper wins.
pub fn contact(w: &Washer, xi: DVec3, qi: DQuat, xk: DVec3, qk: DQuat) -> Option<Contact> {
    // Quick reject: the washers fit inside spheres of radius sqrt(r_out^2 + half_h^2).
    let reach = (w.r_out * w.r_out + w.half_h * w.half_h).sqrt();
    if (xk - xi).length() > 2.0 * reach {
        return None;
    }
    let pts = w.core_boundary(96, 24);
    let gap = 2.0 * w.round;
    let (pi, di) = deepest(w, xi, qi, xk, qk, &pts);
    let (pk, dk) = deepest(w, xk, qk, xi, qi, &pts);
    if di.min(dk) >= gap {
        return None;
    }
    if di <= dk {
        // Point on i's core inside k: k's gradient points out of k, toward i.
        let n = -world_grad(w, xk, qk, pi);
        Some(Contact { point: pi + n * (0.5 * di), normal: n, depth: gap - di })
    } else {
        // Point on k's core inside i: i's gradient points out of i, toward k.
        let n = world_grad(w, xi, qi, pk);
        Some(Contact { point: pk - n * (0.5 * dk), normal: n, depth: gap - dk })
    }
}

/// Doc §15.98: a ball (an electron) of radius `r` at `xe` against a washer at
/// (xk, qk). Normal from the ball toward the washer. The hole is open, so a
/// small ball can sit in it.
pub fn ball_contact(w: &Washer, xe: DVec3, r: f64, xk: DVec3, qk: DQuat) -> Option<Contact> {
    let d = world_sdf(w, xk, qk, xe) - w.round;
    if d >= r {
        return None;
    }
    let n = -world_grad(w, xk, qk, xe);
    Some(Contact { point: xe + n * d, normal: n, depth: r - d })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn real_trace_touches_only_where_the_traces_do() {
        let w = Washer::real_trace(trace_extent(crate::baryon_shells::PROTON_STATES[0], 20000));
        let q = DQuat::IDENTITY;
        println!("{w:?}");
        // Stacked: free down to 1.0 (two half heights); side by side: to 1.626.
        assert!(contact(&w, DVec3::ZERO, q, DVec3::Z * 1.02, q).is_none());
        assert!(contact(&w, DVec3::ZERO, q, DVec3::Z * 0.97, q).is_some());
        assert!(contact(&w, DVec3::ZERO, q, DVec3::X * 1.65, q).is_none());
        assert!(contact(&w, DVec3::ZERO, q, DVec3::X * 1.6, q).is_some());
        // The skin's reach along any direction lands on the skin.
        for i in 0..200 {
            let th = (i as f64 + 0.5) / 200.0 * std::f64::consts::PI;
            let u = DVec3::new(th.sin(), 0.0, th.cos());
            assert!(w.skin_sdf(u * w.skin_reach(u)).abs() < 1e-9, "{th}");
        }
        assert!((w.skin_reach(DVec3::Z) - w.half_h).abs() < 1e-12 && (w.skin_reach(DVec3::X) - w.r_out).abs() < 1e-12);
        // A small electron sits in the hole untouched; pressed on the rim it is pushed out.
        assert!(ball_contact(&w, DVec3::ZERO, 0.05, DVec3::ZERO, q).is_none());
        let c = ball_contact(&w, DVec3::X * 0.84, 0.05, DVec3::ZERO, q).unwrap();
        assert!(c.normal.dot(-DVec3::X) > 0.999 && (c.depth - (0.05 - (0.84 - w.r_out))).abs() < 1e-6, "{c:?}");
    }

    fn trace_washer() -> Washer {
        let t = trace_extent(crate::baryon_shells::PROTON_STATES[0], 20000);
        Washer::from_trace(t, 1.0)
    }

    #[test]
    fn trace_is_a_flat_washer_with_the_measured_hole() {
        let t = trace_extent(crate::baryon_shells::PROTON_STATES[0], 20000);
        // Material reach: hole ~0.222, equator ~0.813, axial ~0.5 (doc §15.75).
        assert!((t.c_rmin - t.ball_r - 0.222).abs() < 0.01, "{t:?}");
        assert!((t.c_rmax + t.ball_r - 0.813).abs() < 0.01, "{t:?}");
        assert!((t.c_zmax + t.ball_r - 0.5).abs() < 0.01, "{t:?}");
        let w = Washer::from_trace(t, 1.0);
        assert!((w.r_out - 1.0).abs() < 1e-12 && (w.half_h - 1.0).abs() < 1e-12);
        assert!(w.r_in > 0.25 && w.r_in < 0.29 && w.round > 0.14 && w.round < 0.16, "{w:?}");
    }

    #[test]
    fn keeps_the_envelope_contact_distances() {
        let w = trace_washer();
        let q = DQuat::IDENTITY;
        // Coaxial: touching at 2, overlap 0.1 at 1.9, along the axis.
        assert!(contact(&w, DVec3::ZERO, q, DVec3::Z * 2.01, q).is_none());
        let c = contact(&w, DVec3::ZERO, q, DVec3::Z * 1.9, q).unwrap();
        assert!((c.depth - 0.1).abs() < 0.01 && c.normal.dot(DVec3::Z) > 0.999, "{c:?}");
        // Side by side (equator to equator): touching at 2.
        assert!(contact(&w, DVec3::ZERO, q, DVec3::X * 2.01, q).is_none());
        let c = contact(&w, DVec3::ZERO, q, DVec3::X * 1.95, q).unwrap();
        assert!((c.depth - 0.05).abs() < 0.01 && c.normal.dot(DVec3::X) > 0.999, "{c:?}");
    }

    #[test]
    fn a_tilted_body_bears_on_its_low_rim_and_is_turned_back() {
        let w = trace_washer();
        // Upper body tilted 5 deg about +y (its axis leans toward +x), pressed
        // onto the lower body's flat face.
        let tilt = DQuat::from_rotation_y(5f64.to_radians());
        let xk = DVec3::Z * 1.97;
        let c = contact(&w, DVec3::ZERO, DQuat::IDENTITY, xk, tilt).expect("contact");
        // Turning about +y lowers the +x rim of the tilted face: the contact
        // is off axis there, near the rim.
        let rk = c.point - xk;
        assert!(rk.x > 0.5, "contact point {c:?}");
        // The lower body pushes the upper one along +normal (~+z): the torque
        // on the upper body, rk x F, must turn its axis back toward +z.
        let torque = rk.cross(c.normal);
        let axis = tilt * DVec3::Z;
        // d(axis)/dt ~ torque x axis / L for a gyro; for a plain rigid turn the
        // axis moves along torque x axis. Restoring = that motion lowers axis.x.
        assert!(torque.cross(axis).x < 0.0, "torque {torque:?} axis {axis:?}");
        // A sphere contact through the centres would give no torque at all.
        assert!(torque.length() > 0.5);
    }

    #[test]
    fn an_off_axis_post_carries_a_disk() {
        // Mathis's alpha (stack.html): a proton disk above a neutron post that
        // sits off its axis. The contact point is off the proton's centre line.
        let w = trace_washer();
        let q = DQuat::IDENTITY;
        let c = contact(&w, DVec3::X * 1.0, q, DVec3::Z * 1.95, q).expect("post contact");
        assert!(c.normal.dot(DVec3::Z) > 0.99, "{c:?}");
        assert!(c.point.x > 0.2, "{c:?}");
    }

    /// Doc §15.90: the He4 sandwich with circling neutrons under the harness's
    /// own contact and turning rules, but constant pushes instead of the photon
    /// field: protons pressed in along the axis (CFM_T_FP), neutrons toward the
    /// axis (CFM_T_FN), drag time CFM_T_TAU (0 = none), bounce CFM_T_E. Prints the
    /// proton distance and where the energy sits. Energy must not grow.
    #[test]
    #[ignore]
    fn report_circling_contact_toy() {
        let env = |k: &str, d: f64| std::env::var(k).map(|v| v.parse().unwrap()).unwrap_or(d);
        let (m, inertia, l_spin) = (env("CFM_T_M", 1.12e8), env("CFM_T_I", 4.48e7), env("CFM_T_L", 1.4e7));
        let (fp, fnr, tau, e, dt) = (env("CFM_T_FP", 85.0), env("CFM_T_FN", 560.0), env("CFM_T_TAU", 0.0), env("CFM_T_E", 1.0), env("CFM_T_DT", 0.06));
        let steps = (env("CFM_T_T", 6000.0) / dt) as usize;
        let (r0, v0, kick) = (env("CFM_T_R", 1.5), env("CFM_T_V", 0.00279), env("CFM_T_KICK", 1e-5));
        let w = trace_washer();
        let flip = DQuat::from_rotation_arc(DVec3::Z, -DVec3::Z);
        let mut x = [DVec3::Z * -2.0, DVec3::X * r0, DVec3::X * -r0, DVec3::Z * 2.0];
        let mut q = [DQuat::IDENTITY, DQuat::IDENTITY, flip, DQuat::IDENTITY];
        // small uneven start speeds stand in for the field's noise
        let mut v = [DVec3::new(kick, 0.0, 0.0), DVec3::new(0.0, v0, kick), DVec3::new(0.0, -v0, 0.5 * kick), DVec3::new(0.0, -kick, 0.0)];
        let mut l: Vec<DVec3> = q.iter().map(|q| *q * DVec3::Z * l_spin).collect();
        let perp = |l: DVec3, q: DQuat| { let a = q * DVec3::Z; l - a * l.dot(a) };
        let (mut de_contact, mut nc) = (0.0f64, 0u64);
        let every = (steps / 25).max(1);
        for s in 1..=steps {
            for b in 0..4 {
                let f = if b == 0 || b == 3 { DVec3::Z * (-fp * x[b].z.signum()) } else { -DVec3::new(x[b].x, x[b].y, 0.0).normalize_or_zero() * fnr };
                v[b] += f * (dt / m);
                if tau > 0.0 {
                    v[b] *= 1.0 - dt / tau;
                }
                x[b] += v[b] * dt;
            }
            for i in 0..4 {
                for k in i + 1..4 {
                    if let Some(c) = contact(&w, x[i], q[i], x[k], q[k]) {
                        let n = c.normal;
                        x[i] -= n * (c.depth * 0.5);
                        x[k] += n * (c.depth * 0.5);
                        let (ri, rk) = (c.point - x[i], c.point - x[k]);
                        let (wi, wk) = (perp(l[i], q[i]) / inertia, perp(l[k], q[k]) / inertia);
                        let vn = ((v[k] + wk.cross(rk)) - (v[i] + wi.cross(ri))).dot(n);
                        if vn < 0.0 {
                            let ke = |v: &[DVec3; 4], l: &[DVec3]| [i, k].iter().map(|&b| 0.5 * m * v[b].length_squared() + 0.5 * perp(l[b], q[b]).length_squared() / inertia).sum::<f64>();
                            let k0 = ke(&v, &l);
                            let den = 2.0 / m + (ri.cross(n).length_squared() + rk.cross(n).length_squared()) / inertia;
                            let j = n * (-(1.0 + e) * vn / den);
                            v[i] -= j / m;
                            v[k] += j / m;
                            l[i] += ri.cross(-j);
                            l[k] += rk.cross(j);
                            de_contact += ke(&v, &l) - k0;
                            nc += 1;
                        }
                    }
                }
            }
            for b in 0..4 {
                let rule = if env("CFM_T_OLD", 0.0) > 0.0 { crate::gyro::turn_old } else { crate::gyro::turn };
                (q[b], l[b]) = rule(q[b], l[b], inertia, l_spin, dt);
            }
            if s % every == 0 {
                let plane: f64 = (1..3).map(|b| 0.5 * m * (v[b].x * v[b].x + v[b].y * v[b].y)).sum();
                let up: f64 = (0..4).map(|b| 0.5 * m * v[b].z * v[b].z).sum();
                let tum: f64 = (0..4).map(|b| 0.5 * perp(l[b], q[b]).length_squared() / inertia).sum();
                let pot = fp * (x[0].z.abs() + x[3].z.abs()) + fnr * (1..3).map(|b| x[b].x.hypot(x[b].y)).sum::<f64>();
                let tilt: Vec<f64> = q.iter().map(|q| (*q * DVec3::Z).z.abs().min(1.0).acos().to_degrees()).collect();
                println!(
                    "t {:6.0} p-p {:.3} n r {:.2} {:.2} | circling {plane:7.1} up-down {up:6.2} tumble {tum:6.2} total {:8.1} | contacts {nc} made energy {de_contact:+.2} | tilt {:.1} {:.1} {:.1} {:.1}",
                    s as f64 * dt, x[3].distance(x[0]), x[1].x.hypot(x[1].y), x[2].x.hypot(x[2].y), plane + up + tum + pot, tilt[0], tilt[1], tilt[2], tilt[3]
                );
            }
        }
    }
}
