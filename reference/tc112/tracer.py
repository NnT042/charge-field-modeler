# Doc 15.98: a small electron carried by a measured charge flow (a map of report_deuteron, one proton at the centre). It does not disturb the flow.
# Force = catch area x outside density x J (J = density x mean velocity of the map); drag = 4/3 x catch area x density x speed (even intake, even output).
# Usage: tracer.py map.json catch_radius mass [tu]. Prints where electrons let go at rest end up.
import json, sys
import numpy as np
d = json.load(open(sys.argv[1])); a, m = float(sys.argv[2]), float(sys.argv[3]); T = float(sys.argv[4]) if len(sys.argv) > 4 else 20000
nr, nz, h, R, na = d['nr'], d['nz'], d['dr'], d['r_max'], d['n_a']
g = lambda k: np.array(d[k]).reshape(nr, nz)
n = g('dens'); J = [n*g('vr'), n*g('vphi'), n*g('vz')]
# lone proton: fold top and bottom together, then smooth over 3 x 3 cells weighted by ring area
fl = lambda q, s: (q+s*q[:, ::-1])/2
n = fl(n, 1); J = [fl(J[0], 1), fl(J[1], 1), fl(J[2], -1)]
rc = (np.arange(nr)+.5)*h; W = np.repeat(rc[:, None], nz, 1)
def sm(q, odd):
    def pad(x, o): x = np.vstack([x[:1]*(-1 if o else 1), x, x[-1:]]); return np.hstack([x[:, :1], x, x[:, -1:]])
    p, w = pad(q*W, odd), pad(W, False)
    s = lambda x: sum(x[1+i:nr+1+i, 1+j:nz+1+j] for i in (-1, 0, 1) for j in (-1, 0, 1))
    return s(p)/s(w)
n = sm(n, False); J = [sm(J[0], True), sm(J[1], True), sm(J[2], False)]
def at(q, r, z, odd=False):
    u = np.clip(r/h-.5, -.5, nr-1.001); w = np.clip((z+R)/h-.5, 0, nz-1.001)
    i = np.floor(u).astype(int); j = w.astype(int); fu, fw = u-i, w-j
    lo = np.where(i < 0, 0, i); s = np.where(i < 0, -1. if odd else 1., 1.)
    return (1-fu)*s*((1-fw)*q[lo, j]+fw*q[lo, j+1])+fu*((1-fw)*q[i+1, j]+fw*q[i+1, j+1])
C = np.pi*a*a*na
print(f'catch radius {a}, mass {m:.0f}: {C:.3g} photons per tu, drag time {m/(4/3*C):.3g} tu, time to cross one radius from rest at J 0.02: {np.sqrt(2*m/(C*.02)):.3g} tu')
starts = [(r, z) for r in (.05, .15, .3, .6) for z in (.7, 1., 1.5, 2.5)]+[(r, z) for r in (1.2, 1.6, 2.5) for z in (0., .5, 1.)]
x = np.array([[r, 0, z] for r, z in starts], float); v = np.zeros_like(x); dt = min(1., .05*m/(4/3*C), 20.)
fate = np.array(['still out at the end']*len(x), dtype=object); tend = np.full(len(x), T); live = np.ones(len(x), bool)
dt = max(dt, .05)
for s in range(int(T/dt)):
    r = np.hypot(x[:, 0], x[:, 1]); z = x[:, 2]; e = np.stack([x[:, 0], x[:, 1]], 1)/np.maximum(r, 1e-9)[:, None]
    jr, jp, jz = at(J[0], r, z, True), at(J[1], r, z, True), at(J[2], r, z)
    F = C*np.stack([jr*e[:, 0]-jp*e[:, 1], jr*e[:, 1]+jp*e[:, 0], jz], 1); k = 4/3*C*at(n, r, z)/m
    v = np.where(live[:, None], (v+F/m*dt)/(1+k*dt)[:, None], 0); x += v*dt
    r = np.hypot(x[:, 0], x[:, 1]); z = np.abs(x[:, 2])
    hit = (r > .2216) & (r < .8132) & (z < .5); out = (r > R-.1) | (z > R-.1); hole = (r < .2216) & (z < .5)
    for c, name in ((hit, 'on the trace'), (out, 'carried off')):
        q = live & c; fate[q] = name; tend[q] = s*dt; live &= ~c
    fate[live & hole] = 'in the hole'; fate[live & ~hole] = 'still out at the end'
    if not live.any(): break
for (r, z), f, t, p in zip(starts, fate, tend, x): print(f'  from r {r:.2f} z {z:.2f}: {f} (t {t:.0f}) at r {np.hypot(p[0], p[1]):.2f} z {p[2]:+.2f}')
