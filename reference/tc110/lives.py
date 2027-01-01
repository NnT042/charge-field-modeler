# One rule for all free runs, lone or stacked. An alpha is open from the first row after which it never again has all of: p-p within 3.9 .. 4.15, slides (opposite, together) under 1. Life of a run = its first alpha to open. 'L before' = mean angular momentum per mass (e-3) of that alpha's neutrons over the 300 tu before, 'L 300-900' the same early on, r = circle radius before.
import re, sys, math, statistics as s
def read(f):
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?\| pos (.*?)\|', l)
        if m: R.append((float(m[1]), [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', m[2])]))
    return R
def L(R, o, a, b):
    d = [(t, P[o+1][0]-P[o+2][0], P[o+1][1]-P[o+2][1]) for t, P in R if a <= t < b]
    if len(d) < 3: return float('nan'), float('nan')
    return 1e3*s.mean((p[1]*q[2]-p[2]*q[1])/4/(q[0]-p[0]) for p, q in zip(d, d[1:])), s.mean(math.hypot(*x[1:])/2 for x in d)
for f in sys.argv[1:]:
    R = read(f); out = []
    for o in range(0, len(R[0][1]), 4):
        ok = []
        for t, P in R:
            p, n, m, q = P[o:o+4]
            opp = math.hypot(q[0]-p[0], q[1]-p[1])/2; tog = math.hypot(p[0]+q[0]-n[0]-m[0], p[1]+q[1]-n[1]-m[1])/2
            ok.append(3.9 <= math.dist(p, q) <= 4.15 and opp < 1 and tog < 1)
        last = max(i for i, x in enumerate(ok) if x)
        t = R[last][0]; l, r = L(R, o, t-300, t); e, _ = L(R, o, 300, 900)
        out.append(f"{'closed to end' if last == len(R)-1 else 'open from'} {t:5.0f} (L 300-900 {e:4.1f}, before {l:4.1f}, r {r:.2f})")
    print(f"{f.replace(chr(92),'/').split('/')[-1][:44]:44s} | " + ' | '.join(out))
