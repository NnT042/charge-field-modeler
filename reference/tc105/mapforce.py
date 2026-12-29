# Force on held electrons around the outer poles: away from the proton's centre (+ = pushed off) and along the surface (+ = toward its equator). Usage: mapforce.py files (only electrons within RM = 2.5 of a proton; with --far, 6)
import re, sys, math
RM = 6 if '--far' in sys.argv else 2.5
for f in [a for a in sys.argv[1:] if a != '--far']:
    print('==', f.replace('\\', '/').split('/')[-1]); B = {}
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r'screen body (\d+) (\w+) +at \(([^)]*)\).*?: force \(([^)]*)\)', l)
        if m: B[int(m[1])] = (m[2], [float(x) for x in m[3].split(',')], [float(x) for x in m[4].split(',')])
    P = [b for b in B.values() if b[0] == 'proton']
    for q in P:
        for up in ((1, -1) if len(P) == 1 else (1 if q[1][2] > 0 else -1,)):
            for b in B.values():
                d = [b[1][a] - q[1][a] for a in range(3)]; r = math.hypot(*d)
                if b[0] != 'electron' or r > RM or d[2] * up < -1e-6: continue
                s = math.hypot(d[0], d[1]); u = [x / r for x in d]; an = math.degrees(math.atan2(s, d[2] * up))
                h = (d[0] / s, d[1] / s) if s > 1e-6 else (1, 0); c, n = d[2] * up / r, s / r
                w = (h[0] * c, h[1] * c, -up * n); F = b[2]
                print(f"  {'north' if up > 0 else 'south'} pole side, r {r:.2f}, {an:3.0f} deg off pole: away {sum(x*y for x, y in zip(F, u)):+6.1f}  toward equator {sum(x*y for x, y in zip(F, w)):+6.1f}  round the axis {-F[0]*h[1]+F[1]*h[0]:+6.1f}")
