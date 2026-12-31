# Free runs, lone (pnnp) or stacked (pnnppnnp): per alpha and time window, means of: neutron radius r, angular momentum per mass of the neutron pair L (e-3), inward push on the pair Fr (per neutron), push along the circle Ft, press of outer / facing proton toward the neutrons, slides opposite and together, p-p; and the lag in degrees between the two neutron pairs.
# Usage: drive.py window_tu files...
import re, sys, math, statistics as s
w = float(sys.argv[1])
for f in sys.argv[2:]:
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|', l)
        if not m: continue
        v = lambda q: [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', q)]
        R.append((float(m[1]), v(m[2]), v(m[3])))
    n = len(R[0][2]) // 4; print('==', f.replace('\\', '/').split('/')[-1])
    t = 0
    while t < R[-1][0]:
        q = [r for r in R if t <= r[0] < t + w]
        if len(q) < 3: t += w; continue
        out = f'  t {t:5.0f}'
        for a in range(n):
            o = 4*a; d = [(r[2][o+1][0]-r[2][o+2][0], r[2][o+1][1]-r[2][o+2][1]) for r in q]
            L = s.mean((d[i][0]*d[i+1][1]-d[i][1]*d[i+1][0])/4/(q[i+1][0]-q[i][0]) for i in range(len(q)-1))
            rad = s.mean(math.hypot(*x)/2 for x in d)
            # only fx is logged: project on x where the pair lies near the x axis
            fx = [-(r[1][o+1][0]-r[1][o+2][0])/2*(1 if x[0] > 0 else -1)/(abs(x[0])/math.hypot(*x)) for r, x in zip(q, d) if abs(x[0]) > .8*math.hypot(*x)]
            P = [r[2][o:o+4] for r in q]
            opp = s.mean(math.hypot(p[3][0]-p[0][0], p[3][1]-p[0][1])/2 for p in P)
            tog = s.mean(math.hypot((p[0][0]+p[3][0]-p[1][0]-p[2][0])/2, (p[0][1]+p[3][1]-p[1][1]-p[2][1])/2) for p in P)
            out += f' | r {rad:.2f} L {L*1e3:5.2f} in {s.mean(fx) if fx else float("nan"):4.0f} z {s.mean(r[1][o][1] for r in q):+4.0f} {s.mean((r[1][o+1][1]+r[1][o+2][1])/2 for r in q):+4.0f} {s.mean(r[1][o+3][1] for r in q):+4.0f} opp {opp:.2f} tog {tog:.2f} pp {s.mean(p[3][2]-p[0][2] for p in P):.2f}'
        if n == 2:
            g = [(math.degrees(math.atan2(r[2][5][1]-r[2][6][1], r[2][5][0]-r[2][6][0]) - math.atan2(r[2][1][1]-r[2][2][1], r[2][1][0]-r[2][2][0])) + 180) % 360 - 180 for r in q]
            out += f' | lag {s.mean(g):+4.0f}'
        print(out); t += w
