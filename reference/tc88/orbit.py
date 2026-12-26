# Circling neutron pair: orbital rate and angular momentum over time from positions, and the measured orbital torque.
# Usage: orbit.py free-run files / frozen files (frozen: only the mean torque about the axis is printed).
import re, sys, math, statistics as s
for f in sys.argv[1:]:
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+): .*?\| pos (.*?)\|(.*)', l)
        if not m: continue
        P = [tuple(map(float, a.split(','))) for a in re.findall(r'\(([^)]*)\)', m[2])]
        q = re.search(r'orbital torque z((?: [-+]\d+)+)', m[3])
        R.append((float(m[1]), P, [float(x) for x in q[1].split()] if q else None))
    print('==', f.split('/')[-1], len(R), 'rows')
    if R and R[0][2]:
        n = [(r[2][1] + r[2][2]) / 2 for r in R]
        print(f'  mean orbital torque per neutron {s.mean(n):+.1f} +/- {s.stdev(n)/len(n)**.5:.1f}')
    d = [(r[1][1][0]-r[1][2][0], r[1][1][1]-r[1][2][1]) for r in R]
    if len(R) < 8 or math.dist(d[0], d[-1]) < .05: continue
    a = [math.atan2(y, x) for x, y in d]; T = [a[0]]
    for i in range(1, len(a)): T.append(T[-1] + (a[i]-a[i-1]+math.pi) % (2*math.pi) - math.pi)
    k = 5
    for i in range(k, len(R)-k, 10):
        w = (T[i+k]-T[i-k])/(R[i+k][0]-R[i-k][0]); r2 = s.mean((x*x+y*y)/4 for x, y in d[i-k:i+k+1])
        print(f'  t {R[i][0]:6.0f}  r {math.sqrt(r2):.2f}  rate {math.degrees(w)*100:5.1f} deg/100tu  r^2*rate {r2*w*1e3:6.2f}e-3')
