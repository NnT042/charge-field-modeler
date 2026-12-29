# Each electron in its proton's frame: distance, angle off the outer pole, longitude, and speed split into outward / toward equator / round the axis. Usage: ring.py every_nth_row t_max files
import re, sys, math
k, tm = int(sys.argv[1]), float(sys.argv[2])
for f in sys.argv[3:]:
    print('==', f.replace('\\', '/').split('/')[-1]); R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?\| pos (.*?)\|', l)
        if m: R.append((float(m[1]), [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', m[2])]))
    for e in range(4, len(R[0][1]) if R else 0):
        q = 3 if R[0][1][e][2] > 0 else 0; up = 1 if q else -1; print(f'  e{e} (proton {q})')
        for i in range(1, len(R)):
            (t0, A), (t, P) = R[i - 1], R[i]
            if t > tm: break
            if i % k: continue
            a = [A[e][j] - A[q][j] for j in range(3)]; b = [P[e][j] - P[q][j] for j in range(3)]; v = [(y - x) / (t - t0) for x, y in zip(a, b)]; c = [(x + y) / 2 for x, y in zip(a, b)]
            r = math.hypot(*c); s = math.hypot(c[0], c[1]) or 1e-9; h = (c[0] / s, c[1] / s); w = (h[0] * c[2] * up / r, h[1] * c[2] * up / r, -up * s / r)
            print(f"    t {t:5.0f} r {r:.2f} off pole {math.degrees(math.atan2(s, c[2]*up)):3.0f} longitude {math.degrees(math.atan2(c[1], c[0])):+4.0f} | speed out {sum(x*y for x, y in zip(v, c))/r:+.3f} to equator {sum(x*y for x, y in zip(v, w)):+.3f} round {v[1]*h[0]-v[0]*h[1]:+.3f}")
