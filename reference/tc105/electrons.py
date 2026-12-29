# Where each electron sits against its nearest proton: distance, angle off that proton's outer pole (0 = outer pole, 90 = equator, 180 = facing the neutrons), speed. Usage: electrons.py every_nth_row files (pnnp first, electrons after)
import re, sys, math
k = int(sys.argv[1])
for f in sys.argv[2:]:
    print('==', f.replace('\\', '/').split('/')[-1]); last = None; i = 0; tot = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?\| pos (.*?)\|', l)
        if not m: continue
        t = float(m[1]); P = [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', m[2])]
        mid = [(P[0][a] + P[3][a]) / 2 for a in range(3)]
        out = f't {t:6.0f} p-p {math.dist(P[0], P[3]):.2f} n-n {math.dist(P[1], P[2]):.2f}'; row = []
        for e in range(4, len(P)):
            q = min((0, 3), key=lambda j: math.dist(P[j], P[e]))
            u = [P[q][a] - mid[a] for a in range(3)]; d = [P[e][a] - P[q][a] for a in range(3)]
            r = math.hypot(*d); c = sum(x * y for x, y in zip(u, d)) / (r * math.hypot(*u)); an = math.degrees(math.acos(max(-1, min(1, c))))
            v = math.dist(P[e], last[1][e]) / (t - last[0]) if last else 0
            out += f' | e{e} on p{q} r {r:.2f} off pole {an:3.0f} v {v:.3f}'; row.append((r, an))
        tot.append((t, row)); last = (t, P)
        if i % k == 0: print('  ' + out)
        i += 1
    for e in range(len(tot[0][1]) if tot else 0):
        n = len(tot); print(f'  e{e+4} by quarter, mean r / mean angle off pole / share within 45 deg and r < 2: ' + '; '.join(f'{sum(a[1][e][0] for a in q)/len(q):.2f} / {sum(a[1][e][1] for a in q)/len(q):.0f} / {sum(a[1][e][1] < 45 and a[1][e][0] < 2 for a in q)/len(q):.2f}' for q in (tot[j*n//4:(j+1)*n//4] for j in range(4)) if q))
