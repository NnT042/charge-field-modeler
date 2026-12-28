# Row by row: p-p distance, protons shifted opposite ways / together against the neutron pair, each proton axis's distance to the nearest neutron, neutron pair separation, neutron z, push in.
# Usage: slip.py t_from t_to every_nth_row files...
import re, sys, math
a, b, k = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
for f in sys.argv[4:]:
    print('==', f.replace('\\', '/').split('/')[-1]); i = 0
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|.*contact steps (\d+)', l)
        if not m or not a <= float(m[1]) <= b: continue
        i += 1
        if (i - 1) % k: continue
        v = lambda q: [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', q)]
        F, P = v(m[2]), v(m[3])
        o = math.hypot(P[3][0]-P[0][0], P[3][1]-P[0][1])/2
        s = math.hypot((P[0][0]+P[3][0]-P[1][0]-P[2][0])/2, (P[0][1]+P[3][1]-P[1][1]-P[2][1])/2)
        n = [min(math.hypot(P[q][0]-P[j][0], P[q][1]-P[j][1]) for j in (1, 2)) for q in (0, 3)]
        print(f'  t {float(m[1]):6.0f} p-p {math.dist(P[0],P[3]):.3f} opposite {o:.2f} together {s:.2f} nearest {n[0]:.2f} {n[1]:.2f} n-n {math.dist(P[1],P[2]):.2f} n z {P[1][2]:+.2f} {P[2][2]:+.2f} push in {(F[0][1]-F[3][1])/2:+4.0f} contacts {m[4]}')
