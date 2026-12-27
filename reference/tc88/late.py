# Compact table of a free sandwich at evenly spaced times (averages over each stretch). Usage: late.py [n rows] files...
import re, sys, math, statistics as s
N = int(sys.argv[1])
for f in sys.argv[2:]:
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+): gaps [\d. ]+\| interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\| axes (.*?)\| net.*contact steps (\d+)', l)
        if m:
            v = lambda q: [tuple(map(float, a.split(','))) for a in re.findall(r'\(([^)]*)\)', q)]
            R.append((float(m[1]), v(m[2]), v(m[3]), v(m[4]), int(m[5])))
    print('==', f.replace('\\', '/').split('/')[-1], len(R), 'rows')
    k = max(1, len(R)//N)
    for i in range(0, len(R)-k+1, k):
        B = R[i:i+k]; g = lambda h: s.mean(h(r) for r in B); t, F, P, A, c = B[-1]
        tilt = [math.degrees(math.atan2(math.hypot(a[0], a[1]), abs(a[2]))) for a in A]
        off = lambda b: math.hypot(P[b][0], P[b][1])
        print(f'  t {t:6.0f} p-p {math.dist(P[0],P[3]):.2f}  p z {P[0][2]:+.2f} {P[3][2]:+.2f} off axis {off(0):.2f} {off(3):.2f} | n r {off(1):.2f} {off(2):.2f} z {P[1][2]:+.2f} {P[2][2]:+.2f} | tilt {" ".join("%2.0f"%q for q in tilt)}'
              f' | push in: p {g(lambda r:r[1][0][1]):+4.0f} {g(lambda r:-r[1][3][1]):+4.0f}  n z {g(lambda r:r[1][1][1]):+4.0f} {g(lambda r:r[1][2][1]):+4.0f} | contacts {B[-1][4]-(R[i-1][4] if i else 0)}')
