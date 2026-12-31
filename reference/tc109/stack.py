# Two free stacked alphas (pnnppnnp, bodies 0-3 below, 4-7 above): row by row, for each alpha the p-p distance, slide of the protons opposite / together against its neutrons, neutron circle radius and height; and the gap between the facing protons, their sideways offset, contacts.
# Usage: stack.py t_from t_to every_nth_row files...
import re, sys, math
a, b, k = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3])
def al(P, o):
    p, n, m, q = P[o:o+4]
    opp = math.hypot(q[0]-p[0], q[1]-p[1])/2
    tog = math.hypot((p[0]+q[0]-n[0]-m[0])/2, (p[1]+q[1]-n[1]-m[1])/2)
    return f'p-p {math.dist(p,q):.2f} opp {opp:.2f} tog {tog:.2f} n-n/2 {math.dist(n,m)/2:.2f} nz {(n[2]+m[2])/2-(p[2]+q[2])/2:+.2f}'
for f in sys.argv[4:]:
    print('==', f.replace('\\', '/').split('/')[-1]); i = 0; R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?\| pos (.*?)\|.*contact steps (\d+)', l)
        if not m: continue
        P = [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', m[2])]
        if len(P) != 8: continue
        t = float(m[1]); R.append((t, P))
        if not a <= t <= b: continue
        i += 1
        if (i-1) % k: continue
        print(f'  t {t:6.0f} | A {al(P,0)} | B {al(P,4)} | facing d {math.dist(P[3],P[4]):.2f} side {math.hypot(P[3][0]-P[4][0],P[3][1]-P[4][1]):.2f} | contacts {m[3]}')
    for nm, g in (('A p-p > 4.1', lambda P: math.dist(P[0],P[3]) > 4.1), ('B p-p > 4.1', lambda P: math.dist(P[4],P[7]) > 4.1),
                  ('A together > 1', lambda P: math.hypot((P[0][0]+P[3][0]-P[1][0]-P[2][0])/2,(P[0][1]+P[3][1]-P[1][1]-P[2][1])/2) > 1),
                  ('B together > 1', lambda P: math.hypot((P[4][0]+P[7][0]-P[5][0]-P[6][0])/2,(P[4][1]+P[7][1]-P[5][1]-P[6][1])/2) > 1),
                  ('facing d > 3', lambda P: math.dist(P[3],P[4]) > 3), ('facing side > 1', lambda P: math.hypot(P[3][0]-P[4][0],P[3][1]-P[4][1]) > 1)):
        x = [t for t, P in R if g(P)]; print(f'  first {nm}: {x[0] if x else None}', end=' ;')
    print(f'  last row {R[-1][0]}')
