# Frozen shifted runs: pull back and push round per unit shift, from the whole-run body forces ("screen body" lines). Name must hold same_x, same_y, opp_x or opp_y.
# Convention: push round > 0 = shoves a shifted proton the way the neutrons circle (F = c*(-y, x)). Whole-run numbers; errors from the 50 tu x-force rows, given for the x component only.
import re, sys, math
for f in sys.argv[1:]:
    B = []; X = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r'screen body.*?at \(([^)]*)\).*?force \(([^)]*)\)', l)
        if m: B.append([tuple(map(float, m[i].split(','))) for i in (1, 2)])
        m = re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\|', l)
        if m: X.append([float(a.split(',')[0]) for a in re.findall(r'\(([^)]*)\)', m[2])])
    P = [b[0] for b in B]; F = [b[1] for b in B]; n = f.replace('\\', '/').split('/')[-1]
    if 'same' in n: V = lambda q, i: (q[0][i]+q[3][i]-q[1][i]-q[2][i])/2; h = lambda r: (r[0]+r[3]-r[1]-r[2])/2
    else: V = lambda q, i: (q[0][i]-q[3][i])/2; h = lambda r: (r[0]-r[3])/2
    x, y, fx, fy = V(P,0), V(P,1), V(F,0), V(F,1); d = x*x+y*y
    v = [h(r) for r in X]; e = math.sqrt(sum((a-sum(v)/len(v))**2 for a in v)/(len(v)-1)/len(v))/math.sqrt(d)
    print(f'{n:34s} shift ({x:+.2f},{y:+.2f}) pull back {-(fx*x+fy*y)/d:+5.0f}  push round {(x*fy-y*fx)/d:+5.0f}  (x-force error {e:.0f}) | push in {(F[0][2]-F[3][2])/2:+.0f}')
