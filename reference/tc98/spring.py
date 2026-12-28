# Held-off-axis runs (q98_same/opp): sideways force per unit shift, and the block-to-block scatter of the x forces (noise density S = var x block length).
import re,math
D='reference/tc98/q98_%s.txt'
def rd(n):
    B=[];X=[]
    for l in open(D%n,encoding='utf-8',errors='replace'):
        m=re.match(r'screen body.*?at \(([^)]*)\).*?force \(([^)]*)\)',l)
        if m: B.append([tuple(map(float,m[i].split(','))) for i in (1,2)])
        m=re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\|',l)
        if m: X.append([float(a.split(',')[0]) for a in re.findall(r'\(([^)]*)\)',m[2])])
    return B,X
for n in ('same_x','same_y','opp_x','opp_y'):
    B,X=rd(n); F=[b[1] for b in B]; a=0 if n[-1]=='x' else 1; o=1-a
    if n[:4]=='same': g=lambda i:(F[0][i]+F[3][i]-F[1][i]-F[2][i])/2/0.4; h=lambda r:(r[0]+r[3]-r[1]-r[2])/2/0.4
    else: g=lambda i:(F[0][i]-F[3][i])/2/0.4; h=lambda r:(r[0]-r[3])/2/0.4
    s=lambda v:math.sqrt(sum((q-sum(v)/len(v))**2 for q in v)/(len(v)-1))
    v=[h(r) for r in X]; p=[r[i] for r in X for i in (0,)]; q=[r[3] for r in X]
    print(f'{n}: along shift {g(a):+.0f} per unit, across {g(o):+.0f}; x-row error of mean +/-{s(v)/math.sqrt(len(v)):.0f}; proton x force scatter per 50 tu {s(p):.1f} {s(q):.1f}, neutrons {s([r[1] for r in X]):.1f} {s([r[2] for r in X]):.1f}')
