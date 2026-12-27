# Loss of circling over the same time window in several runs: angular momentum of the neutron pair about the axis, per neutron.
# Usage: drive.py tmin tmax mass@file ...   Prints L at both ends (straight-line fit) and the mean torque with a block error.
import re,sys,math,statistics as s
t0,t1=map(float,sys.argv[1:3])
for a in sys.argv[3:]:
    M,f=a.split('@'); M=float(M); R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): .*?\| pos (.*?)\|',l)
        if m:
            P=[tuple(map(float,x.split(','))) for x in re.findall(r'\(([^)]*)\)',m[2])]
            R.append((float(m[1]),P[1][0]-P[2][0],P[1][1]-P[2][1]))
    X=[];Y=[]
    for i in range(3,len(R)-3):
        if not t0<=R[i][0]<=t1: continue
        A=sum(R[j][1]*R[j+1][2]-R[j][2]*R[j+1][1] for j in range(i-3,i+3))
        X.append(R[i][0]);Y.append(M*A/4/(R[i+3][0]-R[i-3][0]))
    def fit(x,y):
        mx,my=s.mean(x),s.mean(y);return sum((p-mx)*(q-my) for p,q in zip(x,y))/sum((p-mx)**2 for p in x),mx,my
    b,mx,my=fit(X,Y); res=[y-my-b*(x-mx) for x,y in zip(X,Y)]
    # rows overlap over 6 log steps, so count one independent point per 6
    err=(sum(r*r for r in res)/max(1,len(res)-2))**.5/(sum((x-mx)**2 for x in X)/6)**.5
    print(f"{f.split('/')[-1]:28s} L/m {(my+b*(t0-mx))/M*1e3:+6.2f} -> {(my+b*(t1-mx))/M*1e3:+6.2f} e-3 | mean torque {b:+6.1f} +/- {err:.1f}")
