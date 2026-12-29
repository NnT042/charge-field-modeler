# Same stretch of time for every run, while the helium is still whole: neutron circling rate and radius, pull of the neutrons to the axis, pull back on the two proton shifts, push in on the protons.
# Pulls are least-squares slopes of the logged x force against the x shift (sideways y pushes fitted too, see tc101/whirl.py); errors from leaving out one of 10 blocks.
# Usage: early.py t_from t_to files...
import re, sys, math
def ls(E):
    n=len(E); mx,my,mf=(sum(e[i] for e in E)/n for i in range(3))
    xx=sum((e[0]-mx)**2 for e in E); yy=sum((e[1]-my)**2 for e in E); xy=sum((e[0]-mx)*(e[1]-my) for e in E)
    xf=sum((e[0]-mx)*(e[2]-mf) for e in E); yf=sum((e[1]-my)*(e[2]-mf) for e in E); d=xx*yy-xy*xy
    return (xf*yy-yf*xy)/d,(yf*xx-xf*xy)/d
def fit(D):
    a,b=ls(D); k=max(len(D)//10,1); J=[ls(D[:i*k]+D[(i+1)*k:]) for i in range(10)]
    e=[math.sqrt(.9*sum((j[q]-sum(z[q] for z in J)/10)**2 for j in J)) for q in (0,1)]
    return -a,e[0],-b,e[1]
t0,t1=float(sys.argv[1]),float(sys.argv[2])
for f in sys.argv[3:]:
    R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|',l)
        if not m or not t0<=float(m[1])<=t1: continue
        v=lambda q:[tuple(map(float,a.split(','))) for a in re.findall(r'\(([^)]*)\)',q)]
        R.append((float(m[1]),v(m[2]),v(m[3])))
    print('==',f.replace('\\','/').split('/')[-1],len(R),'rows, t %.0f-%.0f'%(R[0][0],R[-1][0]))
    if len(R)<20: print('  too few'); continue
    N=[((p[1][0]-p[2][0])/2,(p[1][1]-p[2][1])/2,(g[1][0]-g[2][0])/2) for _,g,p in R]
    O=[((p[3][0]-p[0][0])/2,(p[3][1]-p[0][1])/2,(g[3][0]-g[0][0])/2) for _,g,p in R]
    S=[((p[0][0]+p[3][0]-p[1][0]-p[2][0])/2,(p[0][1]+p[3][1]-p[1][1]-p[2][1])/2,(g[0][0]+g[3][0]-g[1][0]-g[2][0])/2) for _,g,p in R]
    w=sum(math.atan2(a[0]*b[1]-a[1]*b[0],a[0]*b[0]+a[1]*b[1]) for a,b in zip(N,N[1:]))/(R[-1][0]-R[0][0])
    rad=[math.hypot(a[0],a[1]) for a in N]; pin=[(g[0][1]-g[3][1])/2 for _,g,_ in R]
    print('  neutrons: circle %+.1f deg/100tu, radius %.2f (%.2f-%.2f)'%(math.degrees(w)*100,sum(rad)/len(rad),min(rad),max(rad)),'| push in on protons %+.0f'%(sum(pin)/len(pin)))
    for n,V in (('neutrons to axis',N),('opposite shift',O),('together shift',S)):
        a,ea,b,eb=fit(V); print('  %-17s mean size %.2f  pull %4.0f +/- %.0f  across %+4.0f +/- %.0f'%(n,sum(math.hypot(q[0],q[1]) for q in V)/len(V),a,ea,b,eb))
