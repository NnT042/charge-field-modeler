# Does the sideways slip of the protons circle, and is it pushed round? Closed rows only (p-p < 4.15).
# For the opposite shift o = (p2-p1)/2 and the shared shift s (protons against the neutron pair):
#   turn = its mean circling rate (deg/100 tu, amplitude-weighted; + = the way the neutrons go round when that is +)
#   pull, across: fit of the measured x force F_x = -pull*x - across*y (only x and z forces are logged). A steady push round in the + sense is F = across*(-y, x), so across > 0 feeds a + circling.
#   The forces are taken on the moving bodies, so the drag is already in them: across is what is left after drag. The slip then grows e-fold in 2*mass*circling rate/across
#   (free swing rate used). Compared with the growth seen (slope of log size over time; negative = shrinks). Contact forces are not in the logged ones.
# Usage: whirl.py mass@file ...
import re, sys, math
import statistics as st
def fit(D):
    # least squares F = a*x + b*y + c, errors from 10 blocks
    def ls(E):
        n=len(E); mx,my,mf=(sum(e[i] for e in E)/n for i in range(3))
        xx=sum((e[0]-mx)**2 for e in E); yy=sum((e[1]-my)**2 for e in E); xy=sum((e[0]-mx)*(e[1]-my) for e in E)
        xf=sum((e[0]-mx)*(e[2]-mf) for e in E); yf=sum((e[1]-my)*(e[2]-mf) for e in E); d=xx*yy-xy*xy
        return (xf*yy-yf*xy)/d, (yf*xx-xf*xy)/d
    a,b=ls(D); k=len(D)//10; J=[ls(D[:i*k]+D[(i+1)*k:]) for i in range(10)]
    e=[math.sqrt(.9*sum((j[q]-sum(z[q] for z in J)/10)**2 for j in J)) for q in (0,1)]
    return a,b,e
for arg in sys.argv[1:]:
    md,f=arg.split('@'); M=float(md); R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|',l)
        if not m: continue
        v=lambda q:[tuple(map(float,a.split(','))) for a in re.findall(r'\(([^)]*)\)',q)]
        F,P=v(m[2]),v(m[3])
        if math.dist(P[0],P[3])>=4.15: break
        R.append((float(m[1]),F,P))
    if len(R)<30: print(f,'too few rows'); continue
    dt=R[1][0]-R[0][0]
    th=[(p[1][0]-p[2][0],p[1][1]-p[2][1]) for _,_,p in R]
    def turn(V):
        n=sum(a[0]*b[1]-a[1]*b[0] for a,b in zip(V,V[1:])); c=sum(a[0]*b[0]+a[1]*b[1] for a,b in zip(V,V[1:]))
        return math.degrees(math.atan2(n,c))/dt*100
    O=[((p[3][0]-p[0][0])/2,(p[3][1]-p[0][1])/2) for _,_,p in R]
    S=[((p[0][0]+p[3][0]-p[1][0]-p[2][0])/2,(p[0][1]+p[3][1]-p[1][1]-p[2][1])/2) for _,_,p in R]
    fo=[(g[3][0]-g[0][0])/2 for _,g,_ in R]; fs=[(g[0][0]+g[3][0]-g[1][0]-g[2][0])/2 for _,g,_ in R]
    print('== %s  to t %.0f  neutrons circle at %+.1f deg/100tu'%(f.replace('\\','/').split('/')[-1],R[-1][0],turn(th)))
    for n,V,G in (('opposite',O,fo),('together',S,fs)):
        a,b,e=fit([(x,y,g) for (x,y),g in zip(V,G)]); w=turn(V); k=max(-a,1)
        q=len(V)//4; H=[(R[i][0],math.log(math.hypot(*V[i])+.005)) for i in range(len(V)) if R[i][0]>300]; mt=st.mean(h[0] for h in H); ml=st.mean(h[1] for h in H); g=1000*sum((h[0]-mt)*(h[1]-ml) for h in H)/sum((h[0]-mt)**2 for h in H); amp=[math.sqrt(sum(x*x+y*y for x,y in V[i*q:(i+1)*q])/q) for i in range(4)]
        print('  %s: size by quarter %s | turn %+5.1f (free swing would be %.1f) | pull %4.0f +/- %.0f  across %+4.0f +/- %.0f  growth per 1000 tu: from the force %+.2f +/- %.2f, seen %+.2f'%(n,' '.join('%.2f'%z for z in amp),w,math.degrees(math.sqrt(k/M))*100,-a,e[0],-b,e[1],-b*500/math.sqrt(k*M),e[1]*500/math.sqrt(k*M),g))
