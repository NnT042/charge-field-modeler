import re,sys,math,statistics as s
# Inward field push on the protons, circling speed and angular momentum against the neutrons' radius. pushr.py files
for f in sys.argv[1:]:
    R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): .*?interaction \(x,z\):(.*?)\|.*?\| pos (.*?)\|',l)
        if not m: continue
        F=[float(x) for x in re.findall(r',([-+]\d+)\)',m[2])]
        P=[tuple(map(float,x.split(','))) for x in re.findall(r'\(([^)]*)\)',m[3])]
        R.append((float(m[1]),P,(F[0]-F[3])/2))
    t0=[r[0] for r in R]; pp=[r[1][3][2]-r[1][0][2] for r in R]
    for th in (4.05,4.1,4.2,4.5,5): 
        x=[t for t,p in zip(t0,pp) if p>th]; print(f"p-p first above {th}: {x[0] if x else None}", end=' | ')
    last=[t for t,p in zip(t0,pp) if p<4.05]; print('last below 4.05:',last[-1])
    d=[(r[1][1][0]-r[1][2][0],r[1][1][1]-r[1][2][1]) for r in R]; k=5; Q=[]
    for i in range(k,len(R)-k):
        A=sum(d[j][0]*d[j+1][1]-d[j][1]*d[j+1][0] for j in range(i-k,i+k))
        L=A/4/(t0[i+k]-t0[i-k]); r=s.mean(math.hypot(*x)/2 for x in d[i-k:i+k+1]); Q.append((t0[i],r,L,pp[i],R[i][2]))
    print(' closed rows (p-p<4.05): radius bin, push in mean+-se, L/m e-3, n')
    for lo in [x/20 for x in range(18,34)]:
        q=[a for a in Q if lo<=a[1]<lo+.05 and a[3]<4.05]
        if len(q)>3: print(f"  r {lo:.2f}-{lo+.05:.2f} push {s.mean(a[4] for a in q):+6.1f} +- {s.stdev(a[4] for a in q)/len(q)**.5:4.1f}  L {s.mean(a[2] for a in q)*1e3:.2f}  n {len(q)}")
    print(' in time:')
    n=max(1,len(Q)//22)
    for i in range(0,len(Q)-n+1,n):
        q=Q[i:i+n]; print(f"  t {q[0][0]:6.0f} r {s.mean(a[1] for a in q):.2f} L {s.mean(a[2] for a in q)*1e3:5.2f} v {s.mean(a[2]/a[1] for a in q)*1e3:5.2f} p-p {s.mean(a[3] for a in q):.2f} push {s.mean(a[4] for a in q):+6.1f}")
