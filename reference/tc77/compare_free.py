# Free He4 sandwich timelines: gaps, tilt, pair turn, forces. usage: python compare_free.py file...
import re,sys,math
for f in sys.argv[1:]:
    R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): gaps ([\d. ]+)\| interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\| axes (.*?)\| net',l)
        if not m: continue
        t=float(m[1]); g=[float(x) for x in m[2].split()]
        v=lambda s:[tuple(float(c) for c in a.split(',')) for a in re.findall(r'\(([^)]*)\)',s)]
        R.append((t,g,v(m[3]),v(m[4]),v(m[5])))
    print('==',f.split('/')[-1],len(R),'rows, last t',R[-1][0] if R else None)
    if not R: continue
    first=lambda c:next((r[0] for r in R if c(r)),None)
    print('  p-p>4.1:',first(lambda r:r[1][2]>4.1),' p-p>4.2:',first(lambda r:r[1][2]>4.2),' p-p>4.5:',first(lambda r:r[1][2]>4.5),' p-p<3.9:',first(lambda r:r[1][2]<3.9),
      '| n-n>2.2:',first(lambda r:r[1][3]>2.2),' n-n>3:',first(lambda r:r[1][3]>3),'| any p-n >2.6:',first(lambda r:max(r[1][1],r[1][0],r[1][4],r[1][5])>2.6))
    prev=0;turn=0;T={}
    for t,g,F,P,A in R:
        a=math.degrees(math.atan2(P[1][1]-P[2][1],P[1][0]-P[2][0])); d=(a-prev+180)%360-180; turn+=d; prev=a; T[t]=turn
    for want in (50,150,250,350,450,550,650,750,850,950,1050,1190):
        r=min(R,key=lambda r:abs(r[0]-want))
        if abs(r[0]-want)>8: continue
        t,g,F,P,A=r
        L=[P[3][i]-P[0][i] for i in range(3)]; n=math.sqrt(sum(x*x for x in L))
        nn=[P[1][i]-P[2][i] for i in range(3)]
        lean=math.degrees(math.asin(max(-1,min(1,nn[2]/math.sqrt(sum(x*x for x in nn))))))
        mx=[(P[1][i]+P[2][i])/2-(P[0][i]+P[3][i])/2 for i in range(3)]
        print(f'  t{t:7.0f} pp {g[2]:.2f} nn {g[3]:.2f} pn {g[0]:.2f} {g[1]:.2f} {g[4]:.2f} {g[5]:.2f} | pair turn {T[t]:+5.0f} dip {lean:+4.0f} | pp line tilt {math.degrees(math.acos(L[2]/n)):3.0f} axes {" ".join("%.0f"%math.degrees(math.acos(min(1,abs(a[2])))) for a in A)} | pair centre off {math.hypot(mx[0],mx[1]):.2f} | p Fz in {F[0][1]:+.0f} {-F[3][1]:+.0f}')
