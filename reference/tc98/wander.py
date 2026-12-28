# Sideways wander of the protons in a free pnnp run, taken about the centre of the four bodies.
# same = both protons shifted together against the neutron pair; opp = shifted opposite ways. Slope = x force per unit x shift (negative = pulled back), closed rows only.
import re, sys, math
for f in sys.argv[1:]:
    R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|',l)
        if m:
            v=lambda q:[tuple(map(float,a.split(','))) for a in re.findall(r'\(([^)]*)\)',q)]
            R.append((float(m[1]),v(m[2]),v(m[3])))
    print('==',f.replace('\\','/').split('/')[-1])
    k=max(1,len(R)//10); S=[];O=[];
    out=[]
    for t,F,P in R:
        d=lambda i:[(P[0][i]+P[3][i])/2-(P[1][i]+P[2][i])/2]
        s=[d(0)[0],d(1)[0]]; o=[(P[3][i]-P[0][i])/2 for i in (0,1)]
        c=[sum(p[i] for p in P)/4 for i in (0,1)]
        pp=math.dist(P[0],P[3]); out.append((t,pp,math.hypot(*c),math.hypot(*s),math.hypot(*o)))
        if pp<4.1:
            S.append((s[0],(F[0][0]+F[3][0]-F[1][0]-F[2][0])/2)); O.append((o[0],(F[3][0]-F[0][0])/2))
    for i in range(k-1,len(out),k): print('  t %5.0f p-p %.2f  centre moved %.2f  same %.2f  opp %.2f'%out[i])
    for n,D in (('same',S),('opp',O)):
        N=len(D); mx=sum(a for a,_ in D)/N; my=sum(b for _,b in D)/N
        sxx=sum((a-mx)**2 for a,_ in D); b=sum((a-mx)*(y-my) for a,y in D)/sxx
        r=sum((y-my-b*(a-mx))**2 for a,y in D)/(N-2)
        print(f'  {n}: slope {b:+.0f} +/- {math.sqrt(r/sxx):.0f}  (n {N})')
