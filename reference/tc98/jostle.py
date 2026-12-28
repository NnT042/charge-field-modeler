# Expected random wander of the protons (opposite-ways mode, both axes together) from measured numbers, against the wander seen in the free runs.
# m x'' + c x' + k x = noise. Noise S = (scatter of the 50 tu force blocks)^2 x 50, from the held-off-axis runs; k from the same; c = 8240 (doc 15.92). Radius 8: all three / 2.35.
import re,math,sys
def rows(f):
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+):.*?interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\|',l)
        if m:
            v=lambda q:[tuple(map(float,a.split(','))) for a in re.findall(r'\(([^)]*)\)',q)]
            yield float(m[1]),v(m[2]),v(m[3])
W=[]
for n in ('same_x','same_y','opp_x','opp_y'):
    x=[(F[0][0]-F[3][0])/2 for _,F,_ in rows(f'reference/tc98/q98_{n}.txt')]; a=sum(x)/len(x); W.append(sum((q-a)**2 for q in x)/(len(x)-1))
S=sum(W)/4*50; K=109; C=8240
print(f'noise: {math.sqrt(S/50):.1f} per 50 tu block, S {S:.0f}')
def rms(m,d,T):
    s,k,c=S/d,K/d,C/d; dt=1.0; # exact second moments by stepping the moment equations
    xx=xv=vv=0.0; tot=0
    for i in range(int(T)):
        nx=xx+2*xv*dt; nv=xv+(vv-k/m*xx-c/m*xv)*dt; vv+=(-2*k/m*xv-2*c/m*vv+s/m/m)*dt; xx,xv=max(nx,0),nv; tot+=xx
    return math.sqrt(2*tot/int(T)), math.sqrt(2*s/(2*c*k))
for f,m,d in (('tc96/q96_1_sw0.21_light_s1',7e6,1),('tc96/q96_3_sw0.21_light_s2',7e6,1),('tc97/q97_1_sw0.0525_m16_s1',1.12e8,1),('tc97/q97_e_sw0.21_light_s1',2.975e6,2.35),('tc97/q97_e_sw0.21_light_s2',2.975e6,2.35)):
    o=[(t,((P[3][0]-P[0][0])**2+(P[3][1]-P[0][1])**2)/4) for t,F,P in rows(f'reference/{f}.txt') if math.dist(P[0],P[3])<4.1]
    for lo,hi in ((0,900),(900,1800),(1800,3000),(3000,6100)):
        w=[q for t,q in o if lo<=t<hi]
        if w: print(f.split('/')[1],f'{lo}-{hi}: seen rms {math.sqrt(sum(w)/len(w)):.3f}, largest {math.sqrt(max(w)):.2f} ({len(w)} rows)')
    T=o[-1][0]; a,b=rms(m,d,T); print(f'   expected over {T:.0f} tu {a:.3f}, settled {b:.3f}')
