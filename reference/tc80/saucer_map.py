# Doc 15.81: is the protons' output shaped like two saucers, and is the field denser there than between them?
# Arrays in the map file run z fastest (50 r bins x 100 z bins).
import json,sys,numpy as np
d=json.load(open(sys.argv[1]))
g=lambda k:np.array(d[k]).reshape(50,100).T
den,c,vr,vz=g('dens'),g('count'),g('vr'),g('vz')
P=g('tag_b0')+g('tag_b3')
r=(np.arange(50)+.5)*.1; z=-5+(np.arange(100)+.5)*.1
print('order check, count should grow ~27x with r:',c[50,1],c[50,40])
R,Z=np.meshgrid(r,z); w=R
av=lambda q,m:(q*w)[m].sum()/w[m].sum()
cols=[(0,.5),(.5,1),(1,1.5),(1.5,2),(2,2.5),(2.5,3),(3,3.5),(3.5,4),(4,5)]
print('density total | from the protons | radial flow ; rows |z|, columns r'); print('       ',' '.join(f'{a:.1f}-{b:.1f}'.rjust(16) for a,b in cols))
for a in np.arange(0,4.5,.5):
    o=[]
    for x,y in cols:
        m=(abs(Z)>=a)&(abs(Z)<a+.5)&(R>=x)&(R<y)
        o.append(f'{av(den,m):.2f}|{av(den*P,m):.3f}|{av(vr*den,m)/av(den,m):+.3f}'.rjust(16))
    print(f'{a:.1f}-{a+.5:.1f}',' '.join(o))
print('own output, density x s^2, by latitude about each proton (+ = toward the partner)')
for lo,hi in ((1.2,1.6),(1.6,2.2),(2.2,3.0)):
    o=[]
    for L in range(-90,90,15):
        num=de=0
        for zb,tag,sg in ((-2,'tag_b0',1),(2,'tag_b3',-1)):
            t=g(tag);dz=(Z-zb)*sg;s=np.hypot(R,dz);la=np.degrees(np.arctan2(dz,R))
            m=(s>=lo)&(s<hi)&(la>=L)&(la<L+15)&(abs(Z)<5)
            num+=(t*den*s*s*w)[m].sum();de+=w[m].sum()
        o.append(f'{L}:{num/de:.2f}')
    print(lo,hi,' '.join(o))
