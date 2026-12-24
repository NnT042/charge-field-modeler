# Seesaw of the neutron pair (n1 up, n2 down): dip against p-p opening, and the vertical photon forces that start it.
import re,sys,math
for f in sys.argv[1:]:
    R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): gaps ([\d. ]+)\| interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\| axes',l)
        if m:
            v=lambda s:[[float(c) for c in a.split(',')] for a in re.findall(r'\(([^)]*)\)',s)]
            R.append((float(m[1]),[float(x) for x in m[2].split()],v(m[3]),v(m[4])))
    dz=lambda r:r[3][1][2]-r[3][2][2]
    t42=next((r[0] for r in R if r[1][2]>4.2),None)
    out=[]
    for a,b in((0,100),(100,200),(200,300)):
        W=[(r[2][1][1]-r[2][2][1])/2 for r in R if a<r[0]<=b]; out.append('%+4.0f'%(sum(W)/len(W)))
    at=lambda t:min(R,key=lambda r:abs(r[0]-t))
    # p-p a rigid seesaw would give: protons ride the higher neutron on each side
    print(f'{f.split("/")[-1][:-4]:30s} p-p>4.2 {str(t42):>7} | n1-n2 up-down photon force, 0-100/100-200/200-300: {" ".join(out)} | '+' '.join('t%d dz %+.2f pp-4 %+.2f'%(t,dz(at(t)),at(t)[1][2]-4) for t in(100,150,200,250,300,400,500)))
