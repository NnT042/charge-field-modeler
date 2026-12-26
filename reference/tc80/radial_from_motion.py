# Doc 15.81: force on the neutron pair along and across its line, from the motion itself (m 7e6), once the neutrons no longer touch.
# Quadratic fit of the half separation (x, y) over +/- 50 tu; force = m * acceleration, both neutrons averaged.
import re,sys,math
import numpy as np
M=7e6; W=50
rows=[]
for f in sys.argv[1:]:
    T=[];D=[];PP=[];Z=[]
    for l in open(f,encoding='utf-8',errors='ignore'):
        m=re.match(r't\s+([\d.]+):.*?pos (.*?) \|',l)
        if not m: continue
        P=[[float(c) for c in x.split(',')] for x in re.findall(r'\(([^)]*)\)',m[2])]
        T.append(float(m[1])); D.append([(P[1][k]-P[2][k])/2 for k in (0,1)]); PP.append(math.dist(P[0],P[3])); Z.append((abs(P[1][2]-P[0][2])+abs(P[2][2]-P[3][2]))/2)
    T=np.array(T);D=np.array(D);PP=np.array(PP)
    r=np.hypot(D[:,0],D[:,1])
    for t in np.arange(100,T[-1]-W,100):
        s=abs(T-t)<=W
        if s.sum()<8 or r[s].min()<1.03: continue
        c=[np.polyfit(T[s]-t,D[s][:,k],2) for k in (0,1)]
        p=np.array([q[2] for q in c]);v=np.array([q[1] for q in c]);a=np.array([2*q[0] for q in c])
        u=p/np.hypot(*p);n=np.array([-u[1],u[0]])
        rows.append((np.hypot(*p),-M*a@u,M*a@n,math.degrees((v@n)/np.hypot(*p))*100,PP[s].mean(),f.split('/')[-1].split(chr(92))[-1][:-4],t))
print('  r    inward  across  turn/100tu  p-p')
for q in sorted(rows): print('%.2f  %+6.0f  %+6.0f  %+6.0f  %.2f  %s t%d'%q)
