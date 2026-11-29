import numpy as np, sys
I=2.8e6; Ls=8.75e5; dt=0.06; k=float(sys.argv[1]); mode=sys.argv[2]
def rot(v,ax,ang):
    ax=ax/np.linalg.norm(ax); return v*np.cos(ang)+np.cross(ax,v)*np.sin(ang)+ax*np.dot(ax,v)*(1-np.cos(ang))
a=np.array([np.sin(0.3),0,np.cos(0.3)]); L=a*Ls; sh=np.array([0,0,1.])
for s in range(20001):
    if s%2000==0: print(f"t {s*dt:6.0f} tilt {np.degrees(np.arccos(a[2])):6.1f}")
    p=sh-a*np.dot(sh,a)
    if mode=="push": L=L+p*k*Ls*dt          # current rule: torque along the target
    elif mode=="cross": L=L+np.cross(a,p)*k*Ls*dt         # torque along a x target
    if mode=="turn":
        ax=np.cross(a,sh); s_=np.linalg.norm(ax)
        if s_>0: g=k*np.arcsin(min(s_,1))*dt; a=rot(a,ax,g); L=rot(L,ax,g)
    L=L-(L-a*np.dot(L,a))*float(sys.argv[3])*dt
    w=(L-a*np.dot(L,a))/I; ang=np.linalg.norm(w)*dt
    if ang>0: a=rot(a,w,ang)
    L=L-a*np.dot(L,a)+a*Ls
