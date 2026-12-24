# Does the neutron pair leave when its turn round the axis needs more inward force than it gets?
# At n-n = 2.05: turn rate over the last ~100 tu, force needed m w^2 r (m 7e6, r 1) and photon force inward (mean of both neutrons).
import re,sys,math
M=7e6
for f in sys.argv[1:]:
    R=[];prev=None;turn=0
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): gaps ([\d. ]+)\| interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\| axes',l)
        if not m: continue
        g=[float(x) for x in m[2].split()]; P=[[float(c) for c in a.split(',')] for a in re.findall(r'\(([^)]*)\)',m[4])]
        a=math.atan2(P[1][1]-P[2][1],P[1][0]-P[2][0])
        if prev is not None: turn+=(a-prev+math.pi)%(2*math.pi)-math.pi
        prev=a; R.append((float(m[1]),g,turn))
    k=next((i for i,r in enumerate(R) if r[1][3]>2.05),None)
    if k is None: print(f.split('/')[-1],'n-n never past 2.05, max turn %.0f deg'%math.degrees(turn)); continue
    a,b=R[max(0,k-5)],R[min(k+5,len(R)-1)]; w=abs(b[2]-a[2])/(b[0]-a[0])
    print(f'{f.split("/")[-1][:-4]:32s} n-n 2.05 at {R[k][0]:6.0f} | p-p then {R[k][1][2]:.2f} | turn so far {math.degrees(R[k][2]):+5.0f} deg, rate {math.degrees(w)*100:4.0f} deg/100tu | needed inward {M*w*w:5.0f}')
