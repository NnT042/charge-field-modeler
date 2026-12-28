# Free pnnp runs in time blocks: proton and neutron axis tilt from z, contact steps, p-p, circle, sideways shifts.
import re,math,sys
B=int(sys.argv[1])
for f in sys.argv[2:]:
    print('==',f.replace('\\','/').split('/')[-1]); R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+):.*?\| interaction \(x,z\): (.*?)\| max.*?\| pos (.*?)\| axes (.*?)\|.*?contact steps (\d+)',l)
        if not m: continue
        v=lambda q:[tuple(map(float,a.split(','))) for a in re.findall(r'\(([^)]*)\)',q)]
        F,P,A=v(m[2]),v(m[3]),v(m[4]); t=[math.degrees(math.atan2(math.hypot(*a[:2]),abs(a[2]))) for a in A]
        r=math.hypot(P[1][0]-P[2][0],P[1][1]-P[2][1])/2
        # nearest sideways distance from a proton's axis to a neutron
        near=min(math.hypot(P[i][0]-P[j][0],P[i][1]-P[j][1]) for i in (0,3) for j in (1,2))
        R.append((float(m[1]),math.dist(P[0],P[3]),(F[0][1]-F[3][1])/2,r,near,(t[0]+t[3])/2,(t[1]+t[2])/2,int(m[5])))
    for i in range(0,len(R)-B,B):
        w=R[i:i+B]; a=lambda k:sum(q[k] for q in w)/B
        print(f'  t {w[-1][0]:5.0f} p-p {a(1):.3f} push in {a(2):+4.0f} r {a(3):.2f} nearest {a(4):.2f} (min {min(q[4] for q in w):.2f}) tilt p {a(5):4.1f} n {a(6):4.1f} contact steps {R[i+B][7]-w[0][7]}')
        if a(1)>5: break
