import re,sys,math
# fit ln|L| of the relative neutron pair against time; loss torque per neutron = m*L/tau
for a in sys.argv[1:]:
    m0,f=a.split('@'); M=float(m0); R=[]
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): .*?\| pos (.*?)\|',l)
        if m:
            P=[tuple(map(float,x.split(','))) for x in re.findall(r'\(([^)]*)\)',m[2])]
            R.append((float(m[1]),P[1][0]-P[2][0],P[1][1]-P[2][1]))
    X=[];Y=[];k=4
    for i in range(k,len(R)-k):
        A=0
        for j in range(i-k,i+k): A+=R[j][1]*R[j+1][2]-R[j][2]*R[j+1][1]
        L=A/4/(R[i+k][0]-R[i-k][0])
        if L*(1 if A>0 else -1)>0: X.append(R[i][0]);Y.append(math.log(abs(L)))
    n=len(X);h=n//2
    def fit(x,y):
        mx=sum(x)/len(x);my=sum(y)/len(y);return sum((p-mx)*(q-my) for p,q in zip(x,y))/sum((p-mx)**2 for p in x)
    for nm,x,y in(('all',X,Y),('1st half',X[:h],Y[:h]),('2nd half',X[h:],Y[h:])):
        s=fit(x,y);L=math.exp(sum(y)/len(y));print(f"{f.split('/')[-1]:28s} {nm:9s} L/m {L*1e3:6.2f}e-3 decay time {-1/s:8.0f} loss torque per n {-s*L*M:6.1f}")
