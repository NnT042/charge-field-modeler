# Sideways force on the neutron pair relative to the protons, frozen runs. usage: python sideways.py file...
import re,sys
for f in sys.argv[1:]:
    F={};T={};ok=False
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.search(r'screen body (\d) .*?force \(([^)]*)\).*?tilt torque (\d+) \(([^)]*)\)',l)
        if m: F[int(m[1])]=[float(x) for x in m[2].split(',')]; T[int(m[1])]=(int(m[3]),m[4])
        ok|='test result: ok' in l
    n=[F[1][i]+F[2][i] for i in(0,1)]; p=[F[0][i]+F[3][i] for i in(0,1)]
    print(f'{f.split("/")[-1][:-4]:28s} ok {ok} | pair {n[0]:+5.0f} {n[1]:+5.0f} | protons {p[0]:+5.0f} {p[1]:+5.0f} | rel x {n[0]-p[0]:+5.0f} rel y {n[1]-p[1]:+5.0f} | tilt torque p0 {T[0]} p3 {T[3]}')
