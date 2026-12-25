# Raw photon push along each body's own axis in the frozen He4 sandwich: reported force + the self-force that run subtracted.
# Run from reference/. Doc 15.78.
import re,glob,statistics as s
A=[]
for f in sorted(glob.glob('tc75/*frozen_n050*.txt')+glob.glob('tc76/*frozen*.txt')+glob.glob('tc77/q77_*.txt')):
    t=open(f,encoding='utf-8',errors='replace').read()
    if '_half' in f or 'free' in f: continue
    cal={c:float(re.search(r'self-force '+c+r'\s*: \([-+\d.]+, [-+\d.]+, ([-+\d.]+)\)',t)[1]) for c in('neutron','proton')}
    raw={'neutron':[],'proton':[]}
    for m in re.finditer(r'screen body \d (\w+)\s+at \(.*?\) axis \((.*?)\): force \((.*?)\)',t):
        a=[float(x) for x in m[2].split(',')];F=[float(x) for x in m[3].split(',')]
        raw[m[1]].append(sum(p*q for p,q in zip(a,F))+cal[m[1]])
    if len(raw['neutron'])!=2: continue
    print(f'{f[5:-4]:34s} subtracted {cal["neutron"]:+4.0f} | raw n1, n2 {raw["neutron"][0]:+4.0f} {raw["neutron"][1]:+4.0f}')
    A.append(s.mean(raw['neutron']))
print(f'{len(A)} runs: mean {s.mean(A):.0f}, sd {s.stdev(A):.0f}, se {s.stdev(A)/len(A)**.5:.0f}')
