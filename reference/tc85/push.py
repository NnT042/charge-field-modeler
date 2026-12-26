# Frozen sandwich (pnnp, protons on z, neutrons on x): mean push per proton outward (+) and per neutron inward (+),
# error over the log blocks. Usage: push.py files...
import re, sys, statistics as s
g = lambda v: f"{s.mean(v):+5.0f} +/- {s.stdev(v)/len(v)**.5:.0f}"
for f in sys.argv[1:]:
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.search(r'interaction \(x,z\):(.*?)\| max', l)
        if m:
            R.append([(float(a), float(b)) for a, b in re.findall(r'\(([-+\d.]+),([-+\d.]+)\)', m[1])])
    if len(R) < 2 or len(R[0]) != 4:
        print(f, 'rows', len(R)); continue
    out = [(r[3][1] - r[0][1]) / 2 for r in R]
    inn = [(r[2][0] - r[1][0]) / 2 for r in R]
    print(f"{f.split('/')[-1]:28s} rows {len(R)} proton out {g(out)}  (lower {g([-r[0][1] for r in R])}, upper {g([r[3][1] for r in R])})  neutron in {g(inn)}")
