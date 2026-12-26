# Momentum bookkeeping of the proton pair: does the speed of parting follow from the measured field push?
# d(p-p)/dt from the 4-decimal gaps; expected change = (outward push)/m. What is left over must come from contacts.
# Usage: kicks.py mass files...
import re, sys, statistics as s
M = float(sys.argv[1])
for f in sys.argv[2:]:
    R = []
    for l in open(f, encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+): gaps ([\d. ]+)\| interaction \(x,z\): (.*?)\| max.*contact steps (\d+)', l)
        if m:
            F = [tuple(map(float, a.split(','))) for a in re.findall(r'\(([^)]*)\)', m[3])]
            R.append((float(m[1]), float(m[2].split()[2]), F[3][1]-F[0][1], int(m[4])))
    print('==', f.replace('\\','/').split('/')[-1])
    cum_field = cum_left = 0; n = max(1, len(R)//30)
    for i in range(1, len(R)-1):
        dt = R[i][0]-R[i-1][0]
        v0 = (R[i][1]-R[i-1][1])/dt; v1 = (R[i+1][1]-R[i][1])/dt
        field = (R[i][2]+R[i+1][2])/2*dt/M
        cum_field += field; cum_left += (v1-v0)-field
        if i % n == 0 or R[i+1][3]-R[i][3] and R[i][0] > R[-1][0]*.4:
            print(f'  t {R[i][0]:6.0f} pp {R[i][1]:.4f} parting speed {v1*1e5:+7.1f}e-5 | field total {cum_field*1e5:+7.1f} other total {cum_left*1e5:+7.1f} | contacts in next row {R[i+1][3]-R[i][3]}')
