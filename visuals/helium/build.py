# Builds helium.html from template.html, two recorded runs and a flow map. Usage: build.py [map.json]
import json, math, re, sys, os
here = os.path.dirname(os.path.abspath(__file__)); ref = os.path.join(here, '..', '..', 'reference')
mp = sys.argv[1] if len(sys.argv) > 1 else os.path.join(ref, 'tc107', 'q107_5m_map.json')
note = 'the helium without electrons, over its first 600 time units with the neutrons circling,' if 'q107_5m' in mp else 'an earlier run, with the helium held still and the neutrons closer in,'
def run(name, f, kinds, start, open_t):
    v = lambda q: [tuple(map(float, x.split(','))) for x in re.findall(r'\(([^)]*)\)', q)]
    n = len(kinds); T, X, A, O, sg = [0], [[c for p in start for c in p]], [[0] * 2 * n], [0], None
    for l in open(os.path.join(ref, f), encoding='utf-8', errors='replace'):
        m = re.match(r't +([\d.]+):.*?\| pos (.*?)\| axes (.*?)\|', l)
        if not m: continue
        P, Q = v(m[2]), v(m[3]); assert len(P) == len(Q) == n
        sg = sg or [1 if q[2] > 0 else -1 for q in Q]
        # how far the protons are out of place: the largest of the opposite shift, the together shift (tc101/slip.py) and the change of their distance from 4
        o = math.hypot(P[3][0] - P[0][0], P[3][1] - P[0][1]) / 2
        s = math.hypot((P[0][0] + P[3][0] - P[1][0] - P[2][0]) / 2, (P[0][1] + P[3][1] - P[1][1] - P[2][1]) / 2)
        T.append(float(m[1])); X.append([c for p in P for c in p]); A.append([c for q in Q for c in q[:2]]); O.append(round(max(o, s, abs(math.dist(P[0], P[3]) - 4)), 3))
    return dict(name=name, kinds=kinds, t=T, x=X, a=A, off=O, sg=sg, open=open_t)
wide = [(0, 0, -2), (1.5, 0, 0), (-1.5, 0, 0), (0, 0, 2)]
runs = [run('Helium', 'tc101/q101_2_wide_bounce0.5_light_s1.txt', 'pnnp', wide, 7680),
        run('With two electrons', 'tc106/q106_1_he_2e_wide_bounce0.5_light_s2.txt', 'pnnpee', wide + [(0, -1.06, -2.662), (0, 1.06, 2.662)], 1650)]
d = json.load(open(mp)); nr, nz, cnt = d['nr'], d['nz'], d['count']
def smooth(a):  # 3 x 3 cells, weighted by photon count
    r = []
    for i in range(nr):
        for j in range(nz):
            s = w = 0
            for p in range(max(0, i - 1), min(nr, i + 2)):
                for q in range(max(0, j - 1), min(nz, j + 2)):
                    k = p * nz + q; s += a[k] * cnt[k]; w += cnt[k]
            r.append(s / w if w else 0)
    return r
q = lambda a, m: [round(x * m) for x in a]
flow = dict(nr=nr, nz=nz, dr=d['dr'], r_max=d['r_max'], dens=q(d['dens'], 100), vr=q(smooth(d['vr']), 1000), vz=q(smooth(d['vz']), 1000), vp=q(smooth(d['vphi']), 1000), own=q(smooth([1 - x for x in d['tag_amb']]), 100))
shape = dict(r_in=0.27243725849371414, r_out=1, half_h=1, round=0.15370935794436974)  # contact washer printed by the run
js = json.dumps(dict(runs=runs, flow=flow, shape=shape, re=0.2), separators=(',', ':'))
h = open(os.path.join(here, 'template.html'), encoding='utf-8').read().replace('/*DATA*/', js).replace('__MAPNOTE__', note)
open(os.path.join(here, 'helium.html'), 'w', encoding='utf-8').write(h); print('helium.html', len(h) // 1024, 'KB', '|', note)
