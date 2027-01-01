# What could pay for a proton's spin? From held runs: W = axial momentum the incoming photons bring through the two halves of each proton (toward the body, both halves added), the spin it gives away per tu, and W x 1 body radius / (loss per unit push) = the push a fan could keep up that turns all of that momentum sideways at its rim.
import re, sys
for f in sys.argv[1:]:
    T = open(f, encoding='utf-8', errors='replace').read()
    k = float(re.search(r'sprinkler: escapes carry ([\d.]+)', T)[1])
    loss = {int(b): float(v) for b, v in re.findall(r'p(\d) ([-+]\d+)', re.search(r'spin torque about each.*', T)[0])}
    out = []
    for b in loss:
        s = re.split(r'push by source, body', T.split(f'push by source, body {b} ')[1])[0]
        W = W2 = 0; n = 0
        for name, pole, cnt, fo in re.findall(r'^  (\S.*?) +([NS]) entry: +(\d+) /.*?\| +([-+][\d.]+)', s, re.M):
            n += int(cnt); W += abs(float(fo))
        out.append(f'p{b} in {n} W {W:6.0f} loss {loss[b]:6.0f} push kept up {W*k/-loss[b]:.3f}')
    print(f.replace('\\','/').split('/')[-1][:34], '|', ' | '.join(out))
