# Doc 15.98: what a charge flow map says about a tiny electron. Usage: stream.py map.json...
# A tiny ball that takes in every photon reaching it and sends it out evenly is pushed along J = density x mean velocity (in units of the outside density x c).
# Prints J on the axis and along the equator, how well J balances (div J, outside the trace), and every place on the axis where J is zero, with the pull back along and across the axis (negative = back).
import json, sys
import numpy as np
for f in sys.argv[1:]:
    d = json.load(open(f)); nr, nz, h, R = d['nr'], d['nz'], d['dr'], d['r_max']
    g = lambda k: np.array(d[k]).reshape(nr, nz)
    n = g('dens'); Jr, Jz = n*g('vr'), n*g('vz')
    r = (np.arange(nr)+.5)*h; z = (np.arange(nz)+.5)*h-R
    print('==', f.replace('\\', '/').split('/')[-1], 'free path', d['lambda'])
    # axis value: area-weighted over the inner 3 rings (r < 0.3)
    w = r[:3]/r[:3].sum(); ax = (w[:, None]*Jz[:3]).sum(0)
    # fold by mirror symmetry when there is one proton at the centre
    print('  along the axis  z:Jz ', ' '.join(f'{z[j]:.2f}:{(ax[j]-ax[nz-1-j])/2:+.3f}' for j in range(nz//2, nz, 4)))
    e = nz//2; eq = Jr[:, e-2:e+2].mean(1)
    print('  along the equator r:Jr', ' '.join(f'{r[i]:.2f}:{eq[i]:+.3f}' for i in range(2, nr, 4)))
    # net outflow through closed cylinders of growing size (should be 0 in steady flow)
    for a in (1.0, 1.5, 2.0, 3.0, 4.0):
        i = round(a/h); jl, jh = nz//2-i, nz//2+i
        side = 2*np.pi*a*h*((Jr[i-1, jl:jh]+Jr[i, jl:jh])/2).sum()
        top = (2*np.pi*r[:i]*h*((Jz[:i, jh-1]+Jz[:i, jh])/2)).sum(); bot = -(2*np.pi*r[:i]*h*((Jz[:i, jl-1]+Jz[:i, jl])/2)).sum()
        print(f'  cylinder +-{a}: out the side {side:+.3f}, ends {top+bot:+.3f}, net {side+top+bot:+.3f}')
    k = np.ones(5)/5; s = np.convolve(ax, k, 'same')
    for j in range(3, nz-4):
        if s[j]*s[j+1] < 0:
            gz = (s[j+2]-s[j-1])/(3*h); gr = (Jr[:4, j-1:j+3].mean(1)*r[:4]).sum()/(r[:4]**2).sum()
            print(f'  J = 0 on the axis at z {z[j]+h/2:+.2f}: slope along {gz:+.3f}, across {gr:+.3f}, sum along + 2 x across {gz+2*gr:+.3f}')
