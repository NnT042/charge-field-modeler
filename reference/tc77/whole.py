# How long the free sandwich stays whole: every neutron still over both protons (p-n sideways < limit), n-n and p-p close.
import re,sys,math
def rows(f):
    for l in open(f,encoding='utf-8',errors='replace'):
        m=re.match(r't +([\d.]+): gaps ([\d. ]+)\|.*?\| pos (.*?)\| axes',l)
        if m:
            P=[tuple(float(c) for c in a.split(',')) for a in re.findall(r'\(([^)]*)\)',m[3])]
            c=re.search(r'contact R A (.*?)\| contact steps (\d+)',l)
            yield float(m[1]),[float(x) for x in m[2].split()],P,c[1].strip() if c else '',int(c[2]) if c else 0
print('run | p-p>4.2 | n-n>2.2 | worst p-n>2.6 | FIRST of these | stricter first (4.1, 2.1, 2.45) | last t')
for f in sys.argv[1:]:
    R=list(rows(f)); fi=lambda c:next((r[0] for r in R if c(r[1])),None)
    w=lambda g:max(g[0],g[1],g[4],g[5])
    a=[fi(lambda g:g[2]>4.2),fi(lambda g:g[3]>2.2),fi(lambda g:w(g)>2.6)]
    b=[fi(lambda g:g[2]>4.1),fi(lambda g:g[3]>2.1),fi(lambda g:w(g)>2.45)]
    m=lambda x:min([y for y in x if y] or [None])
    print(f.split('/')[-1],'|',*a,'|',m(a),'|',m(b),'|',R[-1][0])
