import mpmath as mp, lat, sys
from fractions import Fraction as Fr
dps=int(sys.argv[1]) if len(sys.argv)>1 else 50
lat.set_precision(dps, 3000 if dps>60 else 1200)
K=int(dps*0.62)+8
def B(a,l): return lat.diff_vs_alt(mp.mpf(a),[l],[1],K)
a=mp.mpf('0.96')
for l in ['2247/4000','2809/5000','561807/1000000','35113/62500','5619/10000','4/5']:
    f=Fr(l); print('ABC',l, mp.nstr(B(a,mp.mpf(f.numerator)/f.denominator),15))
for e in ['0.561807233054251','0.561807233054252']:
    print('endpoint',e, mp.nstr(B(a,mp.mpf(e)),8))
l0=mp.findroot(lambda l:B(a,l), (mp.mpf('0.561807'),mp.mpf('0.561808')), solver='anderson', tol=mp.mpf(10)**(-dps+8))
print('root', mp.nstr(l0, dps-10))
