import sys, numpy as np, search, search2
from scipy.optimize import minimize
def gap(b, s, w, cap):
    hs=[b*(1+(cap-1)*x) for x in s]
    n=len(w); per=n if n%2==0 else 2*n
    alt=[1 if j%2==0 else -1 for j in range(per)]
    return search2.estar(0.96,hs,list(w))-search2.estar(0.96,[hs[j%n] for j in range(per)],alt)
cap=float(sys.argv[1]); nmax=int(sys.argv[2]); bs=[float(x) for x in sys.argv[3].split(',')]
rng=np.random.default_rng(3)
for b in bs:
    best=(np.inf,None,None)
    for w in search.words(nmax):
        n=len(w)
        for st in range(3):
            x0=rng.random(n) if st else np.zeros(n)
            if st==2: x0=np.round(rng.random(n))
            r=minimize(lambda x:gap(b,x,w,cap)*1e4,x0,method='L-BFGS-B',bounds=[(0,1)]*n)
            if r.fun/1e4<best[0]: best=(r.fun/1e4,w,r.x)
    v,w,x=best
    print('cap %.2f b %.4f min gap %.6e word %s h/b=%s'%(cap,b,v,''.join('+' if e>0 else '-' for e in w),','.join('%.3f'%(1+(cap-1)*t) for t in x)),flush=True)
