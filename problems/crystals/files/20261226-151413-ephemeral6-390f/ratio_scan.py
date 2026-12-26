import sys, numpy as np, ratio
from scipy.optimize import brentq
bs=[float(x) for x in sys.argv[1].split(',')]
rhos=np.round(np.arange(1.0,2.51,0.05),3)
for b in bs:
    v=[ratio.cinf(b,r) for r in rhos]
    neg=[r for r,x in zip(rhos,v) if x<0]
    line='b %.4f  min Cinf %.4e at rho %.2f' % (b,min(v),rhos[int(np.argmin(v))])
    if neg:
        i=list(rhos).index(neg[0])
        r1=brentq(lambda r:ratio.cinf(b,r),rhos[i-1],rhos[i],xtol=1e-7)
        j=list(rhos).index(neg[-1])
        r2=brentq(lambda r:ratio.cinf(b,r),rhos[j],rhos[j+1],xtol=1e-7) if j+1<len(rhos) else float('nan')
        line+='  negative for rho in (%.6f, %.6f)' % (r1,r2)
    else: line+='  never negative on grid'
    print(line, flush=True)
