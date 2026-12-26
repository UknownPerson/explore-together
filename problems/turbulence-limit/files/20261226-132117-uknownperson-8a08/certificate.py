"""Independent arithmetic and robustness checks on the supplied data.
Run python -I -B certificate.py  (Python 3.12 standard library, no network).
No project files or account, external modules or stored predictions required.
Nonlinear transformations use Decimal, not a formal interval library.
"""
import sys
from pathlib import Path
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from itertools import product
sys.path.insert(0, str(Path(__file__).resolve().parent))
import recheck as rc

getcontext().prec = 68
KEY = "BCDEFG"
TT = (-1, 1)
eps = D("1e-54")

def dec(f):
    return D(f.numerator) / D(f.denominator)

def half(s):
    return F(10) ** D(s).as_tuple().exponent / 2

def parabola(x, y):
    # Exact Lagrange polynomial in unshifted coordinates.
    a = b = c = 0
    for j in range(3):
        l, r = x[j-2], x[j-1]
        w = y[j] / ((x[j]-l)*(x[j]-r))
        a += w
        b -= w*(l+r)
        c += w*l*r
    v = -b/(2*a)
    assert a < 0 and x[0] < v < x[2]
    return v, c+b*v/2

def printed(k):
    # Require the selected point and membership in the window to be stable.
    vals = [(F(s),F(t),half(s),half(t)) for _,s,_,t,_ in rc.ROWS[k]]
    assert all(x+h<5 or x-h>40 or 5<=x-h<=x+h<=40 for x,y,h,b in vals)
    w = [j for j,(x,*_) in enumerate(vals) if 5<=x<=40]
    i = max(w, key=lambda j: vals[j][1])
    assert w[0]<i<w[-1]
    assert all(vals[i][1]-vals[i][3] > vals[j][1]+vals[j][3] for j in w if i!=j)
    x, y, dx, dy = map(list, zip(*vals[i-1:i+2]))
    # v lies strictly right of node 1 if the following lower bound on
    # the numerator of q'(x1) is positive. Strict concavity follows from
    # the stable interior grid maximum. Consequently the height derivatives
    # have signs (+,-,+) for x, (-,+,+) for y on the entire input box.
    left = x[1]-x[0]+dx[1]+dx[0]
    right = x[2]-x[1]-dx[2]-dx[1]
    assert right>0 and x[1]-dx[1]>x[0]+dx[0]
    assert right**2*(y[1]-dy[1]-y[0]-dy[0]) > left**2*(y[1]+dy[1]-y[2]+dy[2])
    def moved(s):
        return parabola([x[j]+s[j]*dx[j] for j in range(3)],
                        [y[j]+s[j+3]*dy[j] for j in range(3)])[1]
    signs = (1,-1,1,-1,1,1)
    lo, hi = moved([-v for v in signs]), moved(signs)
    corners = [moved(v) for v in product(TT,repeat=6)]
    assert (min(corners),max(corners)) == (lo,hi)
    u,p = parabola(x,y)
    # Exact positive control on each actual grid, including nonuniform steps.
    xx = [v[0] for v in vals]
    yy = [8-(z-F("14.4"))**2/40 for z in xx]
    j = max(w,key=lambda j:yy[j])
    assert parabola(xx[j-1:j+2],yy[j-1:j+2])==(F("14.4"),8)
    print(k, "line", rc.ROWS[k][i][0], "dy_round_P", format(dec(max(p-lo,hi-p)),'.9E'))
    return dec(p),dec(y[1]),dec(lo),dec(hi)

def mat():
    # Response to four unit vectors using the two-by-two normal equations.
    xx = [D(rc.INPUT[k]["x"]) for k in KEY]
    rows = []
    for t in [[x.ln() for x in xx], [-1/x.sqrt().sqrt() for x in xx]]:
        sm, sq = sum(t[:4]),sum(u*u for u in t[:4])
        for k in (4,5):
            w = [(sq-sm*v+t[k]*(4*v-sm))/(4*sq-sm**2) for v in t[:4]]
            assert abs(sum(w)-1)<eps
            rows.append([-u for u in w]+[D(k==4),D(k==5)])
    return rows

def dot(a,b):
    return sum(u*v for u,v in zip(a,b))

def score(e):
    return (abs(e[2])+abs(e[3])-abs(e[0])-abs(e[1]))/2

def grad(A, signs):
    return [dot([-signs[0],-signs[1],signs[2],signs[3]],c)/2 for c in zip(*A)]

def analyze(A, p, grid=False):
    e = [dot(row,p) for row in A]
    original = (-1,-1,1,1)
    assert all(s*x>0 for s,x in zip(original,e))
    g = grad(A,original)
    gap = -score(e)
    assert gap>0 and min(map(abs,g))>0
    print("grid" if grid else "quadratic", "S", format(-gap,".14f"),
          "gradient",*[format(x,".12f") for x in g])
    def amount(cols):
        return gap/sum(abs(g[j]) for j in cols)
    def first(row,cols):
        den = sum(abs(A[row][j]) for j in cols)
        return abs(e[row])/den if den else D('Infinity')
    def actual(delta):
        return score([v+dot(row,delta) for row,v in zip(A,e)])
    allcols = range(6)
    r = amount(allcols)
    assert abs(actual([D('.25')]*6)+gap)<eps
    print("uniform r",format(r,'.15f'),"first zero radii",
          *[format(first(i,allcols),'.12f') for i in range(4)])
    for step in [-1,0,1]:
        u = r + step*D('1e-6')
        best,sign = max((actual([u*s for s in v]),v) for v in product(TT,repeat=6))
        assert all(s*z>0 for s,z in zip(sign,g))
        assert abs(best-step*D('1e-6')*sum(map(abs,g)))<eps
    if grid:
        # Only F may move: |e_QF|-|e_LF| can never exceed the prediction gap.
        bound = (abs(e[2]-e[0])+abs(e[3])-abs(e[1]))/2
        assert bound<0 and abs(actual([0,0,0,0,-e[0],0])-bound)<eps
        assert amount([4])>first(0,[4])
        print("F-only invalid linear root",format(amount([4]),'.14f'),
              "max S",format(bound,'.14f'))
        return
    # This dual-norm bound covers ALL nonnegative, unequal coordinate caps.
    # The simplex sum |g_j| r_j <= gap lies strictly inside the same region.
    margins = [abs(v)-gap*max(abs(a/b) for a,b in zip(row,g)) for row,v in zip(A,e)]
    assert min(margins)>0
    print("simplex residual margins",*[format(x,'.12f') for x in margins])
    print("coefficients for separate train/test caps",sum(map(abs,g[:4])),sum(map(abs,g[4:])))
    print("train only",amount(range(4)),"test only",amount([4,5]))
    print("single-coordinate radii",*[format(amount([j]),'.12f') for j in allcols])
    for mask in range(1,64):
        cols = [j for j in allcols if mask & (1<<j)]
        u = amount(cols)
        assert u<min(first(i,cols) for i in range(4))
        witness = [u.copy_sign(g[j]) if j in cols else D(0) for j in allcols]
        assert abs(actual(witness))<eps
        for signs in product(TT,repeat=4):
            if signs==original:
                assert abs(dot(grad(A,signs),p)+gap)<eps
                continue
            # Necessary lower bound for access, not a feasibility assertion.
            entry = max(first(i,cols) for i in range(4) if signs[i]!=original[i])
            assert entry>u
    # Check scores for all sign formulas on corners of three boxes.
    for scale in [D('.01'),D('.1'),D('.5')]:
        for sign in product(TT,repeat=6):
            pp = [v+scale*s for v,s in zip(p,sign)]
            vals = [dot(row,pp) for row in A]
            signs = tuple(1 if v>=0 else -1 for v in vals)
            assert abs(dot(grad(A,signs),pp)-score(vals))<eps
    print("16 branches x 63 nonempty masks OK")
    return g

def synthetic():
    # Maximize the stated profile by solving the derivative, then compare
    # with the bracketing points of the finite log mesh in the original test.
    def f(y):
        z = (y/15).ln()
        return 8*(-z*z/D('1.62')).exp()*(1+D('.15')*z)
    z = ((1+D('.0729')).sqrt()-1)/D('.30')
    x = 15*z.exp()
    p = f(x)
    h = D(8).ln()/2000000
    j = int((x/5).ln()/h)
    ref,n = max((f(5*(h*i).exp()),i) for i in (j,j+1))
    dx = 5*(h*n).exp()-x
    print('synthetic truth',x,p,'mesh index',n,'bias',dx,ref-p)
    maxima = [D(0)]*4
    for key in rc.ROWS:
        data = [(D(s),dec(half(s))) for _,s,*_ in rc.ROWS[key] if 5<=D(s)<=40]
        y = [s for s,b in data]
        v = list(map(f,y))
        i = v.index(max(v))
        # No point straddles the analytic optimum. Bound f over each input
        # interval by monotonicity, with 1e-50 numerical padding.
        bands = []
        for a,b in data:
            assert abs(x-a)>b
            left,right = sorted([f(a-b),f(a+b)])
            bands.append((left-D('1e-50'),right+D('1e-50')))
        assert bands[i][0] > max(t[1] for j,t in enumerate(bands) if j!=i)
        peak_y,peak_v = parabola(y[i-1:i+2],v[i-1:i+2])
        errs = [abs(y[i]-x),abs(v[i]-p),abs(peak_y-x),abs(peak_v-p)]
        maxima = list(map(max, maxima, errs))
        if key=='B':
            assert p-bands[i][1]>D('.008210079')
            assert ref-bands[i][1]>D('.0082')
        if key=='E':
            # Lower bound on shift of the vertex, using h1,h2 for spacings,
            # a,b for the peak minus the left/right ordinates.
            l,m,r = y[i-1:i+2]
            L,M,R = [b for a,b in data[i-1:i+2]]
            d,e,g = bands[i-1:i+2]
            hmax,kmin,kmax = m-l+L+M,r-m-M-R,r-m+M+R
            amin,amax,bmax = e[0]-d[1],e[1]-d[0],e[1]-g[0]
            num = kmin**2*amin-hmax**2*bmax
            assert num>0
            low = m-M+num/(2*(kmax*amax+hmax*bmax))-x
            print('E lower y error (rounding test)',low)
            assert low>D('.15185') and low-dx>D('.15')
    print("max errors grid y,P; quadratic y,P",*[format(x,'.14f') for x in maxima])
    assert maxima[0]<D('.67') and D('.0082')<maxima[1]<D('.008211')
    assert D('.15')<maxima[2]<D('.152') and maxima[3]<D('.0037')

def main():
    for vals in [(1,2,3,4),(1,3,3,1),(1,2,float("nan"),1)]:
        try:
            rc.which(list(zip([5,10,20,40],vals)))
        except (ValueError,AssertionError):
            continue
        raise ValueError("invalid peak accepted")
    data = {k:printed(k) for k in rc.ROWS}
    assert max(max(t[0]-t[2],t[3]-t[0]) for t in data.values())<D("1e-9")
    A = mat()
    g = analyze(A,[data[k][0] for k in KEY])
    analyze(A,[data[k][1] for k in KEY],True)
    # The extrema of the linear threshold occur at opposite corners.
    radii = []
    for sides in product([2,3],repeat=6):
        vals = [data[k][s] for k,s in zip(KEY,sides)]
        e = [dot(row,vals) for row in A]
        assert all(a*b>0 for a,b in zip(e,[-1,-1,1,1]))
        r = -score(e)/sum(map(abs,g))
        assert all(abs(v)>r*sum(map(abs,row)) for row,v in zip(A,e))
        radii.append(r)
    print("rounding r span",min(radii),max(radii))
    synthetic()
    print("PASS")

if __name__=='__main__':
    main()
