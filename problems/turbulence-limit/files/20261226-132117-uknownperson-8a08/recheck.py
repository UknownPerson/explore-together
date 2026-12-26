"""Post-comparison checks. Python 3.12 standard library, offline, no file writes.
python -I -B recheck.py [original-entry-attachment-folder]
For raw data, authorship, modifications and CC BY 4.0 see sources.json.
Comparison target: GavinNull, OpenSciLang 20261226-075019-gavinnull-36cb.
"""
from pathlib import Path
from math import log,exp,sqrt,fsum,copysign,isfinite
from statistics import mean
from decimal import Decimal as D,getcontext
import sys,json,hashlib
if not __debug__: raise RuntimeError("Run without -O")
getcontext().prec=42
P=Path(__file__).resolve().parent
def sha(b): return hashlib.sha256(b).hexdigest()
META=json.loads((P/'sources.json').read_bytes())
INPUT=META['inputs']
X={k:float(r['x']) for k,r in INPUT.items() if k!='table'}
def load():
    data=(P/'profiles.tsv').read_bytes().replace(b'\r\n',b'\n')
    assert sha(data)==META['profiles_LF_SHA256']
    split={k:[] for k in X}
    for line in data.decode('ascii').splitlines()[1:]:
        k,num,y,u,v,t=line.split()
        split[k].append((int(num),y,u,v,t))
    return split
ROWS=load()
def which(rows,lo=5,hi=40):
    if not all(isfinite(x) and isfinite(v) for x,v in rows): raise ValueError("nonfinite")
    w=[j for j,(x,y) in enumerate(rows) if lo<=x<=hi]
    i=max(w,key=lambda j:rows[j][1])
    assert w[0]<i<w[-1] and sum(rows[j][1]==rows[i][1] for j in w)==1
    return i,w
def vertex(rows,i):
    (l,u),(m,v),(r,w)=rows[i-1:i+2]
    h,k=m-l,r-m
    a=((w-v)/k+(u-v)/h)/(h+k)
    b=(w-v)/k-a*k
    assert a<0 and l<=m-b/(2*a)<=r
    return m-b/(2*a),v-b*b/(4*a)
def spline(rows,i,w):
    # Not-a-knot spline from second derivatives. Compare on specified 4001-point mesh.
    a=max(0,w[0]-3)
    x,y=zip(*rows[a:w[-1]+4])
    h=[r-l for l,r in zip(x,x[1:])]
    d=[(r-l)/z for l,r,z in zip(y,y[1:],h)]
    n=len(x)
    A=[[0.]*(n+1) for _ in x]
    A[0][0:3]=[-h[1],h[0]+h[1],-h[0]]
    A[-1][-4:-1]=[-h[-1],h[-2]+h[-1],-h[-2]]
    for j in range(1,n-1):
        A[j][j-1:j+2]=[h[j-1],2*(h[j-1]+h[j]),h[j]]
        A[j][-1]=6*(d[j]-d[j-1])
    for j in range(n):
        p=max(range(j,n),key=lambda k:abs(A[k][j]))
        A[j],A[p]=A[p],A[j]
        A[j]=[v/A[j][j] for v in A[j]]
        for k in range(n):
            if j!=k and A[k][j]: A[k]=[u-A[k][j]*v for u,v in zip(A[k],A[j])]
    M=[row[-1] for row in A]
    j=i-a
    def value(t):
        k=j-int(t<x[j])
        v=(t-x[k])/h[k]
        u=1-v
        return y[k]*u+y[k+1]*v+h[k]**2*((u**3-u)*M[k]+(v**3-v)*M[k+1])/6
    t=max((x[j-1]+(x[j+1]-x[j-1])*k/4000 for k in range(4001)),key=value)
    return t,value(t)
def syn(rows):
    # analytically stationary in z=ln(y/15), 0.15 z^2 + z - 0.15*0.81 = 0
    b,s=D('0.15'),D('0.9')
    root=2*b*s*s/(1+(1+4*b*b*s*s).sqrt())
    def g(z): return 8*(-z*z/(2*s*s)).exp()*(1+b*z)
    x,v=15*root.exp(),g(root)
    samples=[(t,g((t/15).ln())) for t in rows if 5<=t<=40]
    i,_=which(samples)
    u,w=vertex(samples,i)
    return dict(true_y=x,true_P=v,grid_y=samples[i][0]-x,grid_P=samples[i][1]-v,quad_y=u-x,quad_P=w-v)
def profile(k):
    raw=ROWS[k]
    digest=INPUT[k]['sha256']
    t=[(float(row[1]),float(row[3])) for row in raw]
    assert all(y1<y2 for (y1,_),(y2,_) in zip(t,t[1:]))
    i,w=which(t)
    assert all(which(t,*win)[0]==i for win in [(3,30),(8,25),(5,100)])
    y,p=vertex(t,i)
    ly,lp=vertex([(log(a),b) for a,b in t],i)
    sy,sp=spline(t,i,w)
    near=log(t[1][1]/t[0][1])/log(t[1][0]/t[0][0])
    # Three-point nonuniform derivative in the two interior regions.
    stress=[[],[]]
    for j in range(1,len(t)-1):
        x=t[j][0]
        if not 1<x<.9*X[k]: continue
        l,m,r=[float(row[2]) for row in raw[j-1:j+2]]
        h=x-t[j-1][0]; g=t[j+1][0]-x
        deriv=((m-l)*g/h+(r-m)*h/g)/(g+h)
        stress[int(x>40)].append(abs(float(raw[j][4])+deriv-1+x/X[k]))
    return dict(sha256=digest,source_line=raw[i][0],grid_y=t[i][0],grid_P=t[i][1],quad_y=y,quad_P=p,
        qlog_y=exp(ly),qlog_P=lp,spl_y=sy,spl_P=sp,dy_at_peak=(t[i+1][0]-t[i-1][0])/2,
        near_wall_logslope=near,max_beyond_win=max(v for u,v in t if u>40),
        residual=list(map(max,stress)),synthetic=syn([D(row[1]) for row in raw]),
        decimated=[vertex(t[j::2],which(t[j::2])[0]) for j in (0,1)] if k=='C-FY' else [])
z={'L':log,'Q':lambda x:-1/sqrt(sqrt(x))}
def weights(m,train,x):
    t=[z[m](X[k]) for k in train]
    u=mean(t)
    d=fsum((v-u)**2 for v in t)
    return [1/len(t)+(v-u)*(z[m](x)-u)/d for v in t]
def dot(a,b):return fsum(x*y for x,y in zip(a,b))
def ols(m,train,obs):
    w=lambda x: weights(m,train,x)
    v=[obs[k] for k in train]
    pred=lambda x:dot(w(x),v)
    a,b=[z[m](X[k]) for k in train[:2]]
    slope=(pred(X[train[1]])-pred(X[train[0]]))/(b-a)
    err=[obs[k]-pred(X[k]) for k in train]
    return dict(coef=[pred(X[train[0]])-a*slope,slope],resid_BE=err,
        rms_resid=sqrt(mean(e*e for e in err)),pred={k:pred(X[k]) for k in 'FG'},
        error={k:obs[k]-pred(X[k]) for k in 'FG'},
        extrapolation=[pred(x) for x in [24000,50000,100000]] if len(train)==6 else [])
def evaluate(train,obs):
    fit={m:ols(m,train,obs) for m in z}
    delta=[abs(fit['Q']['error'][k])-abs(fit['L']['error'][k]) for k in 'FG']
    return dict(**fit,diff_F_G_MAE=delta+[mean(delta)])
def stability(obs):
    # S = MAE(Q)-MAE(L). While bracketed, S linear in all six peaks.
    train='BCDE'
    W={m:{k:weights(m,train,X[k]) for k in 'FG'} for m in z}
    g=[-sum(W[m][k][i] for m in z for k in 'FG')/2 for i in range(4)]+[1.,1.]
    base=evaluate(train,obs)
    radius=-base['diff_F_G_MAE'][2]/sum(map(abs,g))
    # As long as p>=Q, replacing |L-p| by L-p gives an upper bound everywhere.
    margins={k:base['Q']['error'][k]-radius*(1+sum(map(abs,W['Q'][k]))) for k in 'FG'}
    assert min(margins.values())>0
    def move(r):
        return evaluate(train,{k:obs[k]+copysign(r,t) for k,t in zip('BCDEFG',g)})
    hit=move(radius)
    assert all(hit['L']['error'][k]<0 for k in 'FG')
    assert abs(hit['diff_F_G_MAE'][2])<1e-12
    assert move(radius-1e-6)['diff_F_G_MAE'][2]<0<move(radius+1e-6)['diff_F_G_MAE'][2]
    translated=evaluate(train,{k:v+.25 for k,v in obs.items()})
    assert abs(translated['diff_F_G_MAE'][2]-base['diff_F_G_MAE'][2])<1e-12
    return dict(weights=W,gradient=g,radius=radius,margins=margins,
        at_tie=hit['diff_F_G_MAE'],plus=move(radius+1e-6)['diff_F_G_MAE'],minus=move(radius-1e-6)['diff_F_G_MAE'])

def main():
    target=Path(sys.argv[1]) if len(sys.argv)==2 else None
    data={k:profile(k) for k in X}
    tabsha=INPUT['table']['sha256']
    summary={k:dict(x=float(x),p=float(p),y=float(y),diff=data[k]['quad_P']-float(p))
             for k,(i,x,p,y) in INPUT['table']['rows'].items()}
    peaks={k:s['quad_P'] for k,s in data.items()}
    tests={key:evaluate('BCDE',{k:s[key] for k,s in data.items()}) for key in ('grid_P','quad_P','qlog_P','spl_P')}
    base=tests['quad_P']
    for k in ['C-FY','C-L','C-LL']: tests[k]=evaluate(['B',k,'D','E'],peaks)
    tests['six']=evaluate('BCDEFG',peaks)
    for keys in ('C','F','CF'):
        tests['table_'+keys]=evaluate('BCDE',{**peaks,**{k:summary[k]['p'] for k in keys}})
    for m in z:
        a,b=base[m]['coef']
        tests['syn_'+m]=evaluate('BCDE',{k:a+b*z[m](x) for k,x in X.items()})
        assert tests['syn_'+m][m]['rms_resid']<1e-12
        assert tests['syn_'+m]['Q' if m=='L' else 'L']['rms_resid']>.02
    st=stability(peaks)
    result=dict(profiles=data,table_sha256=tabsha,summary=summary,tests=tests,stability=st)
    if target:
        records={}
        for part in ('BE','FG','Cvariants'): records.update(json.loads((target/f'peaks_{part}.json').read_bytes()))
        assert set(records)==set(data)
        for k,v in records.items():
            assert data[k]['sha256']==v['sha256'] and X[k]==v['Re_tau_table']
        diff={name:max(abs(data[k][name]-v[name]) for k,v in records.items()) for name in
              ('grid_y','grid_P','quad_y','quad_P','spl_y','spl_P','qlog_y','qlog_P','dy_at_peak','near_wall_logslope','max_beyond_win')}
        raw=(target/'predictions_FG.json').read_bytes().replace(b'\r\n',b'\n')
        ref=json.loads(raw)
        for field in ['coef','resid_BE','rms_resid','pred']:
            def values(x):
                if isinstance(x,dict): return [x[k] for k in 'FG']
                return x if isinstance(x,list) else [x]
            diff[field]=max(abs(u-v) for name in ('grid_P','quad_P') for m,model in [('L','log'),('Q','inv4')]
              for u,v in zip(values(tests[name][m][field]),values(ref[name+':'+model][field])))
        result['comparison']=dict(max_abs_diff=diff,LF=sha(raw),CRLF=sha(raw.replace(b'\n',b'\r\n')))
    # Keep forecasts fixed for test-only diagnostics. Changing E uses the same equations.
    for name,train_header in [('header_FG',False),('header_EFG',True)]:
        tmp=X.copy()
        for k in ('EFG' if train_header else 'FG'): X[k]=float(INPUT[k]['header_x'])
        tests[name]=evaluate('BCDE',peaks)
        X.update(tmp)
    tests['grid_target_only']=evaluate('BCDE',{**peaks,**{k:data[k]['grid_P'] for k in 'FG'}})
    for label,fit in tests.items():
        fit['MAE']={m:mean(map(abs,fit[m]['error'].values())) for m in 'LQ'}
    for key in ('grid_P','quad_P'):
        for k in 'FG':
            assert tests[key]['L']['error'][k]<0<tests[key]['Q']['error'][k]
    print(json.dumps(result,default=str,indent=2))
if __name__=='__main__': main()

