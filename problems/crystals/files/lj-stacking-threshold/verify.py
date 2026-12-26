"""Use --full for the independent endpoint methods and extreme-gap trials."""
import io
from contextlib import redirect_stdout
from pathlib import Path
import runpy
import sys

ROOT=Path(__file__).resolve().parent
CORE=('registry','scaling','windows')
EXTRA=('stress','hundred','rows')

def replay(name):
    buffer=io.StringIO()
    with redirect_stdout(buffer):
        runpy.run_path(str(ROOT/(name+'.py')),run_name='__main__')
    lines=buffer.getvalue().splitlines()
    expected=(ROOT/(name+'.txt')).read_text(encoding='utf-8').splitlines()
    if expected!=lines:
        raise ArithmeticError('unexpected output from '+name)
    print('OK',name,len(lines),'lines',flush=True)
    return lines

def endpoints(lines):
    result=[]
    for s in lines:
        if s.startswith('h = 0.'):
            z=s.split()
            if len(z[2])!=102 or z[3:6]!=['B','in','1e-112']:
                raise ArithmeticError('endpoint format')
            result.append((int(z[2][2:]),int(z[-2]),int(z[-1])))
    if len(result)!=2 or result[0][0]+1!=result[1][0] or result[0][0]//10**85!=561807233054251:
        raise ArithmeticError('rational bracket')
    return result

def run(full):
    for name in CORE:
        replay(name)
    if full:
        replay('stress')
        a,b=[endpoints(replay(name)) for name in EXTRA[1:]]
        for j,((x,p,q),(y,r,s)) in enumerate(zip(a,b)):
            if x!=y or max(p,r)>min(q,s) or (max(q,s)>=0 if j==0 else min(p,r)<=0):
                raise ArithmeticError('inconsistent endpoint signs')
        print('OK same adjacent rational endpoints, two overlapping nonzero sign intervals')

if __name__=='__main__':
    if sys.argv[1:] not in ([],['--full']):
        raise SystemExit('usage: python -IB -W error verify.py [--full]')
    run(bool(sys.argv[1:]))
