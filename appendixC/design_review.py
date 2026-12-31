"""Reproduce Appendix C and the course project. Python 3, standard library.
Run from appendixC/: python design_review.py. The three cards are teaching data.
"""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent.parent / "appendixA"))  # tile.py
from math import ceil, floor, isfinite, log, sqrt
from tile import evaluate, P

TMAX, AMAX = 316.15, 5e-8
APE = evaluate(1, 1)['A']
LIMIT = AMAX / APE

def best_v(n, p=P, step=None):
    """Use monotonicity on the stable branch. Keep the feasible bracket end."""
    def passes(v):
        r = evaluate(v,n,p)
        return isfinite(r['T']) and r['T'] <= TMAX and r['A'] <= AMAX + 1e-21
    if not passes(.4):
        return None
    lo, hi = .4, 1.2
    if passes(hi):
        lo = hi
    else:
        for _ in range(50):
            mid = (lo + hi)/2
            if passes(mid):
                lo = mid
            else:
                hi = mid
    if step:
        lo = .4 + floor((lo-.4)/step+1e-11)*step
        if not passes(lo):
            lo -= step
    assert passes(lo)
    return evaluate(lo,n,p)['R']/1e12, n, lo

def sweep(step=None, p=P):
    return [z for n in range(10,1001) if (z:=best_v(n,p,step)) is not None]

# pJ/issued slot, pJ/valid partial word (includes combination), pJ/issue,
# microseconds/issue, microwatts standing, nJ/refill, microseconds/refill
CARDS={'D':(1,20,500,20,4,0,0),'V':(.65,25,650,35,5,0,0),
       'F':(.1,65,900,22,3,600,130)}
def cost(name,b,K=100,rate=1000):
    e,a,h,t,p,w,u = CARDS[name]
    j=ceil(96/b)*ceil(160/b)
    m=96*ceil(160/b)
    dyn=(j*b*b*e+m*a+j*h)/1000
    return dyn,p*1000/rate,w/K,dyn+p*1000/rate+w/K,j*t,j*t+u

def check_matrix():
    # Signed four-bit inputs. Zero pad edges, reduce at full integer precision.
    x=[(3*i+1)%16-8 for i in range(160)]
    mat=[[(7*i+5*j+1)%16-8 for i in range(160)] for j in range(96)]
    gold=[sum(v*w for v,w in zip(x,row)) for row in mat]
    for b in (64,128):
        y=[0]*96
        for r in range(0,96,b):
            for c in range(0,160,b):
                for j in range(r,min(r+b,96)):
                    y[j]+=sum(x[i]*mat[j][i] for i in range(c,min(c+b,160)))
        assert y==gold and all(-32768<=v<32768 for v in y)
    return gold[0], gold[-1], sum(gold)

def hv(points,ref):
    y=ref[1]; area=0
    for x,z in sorted(points):
        if x<ref[0] and z<y:
            area+=(ref[0]-x)*(y-z); y=z
    return area

if __name__=='__main__':
    print('A relaxed:',best_v(LIMIT))
    print('300 PE area mm2:',300*APE*1e6)
    print('A.2 repaired:',evaluate(.7,299)['R']/1e12)
    print('Drive endpoints:',[evaluate(.76,300,dict(P,i_on0=i*1e-6))['R']/1e12 for i in (2.1,4.3)])
    print('C.4: R, n, V')
    for step in (None,.01,.025):
        optimum=max(sweep(step))
        print(step,optimum)
        assert optimum[1]<=299
        if not step: assert abs(optimum[0]-.8700927565)<1e-8
    for n in (295,296,297,298,299):
        print(n,best_v(n),best_v(n,step=.01))
    print('Quantized at 10 mV, four strengths:')
    for N in (4,24,44,64):
        print(N,max(sweep(.01,dict(P,N=N))))
    for h in (.01,.001,.0001):
        f=lambda v:evaluate(v,299)['R']/1e12
        print('Slope',h,(f(.8+h)-f(.8-h))/(2*h))
    print('matrix endpoints and sum',check_matrix())
    for k in CARDS:
        for b in (64,128):
            print(k,b,cost(k,b))
    assert abs(cost('V',128)[3]-32.3992)<1e-6

    assert check_matrix()==(240,-960,3840)
    assert next(k for k in range(1,101) if cost('F',128,k)[3]<cost('V',128)[3])==51
    assert next(k for k in range(1,101) if cost('F',128,k)[3]<=35)==42
    extra=96*ceil(160/128)*2*8/1000
    assert abs(cost('F',128)[3]+extra-29.6288)<1e-8
    assert cost('F',128)[5]+10==184 and cost('V',128)[3]+extra>35
    for ref in [(6,6),(10,6)]:
        print('HV',ref,hv([(1,5),(4,2)],ref),hv([(2,3)],ref))
    print('zero failure tests',ceil(log(.05)/log(.99)))
