"""Appendix C, reproducible laboratory. Python >=3.9, no third-party modules.
Run python laboratory.py in appendixC/. Writes one local CSV of the 24-call searches.
The known model is used for grading only, not to rank unobserved candidates.
"""
from design_review import *
import csv
from random import Random

def run(n, k, p=P):
    v=k/100
    r=evaluate(v,n,p)
    reason=('area' if r['A']>AMAX else 'unresolved' if not isfinite(r['T'])
            else 'thermal' if r['T']>TMAX else 'pass')
    return reason,r['R']/1e9,r['T']-273.15

def grade(p=P):
    # Exhaustive independent reference; do not use best_v or snap a continuous result.
    winner=None
    for n in range(10,1001):
        if n*p['N_g']*(p['a_0']+2*p['N']*p['a_w'])>AMAX:
            continue
        for k in range(40,121):
            s,r,_=run(n,k,p)
            if s=='pass' and (winner is None or r>winner[0]):
                winner=(r,n,k)
    return winner

def campaign(method,seed,writer):
    rng=Random(seed)
    # Randomly pair strata. Counts up to 299 known from area alone.
    size=24 if method=='space' else 12
    js=list(range(size))
    rng.shuffle(js)
    queue=[(10+int(290*(i+rng.random())/size),40+int(81*(j+rng.random())/size))
           for i,j in enumerate(js)]
    seen=set()
    win=None
    for i in range(24):
        if i<size:
            n,k=queue[i]
        else:
            # Start with random trials if no feasible incumbent exists.
            for attempt in range(1000):
                if win is None or attempt>60:
                    n,k=rng.randint(10,299),rng.randint(40,120)
                else:
                    _,n0,k0=win
                    n=min(299,max(10,n0+rng.randint(-20,40)))
                    k=min(120,max(40,k0+rng.randint(-5,5)))
                if (n,k) not in seen: break
            else: raise RuntimeError('no fresh point')
        assert (n,k) not in seen
        seen.add((n,k))
        status,r,t=run(n,k)
        if status=='pass' and (win is None or r>win[0]): win=(r,n,k)
        writer.writerow([method,seed,i+1,n,k,status,r,t,win[0] if win else ''])
    return win

def main():
    from statistics import median
    from platform import python_version
    print('Python',python_version())
    print('1 relaxed and 2 integer:',best_v(LIMIT),max(sweep()))
    ranking=sorted(sweep(.01),reverse=True)
    print('3 per-count leaders, continuous search then grid:',ranking[:2])
    gap=(ranking[0][0]-ranking[1][0])*1000
    for repeats in (1,4,16):
        losses=0
        for seed in range(30):
            rng=Random(seed)
            d=sum(gap+rng.gauss(0,5)-rng.gauss(0,5) for _ in range(repeats))
            losses+=int(d<0)
        print('4 repeats',repeats,'reversals',losses,'out of 30')
    results={}
    with open('search_log.csv','w',newline='') as out:
        writer=csv.writer(out)
        writer.writerow(['method','seed','call','PE','centivolts','status','GMAC_s','degC','best_GMAC_s'])
        for method in ('space','adaptive'):
            results[method]=[campaign(method,i,writer) for i in range(30)]
    ref=grade()
    print('5 exhaustive GMAC/s, PE, centivolts',ref)
    assert ref[1:]==(297,84) and abs(ref[0]-ranking[0][0]*1000)<1e-6
    for method,runs in results.items():
        good=[x[0] for x in runs if x]
        print(method,len(good),median(good),min(good),max(good),median([ref[0]-x for x in good]))
    for drive in (2.1,4.3):
        for act in (.08,.10,.12):
            p=dict(P,i_on0=drive*1e-6,act=act)
            print('6 current, activity, status, GMAC/s, deg C:',drive,act,run(297,84,p))
    for label,d in [('baseline',{}),('leakage only',{'i_off0':P['i_off0']/50}),
                    ('leakage and drive',{'i_off0':P['i_off0']/50,'i_on0':2e-6})]:
        print('7',label,grade(dict(P,**d)))

if __name__=='__main__':
    main()
