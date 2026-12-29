import numpy as np, math
from scipy.optimize import minimize_scalar, brentq
from tile import evaluate, P
R_REQ, T_MAX = 0.5e12, 316.15

def design(V):
    f = evaluate(V, 1)['f']; n = R_REQ / f
    return evaluate(V, n), n

# the front is one-dimensional: for each V, the smallest n meeting R_REQ
Vs = np.linspace(0.40, 1.20, 161)
rows = []
for V in Vs:
    r, n = design(V)
    rows.append((V, n, r['E']*1e15, r['A']*1e6, r['T']-273.15, r['P']*1e3))
rows = np.array(rows)
i = np.argmin(rows[:,2]); print("min-energy V", rows[i])
# Pareto: minimise E and A -> keep non-dominated
nd = [r for r in rows if not any((o[2]<=r[2] and o[3]<=r[3]) and (o[2]<r[2] or o[3]<r[3]) for o in rows)]
nd = np.array(nd); nd = nd[nd[:,4]<=43.0]; print("front V range", nd[:,0].min(), nd[:,0].max(), "points", len(nd))
print("feasible T max on front", nd[:,4].max())
# epsilon-constraint: min E s.t. A <= eps
eps = np.linspace(0.025, 0.075, 11)
pts = []
for e in eps:
    # area decreases with V; constraint A<=e gives V >= V_e ; E increases with V above V_mep
    try:
        Ve = brentq(lambda V: design(V)[0]['A']*1e6 - e, 0.40, 1.2)
    except ValueError:
        Ve = 0.40
    Vb = max(Ve, rows[i,0])
    r, n = design(Vb)
    pts.append((e, Vb, n, r['E']*1e15, r['A']*1e6))
for p in pts: print("eps %.3f V=%.3f n=%.0f E=%.2f A=%.4f"%p)
pts = np.array(pts)
# knee: normalised distance to the chord on the front (E,A)
F = nd[:, [2,3]]
Fn = (F - F.min(0)) / (F.max(0) - F.min(0))
a, b = Fn[np.argmin(Fn[:,0])], Fn[np.argmin(Fn[:,1])]
v=b-a; w=Fn-a; d = np.abs(v[0]*w[:,1]-v[1]*w[:,0]) / np.linalg.norm(v)
k = np.argmax(d); print("knee", nd[k])
# exchange rates fJ per mm^2 between some front points
sel = [0.45,0.55,0.65,0.75,0.85,1.0,1.2]
for V in sel:
    r,n = design(V); print(f"V={V:.2f} n={n:.0f} E={r['E']*1e15:.2f} A={r['A']*1e6:.4f} T={r['T']-273.15:.2f}")
# hypervolume of eps front, reference (E=60 fJ, A=0.08 mm2) minimisation both
def hv(points, ref):
    P_ = sorted(points, key=lambda z: z[0])  # by E ascending, A descending
    h = 0; prevA = ref[1]
    for E_, A_ in P_:
        if E_ >= ref[0] or A_ >= ref[1]: continue
        if A_ < prevA:
            h += (ref[0]-E_) * (prevA - A_); prevA = A_
    return h
ref = (60.0, 0.08)
print("HV eps", hv(list(zip(pts[:,3], pts[:,4])), ref))
np.save('front.npy', nd); np.save('eps.npy', pts); np.save('rows.npy', rows)
# NSGA-II
from pymoo.algorithms.moo.nsga2 import NSGA2
from pymoo.core.problem import ElementwiseProblem
from pymoo.optimize import minimize as pminimize
class Prob(ElementwiseProblem):
    def __init__(s): super().__init__(n_var=2, n_obj=2, n_ieq_constr=2, xl=[0.40, 10], xu=[1.2, 1000])
    def _evaluate(s, x, out, *a, **k):
        r = evaluate(x[0], x[1])
        T = r['T'] if r['T'] < math.inf else 1000
        out['F'] = [r['E']*1e15, r['A']*1e6]
        out['G'] = [1 - r['R']/R_REQ, (T - T_MAX)/10]
res = pminimize(Prob(), NSGA2(pop_size=60), ('n_gen', 80), seed=1, verbose=False)
Fn2 = res.F; print("NSGA2 points", len(Fn2), "HV", hv(list(map(tuple,Fn2)), ref))
np.save('nsga.npy', Fn2)
