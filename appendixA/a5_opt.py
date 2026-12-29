import numpy as np, math
from scipy.optimize import minimize, differential_evolution, brentq
import cma
from tile import evaluate, P

T_MAX = 316.15      # 43 C
A_MAX = 0.05e-6     # 0.05 mm^2
VL, VU, NL, NU = 0.40, 1.20, 10.0, 1000.0

def unpack(u):
    return VL + u[0]*(VU-VL), NL + u[1]*(NU-NL)

count = {'n': 0}
def ev(u, p=P):
    count['n'] += 1
    V, n = unpack(u)
    return evaluate(V, n, p)

def obj(u):   return -ev(u)['R'] / 1e12
def g_T(u):   r = ev(u); return (T_MAX - r['T']) / 10.0 if r['T'] < math.inf else -10
def g_A(u):   return 1 - ev(u)['A'] / A_MAX

def solve_slsqp(u0):
    count['n'] = 0
    res = minimize(obj, u0, method='SLSQP', bounds=[(0,1),(0,1)],
                   constraints=[{'type':'ineq','fun':g_T},{'type':'ineq','fun':g_A}],
                   options=dict(ftol=1e-10, maxiter=200))
    return res, count['n']

if __name__ == '__main__':
    starts = [(0.2,0.2),(0.8,0.1),(0.5,0.6),(0.1,0.9)]
    for s in starts:
        res, n = solve_slsqp(np.array(s))
        V, N = unpack(res.x); r = evaluate(V, N)
        print(f"SLSQP from {s}: V={V:.4f} n={N:.2f} R={r['R']/1e12:.4f} T={r['T']-273.15:.2f}C A={r['A']*1e6:.4f} evals={n}")
    # elimination on the area limit: n = A_MAX / A_PE
    A_PE = evaluate(1.0, 1)['A']; n_max = A_MAX / A_PE
    print("n on area limit", n_max)
    VT = brentq(lambda V: evaluate(V, n_max)['T'] - T_MAX, 0.5, 1.2)
    r = evaluate(VT, n_max)
    print(f"corner: V={VT:.4f} R={r['R']/1e12:.4f} P={r['P']*1e3:.2f}mW E={r['E']*1e15:.2f}fJ f={r['f']/1e9:.3f}GHz leak%={100*r['P_leak']/r['P']:.1f}")
    # shadow prices by re-solving
    def best(Tmax=T_MAX, Amax=A_MAX):
        nm = Amax / A_PE
        V = brentq(lambda V: evaluate(V, nm)['T'] - Tmax, 0.45, 1.2)
        return evaluate(V, nm)['R'], V, nm
    R0 = best()[0]
    print("+1K:", (best(Tmax=T_MAX+1)[0]-R0)/1e9, "GMAC/s ; +0.001mm2:", (best(Amax=A_MAX+0.001e-6)[0]-R0)/1e9, "GMAC/s")
    # without the area limit: thermal only, n free -> best R = P/E at V_mep
    def R_thermal_only(V):
        n = brentq(lambda n: evaluate(V, n)['T'] - T_MAX, 1, 1e5)
        return evaluate(V, n)['R'], n
    Vs = np.arange(0.40, 1.001, 0.01)
    Rs = [R_thermal_only(V)[0] for V in Vs]
    i = int(np.argmax(Rs)); print("thermal-only best V", Vs[i], Rs[i]/1e12, "n", R_thermal_only(Vs[i])[1], "A mm2", evaluate(Vs[i], R_thermal_only(Vs[i])[1])['A']*1e6)
    # Nelder-Mead with penalty
    def pen(u):
        u = np.clip(u, 0, 1)
        r = ev(u)
        if r['T'] == math.inf: return 10.0
        v = max(0, r['T']-T_MAX)/10 ; w = max(0, r['A']/A_MAX - 1)
        return -r['R']/1e12 + 100*(v**2 + w**2)
    for s in starts:
        count['n'] = 0
        res = minimize(pen, np.array(s), method='Nelder-Mead', options=dict(xatol=1e-6, fatol=1e-8, maxfev=5000))
        V, N = unpack(np.clip(res.x,0,1)); r = evaluate(V, N)
        print(f"NM from {s}: V={V:.4f} n={N:.1f} R={r['R']/1e12:.4f} T={r['T']-273.15:.2f} A={r['A']*1e6:.4f} evals={count['n']}")
    # DE with feasibility-first via penalty
    for seed in range(5):
        count['n'] = 0
        res = differential_evolution(pen, [(0,1),(0,1)], seed=seed, tol=1e-8, polish=False, maxiter=1000)
        V, N = unpack(res.x); r = evaluate(V, N)
        print(f"DE seed {seed}: R={r['R']/1e12:.4f} T={r['T']-273.15:.2f} A={r['A']*1e6:.4f} evals={count['n']}")
    for seed in range(5):
        count['n'] = 0
        es = cma.CMAEvolutionStrategy([0.5,0.5], 0.3, {'bounds':[0,1], 'seed':seed+1, 'verbose':-9, 'tolfun':1e-9})
        es.optimize(pen)
        V, N = unpack(es.result.xbest); r = evaluate(V, N)
        print(f"CMA seed {seed}: R={r['R']/1e12:.4f} T={r['T']-273.15:.2f} A={r['A']*1e6:.4f} evals={count['n']}")
