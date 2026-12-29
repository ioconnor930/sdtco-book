import numpy as np, math
from scipy.optimize import brentq
from tile import evaluate, P
T_MAX, A_MAX, R_REQ = 316.15, 0.05e-6, 0.5e12

def best_R(p):
    A_PE = evaluate(1.0, 1, p)['A']; n = A_MAX / A_PE
    g = lambda V: evaluate(V, n, p)['T'] - T_MAX
    if g(1.2) < 0: V = 1.2
    else: V = brentq(g, 0.35, 1.2)
    r = evaluate(V, n, p); return V, n, r

# ---- block fronts: one PE, per drive strength, energy per MAC vs area per (GMAC/s)
print("PE fronts")
for N in (4, 24, 44, 64):
    p = dict(P, N=N)
    for V in (0.5, 0.7, 0.9):
        r = evaluate(V, 1, p)
        print(f"  N={N:2d} V={V} f={r['f']/1e9:.2f} GHz  E={r['E']*1e15:6.1f} fJ  A/R={r['A']*1e12/(r['R']/1e9):.1f} um2 per GMAC/s  A_PE={r['A']*1e12:.0f}")

# ---- architecture / technology swaps, max throughput within 0.05 mm^2 and 43 C
cases = {
 'baseline (card C, X1)': dict(),
 'X6 drive (24 wires)': dict(N=24),
 'thin oxide, leakage /50 (illustrative)': dict(i_off0=P['i_off0']/50),
 'thin oxide, leakage /50, drive 2.0 uA/wire': dict(i_off0=P['i_off0']/50, i_on0=2.0e-6),
 'better module, R_th 150 K/W': dict(R_th=150.0),
}
for name, d in cases.items():
    p = dict(P, **d); V, n, r = best_R(p)
    print(f"{name:45s} V={V:.3f} n={n:.0f} R={r['R']/1e12:.3f} E={r['E']*1e15:.1f} P={r['P']*1e3:.1f} leak%={100*r['P_leak']/r['P']:.1f}")

# ---- robust design with Monte Carlo in the loop (common random numbers), n on the area limit
ranges = dict(i_on0=(2.1e-6,4.3e-6), V_th=(0.25,0.35), i_off0=(2.5e-9,4.8e-9), R_th=(160,240),
              c_w=(30e-18,50e-18), T_L=(25,35), act=(0.08,0.12), alpha=(1.2,1.4), c_g=(18e-18,22e-18))
rng = np.random.default_rng(7); M = 4000
S = [{k: rng.uniform(*v) for k, v in ranges.items()} for _ in range(M)]
n0 = A_MAX / evaluate(1.0, 1)['A']
print("robust scan, n =", round(n0))
for V in np.arange(0.70, 0.86, 0.01):
    T = np.array([evaluate(V, n0, dict(P, **s))['T'] for s in S])
    R = np.array([evaluate(V, n0, dict(P, **s))['R'] for s in S])
    rn = evaluate(V, n0)
    print(f"V={V:.2f} Rnom={rn['R']/1e12:.3f} Rmean={R.mean()/1e12:.3f} Tnom={rn['T']-273.15:.2f} P(T)={np.mean(T<=T_MAX):.3f} P(R)={np.mean(R>=R_REQ):.3f} P(both)={np.mean((T<=T_MAX)&(R>=R_REQ)):.3f}")
# worst corner
pw = dict(P, i_on0=2.1e-6, V_th=0.25, i_off0=4.8e-9, R_th=240, c_w=50e-18, T_L=25, act=0.12, alpha=1.4, c_g=22e-18)
r = evaluate(0.8378, n0, pw); print("worst corner at nominal optimum: R", r['R']/1e12, "T", r['T']-273.15)
