import numpy as np, math, copy
from tile import evaluate, P, gate, temperature
from SALib.sample import sobol as ssob
from SALib.analyze import sobol as asob

V0, n0 = 0.8378, 299.95
r0 = evaluate(V0, n0)
print("nominal", {k: r0[k] for k in ['R','T','P','E','A']})

# --- elasticities of R and T (T as temperature RISE above ambient) w.r.t. parameters, central differences
names = ['i_on0','V_th','i_off0','R_th','c_g','c_w','T_L','act','alpha','a_w','N_g','L_d']
def kpis(p, V=V0, n=n0):
    r = evaluate(V, n, p); return r['R'], r['T'] - p['T_amb'], r['E']
base = kpis(P)
print("elasticities  (R, dT, E)")
for k in names:
    h = 1e-4
    pp = dict(P); pp[k] = P[k]*(1+h); up = kpis(pp)
    pm = dict(P); pm[k] = P[k]*(1-h); dn = kpis(pm)
    e = [(u-d)/(2*h*b) for u,d,b in zip(up,dn,base)]
    print(f"  {k:7s} R {e[0]:+.3f}  dT {e[1]:+.3f}  E {e[2]:+.3f}")
# design variables
for k,(V,n) in {'V':(V0*1.0001,n0),'n':(V0,n0*1.0001)}.items():
    r = evaluate(V,n); print(f"  {k} R {(r['R']/r0['R']-1)/1e-4:+.3f} dT {((r['T']-308)/(r0['T']-308)-1)/1e-4:+.3f} E {(r['E']/r0['E']-1)/1e-4:+.3f}")

# --- bugs
def bug_eval(bug):
    p = P; V, n = V0, n0
    C_L = p['h']*2*p['N']*p['c_g'] + p['c_w']
    if bug == 'one_network': C_L = p['h']*p['N']*p['c_g'] + p['c_w']
    if bug == 'alpha_on_V':
        I_on = p['N']*p['i_on0']*(V/p['V0'])**p['alpha']
    else:
        I_on = p['N']*p['i_on0']*((V-p['V_th'])/(p['V0']-p['V_th']))**p['alpha']
    t_g = p['k_d']*C_L*V/I_on; f = 1/(p['L_d']*t_g)
    act = 1.0 if bug == 'no_activity' else p['act']
    P_dyn = n*act*p['N_g']*C_L*V**2*f
    P_leak0 = n*p['N_g']*p['N']*p['i_off0']*V
    if bug == 'loop_open':
        T = p['T_amb'] + p['R_th']*(P_dyn + P_leak0*math.exp((p['T_amb']-p['T0'])/p['T_L']))
    elif bug == 'leak_celsius':
        # exponent written with T in Celsius against T0 in kelvin -> exp((T-273-300)/T_L): leakage vanishes
        T = p['T_amb']
        for _ in range(200):
            T = p['T_amb'] + p['R_th']*(P_dyn + P_leak0*math.exp((T-273.15-p['T0'])/p['T_L']))
    else:
        T = temperature(P_dyn, P_leak0, p)
    return n*f, T
for b in ['one_network','alpha_on_V','no_activity','loop_open','leak_celsius']:
    R, T = bug_eval(b)
    print(f"bug {b:12s}: R={R/1e12:.3f} T={T-273.15:.2f} C")

# --- Monte Carlo
ranges = dict(i_on0=(2.1e-6,4.3e-6), V_th=(0.25,0.35), i_off0=(2.5e-9,4.8e-9), R_th=(160,240),
              c_w=(30e-18,50e-18), T_L=(25,35), act=(0.08,0.12), alpha=(1.2,1.4), c_g=(18e-18,22e-18))
rng = np.random.default_rng(1)
Nmc = 100000
Rs=np.empty(Nmc); Ts=np.empty(Nmc)
for i in range(Nmc):
    pp = dict(P)
    for k,(lo,hi) in ranges.items(): pp[k] = rng.uniform(lo,hi)
    r = evaluate(V0, n0, pp); Rs[i]=r['R']; Ts[i]=r['T']
fin = np.isfinite(Ts)
print("MC: runaway fraction", 1-fin.mean())
Tc = Ts[fin]-273.15
print(f"R mean {Rs.mean()/1e12:.3f} sd {Rs.std()/1e12:.3f} 5-95 {np.percentile(Rs,5)/1e12:.3f}-{np.percentile(Rs,95)/1e12:.3f}")
print(f"T mean {Tc.mean():.2f} sd {Tc.std():.2f} 5-95 {np.percentile(Tc,5):.2f}-{np.percentile(Tc,95):.2f}")
print("P(T<=43)", np.mean(Ts<=316.15), "P(R>=0.5T)", np.mean(Rs>=0.5e12), "P(both)", np.mean((Ts<=316.15)&(Rs>=0.5e12)))
np.save('mc_T.npy', Ts); np.save('mc_R.npy', Rs)

# --- Sobol
prob = dict(num_vars=len(ranges), names=list(ranges), bounds=[list(v) for v in ranges.values()])
X = ssob.sample(prob, 8192, calc_second_order=False, seed=2)   # 8,192 base samples, as in Section A.4
YR = np.empty(len(X)); YT = np.empty(len(X))
for i,x in enumerate(X):
    pp = dict(P); pp.update(dict(zip(ranges, x)))
    r = evaluate(V0, n0, pp); YR[i]=r['R']; YT[i]=r['T']
# runaway samples return T = inf; give them the largest finite temperature so that they count as hot
# without making the variance infinite (Section A.4, LLM check)
run = ~np.isfinite(YT); print("Sobol: runaway samples", int(run.sum()), "of", len(YT))
YT = np.where(run, YT[~run].max(), YT)
for lab,Y in [('R',YR),('T',YT)]:
    S = asob.analyze(prob, Y, calc_second_order=False, seed=3)
    print(lab, "sumS1=%.3f"%S['S1'].sum())
    for k,s1,st in sorted(zip(ranges,S['S1'],S['ST']), key=lambda z:-z[1]):
        print(f"   {k:7s} S1={s1:.3f} ST={st:.3f}")
