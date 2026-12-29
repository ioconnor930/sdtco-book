import numpy as np, math
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.stats import norm
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C
from tile import evaluate, P

plt.rcParams.update({'font.family': 'serif', 'font.size': 10, 'axes.spines.top': False,
                     'axes.spines.right': False, 'figure.dpi': 200})
BLUE, RED, GREY, GREEN, ORANGE = '#1f4e79', '#b22222', '#888888', '#2e7d32', '#e07b00'
T_MAX, A_MAX = 316.15, 0.05e-6

# A.1 design space
Vg = np.linspace(0.4, 1.2, 161); ng = np.linspace(50, 450, 161)
R = np.zeros((len(ng), len(Vg))); T = np.zeros_like(R); A = np.zeros_like(R)
for i, n in enumerate(ng):
    for j, V in enumerate(Vg):
        r = evaluate(V, n); R[i, j] = r['R']/1e12; T[i, j] = min(r['T'], 400) - 273.15; A[i, j] = r['A']*1e6
fig, ax = plt.subplots(figsize=(5.2, 3.6))
cs = ax.contour(Vg, ng, R, levels=[0.25, 0.5, 0.75, 1.0, 1.25, 1.5], colors=BLUE, linewidths=0.8)
ax.clabel(cs, fmt='%.2f', fontsize=7)
ax.contourf(Vg, ng, (T > 43).astype(float), levels=[0.5, 1.5], colors=[RED], alpha=0.15)
ax.contourf(Vg, ng, (A > 0.05).astype(float), levels=[0.5, 1.5], colors=[GREY], alpha=0.25)
ax.contour(Vg, ng, T, levels=[43], colors=RED, linewidths=1.2)
ax.contour(Vg, ng, A, levels=[0.05], colors='k', linewidths=1.2)
ax.plot(0.8378, 300, marker='*', ms=13, color=ORANGE, mec='k')
ax.text(0.86, 308, 'optimum\n0.872 TMAC/s', fontsize=8, va='bottom')
ax.text(0.45, 425, 'area > 0.05 mm²', fontsize=8, color='k'); ax.text(1.05, 140, 'T > 43 °C', fontsize=8, color=RED)
ax.set_xlabel('supply voltage V (V)'); ax.set_ylabel('processing elements n')
ax.set_title('Throughput (TMAC/s) over the design space', fontsize=10)
fig.tight_layout(); fig.savefig('figA1_space.png'); plt.close(fig)

# A.2 Monte Carlo histograms
Ts = np.load('mc_T.npy'); Rs = np.load('mc_R.npy')
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.6))
t = Ts[np.isfinite(Ts)] - 273.15
axs[0].hist(t[t < 55], bins=60, color=BLUE, alpha=0.8); axs[0].axvline(43, color=RED, lw=1.2)
axs[0].set_xlabel('module temperature (°C)'); axs[0].set_ylabel('samples'); axs[0].text(43.3, axs[0].get_ylim()[1]*0.85, '43 °C', color=RED, fontsize=8)
axs[1].hist(Rs/1e12, bins=60, color=GREEN, alpha=0.8); axs[1].axvline(0.5, color=RED, lw=1.2)
axs[1].axvline(0.872, color='k', lw=0.8, ls='--'); axs[1].text(0.88, axs[1].get_ylim()[1]*0.85, 'nominal', fontsize=8)
axs[1].set_xlabel('throughput (TMAC/s)')
fig.tight_layout(); fig.savefig('figA2_mc.png'); plt.close(fig)

# A.3 Sobol bars
names = ['i_on0', 'V_th', 'R_th', 'act', 'i_off0', 'c_g', 'others']
labels = ['drive per wire', 'threshold', 'thermal resistance', 'activity', 'leakage per wire', 'gate capacitance', 'all others']
SR = [0.917, 0.006, 0.0, 0.0, 0.0, 0.062, 0.012]
ST = [0.133, 0.59, 0.111, 0.046, 0.037, 0.0, 0.006]
y = np.arange(len(names))
fig, ax = plt.subplots(figsize=(5.2, 2.8))
ax.barh(y - 0.2, SR, 0.38, color=GREEN, label='throughput')
ax.barh(y + 0.2, ST, 0.38, color=RED, label='temperature')
ax.set_yticks(y); ax.set_yticklabels(labels); ax.invert_yaxis(); ax.set_xlabel('first-order Sobol index')
ax.legend(frameon=False, fontsize=8, loc='lower right'); fig.tight_layout(); fig.savefig('figA3_sobol.png'); plt.close(fig)

# A.4 Pareto front
nd = np.load('front.npy'); rows = np.load('rows.npy'); eps = np.load('eps.npy'); ns = np.load('nsga.npy')
fig, ax = plt.subplots(figsize=(5.2, 3.4))
rng = np.random.default_rng(3)
cloud = []
for _ in range(1500):
    V = rng.uniform(0.4, 1.2); n = rng.uniform(100, 600); r = evaluate(V, n)
    if r['R'] >= 0.5e12 and r['T'] <= T_MAX: cloud.append((r['A']*1e6, r['E']*1e15))
cloud = np.array(cloud)
ax.scatter(cloud[:, 0], cloud[:, 1], s=4, color=GREY, alpha=0.4, label='feasible designs')
ax.plot(nd[:, 3], nd[:, 2], color=RED, lw=1.2, label='front')
ax.scatter(ns[:, 1], ns[:, 0], s=10, color=BLUE, label='NSGA-II', zorder=3)
ax.scatter(eps[:, 4], eps[:, 3], s=28, facecolor='none', edgecolor='k', label='ε-constraint', zorder=4)
ax.plot(0.0355, 34.1, marker='*', ms=13, color=ORANGE, mec='k', zorder=5); ax.text(0.037, 35.5, 'knee (0.70 V)', fontsize=8)
ax.set_xlabel('tile area (mm²)'); ax.set_ylabel('energy per MAC (fJ)'); ax.set_xlim(0.018, 0.09); ax.set_ylim(15, 95)
ax.legend(frameon=False, fontsize=7.5); ax.set_title('At 0.5 TMAC/s and 43 °C', fontsize=10)
fig.tight_layout(); fig.savefig('figA4_front.png'); plt.close(fig)

# A.5 Bayesian optimisation snapshots
def R_star(V):
    n = brentq(lambda n: evaluate(V, n)['T'] - T_MAX, 1, 1e5); return evaluate(V, n)['R']/1e12
grid = np.linspace(0.40, 1.00, 601); Rg = np.array([R_star(v) for v in grid])
bo = np.load('bo.npy'); Xb, yb = list(bo[0]), list(bo[1])
fig, axs = plt.subplots(2, 2, figsize=(6.6, 3.8), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
for col, nrun in enumerate([3, 5]):
    X = np.array(Xb[:nrun]); Y = np.array(yb[:nrun])
    g = GaussianProcessRegressor(C(1.0)*Matern(length_scale=0.2, nu=2.5), normalize_y=True, n_restarts_optimizer=5, random_state=0, alpha=1e-8).fit(X[:, None], Y)
    mu, sd = g.predict(grid[:, None], return_std=True)
    fb = Y.max(); z = (mu-fb)/np.maximum(sd, 1e-12); EI = (mu-fb)*norm.cdf(z) + sd*norm.pdf(z)
    a = axs[0, col]; a.plot(grid, Rg, color='k', lw=1, label='true'); a.plot(grid, mu, color=BLUE, lw=1, label='GP mean')
    a.fill_between(grid, mu-2*sd, mu+2*sd, color=BLUE, alpha=0.15, label='±2σ'); a.scatter(X, Y, color=RED, zorder=3, s=14, label='runs')
    a.set_title(f'after {nrun} runs', fontsize=9); a.set_ylim(0.6, 1.8)
    axs[1, col].plot(grid, EI, color=GREEN); axs[1, col].set_xlabel('supply voltage V (V)')
axs[0, 0].set_ylabel('TMAC/s at 43 °C'); axs[1, 0].set_ylabel('EI'); axs[0, 0].legend(frameon=False, fontsize=7)
fig.tight_layout(); fig.savefig('figA5_bo.png'); plt.close(fig)

# A.6 robust scan
data = np.array([[0.70, .936, .596, .542], [0.71, .926, .622, .561], [0.72, .916, .646, .577], [0.73, .901, .664, .582],
                 [0.74, .888, .684, .589], [0.75, .874, .703, .595], [0.76, .855, .722, .596], [0.77, .835, .741, .594],
                 [0.78, .819, .757, .596], [0.79, .802, .771, .593], [0.80, .781, .788, .589], [0.81, .757, .803, .581],
                 [0.82, .738, .818, .576], [0.83, .712, .832, .565], [0.84, .683, .844, .547], [0.85, .658, .859, .535], [0.86, .626, .871, .517]])
fig, ax = plt.subplots(figsize=(5.0, 3.0))
ax.plot(data[:, 0], data[:, 1], color=RED, label='P(T ≤ 43 °C)'); ax.plot(data[:, 0], data[:, 2], color=GREEN, label='P(R ≥ 0.5 TMAC/s)')
ax.plot(data[:, 0], data[:, 3], color='k', lw=1.6, label='P(both)'); ax.axvline(0.838, color=GREY, ls='--', lw=0.8); ax.text(0.8395, 0.93, 'nominal\noptimum', fontsize=7, color=GREY)
ax.axvline(0.76, color=ORANGE, ls='--', lw=0.8); ax.text(0.7615, 0.97, 'robust', fontsize=7, color=ORANGE)
ax.set_xlabel('supply voltage V (V), 300 PEs'); ax.set_ylabel('probability'); ax.set_ylim(0.4, 1.0); ax.legend(frameon=False, fontsize=7.5, loc='lower center', ncol=3)
fig.tight_layout(); fig.savefig('figA6_robust.png'); plt.close(fig)
print('done')
