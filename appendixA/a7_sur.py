import numpy as np, math
from scipy.stats import qmc, norm
from scipy.optimize import brentq
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import Matern, ConstantKernel as C, WhiteKernel
from sklearn.preprocessing import PolynomialFeatures
from sklearn.linear_model import LinearRegression
from tile import evaluate, P

VL, VU, NL, NU = 0.45, 1.10, 100, 500
def f_true(u):   # temperature rise [K] over (V, n) normalised
    V = VL + u[0]*(VU-VL); n = NL + u[1]*(NU-NL)
    return evaluate(V, n)['T'] - P['T_amb']
rng = np.random.default_rng(0)
Xt = rng.random((3000, 2)); yt = np.array([f_true(x) for x in Xt])
print("test range", yt.min(), yt.max(), "sd", yt.std())

def fit_quad(X, y):
    pf = PolynomialFeatures(2); m = LinearRegression().fit(pf.fit_transform(X), y)
    return lambda Z: m.predict(pf.transform(Z))
def fit_poly(X, y, d):
    pf = PolynomialFeatures(d); m = LinearRegression().fit(pf.fit_transform(X), y)
    return lambda Z: m.predict(pf.transform(Z))
def fit_gp(X, y):
    k = C(1.0) * Matern(length_scale=[0.5,0.5], nu=2.5) + WhiteKernel(1e-6, (1e-10, 1e-2))
    g = GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=5, random_state=0).fit(X, y)
    return lambda Z: g.predict(Z)
def rmse(fn): return np.sqrt(np.mean((fn(Xt) - yt)**2))
def loo(fitter, X, y):
    e = []
    for j in range(len(X)):
        m = np.ones(len(X), bool); m[j] = False
        e.append(fitter(X[m], y[m])(X[j:j+1])[0] - y[j])
    return np.sqrt(np.mean(np.square(e)))
# CCD (face-centred) 9 runs
ccd = np.array([[0,0],[1,0],[0,1],[1,1],[0,.5],[1,.5],[.5,0],[.5,1],[.5,.5]])
yc = np.array([f_true(x) for x in ccd])
lhs = qmc.LatinHypercube(d=2, optimization='random-cd', seed=3).random(20)
yl = np.array([f_true(x) for x in lhs])
for name, X, y in [('CCD9', ccd, yc), ('LHS20', lhs, yl)]:
    q = fit_quad(X, y); g = fit_gp(X, y)
    r2 = 1 - np.sum((q(X)-y)**2)/np.sum((y-y.mean())**2)
    print(f"{name} quad R2train={r2:.4f} test={rmse(q):.3f} LOO={loo(fit_quad,X,y):.3f}")
    print(f"{name} GP   test={rmse(g):.3f} LOO={loo(fit_gp,X,y):.3f}")
    if name=='CCD9':
        try:
            p4 = fit_poly(X,y,4); print("CCD9 deg4 test", rmse(p4))
        except Exception as e: print(e)

# ---- Bayesian optimisation, 1-D: best throughput under the 43 C limit with n free (no area limit)
T_MAX = 316.15
def R_star(V):
    n = brentq(lambda n: evaluate(V, n)['T'] - T_MAX, 1, 1e5)
    return evaluate(V, n)['R'] / 1e12
grid = np.linspace(0.40, 1.00, 601); Rg = np.array([R_star(v) for v in grid])
print("true best", grid[np.argmax(Rg)], Rg.max())
Xb = list(np.array([0.40, 0.70, 1.00])); yb = [R_star(v) for v in Xb]
for it in range(8):
    k = C(1.0) * Matern(length_scale=0.2, nu=2.5)
    g = GaussianProcessRegressor(k, normalize_y=True, n_restarts_optimizer=5, random_state=0, alpha=1e-8)
    g.fit(np.array(Xb)[:,None], np.array(yb))
    mu, sd = g.predict(grid[:,None], return_std=True)
    fbest = max(yb); z = (mu - fbest)/np.maximum(sd,1e-12)
    EI = (mu - fbest)*norm.cdf(z) + sd*norm.pdf(z)
    xn = grid[np.argmax(EI)]
    print(f"iter {it}: runs={len(Xb)} best so far V={Xb[int(np.argmax(yb))]:.3f} R={fbest:.4f}  maxEI={EI.max():.2e} next V={xn:.3f}")
    if EI.max() < 1e-4: break
    Xb.append(xn); yb.append(R_star(xn))
np.save('bo.npy', np.array([Xb, yb]))
