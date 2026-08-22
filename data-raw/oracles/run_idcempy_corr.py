## idcempy's correlated models call scipy.stats.mvn.mvnun (removed in SciPy 1.17);
## provide an equivalent shim built on scipy.stats.multivariate_normal so the
## ORIGINAL idcempy likelihood code runs unchanged. Small subsamples: the Python
## likelihood is O(n) Genz calls per evaluation with numerical gradients.
import json, time, types, sys
import numpy as np, pandas as pd
import scipy.stats as st
from scipy.stats import multivariate_normal as mvnrm
def mvnun(lower, upper, means, covar, maxpts=None, abseps=1e-6, releps=1e-6):
    lower = np.asarray(lower, float); upper = np.asarray(upper, float)
    means = np.asarray(means, float); covar = np.asarray(covar, float)
    # 2-D rectangle by inclusion-exclusion on the CDF; lower may be -inf
    def F(u):
        if np.any(np.isneginf(u)): return 0.0
        return float(mvnrm.cdf(u, mean=means, cov=covar, abseps=abseps, releps=releps))
    val = F(upper) - F([lower[0], upper[1]]) - F([upper[0], lower[1]]) + F(lower)
    return (max(val, 0.0), 0)
shim = types.SimpleNamespace(mvnun=mvnun)
st.mvn = shim
sys.modules["scipy.stats.mvn"] = shim
from idcempy import zmiopc
zmiopc.mvn = shim
out = {}
def run(name, df, y, x, z, t):
    t0 = time.time()
    try:
        m = zmiopc.iopcmod(t, df, x, y, z)
        out[name+":"+t] = {"llik": float(m.llik), "coefs": m.coefs.reset_index().to_dict(orient="list"), "secs": time.time()-t0, "n": int(len(df))}
        print(name, t, "llik", m.llik, "secs", round(time.time()-t0,1), flush=True)
    except Exception as e:
        out[name+":"+t] = {"error": str(e)}; print(name, t, "ERROR", e, flush=True)
    json.dump(out, open("idcempy_corr_results.json","w"), indent=1, default=str)
rng = np.random.default_rng(7)
bp = pd.read_csv("bp.csv"); bp = bp.iloc[rng.choice(len(bp), 600, replace=False)].reset_index(drop=True); bp.to_csv("bp_600.csv", index=False)
xv = ["logGDPpc","parliament","disaster","major_oil","major_primary"]
run("bp600", bp, ["rep_civwar_DV"], xv, xv, "ziopc")
eu = pd.read_csv("eu_sub.csv"); eu = eu.iloc[rng.choice(len(eu), 600, replace=False)].reset_index(drop=True); eu.to_csv("eu_600.csv", index=False)
xo = ["polit_trust","Xenophobia","discuss_politics","rural","female","age","income"]
zi = ["discuss_politics","female","age","EUbid_Know","EU_Know_obj","TV"]
run("eu600", eu, ["EU_support_ET"], xo, zi, "miopc")
print("ALL DONE")
