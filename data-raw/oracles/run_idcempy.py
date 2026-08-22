import json, time, sys, numpy as np, pandas as pd
from idcempy import zmiopc
out = {}
def run(name, df, y, x, z, types):
    for t in types:
        t0 = time.time()
        try:
            if t in ("ziop","miop"):
                m = zmiopc.iopmod(t, df, x, y, z)
            elif t in ("ziopc","miopc"):
                m = zmiopc.iopcmod(t, df, x, y, z)
            else:
                m = zmiopc.opmod(df, x, y)
            res = {"llik": float(m.llik), "coefs": m.coefs.reset_index().to_dict(orient="list"), "secs": time.time()-t0,
                   "AIC": float(getattr(m, "AIC", np.nan)), "n": int(len(df))}
            out[name+":"+t] = res
            print(name, t, "llik", m.llik, "secs", round(time.time()-t0,1), flush=True)
        except Exception as e:
            out[name+":"+t] = {"error": str(e)}
            print(name, t, "ERROR", e, flush=True)
        json.dump(out, open("idcempy_results.json","w"), indent=1, default=str)
bp = pd.read_csv("bp.csv")
xv = ["logGDPpc","parliament","disaster","major_oil","major_primary"]
run("bp", bp, ["rep_civwar_DV"], xv, xv, ["op","ziop","ziopc"])
tb = pd.read_csv("tobacco.csv")
run("tobacco", tb, ["cig_count"], ["age","grade","gender_dum"], ["age","gender_dum"], ["op","ziop","ziopc"])
eu = pd.read_csv("eu_sub.csv")
xo = ["polit_trust","Xenophobia","discuss_politics","Professional","Executive","Manual","Farmer","Unemployed","rural","female","age","student","income","Educ_high","Educ_high_mid","Educ_low_mid"]
zi = ["discuss_politics","rural","female","age","student","EUbid_Know","EU_Know_obj","TV","Educ_high","Educ_high_mid","Educ_low_mid"]
run("eu", eu, ["EU_support_ET"], xo, zi, ["op","miop","miopc"])
print("ALL DONE")
