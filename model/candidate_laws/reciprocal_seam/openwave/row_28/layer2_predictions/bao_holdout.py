#!/usr/bin/env python3
"""Covariance-aware retrospective split of public DESI compressed distances."""
from hashlib import sha256
from pathlib import Path
import argparse, json
import numpy as np

def run(raw):
    inp = json.loads(raw)
    z = np.array(inp["redshifts"])
    h0 = np.array([inp["fixed_cases_H0_and_matter"][k][0] for k in ("OPH_conditional", "Planck_flat_LCDM")])
    rd = inp["fiducial_rd_Mpc"]
    out = {"input_sha256": sha256(raw).hexdigest(), "fixed_H0": h0.tolist(),
           "fixed_rd": rd, "scope": "Public data known before this retrospective diagnostic. No physical OPH source/observer transfer. The two releases overlap and are evaluated separately.", "datasets": {}}
    for name in ("DESI_DR2_BAO", "DESI_DR2_galaxies_plus_Lyman_alpha_full_shape"):
        data = inp[name]
        y = np.asarray(data["measured_ratios"])
        c = np.asarray(data["covariance"])
        output = []
        for held in (0.934, 2.33):
            h = np.isclose(z, held)
            t = z < held if held == 2.33 else ~h
            ct = c[np.ix_(t,t)]
            cond = np.linalg.solve(ct,c[np.ix_(t,h)]).T
            ch = c[np.ix_(h,h)] - cond @ c[np.ix_(t,h)]
            contributions = {}
            for hnow,k in zip(h0,("OPH_conditional", "Planck_flat_LCDM")):
                f = np.array(data["fixed_cases"][k]["predicted_ratios"])
                ft = f[t]
                fh = f[h] - cond @ ft
                fixed_mean = cond @ y[t] + fh
                v = 1 / (ft @ np.linalg.solve(ct,ft))
                a = v * (ft @ np.linalg.solve(ct,y[t]))
                pred = cond @ y[t] + a * fh
                cp = ch + v * np.outer(fh,fh)
                rf = y[h] - fixed_mean
                rr = y[h] - pred
                contributions[k] = {"fixed_predict": fixed_mean.tolist(), "fixed_chi2": float(rf @ np.linalg.solve(ch,rf)),
                    "free_ruler_predict": pred.tolist(), "free_ruler_sigma": np.sqrt(np.diag(cp)).tolist(),
                    "free_ruler_chi2": float(rr @ np.linalg.solve(cp,rr)),
                    "free_ruler_relative_logdet": float(np.linalg.slogdet(cp)[1]),
                    "fit_rd_if_h0_fixed_Mpc": float(rd/a), "fit_h0_rd_km_per_s": float(hnow * rd/a)}
            a,b = contributions.values()
            for key in ("free_ruler_predict","free_ruler_sigma","free_ruler_chi2","free_ruler_relative_logdet","fit_h0_rd_km_per_s"):
                np.testing.assert_allclose(a[key],b[key],rtol=0,atol=3e-11)
            output.append({"redshift_held": held, "which_quantity_held": np.array(inp['quantity'])[h].tolist(),
                "train_entries": int(t.sum()), "measured_held": y[h].tolist(),
                "max_train_held_covariances": float(np.amax(abs(c[np.ix_(t,h)]))), "held_models": contributions})
        out["datasets"][name] = output
    return out

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("receipt",type=Path)
    p.add_argument("--output",type=Path)
    args = p.parse_args()
    result = json.dumps(run(args.receipt.read_bytes()), indent=2, allow_nan=False) + "\n"
    if args.output:
        args.output.write_text(result)
    else:
        print(result)
