"""Run the observers' experiments on a settled Hush sphere and on the controls.

    python -m model.candidate_laws.hush.run LEVEL [SEED]
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from . import campaign as K
from . import memory
from . import records as R
from .law import settle_sphere


def states(s):
    w = s.w
    con = memory.contraction(w, s.bank, rows=s.rows)
    eps = float(np.arccos(con[0] ** (1 / s.bank.tau)))
    return {
        "law": R.law(s, s.bank.tau // 2),
        "memory off": R.frozen(w, R.blank_product(w), 10_000),
        "local damping": R.markov(w, eps),
        "quiet (reference)": R.quiet(w),
    }


def main(level, seed=None, n_eq=200_000, n_pair=20_000, n_kick=20_000):
    seed = 1800 + level if seed is None else seed
    t0 = time.time()
    import os, pickle
    pk = f"/private/tmp/claude-501/s/798912977951/scratchpad/hush/settled_L{level}.pkl"
    if os.path.exists(pk) and seed == 1800 + level:
        s = pickle.load(open(pk, "rb"))
    else:
        s = settle_sphere(level, seed)
    n, _ = memory.occupation(s.w, s.G)
    print(f"L{level} seed {seed}: rest at round {s.rest_round}, settled at round {s.settled_round}, "
          f"dwell {s.bank.tau}, {s.bank.n} qubits per corner, excess quanta mean {n.mean():.5f} "
          f"max {n.max():.5f} ({time.time() - t0:.0f}s)", flush=True)
    P = K.Patch(s, 0)
    print(f"patch: face 0, {len(P.corners)} corners, centre hop radius {P.inradius}", flush=True)
    out = {}
    for name, st in states(s).items():
        rng = np.random.default_rng(seed * 1000 + len(name))
        t1 = time.time()
        r1 = K.analyse_e1(K.e1_equal_time(st, P, n_eq, rng), P, rng)
        r2 = K.analyse_e2(K.e2_light_cone(st, P, np.arange(0, 6 * P.inradius + 8), n_kick, rng))
        T = int(min(s.bank.tau // 2 - 1, 12 * 2 * np.pi / s.theta[0]))
        r3 = K.analyse_e3(K.e3_tones(st, P, np.arange(0, T, 2), n_pair, n_kick, rng))
        r5 = K.analyse_e5(K.e5_two_channels(st, P, n_eq, rng))
        out[name] = dict(e1=r1, e2=r2, e3={k: v for k, v in r3.items() if k != "S" and k != "A"}, e5=r5)
        print(f"\n== {name} ({time.time() - t1:.0f}s)")
        print("E1 held-out chi2/pair:", {k: round(v["chi2_per_pair_held_out"], 2) for k, v in r1.items()
                                         if isinstance(v, dict) and "chi2_per_pair_held_out" in v},
              "| power", r1["power"], "| amplitude", round(r1["2+1D Euclidean 1/|X|"]["amplitude"], 4),
              "vs", round(r1["amplitude_2+1D_predicted_kappa1"], 4))
        print("E2 speed: peaks", round(r2.get("speed_from_step_of_peak", np.nan), 3), "half-peak",
              round(r2.get("speed_from_first_step_at_half_peak", np.nan), 3), "5 sigma",
              round(r2.get("speed_from_first_step_above_5sigma", np.nan), 3), "vs", round(r2["speed_predicted"], 3),
              {d: (v["first_step_above_5sigma"], v["first_step_at_half_peak"], v["step_of_peak"])
               for d, v in r2["by_distance"].items()})
        print("E3 negative/positive weight per band [nu_lo, nu_hi, kappa, err]:",
              [(round(b["nu_lo"], 3), round(b["nu_hi"], 3), round(b["kappa"], 4), round(b["err"], 4)) for b in r3["bands"]],
              "all", round(r3["kappa_all"], 4))
        print("E5", {k: (np.round(v, 4) if not isinstance(v, tuple) else tuple(round(x, 5) for x in v))
                     for k, v in r5.items()})
    return s, out


if __name__ == "__main__":
    L = int(sys.argv[1])
    sd = int(sys.argv[2]) if len(sys.argv) > 2 else None
    s, out = main(L, sd)
    with open(f"/tmp/hush_run_L{L}.json", "w") as f:
        json.dump(out, f, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
