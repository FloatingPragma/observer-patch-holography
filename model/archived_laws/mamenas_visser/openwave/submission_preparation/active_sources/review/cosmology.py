"""Reconstruct distance likelihoods and native stopped-clock information without the production reductions."""

from hashlib import sha256
from math import pi
import gzip
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize_scalar
from scipy.special import entr, expit, logsumexp, ndtr, rel_entr
from scipy.stats import binom


def dat(p):
    with gzip.open(p, "rt") as f:
        hdr = next(f).lstrip("#").split()
        t = np.loadtxt(f)
    return dict(zip(hdr, t.T, strict=True))


def reported(d):
    a = np.array(
        [
            line.split()
            for line in d.read_text().splitlines()
            if line.strip() and not line.lstrip().startswith("#")
        ]
    )
    return list(zip(a[:, 0].astype(float), a[:, 2], strict=True)), a[:, 1].astype(float)


def model(d, labels):
    # Composite Simpson integration, independent of the Gauss--Legendre production code.
    ans = {}
    unit = np.linspace(0.0, 1.0, 513)
    weights = np.ones(513)
    weights[1:-1:2] = 4
    weights[2:-1:2] = 2
    weights /= 1536
    for z in sorted({s for s, k in labels}):
        tmp = [[], [], []]
        for start in range(0, len(d["H0"]), 2048):
            sl = slice(start, start + 2048)
            m = d["omegam"][sl, None]
            lam = d["omegal"][sl, None]
            x = 1 + z * unit
            ell = np.sqrt(lam + m * x**3 + (1 - lam - m) * x**4)
            scale = 299792.458 / (d["H0"][sl] * d["rdrag"][sl])
            dm = scale * z * ((1 / ell) @ weights)
            dh = scale / ell[:, -1]
            for t, x in zip(tmp, (dm, dh, np.cbrt(z * dm**2 * dh))):
                t.append(x)
        for name, t in zip(("DM_over_rs", "DH_over_rs", "DV_over_rs"), tmp):
            ans[z, name] = np.concatenate(t)
    return np.column_stack([ans[k] for k in labels])


def chi(p, y, cov):
    q = solve_triangular(np.linalg.cholesky(cov), (p - y).T, lower=True)
    return np.sum(q * q, axis=0)


def weighted(d, target, lik=0):
    w = d["weight"] * np.exp(-np.asarray(lik) / 2)
    A = (
        3
        * (1e61 * 1.616255e-35 * 1000 / (3.0856775814913673e22 * 299792458)) ** 2
        * d["H0"] ** 2
        * d["omegal"]
    )
    avg = np.average(A, weights=w)
    sig = np.sqrt(np.average((A - avg) ** 2, weights=w))
    sorted_rows = np.argsort(A)
    cumul = np.cumsum(w[sorted_rows])
    lim = np.searchsorted(cumul, cumul[-1] * np.array([0.025, 0.975]))
    return dict(
        central95=list(A[sorted_rows[lim]]),
        offset=(target - avg) / sig,
        rows=len(w),
        effective=np.sum(w) ** 2 / np.sum(w * w),
    )


def astronomy(place):
    t = place / "tables"
    joint = dat(t / "joint-likelihood.txt.gz")
    cmb = dat(place.parent / "observer_comparisons/cmb_only.txt.gz")
    # Flagship's displayed gauge-width branch and the de Sitter/area identification.
    pixel = 1.6309682414
    levels = {str(k): 5 * pixel * 4**k for k in (122, 201, 202, 203, 212)}
    target = (3 * pi / levels["202"]) * 1e122
    prior_target = json.loads((place.parent / "posterior.json").read_bytes())[
        "level202"
    ]
    assert abs(target - prior_target) < 3e-11
    assert levels["212"] / levels["202"] == 1048576

    rate = (
        target
        / (3 * (1e61 * 1.616255e-35 * 1000 / (3.0856775814913673e22 * 299792458)) ** 2)
    ) ** 0.5
    labels, y = reported(t / "desi-0-mean.txt")
    cov = np.loadtxt(t / "desi-0-cov.txt")
    pj = model(joint, labels)
    pc = model(cmb, labels)
    res = chi(pj, y, cov) - joint["chi2__BAO"]
    bad = pj.copy()
    bad[:, -2:] = pj[:, [-1, -2]]
    minimum_wrong = float(min(chi(bad, y, cov) - joint["chi2__BAO"]))
    by = []
    ids = []
    for i in range(1, 8):
        lab, yy = reported(t / f"desi-{i}-mean.txt")
        ix = [labels.index(k) for k in lab]
        ids.append(ix)
        assert np.equal(y[ix], yy).all()
        by.append(chi(pc[:, ix], yy, cov[np.ix_(ix, ix)]))
    full = np.sum(by, axis=0)
    assert np.max(abs(full - chi(pc, y, cov))) < 1e-8
    assert np.max(abs(res)) < 0.0005 and minimum_wrong > 100
    sloan = np.zeros(len(full))
    for name in ("DR12_LRG", "DR16_LRG", "DR16_QSO"):
        lab, v = reported(t / f"sdss-{name}-mean.txt")
        m = np.loadtxt(t / f"sdss-{name}-cov.txt", ndmin=2)
        sloan += chi(model(cmb, lab), v, m)
    des = {}
    alpha = model(cmb, [(0.851, "DM_over_rs")])[:, 0] * 147.8 / (1.851 * 1627.7)
    for v in ("all", "masked"):
        g = np.loadtxt(t / f"des-{v}.csv", skiprows=1, delimiter=",")
        assert g[0, 0] < min(alpha) and max(alpha) < g[-1, 0]
        des[v] = np.interp(alpha, g[:, 0], g[:, 1])
    forest = json.loads((t / "desi-lya-2026.json").read_bytes())
    pair = [forest["DM_over_rd"], forest["DH_over_rd"]]
    rho = forest["correlation"]
    yy, err = np.array(pair).T
    cc = np.outer(err, err) * [[1, rho], [rho, 1]]
    fs = chi(
        model(cmb, [(forest["z"], q) for q in ("DM_over_rs", "DH_over_rs")]), yy, cc
    )
    by = np.array(by)
    a = cmb["H0"] * np.sqrt(cmb["omegal"])
    ln = np.log(cmb["weight"]) - 0.5 * ((a - rate) / 0.05) ** 2
    marginal = []
    for i, ix in enumerate(ids):
        lw = ln - 0.5 * (full - by[i])
        wt = np.exp(lw - logsumexp(lw))
        for j in ix:
            p = wt @ ndtr((y[j] - pc[:, j]) / np.sqrt(cov[j, j]))
            marginal.append(2 * min(p, 1 - p))

    def cost(k):
        return -2 * logsumexp(ln - 0.5 * chi((1 + k) * pc, y, cov))

    opt = minimize_scalar(cost, bounds=(-0.09, 0.09), method="bounded")
    fits = {}
    for name in ("CMB", "CMB_BAO", "CMB_BAOnoLya", "BAOonly_BBN"):
        f = t / (name + ".txt.gz")
        fits[name] = weighted(dat(f), target)
    return dict(
        whole_screen_capacity=levels,
        branch_lambda_in_1e_minus122=target,
        joint_minus_survey=dict(
            maximum_absolute=np.max(abs(res)),
            rms=np.sqrt(np.average(res * res, weights=joint["weight"])),
            range=np.ptp(res),
            wrong_label_minimum_extra_chisq=minimum_wrong,
        ),
        cmb=weighted(cmb, target),
        direct_joint=weighted(joint, target),
        desi_on_cmb=weighted(cmb, target, full),
        doubled_errors=weighted(cmb, target, full / 4),
        common_CMB_SDSS=weighted(cmb, target, sloan),
        DES_full=weighted(cmb, target, des["all"]),
        joint_DESI_DES_masked=weighted(cmb, target, full + des["masked"]),
        replaced_forest=weighted(cmb, target, full - by[-1] + fs),
        separate_sloan=fits,
        held_tracer_coordinate_p=marginal,
        bonferroni_13=min(1, 13 * min(marginal)),
        supplied_scale_fit=opt.x,
        delta_chi2_profile=cost(0) - cost(opt.x),
    )


def information(v):
    mean = np.mean(v, axis=0)
    return float(np.sum(rel_entr(v, mean)) / 2)


def stop(kappa, cap):
    rates = np.array([1 / 3, 0.5])

    T = joint = 0.0
    alive = (1 - rates * kappa) ** cap
    for n in range(1, cap + 1):
        # Condition pre-click marks on n-1 survived appointments, then add final trigger.
        good = 1 - rates * kappa
        prob = rates * (1 - kappa) / good
        click = rates * kappa * good ** (n - 1)
        mark = binom.pmf(np.arange(n)[None, :], n - 1, prob[:, None]) * click[:, None]
        joint += information(mark)
        T += information(click)
    no = (
        binom.pmf(
            np.arange(cap + 1)[None, :],
            cap,
            ((rates * (1 - kappa)) / (1 - rates * kappa))[:, None],
        )
        * alive[:, None]
    )
    # rel_entr(0,0) has the correct zero contribution.
    return np.array([T + information(alive), joint + information(no), alive.mean()])


def timing(place, usb=None):
    raw = json.loads(gzip.decompress((place / "clock-records.json.gz").read_bytes()))
    # Compute gap and click probabilities from the two triplet rotation vectors.
    conf = json.loads(
        (
            place.parent.parent / "row19_overlap/stress_balance/instrument.json"
        ).read_bytes()
    )
    pts = np.array(conf["ports"])
    conjugate = pts.copy()
    gr = (1 + np.sqrt(5)) / 2
    ix = np.isclose(abs(pts), gr)
    conjugate[ix] = np.sign(pts[ix]) * (1 - gr)
    qmat = {}
    for i in range(12):
        for j in range(12):
            q = []
            for v in (pts, conjugate):
                a, b = v[[i, j]]
                omega = (
                    conf["theta"]
                    * np.linalg.norm(np.sqrt(2) * (a + b) + np.cross(a, b))
                    / 4
                )
                q.append(float(np.sin(omega / 2) ** 2))
            qmat[i, j] = q
    for tag, (i, j) in raw["representative_ordered_ports"].items():
        assert (
            np.max(np.abs(qmat[i, j] - np.array(list(map(float, tag.split("/"))))))
            < 5.1e-11
        )
    if usb:
        for filename, expected in raw["primary_formation_sha256"].items():
            assert sha256((usb / filename).read_bytes()).hexdigest() == expected
        for name, census in raw["gate_census"].items():
            cells = np.frombuffer((usb / f"L{name}.gates").read_bytes(), np.uint8)
            values, counts = np.unique(cells, return_counts=True)
            combined = {}
            for byte, nbyte in zip(values, counts, strict=True):
                tag = "/".join(f"{i:.10f}" for i in qmat[byte & 15, byte >> 4])
                assert tag in census
                combined[tag] = combined.get(tag, 0) + int(nbyte)
            assert combined == {k: 2 * v for k, v in census.items()}
    exact = {}
    est = {}
    cap = raw["cap"]
    n = raw["trials_per_arm"]
    for q, banks in raw["banks"].items():
        gate = 8 / 9 * float(q)
        exact[float(q)] = stop(gate, cap)
        est[q] = []
        p = np.array([1 / 3, 0.5])
        for b in banks:
            both = np.zeros(2)
            maxdev = 0.0
            for i, r in enumerate(b["arms"]):
                s, k, flag, num = np.array(r["counts"]).T
                assert num.sum() == n
                assert r["offers_ABnegative_booked_clicks"][:2] == [
                    int(s @ num),
                    int(k @ num),
                ]
                done = flag == 1
                fn = (
                    np.bincount(s[done], weights=num[done], minlength=cap + 1).cumsum()[
                        1:
                    ]
                    / n
                )
                maxdev = max(
                    maxdev,
                    np.max(abs(fn - (1 - (1 - p[i] * gate) ** np.arange(1, cap + 1)))),
                )
                lr1 = (s - flag) * (
                    np.log1p(-p[0] * gate) - np.log1p(-p[1] * gate)
                ) + flag * np.log(2 / 3)
                lr2 = k * np.log(2 / 3) + (s - k) * np.log(4 / 3)
                for j, lr in enumerate((lr1, lr2)):
                    post = expit(lr)
                    both[j] += ((np.log(2) - entr(post) - entr(1 - post)) @ num) / (
                        2 * n
                    )
            assert maxdev < 0.014 and np.max(abs(exact[float(q)][:2] - both)) < 0.012
            est[q].append([*both, maxdev])
    tables = {}
    for level, census in raw["gate_census"].items():
        nG = sum(census.values())
        data = []
        for band in ("0", "1"):
            weights = {
                raw["meter_click_probabilities"][a + "." + band]: num
                for a, num in census.items()
            }
            vals = sum(n * exact[q] for q, n in weights.items()) / nG
            data.append([*list(vals[:2] * 1.5), vals[2], weights[0.0]])
        tables[level] = data
    return dict(
        channels={str(k): list(v) for k, v in exact.items()},
        calibration_banks=est,
        two_screen_classes=tables,
        upper_first_click=1.5
        * (stop(1.0, 128)[0] + 0.5 * np.log(2) * ((2 / 3) ** 128 + 0.5**128))
        + 5e-15,
        correlated_copy_mark_changes_inference=True,
    )
