"""Infer a Hermitian response from charge, interference and battery reports alone."""

from math import log, sqrt

import numpy as np


def solve(a, b, da, db):
    """Bound a square solve by a componentwise residual and an inverse majorant."""
    a, b, da, db = map(np.asarray, (a, b, da, db))
    if not all(np.isfinite(v).all() for v in (a, b, da, db)):
        raise ValueError("Nonfinite work bank")
    try:
        r = np.linalg.inv(a)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Singular work bank") from exc
    x = r @ b
    error = abs(np.eye(len(x))-r @ a)+abs(r) @ da+1e-12
    if not np.isfinite(error).all() or np.max(error.sum(axis=1)) >= 1:
        raise ValueError("The observations do not resolve this response")
    cost = abs(r) @ (abs(b-a @ x)+db+da @ abs(x))+1e-12
    bound = np.linalg.solve(np.eye(len(x))-error, cost)
    bound += 1e-10
    if not np.isfinite(bound).all() or np.any(bound < cost+error @ bound):
        raise ValueError("Insufficient roundoff allowance")
    return x, bound


def reconstruct(bank, trials, error, unit, coupling=None):
    """With both ends parked, infer the pump and any pair cost together."""
    a, b, da, db = [], [], [], []
    z, dz = sum(unit)/2, (unit[1]-unit[0])/2
    for row in bank["rows"]:
        n = row["range"]
        hits = np.asarray(row["hits"])
        if (hits.shape != (2 if coupling is None else 4, 3)
                or not np.issubdtype(hits.dtype, np.integer)
                or hits.min() < 0 or np.any(hits.sum(axis=1) != trials)):
            raise ValueError("Unaccounted outcome")
        rates = hits/trials
        home, tip, _ = rates[0]
        sign = rates[1:, 0]-rates[1:, 1]
        power = n*z
        dp = abs(n)*dz
        if coupling is None:
            a.append([home, sign[0]])
            da.append([error, 2*error])
            b.append(power*home)
            db.append(dp+abs(power)*error)
        else:
            k, dk = coupling
            a.append([home, tip, *sign[1:]])
            da.append([error, error, 2*error, 2*error])
            # Use the remaining blank fraction to bound total emission.
            b.append(power*(home+tip)-k*sign[0])
            db.append(dp+dk+error*(abs(power)+2*abs(k)))
    x, dx = solve(a, b, da, db)
    return dict(value=x.tolist(), radius=dx.tolist())


def matrix(values):
    a, b, c, d = values
    return np.array([[a, c+1j*d], [c-1j*d, b]])


def activate(estimate, idle):
    """Subtract the measured parked-pair price once, leaving the activation alone."""
    a = matrix(estimate["value"])-idle["value"][0]*np.eye(2)
    radius = np.linalg.norm(matrix(estimate["radius"]), 2)+idle["radius"][0]
    low = np.linalg.eigvalsh(a)[0]
    return a, float(radius), (float(low-radius), float(low+radius))


def analyse(data):
    trials = data["trials"]
    if type(trials) is not int or trials < 1:
        raise ValueError("Invalid trial count")
    unit = [v/9 for v in data["colour"]["field"]]
    rates = sum(3*len(r["hits"]) for p in data["panels"]
                for bank in (p["idle"], *p["live"]) for r in bank["rows"])
    eps = sqrt(log(2*rates/.01)/(2*trials))+1e-10
    panels = []
    for p in data["panels"]:
        idle = reconstruct(p["idle"], trials, eps, unit)
        k = idle["value"][1], idle["radius"][1]
        live = []
        for bank in p["live"]:
            result = reconstruct(bank, trials, eps, unit, k)
            _, bound, interval = activate(result, idle)
            live.append(dict(ends=bank["ends"], active=bank["active"], work=result,
                             error=bound, low=interval))
        panels.append(dict(links=p["idle"]["links"], idle=idle, live=live))
    return dict(rates=rates, error=eps, unit=unit, panels=panels)
