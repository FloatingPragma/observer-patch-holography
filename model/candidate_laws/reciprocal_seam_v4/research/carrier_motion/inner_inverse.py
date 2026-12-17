"""What can the interior recover in return? Controls and bounds for both directions."""

import json
from fractions import Fraction as F
from math import exp

import numpy as np

from . import inner_plan as ip
from . import outer_echo as oe
from .outer_check import read
from .registration import HERE, digest

TOL = 15 * ip.EPS


def counts(xs):
    return (np.array(xs, dtype=object) - ip.SHOTS // 2) * (
        oe.DEN * 2 * ip.BAND // ip.SHOTS
    )


def columns(pilot, last, dates, cut):
    # Same units as the exterior integer separation test. The new row
    # uses independently measured parked responses for face three.
    u = {k: counts(v) for k, v in pilot["pilots"].items()}
    v = {k: counts(z) for k, z in last["stationary"].items()}
    col = pilot["labels"].index(last["port"])
    m = np.zeros((71, 17), dtype=object)
    for n in range(1, 7):
        row = m[14 * (n - 1) : 14 * n]
        for i, (a, b) in enumerate(oe.EDGES):
            t = n - dates[i]
            if t < 0:
                continue
            diff = u[b] - u[a] if n < 6 else v[b] - v[a]
            row[:, i] = diff[t + 1] - diff[t]
            row[:, i + 8] = diff[t]
        if n >= cut:
            full = u["full"][n - cut] - u["P"][n - cut]
            row[:, 16] = full if n < 6 else full[col]
    return m


def fit(a, y):
    # An exact defect for a proposed left inverse of the measured matrix.
    scale = 10**10
    approx = np.array(a, float) / oe.DEN
    l = np.rint(np.linalg.pinv(approx) * scale).astype(np.int64).astype(object)
    dim = len(l)
    prod = oe.DEN * scale
    defect = np.abs(np.eye(dim, dtype=int).astype(object) * prod - l @ a).sum(axis=1)
    norm = np.abs(l).sum(axis=1)
    rank = max(defect) / prod + 4 * ip.EPS * dim * max(norm) / scale
    # Exact integer comparison including every pilot tolerance.
    bound = F(int(max(defect)), prod) + F(12, 10**7) * dim * F(int(max(norm)), scale)
    if bound >= 1:
        raise ValueError("Rank unresolved")
    x = np.array((l @ y) / prod, float)
    rad = np.array(defect / prod + TOL * norm / scale, float) + 1e-12
    assert abs(rank - float(bound)) < 1e-13
    return x, rad, float(bound)


def contacts(pilot, tape):
    # Recover the stationary second shear from the local impulses.
    u = {k: ip.means(v) for k, v in pilot["pilots"].items()}
    d = np.array([u[b] - u[a] for a, b in oe.EDGES])
    c = np.rint(3 * d[:, 1, 8:]).astype(int)
    if np.max(abs(c - 3 * d[:, 1, 8:])) > 6 * ip.EPS or not np.all(
        np.sum(abs(c), axis=1) == 2
    ):
        raise ValueError("Face calibration unresolved")
    p = 3 * (d[:, 1, :8] - d[:, 0, :8])
    # p_ij = sum_a c_ia c_ja h/A_a. Pairs sharing one face
    # determine its coefficient. One diagonal gives the remaining one.
    values = {}
    for i in range(8):
        for j in range(i):
            k = np.flatnonzero(c[i] * c[j])
            if len(k) == 1:
                f = int(k[0])
                values[f] = p[i, j] * c[i, f] * c[j, f]
    assert len(values) == 5
    for i in range(8):
        f, g = map(int, np.flatnonzero(c[i]))
        if (f in values) != (g in values):
            if g not in values:
                g, f = f, g
            values[f] = p[i, i] - values[g]
    gains = np.array([values[i] for i in range(6)])
    assert (
        min(gains) > 24 * ip.EPS
        and max(abs((c * gains) @ c.T - p).ravel()) < 60 * ip.EPS
    )
    e = np.vstack([u["P"][0], ip.means([t["unread"] for t in tape])])
    z = e[1:, 8:]
    q = -np.diff(e[:, :8], axis=0) + z @ (c * gains).T
    delta = (
        2 * ip.EPS
        + ip.EPS * (abs(gains) @ abs(c).T)
        + 24 * ip.EPS * ((abs(z) + ip.EPS) @ abs(c).T)
    )
    dates = []
    for i in range(8):
        (t,) = np.flatnonzero(abs(q[:, i]) > delta[:, i])
        dates.append(int(t) + 1)
    for t in range(1, 6):
        names = "".join(k for k, j in zip(oe.EDGES, dates, strict=True) if j == t)
        assert len(set(names)) == len(names)
    from .outer_net import silent

    assert silent((*dates, 0)) == ("YT", [1, 2, 3])
    gaps = [q[t - 1, i] - delta[t - 1, i] for i, t in enumerate(dates)]
    assert min(gaps) > 0.03
    return dates, {
        "incidence": c.tolist(),
        "gains": gains.tolist(),
        "max_error": delta.max(),
        "min_transfer": min(gaps),
        "crossed": q.tolist(),
        "radii": delta.tolist(),
    }


def decode(pilot, last, tape, sixth):
    y = np.append(
        (
            counts([t["unread"] for t in tape]) - counts(pilot["pilots"]["P"])[1:]
        ).ravel(),
        counts(sixth) - counts(last["stationary"]["P"][-1]),
    )
    dates, info = contacts(pilot, tape)
    bank = {s: columns(pilot, last, dates, s) for s in (2, 3, 4)}
    survivors = []
    rejects = []
    for n in (70, 71):
        keep, gap = oe.reject(np.stack(list(bank.values()))[:, :n], y[:n], 4500)
        survivors.append([k for k, j in zip(bank, keep, strict=True) if j])
        rejects.append(min(gap[~keep]) if (~keep).any() else None)
    if len(survivors[1]) != 1:
        raise ValueError("Unresolved visits or source")
    s = survivors[1][0]
    m = bank[s]
    d = 17 if s == 2 else 16
    _, _, rank0 = fit(m[:70, :d], y[:70])
    x, r, rank = fit(m, y)
    assert min(x + r) > 0 and max(x - r) < 1
    assert np.all(
        abs((np.array(m, float) / oe.DEN) @ x - np.array(y, float) / oe.DEN)
        <= TOL + abs(np.array(m, float) / oe.DEN) @ r
    )
    return {
        "sets": survivors,
        "rejected": rejects,
        "order": dates,
        "contact": info,
        "cut": s,
        "early_rank": d,
        "defects": [rank0, rank],
        "x": x.tolist(),
        "radii": r.tolist(),
    }


def reverse(pred, lab, tape):
    arm, pulse, base = oe.dictionary(lab["pilots"], lab["source"])
    m = oe.matrix(arm, pulse, pred["order"], pred["cut"])
    m = np.array(m, float) / oe.DEN
    change = np.array(oe.raw_counts(tape) - base, float) / oe.DEN
    err = abs(m @ pred["x"] - change)
    allowance = abs(m) @ pred["radii"] + oe.ROW
    assert np.all(err < allowance)
    return {
        "worst": max(err),
        "largest_allowance": max(allowance),
        "relative": max(err / allowance),
    }


def impulse():
    # Independent rational propagation of the isolated strict kick.
    cfg = read("outer_chart")["support"]
    source = read("light_capture")["source"]
    field = cfg["field"]
    names = read("compass_source")["names"]
    row = {(a, b): (i, 1) for i, (a, _, b, *_) in enumerate(field)}
    row.update({(b, a): (i, -1) for (a, b), (i, _) in list(row.items())})
    k, sg = row[tuple(source)]
    x = [F(0)] * len(field)
    x[k] = F(3 * sg)
    phi = [F(0)] * len(cfg["areas"])
    samples = []
    for tick in range(5):
        e = []
        for a, b in oe.EDGES:
            k, s = row[names[a], names[b]]
            e.append(s * x[k])
        samples.append([*e, *phi[:6]])
        if tick == 4:
            break
        for z, (*_, u, v) in zip(x, field, strict=True):
            if z:
                assert v >= 0
                phi[u] -= z / 3
                phi[v] += z / 3
        amps = [v / (3 * area) for v, area in zip(phi, cfg["areas"], strict=True)]
        for i, (*_, u, v) in enumerate(field):
            if v >= 0:
                x[i] += amps[u] - amps[v]
            else:
                assert amps[u] == 0
    assert not any(any(row) for row in samples[:3])
    assert samples[3][11] == F(1, 81)
    return samples


def check_forecast(arm, observed):
    ans = {}
    for k, record in arm.items():
        err = abs(observed - record["prediction"])
        ratio = err / record["allowance"]
        ans[k] = {
            "max_error": err.max(),
            "relative": ratio.max(),
            "outside": int((ratio > 1).sum()),
        }
    return ans


def make():
    inputs = [
        "inner_pilots",
        "inner_plan",
        "inner_returns",
        "inner_last",
        "outer_returns",
        "outer_check",
        "outer_chart",
        "light_capture",
        "compass_source",
        "outer_echo",
    ]
    pilot, plan, raw, last, ext, check = map(read, inputs[:6])
    hashes = {x: digest(HERE / (x + ".json")) for x in inputs}
    assert all(
        q["manifest_sha256"] == pilot["manifest_sha256"]
        for q in (raw, last, ext, plan, check)
    )
    assert (
        plan["pilots"] == hashes["inner_pilots"]
        and plan["exterior"] == hashes["outer_echo"]
    )
    assert (
        last["first"] == hashes["inner_returns"]
        and raw["forecast"] == hashes["inner_plan"]
    )
    assert (
        last["support"] == hashes["outer_chart"]
        and raw["input"] == hashes["outer_returns"]
    )
    assert all(
        q["trials"] == ip.SHOTS and q["band"] == ip.BAND for q in (raw, pilot, last)
    )
    assert max(last["spread"], pilot["spread"]) < 20
    assert max(raw["peak"], pilot["peak"], last["peak"]) < 15 and raw["norm"] < 15
    tail = 2 * 15 * 20 * exp(-0.5 * ((256 - 15) / 20) ** 2)
    chance = 2 * 1200 * exp(-ip.SHOTS * (2.99e-7 / 256) ** 2 / 2)
    assert tail < 1e-25 and chance < 1e-16
    kicks = impulse()
    result = []
    for j, tape in enumerate(raw["records"]):
        opened = ip.means([z["unread"] for z in tape])
        blank = ip.means([z["blank"] for z in tape])
        pred = decode(pilot, last, tape, last["records"][j])
        cut = pred["cut"]
        pulse = (
            np.array(
                [kicks[n - cut] if n >= cut else [0] * 14 for n in range(1, 6)], float
            )
            / 2
        )
        assert np.max(abs(opened - blank - pulse)) < 2 * ip.EPS
        direct = check["passages"][j]
        reference = [
            direct[c][e] for c in ("integrated", "crossed") for e in oe.EDGES
        ] + [0.5]
        assert np.all(abs(np.array(pred["x"]) - reference) < pred["radii"])
        forecast = {}
        reverse_test = {}
        for h in "PW":
            forecast[h] = check_forecast(plan["records"][h][j], opened)
            assert forecast[h]["split"]["outside"] == 0
            lab = ext["surveys"][h]
            reverse_test[h] = reverse(pred, lab, lab["reports"][j]["late"])
        result.append(
            {
                "early": forecast,
                "difference": (opened - blank).tolist(),
                "inner": pred,
                "reverse": reverse_test,
            }
        )
    return {
        "manifest_sha256": pilot["manifest_sha256"],
        "inputs": hashes,
        "sampling": chance,
        "tail": tail,
        "strict": [list(map(str, q)) for q in kicks],
        "checks": result,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
