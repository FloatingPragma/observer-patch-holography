"""Acquire and check ordinary sector, spectral, history and radar records on one native cell."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RER = HERE.parents[6]
sys.path.insert(0, str(RER))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402

N_LABEL = 2**20
N_RADAR = 2**15
N_PATH = 2**12
EPS = 1 / 32
RISK = 0.01 / 4096
ELL = math.log(2 / RISK)
EDGES = sorted(law.LABELLING)
PORTS = (0, 3)
CASES = {
    "at0": (1, 0),
    "at3": (0, 1),
    "both": (1, 1),
    "opposed": (1, -1),
    "polarization": (1, 0),
}
SEED = 26112926051


def stock(port, case, t):
    if port not in PORTS:
        return np.ones(6) / 6
    index = PORTS.index(port)
    s = 0.25
    if case == "polarization" and port == 0:
        bs = (0.25 + t, 0.25 - t / 9)
    else:
        bs = (1.0, 1.0)
        s += t * CASES[case][index]
    return np.array(
        [
            w * x
            for b, w in zip(bs, (s, 1 - s), strict=True)
            for x in (1 - 2 * b / 3, b / 3, b / 3)
        ]
    )


def bernstein(h, n):
    q = h / n
    ell = ELL / n
    rad = math.sqrt(2 * ell * min(q, 1 - q)) + 4 * ell
    return max(0.0, q - rad), min(1.0, q + rad)


def bank(rng, p):
    labels = rng.choice(6, size=N_LABEL, p=p)
    counts = np.bincount(labels, minlength=6)
    first = int(np.count_nonzero(rng.random(N_LABEL) < sum(p[:3])))
    return dict(six=counts.tolist(), first=first, second=N_LABEL - first)


def spectral(bank0, low, high):
    n = sum(bank0["six"])
    assert sum(low["six"]) == sum(high["six"]) == n
    k = -np.log(np.array(bank0["six"]) / n)
    kerr = np.array(
        [
            max(abs(-math.log(q) - v) for q in bernstein(cnt, n))
            for cnt, v in zip(bank0["six"], k, strict=True)
        ]
    )
    a = np.array(low["six"])
    b = np.array(high["six"])
    observed = (b - a) / n
    changes = []
    for i in range(6):
        alo, ahi = bernstein(a[i], n)
        blo, bhi = bernstein(b[i], n)
        changes.append(max(abs(bhi - alo), abs(blo - ahi)))
    sampling = 2 * np.ptp(k) * math.sqrt(ELL / (2 * n))
    return float(k @ observed / (2 * EPS)), float(
        (sampling + kerr @ changes) / (2 * EPS)
    )


def sector(bank0, low, high):
    def odds(s):
        return math.log((1 - s) / s)

    n = bank0["first"] + bank0["second"]
    assert all(b["first"] + b["second"] == n for b in (low, high))
    s = bank0["first"] / n
    lo, hi = bernstein(bank0["first"], n)
    price = odds(s)
    k_bounds = [odds(hi), odds(lo)]
    a, b = [bernstein(arm["first"], n) for arm in (low, high)]
    delta = [b[0] - a[1], b[1] - a[0]]
    values = [k * v / (2 * EPS) for k in k_bounds for v in delta]
    read = price * (high["first"] - low["first"]) / (n * 2 * EPS)
    return read, min(values), max(values)


def polar_axes(port):
    base = law.port_vectors()[0][port]
    base = base / np.linalg.norm(base)
    ref = np.eye(3)[np.argmin(abs(base))]
    side = ref - (ref @ base) * base
    side /= np.linalg.norm(side)
    return np.stack([base, side, np.cross(base, side)])


def frames():
    out = []
    for port in range(12):
        a = polar_axes(port)
        vv = np.zeros((6, 6))
        vv[:3, :3] = a
        vv[3:, 3:] = a
        out.append(vv)
    return out


def histories(rng, center, swap, lines):
    p = [stock(v, "at0", 0) for v in range(12)]
    states = np.stack(
        [lines[v][rng.choice(6, N_PATH, p=q)] for v, q in enumerate(p)], axis=1
    )

    def sector_read():
        probs = np.square(states[:, :, :3]).sum(axis=2)
        return (rng.random(probs.shape) < np.clip(probs, 0, 1)).astype(np.uint8)

    first = sector_read()
    incident = [e for e in EDGES if center in e]
    order = [incident[j % 5] for j in range(12)]
    masks = np.zeros(N_PATH, dtype=np.int64)
    for j, e in enumerate(order):
        a, b = e
        overlap = np.einsum("ij,ij->i", states[:, a], states[:, b])
        hit = rng.random(N_PATH) < np.maximum(0, (1 - overlap**2) / 2)
        masks += hit.astype(np.int64) * (1 << j)
        raw = sum(law.seam_kraus(e, math.sqrt(2)))
        assert np.max(abs(raw.imag)) < 1e-13
        u = raw.real
        if swap:
            u = u[[3, 4, 5, 0, 1, 2]]
        for v in e:
            states[hit, v] = states[hit, v] @ u.T
    end = sector_read()
    transition = np.bincount(2 * first[:, center] + end[:, center], minlength=4)
    any_change = int(np.any(first != end, axis=1).sum())
    assert any_change > 0 if swap else any_change == 0
    return dict(
        center=center,
        changed_rule=swap,
        schedule=order,
        center_initial_to_final=transition.tolist(),
        histories_with_sector_word_change=any_change,
        word_counts=np.bincount(masks, minlength=4096).tolist(),
    )


def radar(rng, a, b, pa, pb, lines):
    overlaps = (lines[a] @ lines[b].T) ** 2
    chance = (1 - pa @ overlaps @ pb) / 2
    assert abs(chance - 5 / 12) < 2e-14
    remaining = N_RADAR
    opportunities = ticks = 0
    while remaining:
        x = rng.choice(6, remaining, p=pa)
        y = rng.choice(6, remaining, p=pb)
        hit = rng.random(remaining) < np.clip((1 - overlaps[x, y]) / 2, 0, 1)
        ticks += int((rng.random(remaining) < 0.5).sum())
        opportunities += remaining
        remaining -= int(hit.sum())
    k = N_RADAR
    t = opportunities
    rad = math.sqrt(ELL / (2 * t))
    lower = k / t - rad
    upper = (k - 1) / (t - 1) + math.sqrt(ELL / (2 * (t - 1)))
    band = [(ticks / t - rad) / upper, (ticks / t + rad) / lower]
    assert band[0] < 6 / 5 < band[1]
    return dict(
        terminal=k,
        offered=t,
        missed=t - k,
        ticks=ticks,
        length=ticks / k,
        joint_99=band,
    )


def collect():
    protocol = json.loads((HERE / "protocol.json").read_bytes())
    assert (
        protocol["design_sha256"]
        == hashlib.sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    rng = np.random.default_rng(SEED)
    lines = frames()
    data = {}
    for name, sites in CASES.items():
        cal = [bank(rng, stock(v, name, 0)) for v in PORTS]
        arms = [[bank(rng, stock(v, name, t)) for v in PORTS] for t in (-EPS, EPS)]
        exact_dk = 0.0
        exact_num = 0.0
        bulk = bulk_error = charge = lo = hi = 0.0
        entropy = []
        for sign in (-1, 1):
            allp = np.stack([stock(v, name, sign * EPS) for v in range(12)])
            entropy.append(float(-np.sum(allp * np.log(allp))))
        for i, v in enumerate(PORTS):
            if not sites[i]:
                continue
            r = stock(v, name, 0)
            diff = (stock(v, name, EPS) - stock(v, name, -EPS)) / (2 * EPS)
            exact_dk += float(-np.log(r) @ diff)
            exact_num += float(math.log(3) * diff[:3].sum())
            score, error = spectral(cal[i], arms[0][i], arms[1][i])
            measured, mincharge, maxcharge = sector(cal[i], arms[0][i], arms[1][i])
            bulk += score
            bulk_error += error
            charge += measured
            lo += mincharge
            hi += maxcharge
        assert bulk - bulk_error < exact_dk < bulk + bulk_error
        assert lo < exact_num < hi
        if name != "polarization":
            assert abs(exact_num - exact_dk) < 1e-13
        else:
            assert abs(exact_num) < 1e-13
        timed = []
        for t in (-EPS, EPS):
            timed.append(
                [
                    radar(rng, a, b, stock(a, name, t), stock(b, name, t), lines)
                    for a, b in EDGES
                ]
            )
        data[name] = dict(
            ordinary=cal,
            arms=arms,
            model_score=exact_dk,
            model_sector=exact_num,
            observed_score=bulk,
            score_99=[bulk - bulk_error, bulk + bulk_error],
            observed_sector=charge,
            sector_99=[lo, hi],
            entropy_secant=(entropy[1] - entropy[0]) / (2 * EPS),
            radar=timed,
        )
    experiments = [
        histories(rng, site, alt, lines) for site in PORTS for alt in (False, True)
    ]
    controls = []
    for chance in (0.0, 0.5):
        read = int((rng.random(N_RADAR) < chance).sum())
        controls.append(dict(predicted=chance, negative=read, positive=N_RADAR - read))
    assert (
        controls[0]["negative"] == 0
        and bernstein(controls[1]["negative"], N_RADAR)[0] > 0
    )
    length = 6 / 5
    return dict(
        design_sha256=protocol["design_sha256"],
        seed=SEED,
        label_bank=N_LABEL,
        returns=N_RADAR,
        trajectories=N_PATH,
        radius_convention="cross-SWAP mean native ticks to a negative comparison",
        length=length,
        area=5 * math.sqrt(3) * length**2,
        volume=5 * (3 + math.sqrt(5)) / 12 * length**3,
        edges=EDGES,
        panels=data,
        service_histories=experiments,
        radar_controls=controls,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = collect()
    text = json.dumps(result, allow_nan=False, separators=(",", ":")) + "\n"
    dst = HERE / "observations.json"
    if parser.parse_args().write:
        dst.write_text(text)
    else:
        assert json.loads(dst.read_text()) == json.loads(text)
    print(
        "Native clock/sector/label exposures confirmed; A,V",
        result["area"],
        result["volume"],
    )
    for name, p in result["panels"].items():
        print(name, p["model_score"], p["score_99"], p["sector_99"])
