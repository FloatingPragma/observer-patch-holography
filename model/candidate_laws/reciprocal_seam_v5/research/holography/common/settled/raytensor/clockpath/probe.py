"""A local electric fringe across the two shutter banks on fork 204."""

import argparse
import json
from functools import cache
from hashlib import sha256
from math import acos, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...scatter import echo, path, phase, radii
from .. import experiment, pairs, panel, uniform

HERE = Path(__file__).resolve().parent
N = 1 << 34
SEED = 202612171502
RAY = np.array([0.6, 0.8, 0.0])
SITES = {
    "node": np.array([0, 5, sqrt(23)]) / sqrt(96),
    "crossing": np.array([0, 0.5, 0.5]),
    "control": np.array([0.5, 0.5, 0]),
}
STOPS = {
    "open": (),
    "parallel": (phase.LINKS,),
    "both": (echo.LEFT, echo.RIGHT),
    "reverse": (echo.RIGHT, echo.LEFT),
    "padded": (echo.LEFT, echo.RIGHT) + ((0,),) * 4,
}
EYE = np.eye(2)


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=0)


def registration():
    p = path.p.registration()
    data = HERE.parents[5] / "cloud/receipts/level202-r13952/manifest.json"
    assert sha256(data.read_bytes()).hexdigest() == p["manifest"]
    gates, fields, prep = path.hardware()
    assert len(gates) == 7 and [row[2] for row in prep] == [0, -1, -1, -1, -2]
    return {
        "manifest": p["manifest"],
        "extract": p["sites_sha256"],
        "homes_DBACXZUTHY": [p["base"] + i for i in (*path.HOMES, path.H, path.Y)],
        "stock_transfers": prep,
        "fields": fields + [prep[-1][2], prep[0][2]],
    }


@cache
def apparatus():
    edges = (*path.EDGES, (path.T, path.H), (path.H, path.Y))
    stock = {i: 4 * int(i == path.D) for i in path.HOMES}
    # Charged stock at H is a representative of any of the three +1 labels.
    stock.update({path.H: 1, path.Y: 4})
    fields = registration()["fields"]
    sec = path.p.law.Sector(edges, stock, fields)
    keep = []
    for x in path.HOMES:
        for y in (path.H, path.Y):
            labels = {i: 4 * int(i == x) for i in path.HOMES}
            labels.update({h: 1 if y == h else 4 for h in (path.H, path.Y)})
            j = sec.words.index(tuple(labels[i] for i in sec.owners))
            assert list(sec.fluxes[j]) == fields[:-1] + [-int(y == path.Y)]
            keep.append(j)
    assert len(sec.words) == 360 and len(set(keep)) == 16
    return sec, keep


@cache
def pulse(layer):
    sec, keep = apparatus()
    active = [i for edge in layer for i in sec.edges[edge]]
    assert 7 not in layer and len(active) == len(set(active))
    g = sec._generator(layer)
    close(g[np.ix_(keep, np.setdiff1d(np.arange(len(g)), keep))], 0)
    block = g[np.ix_(keep, keep)]
    h = np.diag([4 / 108, 5 / 108])
    if 8 in layer:
        h += phase.K * (EYE - EYE[::-1])
    main = phase.gen(tuple(i for i in layer if i != 8))
    close(block, np.kron(main, EYE) + np.kron(phase.I, h))
    return expm(-1j * block)


@cache
def pulse_pair():
    # Remove only the common diagonal offset during a pulse.
    return pulse((8,))[:2, :2] * np.exp(6j / 108)


def run_clock():
    # Full records use the very same source route and all three launch labels.
    code = echo.basis(echo.COMPLEMENT)
    seq = radii.BALANCED["centre"]
    base = np.kron(code, EYE)
    out = pulse((8,)) @ base
    for j in seq:
        out = pulse((j,)) @ out
    transfer = echo.strip(seq) @ code
    data = {}
    for name, layers in STOPS.items():
        v = out.copy()
        for layer in layers:
            v = pulse(layer) @ v
        v = (pulse((8,)) @ v).reshape(8, 2, 3, 2)
        expected = transfer if not layers else transfer @ np.diag([-1j, -1j, 1])
        # Compare every source column and coherence, allowing one clock matrix.
        m = np.einsum("ij,iajb->ab", expected.conj(), v) / 3
        close(v, np.einsum("ij,ab->iajb", expected, m))
        close(m.conj().T @ m, EYE)
        n = len(seq) + len(layers)
        c = pulse_pair()
        pred = c @ np.diag([1, np.exp(-1j * n / 108)]) @ c
        close(m, np.exp(-1j * ((n * 6 + 12) / 108)) * pred)
        prob = abs(m[1, 0]) ** 2
        close(prob, abs(m[0, 1]) ** 2)
        data[name] = float(prob)
    return data


def interval(p, r, eps):
    # The splitter has swap probability r. Either side of 1/2 is allowed.
    near = max(0, abs(r - 0.5) - eps)
    far = abs(r - 0.5) + eps
    lo, hi = 1 - 4 * far**2, 1 - 4 * near**2
    assert eps < p < lo - eps and lo > 0
    return [acos(2 * (p + eps) / lo - 1), acos(2 * (p - eps) / hi - 1)]


def admission(y):
    # Keep the first menu branch as a private bit, hidden in the main reader.
    v, w, _ = panel.design()
    tab = pairs.latent(panel.settings()[0], False)[1]
    score = 18 * np.asarray(tab[:, 0] - tab[:, 1], float)
    close(score, w * (1 / 6 - (v @ RAY) ** 2))
    gate = uniform.gate(y, v)
    close(gate, float(uniform.P) * panel.transition(y[None], v, w)[0] / w)
    c, a, b = uniform.menu(y)[0]
    k = float(uniform.LENGTH)
    anti = c * (1 + k * (v @ a)) * (1 + k * (v @ b)) / 4
    both = np.array([anti, gate - anti]) / float(uniform.P)
    mass, shift = both @ w, both @ score
    close(mass.sum(), 1)
    close(shift.sum(), (1 / 6 - (RAY @ y) ** 2) / 28)
    return mass, shift


def sample(rng, y, charge):
    mass, slope = admission(y)
    rows = {}
    for z in (-1, 1):
        on = mass / 2 + z * slope / 36
        # Independent fair D/B tag. Charge read before terminal source analysis.
        p = np.stack([on / 2, on / 2, mass - on], axis=1)
        joint = np.einsum("ij,k->ijk", p, [1 - charge, charge])
        dist = np.round(joint.ravel(), 14)
        count = rng.multinomial(N, dist / dist.sum()).reshape(2, 3, 2)
        rows[str(z)] = {
            "rejected": int(rng.negative_binomial(N, float(uniform.P))),
            "menu_by_label_by_HY": count.tolist(),
        }
    r = np.linalg.norm(y)
    d = 15 / 28 * r * (RAY @ y)
    return {
        "questions": rows,
        "admitted_slope": float(slope.sum()),
        "opposed_conditional_slope": float(slope[0] / mass[0]),
        "crossing_per_unit_one_minus_alpha": float(d),
        "accepted_action_forecast": float(d * (1 - 1 / (3 * pi))),
    }


def reversal(rng):
    # Start at A or at C. These are physically distinct choices before the
    # same two heralds. Keep the individual sign on separate copies.
    sky = panel.sky
    word = (3, 4, 3, 3, 3)
    rev = phase.reverse(word)
    first = sky.product((2,))[2:4, 2:4]
    herald = sky.product(word)[2:4, 2:4]
    other = sky.product((2, 2) + rev + (2, 2))[2:4, 2:4]
    cols = other @ herald @ first
    close(cols.conj().T @ cols, 5 / 8 * EYE)
    answer = []
    for axis in sky.AXES:
        pos, neg = sky.effects(True, axis)
        close(pos + neg, EYE)
        answer.append(np.diag(cols.conj().T @ (pos - neg) @ cols).real * 8 / 5)
    close(answer, np.stack([RAY, -RAY], axis=1))
    return {
        "plus_XYZ_from_AC": rng.binomial(
            N, np.round((1 + np.array(answer)) / 2, 14)
        ).tolist()
    }


def run():
    rng = np.random.default_rng(SEED)
    law = run_clock()
    split = float(abs(pulse_pair()[1, 0]) ** 2)
    eps = sqrt(25 / (2 * N))
    split_count = int(rng.binomial(N, round(split, 14)))
    stopped = 2 * split * (1 - split)
    records = {}
    for name, p in law.items():
        measured = int(rng.binomial(N, round(p, 14)))
        phase_band = interval(measured / N, split_count / N, eps)
        records[name] = {
            "Y": measured,
            "dephased_Y": int(rng.binomial(N, round(stopped, 14))),
            "fringe": phase_band,
        }
    start = records["open"]["fringe"]
    for row in records.values():
        lo, hi = row["fringe"]
        row["advance"] = [lo - start[1], hi - start[0]]
    sites = {name: sample(rng, y, law["both"]) for name, y in SITES.items()}
    return {
        "registration": registration(),
        "seed": SEED,
        "N": N,
        "tolerance": eps,
        "first_Y": split_count,
        "records": records,
        "sites": sites,
        "reversal": reversal(rng),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    receipt = HERE / "receipt.json"
    text = json.dumps(experiment.rounded(run()), indent=2) + "\n"
    if cli.parse_args().write:
        receipt.write_text(text)
    else:
        experiment.replay(json.loads(text), json.loads(receipt.read_text()))
        print("Clock receipt verified")
