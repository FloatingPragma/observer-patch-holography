"""Native finite material, physical tag reporter, and independent edge and word banks."""

import gzip
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np
from scipy.special import logsumexp
from scipy.stats import binom

from shape import material, targets

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "proper_ball"
sys.path.insert(0, str(HERE.parents[6]))
sys.path.append(str(PRIOR))
sys.path.append(str(HERE.parent / "interior_balance"))
from model.candidate_laws.mamenas_visser import candidate as law  # noqa: E402
import relay  # noqa: E402

old_spec = importlib.util.spec_from_file_location(
    "original_proper_ball_acquisition", PRIOR / "acquire.py"
)
old_acquisition = importlib.util.module_from_spec(old_spec)
old_spec.loader.exec_module(old_acquisition)
native_banks, mesh = old_acquisition.native_banks, old_acquisition.mesh

DIGEST = "a13a4f65ba64ca90814da83421498767684af2329a072bcdde1bcd94043062ef"
EDGES = sorted(law.LABELLING)
ORIGINAL = [i for i in range(12) if i != 4]
EXPOSED = [e for e in EDGES if 4 not in e]
NWORD = 2**47
NPAIR = 2**47
NOFF = 2**48
BLOCK = 2**18
ROUTE = (4, 2, 10)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify_design():
    assert digest(HERE / "DESIGN.md") == DIGEST


def save(name, data, write):
    path = HERE / name
    raw = json.dumps(data, allow_nan=False, separators=(",", ":")).encode() + b"\n"
    if write:
        path.write_bytes(gzip.compress(raw, mtime=0) if path.suffix == ".gz" else raw)
    else:
        actual = path.read_bytes()
        assert (gzip.decompress(actual) if path.suffix == ".gz" else actual) == raw, (
            name
        )


def read(name):
    p = HERE / name
    return json.loads(
        gzip.decompress(p.read_bytes()) if p.suffix == ".gz" else p.read_bytes()
    )


def columns(n):
    sites = ORIGINAL if n == 11 else list(range(12))
    edges = [e for e in EDGES if set(e).issubset(sites)]
    mask = [(1 << sites.index(i)) | (1 << sites.index(j)) for i, j in edges]
    X = np.array(
        [[1 - 2 * ((u & m).bit_count() % 2) for m in mask] for u in range(2**n)], float
    )
    return edges, mask, X


def gibbs(X, moments, base=None):
    w = np.zeros(len(moments))
    prior = 0 if base is None else np.log(base)
    for _ in range(18):
        score = X @ w + prior
        z = logsumexp(score)
        p = np.exp(score - z)
        obs = p @ X
        if np.max(np.abs(moments - obs)) < 8e-14:
            return w, p, float(z)
        centered = X - obs
        cov = centered.T @ (p[:, None] * centered)
        w += np.linalg.solve(cov, moments - obs)
    raise ValueError("unsatisfied finite moment constraints")


def complete(q, coeff):
    if len(q) == 4096:
        return q
    near = sorted({i for e in EDGES if 4 in e for i in e if i != 4})
    u = np.arange(2048)[:, None]
    cols = 1 - 2 * ((u >> np.array([ORIGINAL.index(i) for i in near])) & 1)
    w = np.linalg.solve(
        cols.T @ (q[:, None] * cols), targets(coeff, [(4, i) for i in near])
    )
    hid = cols @ w
    assert max(abs(hid)) < 1
    words = np.arange(4096)
    label = (words & 15) | ((words >> 5) << 4)
    return q[label] * (1 + (1 - 2 * ((words >> 4) & 1)) * hid[label]) / 2


def relay_bank(rng):
    lines = relay.ALL_LINES[4][:3]
    controls = []
    probs = []
    for line in lines:
        cases = []
        for stock in (law.SECTORS[0] / 3, law.SECTORS[1] / 3):
            native = relay.histories(ROUTE, stock, line)
            native = native / native.sum()
            counts = rng.multinomial(NPAIR, native)
            cases.append(dict(probs=native.tolist(), counts=counts.tolist()))
        probs.append([sum(v["probs"][1::2]) for v in cases])
        null = relay.histories(ROUTE, law.SECTORS[0] / 3, line, pinched=True)
        assert sum(null[1::2]) < 1e-14
        controls.append(
            dict(
                cases=cases,
                disabled_mark_count=int(rng.binomial(NPAIR, sum(null[1::2]))),
            )
        )
    mark = np.mean(probs, axis=0)
    measured = np.mean(
        [[sum(v["counts"][1::2]) / NPAIR for v in line["cases"]] for line in controls],
        axis=0,
    )
    threshold = math.ceil(BLOCK * np.mean(measured))
    errors = [
        float(binom.sf(threshold - 1, BLOCK, mark[0])),
        float(binom.cdf(threshold - 1, BLOCK, mark[1])),
    ]
    examples = [rng.binomial(BLOCK, z, 256).tolist() for z in mark]
    assert max(examples[0]) < threshold <= min(examples[1])
    return dict(
        path=ROUTE,
        lines=controls,
        marks=mark.tolist(),
        threshold=threshold,
        blocks=BLOCK,
        errors=errors,
        examples=examples,
    )


def dataset(rng, n, name, t, tags, matrices, monitor, spot=None):
    length, coeff = material(name, t)
    edges, masks, X = matrices[n]
    moments = targets(coeff, edges)
    w, q, logz = gibbs(X, np.array(moments))
    physical = complete(q, coeff)
    assert min(physical) > 0
    full = rng.multinomial(NWORD, physical)
    # Each entire eleven-word exterior record is retained. Decode the hidden
    # tag with a fresh physical challenge on its already enrolled sector.
    decoded = np.zeros(4096, dtype=np.int64)
    failures = [0, 0]
    for u, k in enumerate(full):
        z = (u >> 4) & 1
        wrong = rng.binomial(k, tags["errors"][z])
        decoded[u] += k - wrong
        decoded[u ^ 16] += wrong
        failures[z] += int(wrong)
    label = np.arange(4096)
    margins = []
    for e in EDGES:
        i, j = e
        Xij = 2 * ((label >> i) & 1) + ((label >> j) & 1)
        pi = np.bincount(Xij, weights=physical, minlength=4)
        assert abs(pi[0] + pi[3] - pi[1] - pi[2] - targets(coeff, [e])[0]) < 1e-12
        regs = rng.multinomial(NPAIR, pi)
        signs = [
            rng.multinomial(NOFF, monitor[same]).tolist() for same in (False, True)
        ]
        hands = rng.binomial(NOFF, 0.5, 2)
        margins.append(dict(pair=regs.tolist(), signs=signs, ticks=hands.tolist()))
    body, error = mesh(tuple(map(float, length)))
    individual = None
    if spot is not None:
        sample = spot.choice(4096, 1024, p=physical)
        exposed = [e for e in EDGES if set(e).intersection((0, 8, 10))]
        outside = [
            (2 * ((sample >> i) & 1) + ((sample >> j) & 1)).tolist() for i, j in exposed
        ]
        arrivals = spot.binomial(BLOCK, np.array(tags["marks"])[(sample >> 4) & 1])
        individual = dict(
            gateway_branches=outside,
            reference_words=sample.tolist(),
            reported_marks=arrivals.tolist(),
        )
    return dict(
        n=n,
        name=name,
        t=t,
        force=w.tolist(),
        logZ=logz,
        setting=[float(k) for k in coeff],
        registered=full.tolist(),
        reported=decoded.tolist(),
        relay_errors=failures,
        edges=margins,
        hull=list(body),
        edge_error=error,
        individual=individual,
    )


def collect(which):
    verify_design()
    from shape import panels

    rng = np.random.default_rng(261201)
    banks = (
        {11: rng, 12: rng}
        if which == "ordinary"
        else {11: np.random.default_rng(261202), 12: np.random.default_rng(261203)}
    )
    spot = None if which == "ordinary" else np.random.default_rng(261204)
    matrices = {n: columns(n) for n in (11, 12)}
    _, signs, fix = native_banks()
    if which == "ordinary":
        tags = relay_bank(rng)
        items = [panels()[0]]
    else:
        tags = read("ordinary.json.gz")["reporter"]
        items = panels()[1:]
    return dict(
        protocol=DIGEST,
        seed=261201 if which == "ordinary" else [261202, 261203, 261204],
        native_sha256=digest(Path(law.__file__)),
        edges=EDGES,
        sector_trials=NWORD,
        pair_trials=NPAIR,
        offers=NOFF,
        reporter=tags if which == "ordinary" else None,
        maximum_channel_error=fix,
        forecast_sha256=digest(HERE / "forecast.json") if which == "held" else None,
        rows=[
            dataset(banks[n], n, name, t, tags, matrices, signs, spot)
            for name, t in items
            for n in (11, 12)
        ],
    )
