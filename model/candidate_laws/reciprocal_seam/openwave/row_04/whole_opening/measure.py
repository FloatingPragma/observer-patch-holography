"""All strict common openings. One conditional voltage bank and two exchange signs."""

import argparse
from cmath import rect
from hashlib import sha256
import json
from math import ceil, exp, expm1, floor, log, sqrt
from pathlib import Path
import numpy as np

from ...check_readings import check
from ..terminal_line import measure as prev
from ....electric import swap_term, repair_terms
from . import vacuum

HERE = Path(__file__).parent
FILE = HERE / "result.json"
U = 10**10
SEED = 2026121904
AGES = (*range(7), 13, 150, 1024)
N = 2**27
BANKS = 41 * (len(AGES) * 3 + 4)
R = prev.c.R
NU = prev.c.NU
BASE = 1 / sqrt(2)


def verify_link(write):
    states = (6, 0) if write > 0 else (0, 6)
    arms = repair_terms(*states)
    assert len(arms) == 4
    for bit in (0, 1):
        x, y = sorted(
            [v for v in arms if v.collar[0] == bit], key=lambda v: abs(v.flux)
        )
        assert x.amplitude == -y.amplitude and abs(2 * x.amplitude) == 1
        assert x.flux == 0 and y.flux == write
        for a, b in [(x, y), (y, x)]:
            t = swap_term(a.left, a.right, a.flux)
            assert (t.left, t.right, t.flux, t.amplitude) == (
                b.left,
                b.right,
                b.flux,
                1,
            )
            assert all(
                (k.left, k.right, k.flux) == (a.left, a.right, a.flux)
                for k in repair_terms(a.left, a.right, a.flux)
            )


def sign(a, b, n):
    # Relative amplitude on erasing the moved link by a full exchange.
    p = R**n
    s = a * (a + 2 * b)
    phase = -n * (1 / 12 - NU * s / 3) + s * p.imag
    return rect(exp(-(abs((p - 1) * a) ** 2) / 2), phase)


def errors(shots):
    r = sqrt(log(2 * BANKS / 0.005) / (2 * shots))
    return r + 0.00001, 2 * r + 0.00002


def blank_loss(s):
    return max(
        0,
        min(
            (0.707107 - s + 0.00029**2 / t) / (0.707107 - 0.36 - t)
            for t in (0.002, 0.004, 0.008, 0.012, 0.02, 0.04)
        ),
    )


def joint(loss, v, t):
    return 1 - ((1 + v) * loss + v - t + 2 * sqrt(max(0.0, (1 - v * v) * loss))) / (
        2 * v
    )


def infer(vote, x, y, z):
    score_err, sign_err = errors(N)
    h = z / abs(z)
    v = min(1.0, abs(z))
    lower = vote / N - score_err
    e = blank_loss(lower)
    t = (h.conjugate() * complex(2 * x / N - 1, 2 * y / N - 1)).real - sign_err * (
        abs(h.real) + abs(h.imag)
    )
    assert e < 1 and v > 0.94
    return [
        floor(U * lower),
        ceil(U * e),
        floor(U * t),
        floor(U * joint(e, v, t)),
        ceil(U * (1 + v) / 2),
    ]


def normal(rng, a, b, n):
    z = sign(a, b, n)
    counts = [
        int(rng.binomial(N, p)) for p in [BASE, (1 + z.real) / 2, (1 + z.imag) / 2]
    ]
    return dict(
        age=n,
        sign=[round(U * x) for x in (z.real, z.imag)],
        counts=counts,
        bounds=infer(*counts, z),
    )


def pattern(rng, r, s):
    factor = sqrt(36 * 7 * r["N"] * NU)
    a, b = r["X"] / factor, s["other"] / factor
    records = [normal(rng, a, b, n) for n in AGES]
    marked = [int(rng.binomial(N, 0.5)) for _ in range(2)]

    def residual(j, x):
        return 2 * (prev.CHI * R ** (5 * j) * (1 - R**3) * x).real

    frozen = (
        BASE
        * sum(
            w * exp(-(residual(j, x) ** 2) / 4)
            for j, w in enumerate(vacuum.WEIGHTS)
            for x in (b, a + b)
        )
        / 2e6
    )
    mu = (a + b) ** 2
    flip = 1 - (1 + mu) * exp(-mu)
    assert records[0]["counts"][1] == N
    return dict(
        bits=s["bits"],
        other=s["other"],
        records=records,
        marked=marked,
        frozen_score=round(U * frozen),
        frozen_votes=int(rng.binomial(N, frozen)),
        flip_prob=round(U * flip),
        flip_failures=int(rng.binomial(N, flip)),
    )


def run(mounted=False):
    d = prev.FILE.read_bytes()
    prior = json.loads(d)
    cases = prev.c.rows(mounted)
    assert (
        sha256((prev.c.registered.HERE / "records.json").read_bytes()).hexdigest()
        == prior["archive_sha256"]
    )
    assert len(cases) == 26 and sum(len(r["patterns"]) for r in cases) == 41
    rng = np.random.default_rng(SEED)
    rows = []
    limit = -expm1(log(0.005 / 41) / N)
    for r, c in zip(cases, prior["contacts"], strict=True):
        verify_link(r["write"])
        base = {k: r[k] for k in ("owners", "faces", "archived")}
        assert all(c[k] == v for k, v in base.items())
        patterns = [pattern(rng, r, s) for s in r["patterns"]]
        assert any(not s["other"] for s in patterns)
        mu = r["X"] ** 2 / (36 * 7 * r["N"] * NU)
        # All moved inputs through two, including a private reference.
        pi2 = exp(-mu) * mu**2 / 2
        rows.append(
            dict(
                **base,
                patterns=patterns,
                through_two=floor(U * (1 - 2 * limit / pi2) ** 2),
            )
        )
    return dict(
        release=prior["release"],
        manifest_sha256=prior["manifest_sha256"],
        archive_sha256=prior["archive_sha256"],
        prior_sha256=sha256(d).hexdigest(),
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        seed=SEED,
        unit=U,
        attempts=N,
        banks=BANKS,
        waits=list(AGES),
        limit=ceil(U * limit),
        certificate=vacuum.calculate(),
        contacts=rows,
    )


def report(receipt):
    rows = receipt["contacts"]
    ps = [s for r in rows for s in r["patterns"]]
    d = [z for s in ps for z in s["records"]]
    print("limit", receipt["limit"], "through two", min(r["through_two"] for r in rows))
    for k in ("frozen_score", "frozen_votes", "flip_prob", "flip_failures"):
        print(k, min(s[k] for s in ps), max(s[k] for s in ps))
    for k in range(5):
        print(k, min(z["bounds"][k] for z in d), max(z["bounds"][k] for z in d))
    print("separated", sum(z["bounds"][3] > z["bounds"][4] for z in d))
    for n in AGES:
        print(n, min((z["bounds"][3] - z["bounds"][4]) / U for z in d if z["age"] == n))


TOL = {k: 2 for k in ("through_two", "sign", "bounds", "frozen_score", "flip_prob")}
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    receipt = run(args.mounted)
    report(receipt)
    if args.write:
        FILE.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    check(receipt, json.loads(FILE.read_bytes()), TOL)
