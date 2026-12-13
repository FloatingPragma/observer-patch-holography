"""One final electric comparison on fresh copies, at eleven possible waits."""

from argparse import ArgumentParser
from pathlib import Path
from hashlib import sha256
import cmath
import math
import json
import numpy as np
from . import bound
from ..local_current import capture as c, measure as prior
from ...check_readings import check

HERE = Path(__file__).parent
FILE = HERE / "result.json"
U = 10**10
SEED = 2026121804
CHI = (c.NU - 1j * 7 / 6) / math.sqrt(7)
AGES = c.WAITS
LABELS = ("zero", "centre", "plain", "marked")
FAMILY = 41 * (len(AGES) * len(LABELS) + 2) + 1


def moments(a, b, theta, age, centre=False, mixed=False):
    u = c.R * b
    v = u + (c.R - 1) * a
    z = cmath.exp(-(abs(v - u) ** 2) / 2 + 1j * theta)
    q = CHI * c.R**age
    ref = (q * (u + v)).real if centre else 0.0

    def apply(f):
        def y(x):
            return 2 * (q * x).real - ref

        diag = f(y(u)).real + f(y(v)).real
        cross = f(q * v + (q * u).conjugate() - ref)
        return diag / 2 if mixed else (diag - 2 * (z * cross).real) / (2 * (1 - z.real))

    score = apply(lambda t: (0.5 + t * t / 4) * cmath.exp(-t * t / 4) / math.sqrt(2))
    sine = apply(lambda t: cmath.sin(t / 2) * math.exp(-1 / 8))
    return score, sine, ref


def lower(score):
    # 2 e sqrt(p(1-p)) <= t (1-p) + e^2 p/t. Every listed t is valid.
    a, b, e = map(float, (bound.TARGET, bound.COMP, bound.LEAK))
    return max(
        [0]
        + [
            (score - b - t) / (a - b - t + e * e / t)
            for t in (0.002, 0.004, 0.008, 0.012, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08)
        ]
    )


def bank(rng, prob, means, n):
    assert len(means) == len(bound.WEIGHTS)
    mu = sum(w * x for w, x in zip(bound.WEIGHTS, means)) / 1e6
    flags = int(rng.binomial(n, prob))
    hits = int(rng.binomial(flags, mu / 0.736))
    radius = 0.736 * math.sqrt(math.log(2 * FAMILY / 0.01) / (2 * flags))
    s = 0.736 * hits / flags - radius - 0.0001
    upper = min(1.0, (0.736 * hits / flags + radius + 0.0001 + 0.0041) / 0.53033)
    return dict(
        upper=math.ceil(U * upper),
        attempts=n,
        flags=flags,
        hits=hits,
        score=round(U * mu),
        scores=[round(U * x) for x in means],
        floor=math.floor(U * s),
        one=math.floor(U * lower(s)),
    )


def drift(rng, a, b, prob):
    result = []
    for n in (0, 5):
        s = moments(a, b, 0, n)[1]
        tries = 2**28
        flags = int(rng.binomial(tries, prob))
        up = int(rng.binomial(flags, (1 + s) / 2))
        eps = math.sqrt(2 * math.log(2 * FAMILY / 0.01) / flags) + 0.001
        result.append([tries, flags, up, round(U * s), math.ceil(U * eps)])
    diff = abs(2 * result[0][2] / result[0][1] - 2 * result[1][2] / result[1][1])
    return dict(sine=result, change=math.floor(U * diff) - sum(r[-1] for r in result))


def pattern(rng, r, s):
    norm = math.sqrt(36 * 7 * r["N"] * c.NU)
    a, b = r["X"] / norm, s["other"] / norm
    rates = {}
    for k, t in [("plain", -1 / 12), ("corrected", 0.0)]:
        rates[k] = (1 - math.cos(t) * math.exp(-(abs((c.R - 1) * a) ** 2) / 2)) / 4
        assert round(U * rates[k]) == s[k][0]
    d = r["X"] // r["write"]
    scale = math.sqrt(63 * float(c.Q(r["projection"])) / c.NU)
    static = -d * s["other"] / (7 * r["N"])
    gamma = abs(a * (c.R - 1)) ** 2 / 4
    cases = []
    for n in AGES:
        case = {}
        for label in LABELS:
            base = label in ("zero", "centre")
            plain = label == "plain"
            prob = (
                rates["plain" if plain else "corrected"] if label != "marked" else 0.25
            )
            arm = [
                moments(
                    a,
                    b,
                    -1 / 12 if plain else 0,
                    n + i * bound.STEP,
                    label == "centre",
                    label == "marked",
                )
                for i in range(len(bound.WEIGHTS))
            ]
            if label == "centre":
                case["offsets"] = [round(U * x[2]) for x in arm]
            case[label] = bank(
                rng, prob, [x[0] for x in arm], 2 ** (31 if base else 24)
            )
            truth = (
                gamma / math.sinh(gamma)
                if label == "centre"
                else s["plain" if plain else "corrected"][2 if label == "marked" else 1]
                / U
            )
            assert lower(case[label]["score"] / U) < truth
        cases.append(case)
    return dict(
        bits=s["bits"],
        other=s["other"],
        scale=round(U * scale),
        static=round(U * static),
        displaced_one=round(U * gamma / math.sinh(gamma)),
        ages=cases,
        **drift(rng, a, b, rates["corrected"]),
    )


def run(mounted=False):
    raw = prior.FILE.read_bytes()
    d = json.loads(raw)
    patch = d["compact"]
    cases = c.rows(mounted)
    source = (c.registered.HERE / "records.json").read_bytes()
    assert sha256(source).hexdigest() == patch["prior_sha256"]
    assert patch["manifest_sha256"] == json.loads(source)["manifest_sha256"]
    assert all(
        cases[i]["owners"] == s["owners"] for i, s in enumerate(patch["contacts"])
    )
    rng = np.random.default_rng(SEED)
    rows = []
    for r in cases:
        rows.append(
            dict(
                owners=r["owners"],
                faces=r["faces"],
                archived=r["archived"],
                patterns=[pattern(rng, r, s) for s in r["patterns"]],
            )
        )
    two = bank(rng, 1.0, [7 / (16 * math.sqrt(2)) for _ in bound.WEIGHTS], 2**18)
    return dict(
        release=d["release"],
        manifest_sha256=patch["manifest_sha256"],
        prior_sha256=sha256(raw).hexdigest(),
        archive_sha256=patch["prior_sha256"],
        design_sha256=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        seed=SEED,
        unit=U,
        family=FAMILY,
        waits=list(AGES),
        certificate=bound.certify(),
        contacts=rows,
        two=two,
    )


def report(d):
    all_patterns = [s for r in d["contacts"] for s in r["patterns"]]
    for k in LABELS:
        rows = [z[k] for s in all_patterns for z in s["ages"]]
        print(
            k,
            *[
                (min(nums), max(nums))
                for nums in [[z[f] for z in rows] for f in ("one", "score", "upper")]
            ],
        )
    print("change", min(s["change"] for s in all_patterns), "two", d["two"]["score"])


TOL = {k: 2 for k in ("score", "scores", "offsets", "scale", "static", "displaced_one")}
if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    receipt = run(args.mounted)
    report(receipt)
    if args.write:
        FILE.write_text(json.dumps(receipt, separators=(",", ":")) + "\n")
    check(receipt, json.loads(FILE.read_bytes()), TOL)
