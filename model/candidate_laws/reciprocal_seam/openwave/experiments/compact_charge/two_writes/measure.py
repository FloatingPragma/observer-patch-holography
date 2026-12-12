"""Compare two native strict writes and a signed exterior receiver."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from .....electric import repair_terms, sharp_readings
from ....row_26.catalogue_source.measure import (
    ARCHIVE,
    CAT,
    KAPPA,
    LDC,
    PIN,
    RELEASE,
    RUN,
    source_data,
)

HERE = Path(__file__).resolve().parent
FACES = [7798960, 7798966]
STRICT = [3, 9, 45, 115, 125]


def opening(tap, before):
    """Both endpoints' sharp outcomes from the same native comparison."""
    a, s, _, b, r = tap[:5]
    double, vacancy = 6, 0
    left, right = (double, vacancy) if before == -3 else (vacancy, double)
    law = Counter()
    for z in repair_terms(left, right):
        law[z.flux] += F(abs(z.amplitude) ** 2)
    assert before in (0, -3) and law == {0: F(1, 2), 3 if before else -3: F(1, 2)}

    def reader(i, j, k, sign):
        outcomes = [dict(flux_change=x) for x in sorted(sign * x for x in law)]
        return dict(
            observer=i, unit="e/3", seams=[dict(slot=k, peer=j, outward_flux=outcomes)]
        )

    return reader(a, b, s, 1), reader(b, a, r, -1)


def witnesses(p, seed):
    """Find one shot for every local branch, retaining both other spectators."""
    taps = p["taps"]
    assert [k for k, t in enumerate(taps) if t[-1]] == STRICT
    assert len({taps[i][k] for i in STRICT for k in (0, 3)}) == 10
    readers = [opening(taps[i], p["before"][i]) for i in STRICT]
    found = {}
    for shot in range(1000):
        e = [0] * len(taps)
        for i, ends in zip(STRICT, readers, strict=True):
            x, y = [
                sharp_readings(r, seed, shot)["seams"][0]["outward_flux_change"]
                for r in ends
            ]
            assert x == -y
            e[i] = x
        if shot == 0:
            assert e == p["e"]
        key = tuple(int(bool(e[k])) for k in STRICT)
        found.setdefault(key, (shot, e))
        if len(found) == 32:
            return found
    raise ValueError("Missing witness")


def scores(words):
    """Shannon and agreement-information slopes in (log 2, log 3) coordinates."""
    hist, tangent = Counter(), Counter()
    arms = {True: Counter(), False: Counter()}
    for (u, v, w), label in words.items():
        hist[label] += F(1, 8)
        tangent[label] += F(1 if u == v else -1, 4)
        arms[u == v][label] += F(1, 4)
    assert sum(hist.values()) == 1 and sum(tangent.values()) == 0
    a = b = F(0)
    for k, prob in hist.items():
        while prob < 1:
            a += tangent[k]
            prob *= 2
        if prob != 1:
            assert prob == F(3, 2)
            # The loop stopped at 3/2, costing one further log 2 minus log 3.
            a += tangent[k]
            b -= tangent[k]
    # All conditional histograms on these particular readers are uniform.
    bits = {}
    for same, arm in arms.items():
        assert set(arm.values()) == {F(1, len(arm))}
        bits[same] = {1: 0, 2: 1, 4: 2}[len(arm)]
    return dict(
        probabilities={str(k): str(p) for k, p in sorted(hist.items())},
        slope=list(map(str, [a, b])),
        agreement_info_slope=list(map(str, [a - bits[True] + bits[False], b])),
    )


def verify_chart(p):
    assert p["complete"] and p["ids"][:2] == FACES and p["ids"][3] == 7798268
    assert p["corners"][:2] == [6, 6] and p["corners"][3] == 54
    assert p["left"][:12] == [0] * 6 + [1] * 6
    assert [p["right"][k] for k in (3, 9, 24)] == [3, 3, 8] and p["left"][24] == 3
    assert (p["left"][45], p["right"][45]) == (3, 16)
    # No further incident seam on either face. Their exterior weights agree.
    assert min(p["left"][12:]) > 1 and not set(p["right"]) & {0, 1}
    assert Counter(p["right"][:6]) == Counter(p["right"][6:12])
    assert min(p["right"][:12]) >= 2
    rim = {t[k] for t in p["taps"][:12] for k in (0, 3)}
    for i in (12, 24):
        a, _, _, b, _, _, x, y, z = p["taps"][i]
        assert a not in rim and b not in rim and not (x or y or z)


def measure(archive=ARCHIVE, ldc=LDC):
    raw = (archive / RUN / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    assert sha256(raw).hexdigest() == PIN and manifest["release"] == RELEASE
    engine = ldc / "sphere-field.js"
    meta = json.loads((CAT / "rest_term/readings.json").read_bytes())
    assert sha256(engine.read_bytes()).hexdigest() == meta["engine_sha256"]
    pairs, patches, _ = source_data()
    (p,) = [q for z, q in zip(pairs, patches, strict=True) if z[:2] == FACES]
    verify_chart(p)
    found = witnesses(p, manifest["seed"])
    request = {k: p[k] for k in ("left", "right", "corners")}
    request["inputs"] = [e for _, e in found.values()]
    result = json.loads(
        subprocess.check_output(
            ["node", str(HERE / "reader.mjs"), str(engine)],
            input=json.dumps(request),
            text=True,
        )
    )
    rows = {}
    for key, values in zip(found, result["rows"], strict=True):
        u, v, w, s, t = key
        x, x1, y, blank, cost, part = map(F, values)
        assert x == 3 * (u + v) and x1 == x / 3 and 27 * y == u - v - w and blank == 0
        assert cost == 9 * (u + v) and 12 * part == x * x and KAPPA == 18
        if (s, t) == (0, 1):  # same spectator outcomes as the released shot
            rows[u, v, w] = dict(
                shot=found[key][0],
                X=int(x),
                Y27=int(27 * y),
                energy=str(part / (2 * KAPPA)),
                total=str(cost / (2 * KAPPA)),
            )
    assert len(rows) == 8 and rows[1, 1, 0]["shot"] == 0
    labels = {
        "u": lambda k, r: k[0],
        "v": lambda k, r: k[1],
        "compact": lambda k, r: r["X"],
        "raw": lambda k, r: r["Y27"],
        "corrected": lambda k, r: r["Y27"] + k[2],
        "joint": lambda k, r: (r["X"], r["Y27"]),
    }
    panels = {
        name: scores({k: f(k, r) for k, r in rows.items()})
        for name, f in labels.items()
    }
    assert len(panels["joint"]["probabilities"]) == 8

    def arm(same):
        report = Counter()
        for (u, v, w), r in rows.items():
            if (u == v) == same:
                y = F(r["Y27"], 27)
                report.update(
                    dict(
                        compact=F(r["energy"]) / 4,
                        total=F(r["total"]) / 4,
                        corrected_square=(y + F(w, 27)) ** 2 / 4,
                        raw_square=y**2 / 4,
                    )
                )
        return {k: str(v) for k, v in report.items()}

    addresses = {str(i): p["taps"][i][:6] for i in (3, 9, 45, 24, 12)}
    return dict(
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        seed=manifest["seed"],
        engine_sha256=meta["engine_sha256"],
        faces=FACES,
        addresses=addresses,
        branch_checks=len(found),
        through_shot=max(x[0] for x in found.values()),
        confined_checks=result["steps"],
        words={"".join(map(str, k)): v for k, v in sorted(rows.items())},
        panels=panels,
        agreement=arm(True),
        disagreement=arm(False),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--ldc", type=Path, default=LDC)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Checks require assertions.")
    data = measure(args.archive, args.ldc)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the 32 sharp branches, compact energy and regional slopes.")
    else:
        print(json.dumps(data, indent=2))
