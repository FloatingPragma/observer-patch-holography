"""Check donor-2 early admissions, matched placement marginals, and entropy responses."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
NEW = ("issue/1", "issue/2", "receipt/1", "receipt/2")
WIDE = ("twelve", "thirteen", "eleven-first")
# Each number counts complete equal-placement sweeps. A wide gate admits four
# placements per sweep and each refined gate admits one.
BASE = dict(zip(WIDE + NEW, (2, 3, 2, 1, 1, 1, 1), strict=True))
MATCH = dict(zip(WIDE + NEW, (-1, 1, 0, 2, 2, -2, -2), strict=True))
BLANK = dict(zip(NEW, (1, -1, -1, 1), strict=True))


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def menu(arm):
    original = load(HERE.parent / "gate-books.json.gz")
    measured = load(HERE / "receipts.json.gz")
    assert len(measured) == 128
    homes = {}
    symbols = {}
    for m in range(16):
        choices = {}
        for gate in WIDE + NEW:
            key = f"{arm}/{m}/{gate}"
            r = (original if gate in WIDE else measured)[key]
            active = len(r["herald"]["sourcesAt4"]) == 3
            assert r["herald"]["sourcesAt4"] == [13] * (1 + int(active)) + [15]
            assert r["frame43"][1] - r["frame43"][0] == (
                526 if arm == "baseline" else 527
            ) - int(not active)
            assert r["earlyCatch"] + r["lateCatch"] == 12 and r["extraHeld"] == int(
                not active
            )
            if gate in NEW:
                # The earlier four-way gate includes both the admitted and deferred
                # continuation for each placement; only the finer decision is new.
                references = [
                    original[f"{arm}/{m}/{g}"] for g in (*WIDE, "eleven-other")
                ]
                reference = next(
                    x
                    for x in references
                    if len(x["herald"]["sourcesAt4"]) == len(r["herald"]["sourcesAt4"])
                )
                assert r.keys() == reference.keys()
                assert all(r[k] == reference[k] for k in r if k != "prefixClasses")
                prior = bytes.fromhex(r["priorAt2"])
                hears = sum(w & 7 >= 3 for w in prior)
                sel = hears == 11 and prior[4] & 7 in (4, 5)
                if sel:
                    assert (prior[1] & 7) in (2, 5)
                    kind = "receipt" if prior[1] & 7 >= 3 else "issue"
                    sel = gate == f"{kind}/{(prior[4] & 7) - 3}"
                assert active == sel
            choices[gate] = active
        (homes[m],) = (g for g, v in choices.items() if v)
        if homes[m] in NEW:
            symbols[m] = tuple(measured[f"{arm}/{m}/{homes[m]}"]["prefixClasses"])
    assert set(symbols) == {2, 3, 10, 11} and len(set(symbols.values())) == 1
    return homes


def vector(homes, weights):
    return [weights.get(homes[m], 0) for m in range(16)]


def marginals(delta):
    return [sum(delta[m] for m in range(16) if m & (1 << j)) for j in range(4)]


def slopes():
    results = {}
    joint = json.loads((HERE.parents[2] / "volume_variation/joint.json").read_text())
    for arm in ("baseline", "annulus"):
        homes = menu(arm)
        ref = vector(homes, BASE)
        p = [Q(v, 32) for v in ref]
        source = list(zip(joint[arm]["4"], joint[arm]["43"], strict=True))
        cells = PARENT["COMMON"](source)
        assert all(
            sum(p[m] for m in cell) == Q(len({source[m] for m in cell}), 8)
            for cell in cells
        )
        f = vector(homes, MATCH)
        assert f == [-1, -1, 2, 2, -1, -1, 0, 0, 1, 1, -2, -2, 1, 1, 0, 0]
        swap = {"twelve" if arm == "annulus" else "thirteen": 1, "eleven-first": -1}
        moves = {
            "compensated": MATCH,
            "null": BLANK,
            "sibling": {"issue/1": 1, "issue/2": -1},
            "equal_score": swap,
        }
        directions = {}
        for name, shift in moves.items():
            delta = vector(homes, shift)
            assert sum(shift.values()) == sum(delta) == 0
            for sign in (-1, 0, 1):
                sweeps = {g: 4 * n + sign * shift.get(g, 0) for g, n in BASE.items()}
                assert min(sweeps.values()) > 0 and sum(sweeps.values()) * 16 == 704
                accepted = vector(homes, sweeps)
                assert (
                    accepted
                    == [4 * n + sign * e for n, e in zip(ref, delta, strict=True)]
                    and sum(accepted) == 128
                )
                if name in ("compensated", "null"):
                    assert marginals(accepted) == marginals([4 * n for n in ref])
            # Coefficients of ln 2 and ln 3 per change of 1/(32 k) in
            # sweep amplitude. Integer vectors keep cohort arithmetic exact.
            ds = PARENT["entropy_derivative"](cells, p, delta)
            if name == "compensated":
                assert ds == ((0, -4) if arm == "baseline" else (4, -4))
                # Link to two independently measurable placement covariances.
                assert marginals(delta) == [0] * 4
                assert sum(delta[m] for m in range(16) if m & 10 == 10) == -4
                assert sum(delta[m] for m in range(16) if m & 6 == 6) == 0
            else:
                assert ds == (0, 0)
            directions[name] = {"weights": delta, "entropyLn2Ln3": list(map(int, ds))}
        # Keep the exposure of every original deposit location visible.
        results[arm] = {
            "directions": directions,
            "positivePlacementCounts": marginals([4 * n for n in ref]),
            "placementsPerGate": dict(Counter(homes.values())),
        }
    return results


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = slopes()
    encoded = json.dumps(result, indent=2, sort_keys=True) + "\n"
    target = HERE / "readings.json"
    if opt.record:
        target.write_text(encoded)
    assert target.read_text() == encoded
    print(
        "Two source entropy slopes and four matched donor marginals verified on both arms."
    )
