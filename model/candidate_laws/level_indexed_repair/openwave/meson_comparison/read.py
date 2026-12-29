"""Read the three echo ratios from the same archived four-observer history."""

import argparse
from collections import Counter
from fractions import Fraction
import json
import lzma
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
TRAINS = (
    ROOT
    / "experiments/source_cone_geometry/pulse_diamond/area_test/volume_matching/paid_cut/echo_survey/triangle/single_reply/four_observers/trains"
)
sys.path.insert(0, str(TRAINS))
import read_trains  # noqa: E402


def recorded():
    data = json.loads(lzma.decompress((TRAINS / "trains.json.xz").read_bytes()))
    signals = read_trains.four.load(TRAINS.parent / "signals.json.gz")
    first = json.loads((TRAINS.parent / "records.json").read_text())
    source = read_trains.four.load(
        read_trains.four.CUT / "nested_sources/books-202-1501.json.gz"
    )
    out = []
    for placement in (10, 11):
        trials = read_trains.study(
            source, placement, data[f"1501/{placement}"], signals, first
        )
        out.append(trials["calls"])
    assert out[0] == out[1]
    assert sum(map(len, out[0].values())) == 188
    return out[0]


def collect(calls):
    counts = Counter()
    examples = {}
    by_tracks = {}
    for lab, parent in sorted(calls):
        daughters = sorted(set(read_trains.four.FOUR) - {lab, parent})
        earlier = calls[lab, parent]
        for index in range(1, len(earlier)):
            cut = earlier[index][-1][1]
            pairs = [[earlier[index - 1], earlier[index]]]
            pairs += [
                [r for r in calls[lab, d] if r[0][1] > cut][:2] for d in daughters
            ]
            if any(len(pair) < 2 for pair in pairs):
                continue
            dates = [
                [r[0][2] for r in pair] + [r[-1][2] for r in pair] for pair in pairs
            ]
            if any(b <= a or d <= c for a, b, c, d in dates):
                continue
            xp, x, y = [Fraction(d - c, b - a) for a, b, c, d in dates]
            bracket = min(x, y) < xp < max(x, y)
            sig = (x * y > xp**2) - (x * y < xp**2)
            counts[bracket, sig] += 1
            if bracket:
                # Squared inferred mass of the smaller-address post-cut peer
                # in units of the other, provided these are physical radar coasts.
                ratio = x * (xp - y) ** 2 / (y * (x - xp) ** 2)
                by_tracks.setdefault((lab, parent, *daughters), []).append(
                    (index, ratio)
                )
                examples.setdefault(
                    sig,
                    dict(
                        lab=lab,
                        parent=parent,
                        daughters=daughters,
                        index=index,
                        dates=dates,
                        ratios=list(map(str, (xp, x, y))),
                    ),
                )
    held = []
    for tracks, seq in sorted(by_tracks.items()):
        for later in seq[1:]:
            held.append((tracks, seq[0], later))
    close = sum(before[1] == after[1] for _, before, after in held)
    reversals = sum((before[1] - 1) * (after[1] - 1) < 0 for _, before, after in held)
    assert counts == {
        (False, -1): 61,
        (False, 1): 60,
        (False, 0): 4,
        (True, -1): 5,
        (True, 1): 17,
    }
    assert (len(held), close, reversals) == (11, 1, 5)
    return dict(
        placements=[10, 11],
        callsPerPlacement=188,
        eligible=sum(counts.values()),
        bracketed=counts[True, 1] + counts[True, -1],
        degenerateEqual=counts[False, 0],
        held=len(held),
        matched=close,
        reversedMassOrdering=reversals,
        examples=[
            dict(
                lab=track[0],
                parent=track[1],
                daughters=track[2:],
                first=[first[0] + 1, str(first[1])],
                later=[next_[0] + 1, str(next_[1])],
            )
            for track, first, next_ in held
        ],
        clocks=[examples[1], examples[-1]],
    )


def physical_controls():
    # Exact synthetic tracks, separate from all native clock readings.
    # A,B are the two product Doppler factors; the parent factor is one.
    for A, B, ratio in (
        (Fraction(2), Fraction(1, 2), 1),
        (Fraction(3, 2), Fraction(1, 2), Fraction(9, 5)),
    ):
        m, s = ratio, Fraction(1)
        M = m * A + s * B
        assert M == m / A + s / B
        for scale in (Fraction(1, 3), Fraction(1), Fraction(5)):
            a, b, p = A * scale, B * scale, scale
            x, y, z = a * a, b * b, p * p
            observed = x * (z - y) ** 2 / (y * (x - z) ** 2)
            assert observed == m * m
            assert (x * y == z * z) == (m == s)
            assert M * p == m * a + s * b and M / p == m / a + s / b
            unknown = Fraction(2, 7)
            assert (M + unknown) * p - m * a - s * b == unknown * p
            assert (M + unknown) / p - m / a - s / b == unknown / p


def budget_controls():
    """Exact model-independent examples in a declared mass unit, not native energies."""
    one = Fraction(1)
    A, B = Fraction(2), Fraction(1, 2)
    floor_plus = A + B
    floor_minus = one / A + one / B
    assert floor_plus == floor_minus == Fraction(5, 2)

    def split(excess1, excess2, unseen_plus, unseen_minus):
        actual_plus = (one + excess1) * A + (one + excess2) * B + unseen_plus
        actual_minus = (one + excess1) / A + (one + excess2) / B + unseen_minus
        u, v = actual_plus - floor_plus, actual_minus - floor_minus
        caps = min(u / A, A * v), min(u / B, B * v)
        assert excess1 <= caps[0] and excess2 <= caps[1]
        assert unseen_plus + unseen_minus <= u + v
        return u, v, caps

    assert split(0, 0, 0, 0) == (0, 0, (0, 0))
    # Turning off the plus-budget check alone cannot distinguish a backwards
    # photon with (E+p,E-p)=(0,1) from an empty final-state inventory.
    u, v, caps = split(0, 0, 0, 1)
    assert u == 0 and v == 1 and caps == (0, 0)
    assert split(Fraction(1, 50), Fraction(1, 100), Fraction(1, 200), Fraction(7, 100))[
        :2
    ] == (Fraction(1, 20), Fraction(1, 10))
    alo, ahi = Fraction(199, 100), Fraction(201, 100)
    blo, bhi = Fraction(49, 100), Fraction(51, 100)
    # Produce conservative bounds from separately specified input intervals.
    in_plus_hi = Fraction(253, 100)
    in_minus_hi = Fraction(1, 10) + one / ahi + one / bhi
    assert floor_plus <= in_plus_hi and floor_minus <= in_minus_hi
    uhi = in_plus_hi - alo - blo
    vhi = in_minus_hi - one / ahi - one / bhi
    bounds = [min(uhi / lo, hi * vhi) for lo, hi in ((alo, ahi), (blo, bhi))]
    gap = Fraction(1, 16)
    assert bounds == [Fraction(5, 199), Fraction(51, 1000)] and max(bounds) < gap
    assert (uhi + vhi) / 2 == Fraction(3, 40)
    return dict(
        zero=["0", "0"],
        oneSided=[str(u), str(v)],
        intervalCaps=list(map(str, bounds)),
        nextMassGap=str(gap),
        missingEnergyUpper=str((uhi + vhi) / 2),
    )


def replay(result):
    def values(items):
        return [dict(label=k, value=str(v)) for k, v in items]

    first = result["examples"][0]
    return dict(
        id="meson-echoes",
        rows=["OW-18"],
        title="Can three echo ratios identify two decay products?",
        preparation="On two bounded Level 202 runs, each of four named callers exchanges labelled replies with three ordinary answering stations. Choose two consecutive calls before a cut and the earliest two complete calls to each other peer after it.",
        scope="The native test compares real ordered replies. A two-body interpretation requires coasting physical tracks, common longitudinal radar calibration and a closed vertex. Pion, kaon and hyperon identification remain open.",
        frames=[
            dict(
                label="Identify the three echo pairs on one clock",
                substrate="Rotate each of three answering peers through the earlier role. Use exactly the first two complete later calls to each remaining peer on the same native history.",
                observer="The caller dates its own issues and matched returns. In the worked example 312 hears first from 444 and later tests 564 and 724.",
                clock="For each peer, divide the credit gap between the two replies by the gap between their issues.",
                reading="Most panels already fail the requirement that the two proposed post-cut coasts bracket the earlier coast.",
                values=values(
                    [
                        (
                            "Complete exchanges per placement",
                            result["callsPerPlacement"],
                        ),
                        ("Eligible clock panels", result["eligible"]),
                        ("Strictly bracketed", result["bracketed"]),
                    ]
                ),
            ),
            dict(
                label="Hold out the next pair of readings",
                substrate="Within each ordered trio of peer addresses, freeze the value inferred on the first bracketed panel. Check the later panels for the same roles.",
                observer="At 312 the earlier peer is 444; the two later peers are 564 and 724 in both comparisons.",
                clock="Use the same caller-credit scale for the six intervals in each comparison.",
                reading="The two-body reading does not transfer to these answering stations. Across five held panels it even reverses which later track would be heavier.",
                values=values(
                    [
                        ("First inferred squared ratio at 312", first["first"][1]),
                        ("Later inferred squared ratio", first["later"][1]),
                        (
                            "Exact held agreements",
                            f"{result['matched']} / {result['held']}",
                        ),
                        ("Held mass-order reversals", result["reversedMassOrdering"]),
                    ]
                ),
            ),
            dict(
                label="Measure both remaining energy budgets",
                substrate="Exact kinematic control in declared mass units. Measure the incoming energy and longitudinal momentum independently, and subtract only the two tagged lower masses.",
                observer="Ada measures the parent; Bea measures the two tracks. These illustrative budgets are not native energies on 312.",
                clock="Associate each track measurement to the same vertex. Correct the Doppler readings on the same affine clock calibration.",
                reading="Zero in both budgets excludes a positive-energy remainder. Zero only in the first permits an unseen backward photon. With finite errors a separate gap test can still identify both lowest masses.",
                values=values(
                    [
                        (
                            "Budgets permitting a backward photon",
                            ", ".join(result["budgetControl"]["oneSided"]),
                        ),
                        (
                            "Two upper limits on excess mass",
                            ", ".join(result["budgetControl"]["intervalCaps"]),
                        ),
                        (
                            "Independently supplied next-mass gap",
                            result["budgetControl"]["nextMassGap"],
                        ),
                        (
                            "Maximum remaining energy in the interval example",
                            result["budgetControl"]["missingEnergyUpper"],
                        ),
                    ]
                ),
            ),
            dict(
                label="Match the parent and both arrivals",
                substrate="On a separate emitter experiment, enroll each release once. Read the emitter’s prior sign, its actual payees, and the work each terminal can spend.",
                observer="Two cohorts each have eight releases where the earlier sign and both receiver identities agree. Pairing source tags from one cohort with receiver tags from the other gives zero matching releases.",
                clock="Use the earlier sign assay and the later paired debit and credit on the same source release. Terminal work is checked on copies after release.",
                reading="Counting two receivers alone also accepts three-payee releases. The physical meson comparison requires a positive event surplus for each channel after accidental matches, extra products and species ambiguities are bounded.",
                values=values(
                    [
                        ("Source windows", result["vertexSource"]["windows"]),
                        ("Two-payee releases", result["vertexSource"]["twoPayees"]),
                        ("Three-payee controls", result["vertexSource"]["threePayees"]),
                    ]
                ),
            ),
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Enable assertions.")
    record = parser.parse_args().record
    physical_controls()
    data = collect(recorded())
    data["budgetControl"] = budget_controls()
    windows, pairs, triples = runpy.run_path(str(HERE / "vertex_tags.py"))["check"]()
    data["vertexSource"] = dict(windows=windows, twoPayees=pairs, threePayees=triples)
    for dest, value in (("readings.json", data), ("replay.json", replay(data))):
        payload = json.dumps(value, indent=2) + "\n"
        path = HERE / dest
        if record:
            path.write_text(payload)
        assert path.read_text() == payload
    print(
        "Two placements, 147 eligible clock panels and 11 held comparisons independently checked."
    )
