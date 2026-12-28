"""Check the finite one-channel bound and the witnesses for each neutral preparation."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
single = runpy.run_path(str(BASE / "check.py"))
stock = runpy.run_path(str(BASE / "range_reading/fixed_probe/read.py"))
payment = stock["payment"]


def one_channel():
    matrices = single["checked"]()["localPriceMatrices"]
    for index, W in enumerate(matrices):
        # The two differences against the zero-sign row and column remove all offsets.
        differences = [
            [W[i][j] - W[i][2] - W[2][j] + W[2][2] for j in (0, 1)] for i in (0, 1)
        ]
        assert (
            differences[0][0] * differences[1][1]
            - differences[1][0] * differences[0][1]
            == (3, -3)[index]
        )
        # Sharp upper bound. Absorb the one-sided terms from the centred even response.
        q = (1, -1, 0)
        even = (1, 1, -2)
        fit = [
            [
                F(1, 3)
                + (-1) ** index * F(q[i] * q[j], 2)
                - F(even[i] + even[j], 12)
                - F(1, 24)
                for j in range(3)
            ]
            for i in range(3)
        ]
        assert {
            abs(actual - predicted)
            for row, model in zip(W, fit)
            for actual, predicted in zip(row, model)
        } == {F(3, 8)}
        # With scalar probe strengths, the middle is a convex combination of the
        # extremes. The observed middle-minus-interpolation ranges over three rows:
        # {1, -t, -(1-t)}. The minimal range is attained at t=1/2.
        assert sorted(sum(W, [])) == [0] * 6 + [1] * 3
        assert all(sum(row) == 1 for row in W) and all(sum(col) == 1 for col in zip(*W))
    return matrices


def read():
    with gzip.open(BASE / "books.json.gz") as src:
        reference = json.load(src)
    guides = json.loads((BASE / "guides.json").read_bytes())
    with gzip.open(HERE / "books.json.gz") as src:
        data = json.load(src)
    panels = {(s["guide"], s["priority"]): s for s in reference["panels"]}
    enrolled = set()
    p, m, z = reference["sources"]
    det, park = reference["detector"], data["park"]
    assert len(data["panels"]) == len(panels) == 4
    for panel in data["panels"]:
        key = panel["guide"], panel["priority"]
        roster = panels[key]["roster"]
        guide = guides[key[0]]
        turns = {u: roster[str(u)][0] for u in (p, m, z, det)}
        q, offsets = single["meter"](
            roster, reference["support"], reference["reporters"]
        )
        assert [single["signed"](q.get(v, 0)) for v in (p, m, z, park, det)] == [
            1,
            -1,
            0,
            0,
            0,
        ]
        assert [single["signed"](q.get(path[0], 0)) for path in guide] == [1, -1, 0]

        def inventory(archive):
            return stock["value"](stock["assay"](archive, roster, q, offsets), q)

        opening = inventory(panel["bare"])
        programs = {"A": [p, m, park], "B": [z, z, det]}
        for name in ("A", "B", "AB", "BA"):
            case = panel["cases"][name]
            assert case["funding"] == [u for letter in name for u in programs[letter]]
            source_issues = [u for letter in name for u in programs[letter][:2]]
            count = Counter()
            baseline_deposits = case["funding"].count(det)
            for u, entry in zip(source_issues, case["source"], strict=True):
                dest = payment(entry, roster, u)
                assert dest == turns[u][(turns[u].index(det) + count[u]) % 3]
                count[u] += 1
                baseline_deposits += int(dest == det)
            assert baseline_deposits == 2 * len(name)
            assert single["signed"](inventory(case["inventory"]) - opening) == 0
            signals = {}
            for probe, arm in case["branches"].items():
                label = (*key, name, probe)
                assert label not in enrolled
                enrolled.add(label)
                path = [] if probe in ("blank", "direct") else guide[int(probe)]
                outputs = [
                    payment(entry, roster, u)
                    for u, entry in zip(path, arm["steps"], strict=True)
                ]
                if path:
                    branch = path[-1]
                    assert outputs[:-1] == path[1:]
                    expected = turns[branch][
                        (turns[branch].index(det) + count[branch]) % 3
                    ]
                    assert outputs[-1] == expected
                science_deposit = int(outputs[-1:] == [det] or probe == "direct")
                work = [payment(entry, roster, det) for entry in arm["work"]]
                n = len(work) - 1
                assert work[-1] is None and work[:-1] == [
                    turns[det][i % 3] for i in range(n)
                ]
                assert n == baseline_deposits - 1 + science_deposit
                signals[probe] = n
            gain = tuple(signals[str(i)] - signals["blank"] for i in range(3))
            prediction = {
                "A": (0, 0, 1),
                "B": (1, 1, 0),
                "AB": (0, 0, 0),
                "BA": (0, 0, 0),
            }
            assert (
                gain == prediction[name] and signals["direct"] - signals["blank"] == 1
            )
    assert len(enrolled) == 80


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    one_channel()
    read()
    print("Both nine-price determinants have magnitude 3. Sharp scalar-fit error: 3/8.")
    print("80 probe, direct and blank comparisons verified with neutral inventories.")
