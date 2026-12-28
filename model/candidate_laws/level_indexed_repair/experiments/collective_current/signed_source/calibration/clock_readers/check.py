"""Which scalar functions of a terminal observer's own counters give opposite shifts?"""

import argparse
from dataclasses import dataclass
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PARTS = {
    "calibration": "28f61533c1af2005e77a16df885fbe35ce7e5695c3b239a0a85e2ae471a1b45a",
    "held-reference": "981af640d106f45ec9ee29f7b5b28f844834d8e6d174213ea4e8781439e4109f",
    "held-double": "b64109eb2e91a80b052791bd2039d1d5bf80b7199aab4c19f5721c63067177f2",
}


@dataclass(frozen=True)
class Counters:
    credit: int
    entry: int
    ordinal: int

    def since(self, other):
        return Counters(
            self.credit - other.credit,
            self.entry - other.entry,
            self.ordinal - other.ordinal,
        )


def decode(arm):
    opening, closing, tickets = {}, {}, {}
    for book in arm["collectors"]:
        home, side = book["site"], book["collectorSide"]
        assert home not in opening and side == 1
        credit, entry, ordinal = book["credit"], book["entry"], book["previousIssues"]
        opening[home] = Counters(credit, entry, ordinal)
        for word in bytes.fromhex(book["words"]):
            op = word & 7
            assert op in range(6)
            entry += 1
            credit += int(op >= 3)
            if op == side:
                ordinal += 1
                key = home, side, ordinal
                assert key not in tickets and word == 249
                tickets[key] = Counters(credit, entry, ordinal)
        closing[home] = Counters(credit, entry, ordinal)
    assert set(opening) == set(range(32, 38)) and len(tickets) == 3 + arm["dose"]
    return opening, closing, tickets


def read():
    exposures = {}
    plan = sha256((HERE.parent / "PLAN.md").read_bytes()).hexdigest()
    for part, checksum in PARTS.items():
        raw = (HERE.parent / (part + ".json.gz")).read_bytes()
        assert sha256(raw).hexdigest() == checksum
        data = json.loads(gzip.decompress(raw))
        assert data["planSHA256"] == plan and data["bases"] == {
            "L": [0, 0, 1],
            "R": [0, 1, 1],
        }
        for arm in data["arms"]:
            key = data["seed"], arm["background"], arm["donor"], arm["dose"]
            assert key not in exposures
            exposures[key] = decode(arm)
    assert len(exposures) == 308
    rows = {}
    for seed in (1901, 1879):
        for donor in range(38):
            row = {}
            for background in ("L", "R"):
                base = exposures[seed, background, None, 0]
                for dose, kind in ((1, "m"), (2, "p")):
                    larger = exposures[seed, background, donor, dose]
                    assert base[0] == larger[0] and base[2].keys() < larger[2].keys()
                    (key,) = larger[2].keys() - base[2].keys()
                    home = key[0]
                    stamp = larger[2][key]
                    row[kind + background] = {
                        "site": home,
                        "absolute": stamp,
                        "sinceOpening": stamp.since(larger[0][home]),
                        "sinceLowerClearance": stamp.since(base[1][home]),
                    }
                    base = larger
            rows[seed, donor] = row
    return rows


class RowSpace:
    """An exact row-echelon basis. A row reduces to zero iff already in its span."""

    def __init__(self):
        self.basis = {}

    def remainder(self, row):
        row = list(map(Fraction, row))
        for i, pivot in sorted(self.basis.items()):
            if row[i]:
                factor = row[i]
                row = [x - factor * y for x, y in zip(row, pivot)]
        return row

    def add(self, row):
        row = self.remainder(row)
        i = next((i for i, x in enumerate(row) if x), None)
        if i is not None:
            self.basis[i] = [x / row[i] for x in row]


def features(ticket, origin, fields, affine):
    home = ticket["site"]
    counters = ticket[origin]
    if affine:
        return {
            (home, "offset"): 1,
            **{(home, f): getattr(counters, f) for f in fields},
        }
    return {(home, *(getattr(counters, f) for f in fields)): 1}


def characterize(rows, origin, fields, affine=False, variable_gain=False):
    readings = {
        key: {k: features(t, origin, fields, affine) for k, t in row.items()}
        for key, row in rows.items()
    }
    columns = sorted({k for row in readings.values() for v in row.values() for k in v})
    equations = RowSpace()
    pairs = {}
    for key, f in readings.items():
        minus = [f["mR"].get(i, 0) - f["mL"].get(i, 0) for i in columns]
        plus = [f["pR"].get(i, 0) - f["pL"].get(i, 0) for i in columns]
        pairs[key] = minus, plus
        if not variable_gain:
            equations.add([m + p for m, p in zip(minus, plus)])
    if variable_gain:
        # Every admissible positive finite gain takes zero to zero both ways.
        while True:
            old_rank = len(equations.basis)
            for minus, plus in pairs.values():
                if not any(equations.remainder(minus)):
                    equations.add(plus)
                if not any(equations.remainder(plus)):
                    equations.add(minus)
            if old_rank == len(equations.basis):
                break
    image = RowSpace()
    allowed = []
    for key, (m, p) in pairs.items():
        remainder = equations.remainder(m)
        if any(remainder):
            allowed.append(list(key))
            image.add(remainder)
            if variable_gain and affine:
                assert not any(equations.remainder([2 * x + y for x, y in zip(m, p)]))
    return {
        "parameters": len(columns),
        "constraintRank": len(equations.basis),
        "responseDimension": len(image.basis),
        "possibleNonzero": allowed,
    }


def gate(ticket, home, accepted):
    return int(ticket["site"] == home and ticket["absolute"].credit in accepted)


def report():
    rows = read()
    all_fields = ("credit", "entry", "ordinal")
    forms = {
        "outlet": ("absolute", (), False),
        "outletOrdinal": ("absolute", ("ordinal",), False),
        "affineClockByOutlet": ("absolute", ("credit",), True),
        "affineAllByOutlet": ("absolute", all_fields, True),
        "clockLookup": ("absolute", ("credit",), False),
        "localLookup": ("absolute", all_fields, False),
        "openingLookup": ("sinceOpening", all_fields, False),
        "lowerClearanceLookup": ("sinceLowerClearance", all_fields, False),
    }
    tests = {name: characterize(rows, *spec) for name, spec in forms.items()}
    expected = [[1879, 34], [1879, 37]]
    for k in ("outlet", "outletOrdinal", "affineClockByOutlet", "affineAllByOutlet"):
        assert not tests[k]["possibleNonzero"]
    for k in ("clockLookup", "localLookup", "openingLookup"):
        assert (
            tests[k]["possibleNonzero"] == expected
            and tests[k]["responseDimension"] == 2
        )
    assert tests["lowerClearanceLookup"]["possibleNonzero"] == [[1879, 32], *expected]
    assert tests["lowerClearanceLookup"]["responseDimension"] == 3
    gains = {
        name: characterize(rows, *forms[name], variable_gain=True)
        for name in ("localLookup", "affineAllByOutlet")
    }
    assert all(r["possibleNonzero"] == expected for r in gains.values())
    named = {}
    for home, ticks, sign in [(34, (65, 67), 1), (37, (65, 66), -1)]:
        for key, row in rows.items():
            values = {k: gate(t, home, ticks) for k, t in row.items()}
            shifts = [values[k + "R"] - values[k + "L"] for k in ("m", "p")]
            affine = {}
            for k, t in row.items():
                s = t["absolute"]
                value = 2 * s.credit - s.entry + 3 if home == 34 else 67 - s.credit
                affine[k] = value if t["site"] == home else 0
            two_to_one = [affine[k + "R"] - affine[k + "L"] for k in ("m", "p")]
            if key == (1879, home):
                assert shifts == [sign, -sign]
                assert two_to_one == [-1, 2]
                named[str(home)] = {
                    "credits": ticks,
                    "shifts": shifts,
                    "twoToOneAffine": two_to_one,
                    "tickets": {
                        k: {"site": t["site"], **vars(t["absolute"])}
                        for k, t in row.items()
                    },
                }
            else:
                assert shifts == two_to_one == [0, 0]
    return {
        "exposures": 308,
        "donorComparisons": len(rows),
        "tests": tests,
        "zeroPropagationForPositiveGain": gains,
        "gates": named,
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Verification requires assertions")
    result = report()
    text = json.dumps(result, indent=2) + "\n"
    destination = HERE / "readings.json"
    if args.record:
        destination.write_text(text)
    assert destination.read_text() == text
    print("308 exposures, 76 paired shifts;", result["tests"]["localLookup"])
