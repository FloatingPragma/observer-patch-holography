"""Infer guide momentum ratios and check a held exposure from local records."""

from collections import Counter
from fractions import Fraction as F
import gzip
import json
from math import gcd, isqrt, lcm
from pathlib import Path

HERE = Path(__file__).resolve().parent
ATLAS = HERE / "chart.json"


def chart():
    data = json.loads(ATLAS.read_bytes())
    positions = {int(k): list(map(F, v[:3])) for k, v in data["weights"].items()}
    gram = [
        list(map(F, row.split(",")))
        for row in data["terminalGram"]
        .removeprefix("Matrix([[")
        .removesuffix("]])")
        .split("], [")
    ]
    return positions, gram


def inner(a, b, gram):
    return sum(x * y * gram[i][j] for i, x in enumerate(a) for j, y in enumerate(b))


def sqrt_enclosure(value):
    # Outward bounds in units of one millionth.
    assert value >= 0
    lo = isqrt((value.numerator * 10**12) // value.denominator)
    return [lo, lo + int(lo**2 * value.denominator != value.numerator * 10**12)]


def cross(a, b):
    return [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]


def balance_ray(chords):
    if any(not any(d) for d in chords):
        return None, "coincident coordinate"
    rows = list(zip(*chords))
    for i, j in ((0, 1), (0, 2), (1, 2)):
        ray = cross(rows[i], rows[j])
        if not any(ray):
            continue
        if any(sum(x * y for x, y in zip(r, ray)) for r in rows):
            return None, "rank three"
        if all(x < 0 for x in ray):
            ray = [-x for x in ray]
        if not all(x > 0 for x in ray):
            return None, "rank two without positive balance"
        scale = lcm(*(x.denominator for x in ray))
        integers = [int(x * scale) for x in ray]
        divisor = gcd(*integers)
        return [x // divisor for x in integers], "unique positive balance"
    return None, "collinear"


def gate_counts(run, gate, peers, incoming):
    word = bytes.fromhex(run["words"][gate])
    count = Counter(x % 8 for x in word)
    return [[count[side], count[3 + incoming.index(v)]] for side, v in enumerate(peers)]


def analyze(data):
    x, g = chart()
    cases = data["runs"]
    admissions = Counter()
    failures = Counter()
    gates = []
    for u, peers in enumerate(data["near"]):
        if data["sink"] in peers:
            continue
        intake = data["intake"][u]
        chords = [[b - a for a, b in zip(x[u], x[v])] for v in peers]
        ray, kind = balance_ray(chords)
        admissions[kind] += 1
        scan = gate_counts(cases["boundary"], u, peers, intake)
        reverse = gate_counts(cases["reversed"], u, peers, intake)
        assert scan == reverse == [[1, 1]] * 3
        if ray is None:
            gates.append(dict(gate=u, peers=peers, classification=kind))
            continue
        lengths = [inner(d, d, g) for d in chords]
        ratios = [
            F(k * k, ray[0] ** 2) * length / lengths[0]
            for k, length in zip(ray, lengths)
        ]
        held = {}
        for key in ("source0", "source1"):
            pairs = gate_counts(cases[key], u, peers, intake)
            v = [
                sum(k * (c + d) * leg[i] for leg, k, (c, d) in zip(chords, ray, pairs))
                for i in range(3)
            ]
            square = inner(v, v, g) / (ray[0] ** 2 * lengths[0])
            failures[key] += bool(square)
            held[key] = dict(
                issuesAndReceipts=pairs,
                requiredRecoilSquared=str(square),
                requiredRecoilMicrounits=sqrt_enclosure(square),
                receiptClock=[
                    data["coldCredits"][u],
                    data["coldCredits"][u] + sum(c for _, c in pairs),
                ],
            )
        gates.append(
            dict(
                gate=u,
                peers=peers,
                classification=kind,
                weightRay=ray,
                momentumRatioSquared=list(map(str, ratios)),
                momentumRatiosMicrounits=[sqrt_enclosure(q) for q in ratios],
                commonMagnitudeCompatible=len(set(ratios)) == 1,
                held=held,
            )
        )
    worked = next(
        s["gate"]
        for s in gates
        if s["gate"] not in (0, 1)
        and "held" in s
        and s["held"]["source0"]["requiredRecoilSquared"] != "0"
    )
    return dict(
        admissions=dict(admissions),
        failedHeldClosedRecoil=dict(failures),
        gates=gates,
        worked=worked,
    )


def probe_path(data, run, gate):
    pos = [0] * len(data["near"])
    words = [bytes.fromhex(w) for w in run["words"]]
    path = []
    u = gate
    while u != data["sink"]:
        op = words[u][pos[u]]
        pos[u] += 1
        assert op % 8 < 3
        v = data["near"][u][op % 8]
        path.append([u, v])
        if v != data["sink"]:
            received = words[v][pos[v]]
            pos[v] += 1
            assert (
                data["intake"][v][received % 8 - 3] == u
                and received % 8 >= 3
                and received // 8 == op // 8
            )
        u = v
    assert pos == list(map(len, words))
    return path


def audit_flights(data, run, grants):
    initial = [0] * len(data["near"])
    words = [bytes.fromhex(w) for w in run["words"]]
    lengths = []
    for source, end in zip(grants, run["cuts"], strict=True):
        single = {
            "words": [w[i:j].hex() for w, i, j in zip(words, initial, end, strict=True)]
        }
        lengths.append(len(probe_path(data, single, source)))
        initial = end
    assert initial == list(map(len, words))
    return lengths


def read(data):
    for label, run in data["runs"].items():
        audit_flights(data, run, data["grants"][label])
    report = analyze(data)
    gate = report["worked"]
    control = data["probes"]
    paths = {k: probe_path(data, r, gate) for k, r in control.items()}
    reference = paths["blank"]
    assert all(paths[key] == reference for key in data["runs"])
    changed = [name for name in paths if name.startswith("one-")]
    report["independentProbe"] = dict(
        release=gate,
        length=len(reference),
        firstPayee=reference[0][1],
        changedPath=sum(paths[k] != reference for k in changed),
        changedFirstPayee=sum(paths[k][0] != reference[0] for k in changed),
        changedReaderMetadata={
            k: control[k]["readerMarks"] != control["blank"]["readerMarks"]
            for k in data["runs"]
        },
        positiveExamples=[
            dict(
                earlierSource=int(k[4:]),
                firstPayee=paths[k][0][1],
                length=len(paths[k]),
            )
            for k in changed
            if paths[k][0] != reference[0]
        ][:2],
    )
    return report


if __name__ == "__main__":
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    result = read(data)
    assert result == json.loads((HERE / "results.json").read_bytes())
    print(
        result["admissions"],
        result["failedHeldClosedRecoil"],
        result["independentProbe"],
    )
