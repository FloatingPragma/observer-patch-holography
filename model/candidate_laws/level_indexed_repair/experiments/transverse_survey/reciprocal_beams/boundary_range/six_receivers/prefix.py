"""Compare the enrolled short-exposure triangle on the original sixteen source placements."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_modes import (  # noqa: E402
    AMP,
    CUT,
    GATES,
    RING,
    after_source,
    book,
    diff,
    dot,
    dsq,
    incidence,
    load,
    mul,
    response_modes,
)  # noqa: E402

# These rational directions span the two equally persistent contrasts. Their
# independent rescalings cancel in the ratio of any two triangle areas.
C = (2, 1, -1, -2, -1, 1)
S = (0, 1, 1, 0, -1, -1)


def exits(sites, raw, caller):
    rows, _, _, sent, hits, _, _ = incidence(sites, book(raw))
    tickets = sorted(
        t for t, i in hits.items() if t[0] == caller and rows[i][0] in RING
    )
    landings = []
    for ticket in tickets:
        while True:
            i = hits[ticket]
            h = rows[i][0]
            if h not in RING:
                landings.append(h)
                break
            nxt = rows[i + 1]
            assert nxt[0] == h and nxt[1] == rows[i][1] + 1 and nxt[3] < 3
            ticket = nxt[4]
    assert len(landings) == 40
    return landings


def det_area(a, b, c):
    u = diff(b, a)
    v = diff(c, a)
    return abs(u[0] * v[1] - u[1] * v[0])


def window(p, proj, reference):
    x = mul(p, proj)
    coords = [[dot(row, C), dot(row, S)] for row in x]
    gate = [C[3], S[3]]
    far = det_area(coords[0], coords[4], gate)
    near = det_area(coords[0], coords[1], coords[5])
    harmonic = all(
        3 * x[i][k] == x[i - 1][k] + x[(i + 1) % 6][k] + proj[i][k]
        for i in range(6)
        for k in range(6)
    )
    gap = sum(dsq(x[i], proj[i]) - dsq(x[i], x[i - 1]) for i in range(6))
    if harmonic and gap == 0:
        assert far == 3 * near
    return far / reference, near / reference, int(harmonic), int(gap == 0)


def check():
    raw = load(HERE / "books.json.gz")
    trained = json.loads((HERE / "readings.json").read_text())["counts"]
    p = [[Q(n, 40) for n in row] for row in trained]
    proj = response_modes(p)[Q(1, 2)]
    assert all(
        dot(row, C) == C[i] and dot(row, S) == S[i] for i, row in enumerate(proj)
    )
    reference = window(p, proj, Q(1))[0]
    result = {}
    for seed in (1501, 1502):
        prefix = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        cold = {int(k): v for k, v in prefix["sites"].items()}
        funding_signs = []
        tables = {n: [] for n in (8, 20, 40)}
        for m in range(16):
            sites = after_source(
                cold, book(prefix["modes"]["location"]["runs"][str(m)]["words"])
            )
            bits = [sites[h]["debit"] - sites[h]["credit"] - 3 for h in (0, 2, 4, 6)]
            assert all(v in (0, 1) for v in bits)
            funding_signs.append((-1) ** sum(bits))
            ordered = [exits(sites, raw[f"{seed}/{m}"][f"gate/{g}"], g) for g in GATES]
            for n, values in tables.items():
                mat = [[Q(seq[:n].count(h), n) for h in GATES] for seq in ordered]
                values.append(window(mat, proj, reference))
        result[seed] = {}
        for n, values in tables.items():
            far, near, harmonic, balanced = zip(*values, strict=True)
            d_far = dot(far, funding_signs) / 16
            d_near = dot(near, funding_signs) / 16
            result[seed][n] = dict(
                farAreas=list(map(str, far)),
                nearAreas=list(map(str, near)),
                farSlope=str(d_far),
                nearSlope=str(d_near),
                trueHarmonic=sum(harmonic),
                balancedLengths=sum(balanced),
            )
            if n == 40:
                assert (
                    set(far) == {1}
                    and set(near) == {Q(1, 3)}
                    and all(harmonic)
                    and all(balanced)
                )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "prefix.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Three enrolled exposure lengths and two triangle areas verified from individual bilateral flights."
    )
