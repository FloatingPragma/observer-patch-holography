"""Move the catalogue lower with a compact stationary electric change."""

import argparse
import cmath
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from ......row_26.catalogue_source.transfer.support.static import read as cut
from . import locations

OUT = Path(__file__).with_name("readings.json")
rings = cut.leak.halo.r
Q = cut.source.Q
POTENTIAL = {664: 1, 666: -1, 689: -1, 690: -1, 691: -2}
MOVES = [
    (645, 690),
    (664, 688),
    (664, 667),
    (666, 667),
    (664, 667),
    (664, 688),
    (689, 691),
    (689, 700),
    (689, 691),
    (688, 691),
    (664, 688),
    (664, 996),
    (690, 691),
    (645, 690),
    (688, 691),
    (664, 688),
]


def acquire(collider, owners):
    get = rings.native(rings.ARCHIVE, collider.resolve() / "docs/LSS")
    todo = [rings.A]
    rows = {}
    while todo:
        i = todo.pop()
        key, peers, _, _, row, field = get(i)
        k = key - rings.BASE
        if k in rows or k not in owners:
            continue
        if k == 664:
            assert get(peers[row[3]])[0] - rings.BASE == 688
            assert row[:3] == (2, 1, 2) and field[6] == -3 and not field[row[3]]
        rows[k] = [k, i, row[1], field[6]]
        todo.extend(peers)
    return [rows[k] for k in owners]


def sharp(rows):
    result = {}
    for k, _, load, q in rows:
        # The colour code within a +1 stock is not resolved by this read.
        label = {0: 0, 2: 6}.get(load, {-3: 5, 0: 4, 1: 1}[q])
        assert Q[label] == q
        result[k] = label
    return result


def stroke(stocks, links, program):
    return cut.source.stroke(stocks, links, tuple(links.index(e) for e in program))


def prepare(stocks, links, left, right):
    # Always end with upper singles at both 645 and 700. Optionally
    # put a colour into one or both of the fixed potential wells first.
    program = [(645, 690)] * left + [(689, 700)] * right + [(645, 653), (694, 700)]
    _, ready, _ = stroke(stocks, links, program)
    assert ready[645] == ready[700] == 4
    assert ready[690] == left and ready[689] == right
    return ready, list(map(list, program))


def verify(geometry, stocks):
    links, owners, d, faces, stars = geometry
    assert POTENTIAL.keys() <= stars
    p = sp.Matrix([POTENTIAL.get(i, 0) for i in owners])
    jump, after, tags = stroke(stocks, links, MOVES)
    assert all({s[a], s[b]} != {0, 6} for s in (stocks, after) for a, b in links)
    assert stocks[664] == after[691] == 5 and tags[691] == 664
    assert after[664] == 4 and after[999] == stocks[999] == 5
    assert all(
        tags[i] == i for i in owners if i not in (645, 664, 666, 688, 691, 700, 996)
    )
    back, restored, rev = stroke(after, links, MOVES[::-1])
    assert (
        restored == stocks and back == -jump and all(tags[rev[i]] == i for i in owners)
    )
    before = sp.Matrix([Q[stocks[i]] for i in owners])
    delta = sp.Matrix([Q[after[i]] for i in owners]) - before
    assert jump == d.T * p and d * jump == delta
    assert jump.dot(jump) == 12 and not any(faces.T * jump)
    cross = p.dot(before)
    work = (jump.dot(jump) + 2 * cross) / 36
    return dict(
        writes=[[a, b, int(v)] for (a, b), v in zip(links, jump, strict=True) if v],
        changes=[
            [i, Q[stocks[i]], Q[after[i]]]
            for i in owners
            if Q[stocks[i]] != Q[after[i]]
        ],
        pairing=int(cross),
        work=str(work),
        relative_phase_per_wait=str(-work / 3),
    )


def compare(tests):
    # Additional coherent control. On matched copies interfere the complete
    # programme before n waits with the same programme after those waits.
    prices = [sp.Rational(t["work"]) for t in tests.values()]
    assert prices[3] == prices[1] + prices[2] - prices[0]

    def xy(z):
        return [round((1 + v) / 2, 12) for v in (z.real, z.imag)]

    result = {}
    for n in (0, 1, 27):
        z = [cmath.exp(-1j * n * float(w) / 3) for w in prices]
        forecast = z[1] * z[2] / z[0]
        assert abs(z[3] - forecast) < 1e-12
        result[str(n)] = dict(
            pairs=list(map(xy, z)), predict_11=xy(forecast), marked=xy(0j)
        )
    return result


def first(geometry, stocks, ready):
    links, _, _, faces, _ = geometry
    areas = sp.diag(
        *[
            len(group)
            for path in (cut.leak.halo.PARENT, cut.leak.halo.HALO)
            for group in json.loads(path.read_bytes())["faces"]
        ]
    )
    slot = links.index((664, 688))

    def advance(e):
        return e - faces * areas.inv() * faces.T * e / 9

    raw, raw_out, _ = stroke(stocks, links, MOVES)
    a, midway, _ = stroke(ready, links, MOVES[:2])
    b, returned, _ = stroke(midway, links, MOVES[2:])
    total, end, _ = stroke(ready, links, MOVES)
    assert raw_out[691] == end[691] == 5 and end == returned
    assert advance(total) == total and total == a + b
    assert raw != advance(raw) and advance(a) + b != total
    return dict(
        unprepared=list(map(str, [raw[slot], advance(raw)[slot]])),
        one_wait_after=str(advance(total)[slot]),
        one_wait_inside=str((advance(a) + b)[slot]),
    )


def run(collider=None, full=False):
    geometry = cut.chart(collider)
    links, owners, d, _, stars = geometry
    stored = json.loads(OUT.read_bytes()) if OUT.exists() else {}
    rows = acquire(collider, owners) if collider else stored["owners"]
    assert [r[0] for r in rows] == owners
    stocks = sharp(rows)
    ready, _ = prepare(stocks, links, 0, 0)
    tests = {}
    for left, right in [(0, 0), (1, 0), (0, 1), (1, 1)]:
        start, program = prepare(stocks, links, left, right)
        trial = verify(geometry, start)
        if tests:
            for key in ("changes", "writes"):
                assert trial.pop(key) == tests["00"][key]
        tests[str(left) + str(right)] = dict(stage=program, **trial)
    if full:
        h = locations.signatures(owners, d, stars)
        choices = {
            name: locations.classify(owners, {i: Q[x] for i, x in s.items()}, h)
            for name, s in [("as_found", stocks), ("prepared", ready)]
        }
    else:
        choices = stored["destinations"]
    assert choices["as_found"]["retained"] == []
    assert choices["prepared"]["retained"] == [[691, [666, 691, 996], [645, 688, 700]]]
    return dict(
        release=rings.RELEASE,
        run=rings.RUN,
        manifest_sha256=rings.MANIFEST,
        index_sha256=rings.INDEX,
        blocks=[1485, 1486],
        prefix=rings.BASE,
        footprint=79044661257994,
        chart_sha256=[
            sha256(f.read_bytes()).hexdigest()
            for f in (cut.leak.halo.PARENT, cut.leak.halo.HALO)
        ],
        moves=list(map(list, MOVES)),
        tests=tests,
        coherent_control=compare(tests),
        at_664_toward_688=first(geometry, stocks, ready),
        destinations=choices,
        owners=rows,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--collider", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        raise SystemExit("Use Python assertions")
    result = run(args.collider, full=True)
    if args.write:
        assert args.collider
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(OUT.read_bytes())
    print("Verified both stationary placement filters and four transfer prices.")
