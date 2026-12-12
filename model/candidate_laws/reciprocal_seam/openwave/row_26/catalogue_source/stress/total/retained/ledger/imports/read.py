"""Measure both sides of a neutral exchange through the unique exit."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from struct import Struct

from .. import read as ledger

HERE = Path(__file__).resolve().parent
r = ledger.r
B = (1592, 1544)
EXTRA = [275722, 1360241598, [275710, 275723, 275717], [2, 1, 0], [0, 3, 0], 5]
STAGE = [(1572, 1240)]
VIA = [1246, 1241, 1574, 1575, 1572, 1592]
PATH = list(zip(VIA, VIA[1:]))
STROKES = (
    STAGE
    + [B, (1592, 1595)]
    + PATH
    + PATH[-2::-1]
    + [(1593, 1546), (1546, 1547), B]
    + STAGE
)
VACANT = {1234, 1246, 1544, 1593}


def graph(full):
    price = r.price
    rows = json.loads((price.HERE / "sample.json").read_bytes())[1] + [EXTRA]
    if full:
        values = []
        for name in price.FILES:
            fmt = Struct(price.stock.FORMATS[name])
            with (price.send.m.ARCHIVE / price.send.m.RUN / "material" / name).open(
                "rb"
            ) as f:
                f.seek(fmt.size * EXTRA[0])
                values.append(fmt.unpack(f.read(fmt.size)))
        a, b, c, d = values
        assert [
            EXTRA[0],
            a[0],
            list(b),
            list(c),
            [t >> 4 for t in d[4:7]],
            d[7],
        ] == EXTRA
    refs = {i: row for i, *row in rows}
    moved = set(sum((list(z) for z in STROKES), []))
    links = set()
    for i, (x, peers, back, masks, enrolled) in refs.items():
        if x - r.BASE not in moved:
            continue
        for j, (y, rev, state) in enumerate(zip(peers, back, masks, strict=True)):
            if state == 3:
                continue
            a, b, c, d, e = refs[y]
            assert (
                enrolled >> j & 1
                and e >> rev & 1
                and (b[rev], c[rev], d[rev]) == (i, j, state)
            )
            links.add(tuple(sorted((x - r.BASE, a - r.BASE))))
    assert all(tuple(sorted(z)) in links for z in STROKES)
    return sorted(links)


def energy(a, b):
    return Q(8 * (r.LOAD[a] - r.LOAD[b]) ** 2) + Q(a != b, 2)


def replay(links, inside, cols, reverse=False, control=False, service=None):
    colours = {i - r.BASE for i in cols}
    assert not colours & VACANT
    stock = {
        k: 1
        if k in colours
        else 0
        if k in VACANT or k == 1575
        else 6
        if k == 1572
        else 4
        for e in links
        for k in e
    }
    if reverse:
        stock.update({1246: 4, 1595: 0, 1547: 0, 1593: 4})
    if control:
        stock[1593] = 4
    if service is not None:
        stock[1572], stock[1575] = service.left, service.right
    start = stock.copy()

    def region(e):
        return 0 if set(e) <= inside else 1 if not set(e) & inside else 2

    assert [e for e in links if region(e) == 2] == [B[::-1]]

    def meters():
        return [
            sum(energy(stock[a], stock[b]) for a, b in links if region((a, b)) == i)
            for i in range(3)
        ]

    ids, lo, _, _ = r.price.chart(
        json.loads((r.price.HERE / "sample.json").read_bytes())[1], 5
    )
    volt = lo * r.Matrix([int(i in cols) - 3 * int(i == r.A) for i in ids])
    u = {k - r.BASE: Q(v) for k, v in zip(ids, volt, strict=True)}
    flux = Counter()
    if service is not None:
        flux[1572, 1575] = service.flux
        flux[1575, 1572] = -service.flux
    initial = flux.copy()
    sequence = list(reversed(STROKES)) if reverse else STROKES
    changes = []
    for a, b in sequence:
        if (a, b) == B and not control:
            assert (stock[1572], stock[1595]) == (stock[1220], stock[1547])
            assert {stock[a], stock[b]} == {0, 4}
        before = meters()
        sw = r.swap_term(stock[a], stock[b])
        stock[a], stock[b] = sw.left, sw.right
        z = u.get(a, Q(0)) - u.get(b, Q(0)) + flux[a, b]
        work = ((z + sw.flux) ** 2 - z**2) / 36
        flux[a, b] += sw.flux
        flux[b, a] -= sw.flux
        changes.append([*[x - y for x, y in zip(meters(), before, strict=True)], work])
    assert flux == initial
    assert all(
        Counter(stock[k] for k in stock if (k in inside) == side)
        == Counter(start[k] for k in stock if (k in inside) == side)
        for side in [True, False]
    )
    totals = list(map(sum, zip(*changes, strict=True)))
    changed = {
        str(k): [start[k], stock[k]] for k in sorted(stock) if start[k] != stock[k]
    }
    crossings = [v for e, v in zip(sequence, changes, strict=True) if e == B]
    if control:
        assert crossings[1] == [0, 17, 0, 0]
    else:
        s = -1 if reverse else 1
        assert totals == [17 * s, -17 * s, 0, 0]
        assert crossings == (
            [[0, 0, 0, 0], [-17, 17, 0, 0]]
            if reverse
            else [[17, -17, 0, 0], [0, 0, 0, 0]]
        )
    return dict(
        changes=changed,
        totals=list(map(str, totals)),
        steps=[list(map(str, x)) for x in changes],
    )


def after(links, inside, c):
    # The copied order removes interference on every stock-only bank.
    terms = r.repair_terms(6, 0)
    assert len(terms) == 4
    rows = []
    for z in terms:
        assert Q(z.amplitude) ** 2 == Q(1, 4)
        forward = replay(links, inside, c, service=z)
        back = replay(links, inside, c, service=z, reverse=True)
        assert [[str(-Q(x)) for x in s] for s in reversed(back["steps"])] == forward[
            "steps"
        ]
        assert forward["changes"] == backwards(back["changes"])
        rows.append(
            dict(
                word=[z.left, z.right, z.flux, list(z.collar)], totals=forward["totals"]
            )
        )
    return rows


def backwards(changes):
    return {k: v[::-1] for k, v in changes.items()}


def charged_return():
    stock = {1572: 6, 1592: 4, 1544: 4}
    state = stock.copy()
    history = []
    field = Counter()
    for a, b in [(1572, 1592), B, B, (1572, 1592)]:
        s = r.swap_term(stock[a], stock[b])
        stock[a], stock[b] = s.left, s.right
        field[a, b] += s.flux
        history.append(field[B])
    assert stock == state and not any(field.values()) and history == [0, 3, 0, 0]
    return history


def run(full=False):
    raw = (ledger.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    assert ledger.run(full) == data
    inside = {i - r.BASE for i in data["cut"]["owners"]}
    links = graph(full)
    runs = {}
    for arm, c in zip("LH", r.MATCHED[::2], strict=True):
        runs[arm] = dict(
            forward=replay(links, inside, c),
            back=replay(links, inside, c, reverse=True),
            service_terms=after(links, inside, c),
        )
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        ledger_sha256=sha256(raw).hexdigest(),
        extra=EXTRA,
        links=list(map(list, links)),
        strokes=list(map(list, STROKES)),
        columns=["inside", "outside", "bridge", "field"],
        arms=runs,
        missing_vacancy=replay(links, inside, r.MATCHED[0], control=True),
        charged=charged_return(),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--full", action="store_true")
    args.add_argument("--verify", action="store_true")
    opts = args.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified incoming, returned and uncontrolled transfers.")
    else:
        print(json.dumps(result, indent=2))
