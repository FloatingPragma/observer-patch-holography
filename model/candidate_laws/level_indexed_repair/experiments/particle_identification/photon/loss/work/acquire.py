"""Price paid work at both shutters and the three common receiving sites."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import runpy
import sys

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
prepare, layout, peers, words = (
    LAB[k] for k in ("prepare", "layout", "peers", "words")
)
reserve, admit, attempt = (LAB[k] for k in ("reserve", "advance_reserved", "attempt"))
METERS = (417, 1606, 160, 167, 162)
SOURCES = ("dark", "one", "other", "pair")
# One separate closing payer for each witness, in the meter's physical door order.
CLOSERS = {
    417: (327, 419, 1601),
    1606: (1624, 1628, 1984),
    160: (320, 164, 1984),
    167: (185, 189, 1601),
    162: (190, 164, 422),
}


def setup(width, delay, switches, source, shifted=()):
    base, loc = prepare(width, delay, False, False, False, True)
    mesh = base.a
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    for (u, off, on), bit in zip(LAB["GATES"], switches):
        stock[loc(on)] = stock[loc(off)] = 0
        hand[loc(u)] = peers(u).index(on if bit else off)
        stock[loc(u)] += 1
    if source == "other":
        hand[loc(1940)] = peers(1940).index(1943)
    for u in shifted:
        hand[loc(u)] = (hand[loc(u)] + 1) % 3
    bank = LAB["Settlement"](replace(mesh, stock=stock, hand=hand)).advance()
    funds = {}
    if source in ("one", "pair"):
        funds[loc(1940)] = 1
    if source in ("other", "pair"):
        funds[loc(layout()["funding"][delay])] = 1
    if funds:
        bank = reserve(bank, funds)
        admit(bank, funds)
    assert bank.settled and not bank.stock[mesh.sink]
    return bank, loc


def suffix(bank, loc, start):
    pages = {}
    for u, n in start.items():
        w = bank.words(loc(u))[n:].tobytes()
        if w:
            pages[str(u)] = w.hex()
    return pages


def assay(parent, loc, meter):
    witnesses = peers(meter)
    closing = CLOSERS[meter]
    assert len(set(closing)) == 3 and not set(closing).intersection({meter, *witnesses})
    assert all(
        set(peers(c)).intersection(witnesses) == {w} for c, w in zip(closing, witnesses)
    )
    sites = {meter, *witnesses, *closing, *(u for m in closing for u in peers(m))}
    start = {u: len(parent.words(loc(u))) for u in sites}
    rows = []
    for grants in range(5):
        markers_fund = {loc(m): 4 for m in closing}
        bank = reserve(parent, {loc(meter): grants, **markers_fund})
        admit(bank, {loc(meter): grants}, limit=0)
        for _ in range(3):
            attempt(bank, loc(meter))
        admit(bank, markers_fund, limit=0)
        for m in closing:
            for _ in range(3):
                assert attempt(bank, loc(m))
        rows.append(suffix(bank, loc, start))
    return rows


def deposits(bank, loc, sites):
    funds = {loc(u): 1 for u in sites}
    child = reserve(bank, funds)
    admit(child, funds)
    assert child.settled and words(child) == words(bank)
    return child


def run(width, original):
    exposures, controls, standards = {}, {}, {}
    topology = {
        str(u): peers(u)
        for m in METERS
        for c in CLOSERS[m]
        for u in (m, *peers(m), c, *peers(c))
    }
    mesh, loc = prepare(width, 8, False, False, False, True)
    for u, neighbours in topology.items():
        assert tuple(mesh.a.near[loc(int(u))]) == tuple(loc(v) for v in neighbours)
    for delay, a, b, g in product((8, 20), (0, 1), (0, 1), (0, 1)):
        prefix = f"{delay}/{a}{b}{g}"
        for source in SOURCES:
            bank, loc = setup(width, delay, (a, b, g), source)
            key = f"{prefix}/{source}"
            assert words(bank) == original["cases"][key]["science"]
            exposures[key] = {str(m): assay(bank, loc, m) for m in METERS}
            if source == "dark":
                if not (a or b or g) and delay == 8:
                    for m in METERS:
                        standards[str(m)] = assay(deposits(bank, loc, [m]), loc, m)
                terminal = ([] if a else [417]) + ([] if b else [1606])
                if a or b:
                    terminal.append(160)
                if a and b:
                    terminal.append(162 if g else 167)
                assert len(terminal) == 2
                local = deposits(bank, loc, terminal)
                controls[prefix] = {str(m): assay(local, loc, m) for m in METERS}
    shifted, loc = setup(width, 8, (0, 0, 0), "dark", shifted=(1984, 1628))
    assert words(shifted) == original["cases"]["8/000/dark"]["science"]
    local = deposits(shifted, loc, (417, 1606))
    shifted_pair = {str(m): assay(local, loc, m) for m in METERS}
    primary = dict(
        cases=exposures, localPairs=controls, standards=standards, rosters=topology
    )
    return {"books.json.gz": primary, "shifted.json.gz": shifted_pair}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record"}:
        raise SystemExit("Keep assertions enabled. --record creates a missing archive.")
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = run(16, original)
    assert data == run(17, original)
    for name, books in data.items():
        raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
        dest = HERE / name
        if "--record" in sys.argv and not dest.exists():
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(dest.read_bytes())
    print(
        "64 flight cuts, 16 source-off replacements and five standards matched on both collars."
    )
