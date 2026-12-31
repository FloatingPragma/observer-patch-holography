"""Recognize an alternating response in one release. Score on independent copies."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "rim.py"))
INV = LAB["INV"]
bit, apparatus = LAB["bit"], LAB["apparatus"]
DIGEST = "68c430fd4ec5c06d7afce420b6807a5cf9255ebfeed2f8c169dbc3eef0b30b31"


def signature(chart, ring, pages):
    v = ring[5]
    s, = set(chart[v][0])-set(ring)
    p, = set(chart[ring[6]][0])-set(ring)

    def after(u, mate):
        near = chart[u][0]
        return near[(near.index(mate)+1) % 3]

    y = after(p, ring[6])
    assert set(pages) == {s, p, y} and set(pages).isdisjoint(ring)
    events = ((p, ring[6], 12), (y, after(y, p), 10),
              (p, ring[6], 9), (s, after(s, v), 10))
    return tuple(bit(pages[u], chart[u][1].index(w), k) for u, w, k in events)


def vote(chart, ring, reader, shot):
    p, s, a, *_ = apparatus(chart, ring, reader, 1)
    y = chart[p][0][(chart[p][0].index(a)+1) % 3]
    pages = {u: bytes.fromhex(shot[1][str(u)][1]) for u in (s, p, y)}
    bits = signature(chart, ring, pages)
    return {(1, 0, 1, 0): (1, 0), (1, 1, 1, 1): (0, 1)}.get(bits, ())


def assay(chart, ring, bids):
    balances, doors = [], []
    for u in ring[:7]:
        offer = bids[str(u)]
        balances.append(12-LAB["BILL"](u, chart, offer))
        door = bytes.fromhex(offer[1][str(u)])[0] % 8
        anchor = next(chart[u][0].index(v) for v in ring if v in chart[u][0])
        doors.append((door-anchor) % 3)
    return tuple(balances), tuple(doors)


def minimum(samples):
    """Fixed payer-presence questions on the six complete training books."""
    contacts = sorted(samples[0][0])
    assert contacts == [1576, 1616, 1623, 1641, 1937, 1942]
    all_pairs = [(i, j) for i in range(len(samples)) for j in range(i)
                 if samples[i][1] != samples[j][1]]
    need = (1 << len(all_pairs))-1
    columns = {}
    for u, k, slot in product(contacts, range(1, 13), range(3)):
        bits = [bit(pages[u], slot, k) for pages, _ in samples]
        mask = sum(1 << n for n, (i, j) in enumerate(all_pairs) if bits[i] != bits[j])
        if mask:
            columns.setdefault(mask, (u, k, slot))
    assert len(columns) == 8
    for k in range(1, 5):
        n = 0
        for group in combinations(columns, k):
            covered = 0
            for mask in group:
                covered |= mask
            if covered == need:
                n += 1
        assert n == (4 if k == 4 else 0)


def calibration():
    _, readers, rings, chart, _ = LAB["LAYOUT"](5)
    reader, ring = readers[1], rings[1]
    result, samples = {}, []
    for amounts, doors, _, shots, _ in LAB["load"]("aliases"):
        guess = vote(chart, ring, reader, shots[2])
        bits = tuple(LAB["shot"](chart, ring, reader, k, 0, 2, shots[k-3]) for k in (3, 4))
        assert guess == (bits if bits[0] != bits[1] else ())
        samples.append(({int(u): bytes.fromhex(pair[1]) for u, pair in shots[2][1].items()
                         if int(u) not in ring}, guess))
        normalized = tuple((d-next(chart[u][0].index(v) for v in ring if v in chart[u][0])) % 3
                           for u, d in zip(ring[:7], doors, strict=True))
        result[tuple(amounts), normalized] = guess
    assert len(result) == 96
    minimum(samples)
    return result


def compare_panel(raw, calibration):
    _, readers, rings, chart, _ = LAB["LAYOUT"](202)
    reader, ring = readers[1], rings[1]
    base, trials = raw
    ports, stream = LAB["passive"](chart, ring, base, 20)
    assert stream == stream[:4]*5
    classes = INV["spectrum"](ports, stream[:10])
    counts = Counter()
    seen = set()
    for amounts, doors, diff, test, offers in trials:
        # Only the three outside books of the paying trial enter the decision.
        guess = vote(chart, ring, reader, test)
        # Audit the acquisition and the ordinary counterpart, including the
        # contact at which the receiver buys work, after making the decision.
        LAB["shot"](chart, ring, reader, 3, 1, 2, test)
        pages = base | diff
        assert set(map(int, diff)) <= set(ring)
        assert set(map(int, offers)) == set(ring)
        observed = assay(chart, ring, offers)
        normalized = []
        for i, (u, door) in enumerate(zip(ring[:7], doors, strict=True)):
            offset = next(chart[u][0].index(v) for v in ring if v in chart[u][0])
            normalized.append((door-offset) % 3)
            book = bytes.fromhex(pages[str(u)])
            assert next(w % 8 for w in book if w % 8 < 3) == door
            first = next(j for j, q in enumerate(book) if q % 8 >= 3)
            assert first == (0 if u % 2 else amounts[i//2])
        code = tuple(amounts), tuple(normalized)
        assert code not in seen
        seen.add(code)
        state = (tuple(amounts[i//2] if i % 2 == 0 else 0 for i in range(7)), code[1])
        states = {}
        for t, (arrivals, targets) in enumerate(stream):
            states[t] = state
            state, out = INV["step"](ports, state, arrivals)
            assert out == targets
        assert state == observed
        bits = tuple(INV["response"](ports, states[4*k], stream, k, 0) for k in (3, 4))
        target = bits if bits[0] != bits[1] else ()
        assert target == calibration[code]
        if guess:
            possible = set().union(*(v for b, v in classes.items() if b[:2] == guess))
            assert possible == {observed}
        counts[guess, target] += 1
    assert seen == set(calibration)
    return counts


def check():
    calibration_data = calibration()
    raw = gzip.decompress((HERE / "one.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert set(data) == {"0", "1"}
    for rows in data.values():
        counts = compare_panel(rows, calibration_data)
        assert counts == {((), ()): 91, ((0, 1), (0, 1)): 3, ((1, 0), (1, 0)): 2}
    errors = Counter()
    for name, (_, shots) in LAB["load"]("rim").items():
        level, _, i, arm = name.split("/")
        _, readers, rings, chart, _ = LAB["LAYOUT"](int(level))
        vote_pair = vote(chart, rings[int(i)], readers[int(i)], shots["3/1"][1])
        if vote_pair != {"f": (0, 1), "o": (1, 0)}.get(arm, ()):
            errors[level, i, arm, vote_pair] += 1
    assert errors == {("5", "0", "f", ()): 2, ("5", "0", "o", ()): 2}
    print("Both collars, 96 starts each. Four missed switches on the separate location test.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
