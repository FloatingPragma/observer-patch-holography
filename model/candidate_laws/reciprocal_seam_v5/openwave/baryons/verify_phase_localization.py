"""Stand-alone receipt replay. Only Python's standard library is needed."""

import json
import struct
import sys
from decimal import Decimal, localcontext
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
SCALE = 10**48
TWO = 2**37
FIVE = 2**60
Q = dict(zip("12345", (1, 1, 1, 0, -3)))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def unique(items):
    result = dict(items)
    require(len(items) == len(result), "duplicate key")
    return result


def load(path):
    return json.loads(Path(path).read_bytes(), object_pairs_hook=unique)


def compare(got, expected, path="$"):
    require(type(got) is type(expected), path + " type")
    if isinstance(expected, dict):
        require(got.keys() == expected.keys(), path + " keys")
        for key in expected:
            compare(got[key], expected[key], path + "." + key)
    elif isinstance(expected, list):
        require(len(got) == len(expected), path + " length")
        for i, v in enumerate(expected):
            compare(got[i], v, f"{path}[{i}]")
    else:
        require(got == expected, path + " value")


def registration():
    root = HERE.parents[1]
    manifest = "cloud/receipts/level202-r13952/manifest.json"
    files = [manifest, "SPEC.md", "candidate.py", "dynamics.py",
             "../reciprocal_seam_v4/dynamics.py", "../reciprocal_seam/electric.py",
             "openwave/row_04/panel.py", "openwave/world/frames.py",
             "openwave/world/records.py", "research/holography/receivers/stream.py",
             "research/holography/receivers/assess.py", "research/holography/receivers/glue.py",
             "openwave/baryons/guide.py", "openwave/baryons/guide.json",
             "openwave/baryons/phase_localization_design.md"]
    hashes = {f: sha256((root / f).read_bytes()).hexdigest() for f in files}
    data = load(HERE / "guide.json")
    require(hashes[manifest] == data["manifest"] ==
            "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a", "manifest")
    require(hashes[files[-2]] ==
            "5078cae11925e28063e4e5e087ab1ffaab71b6c5c0036ab7fe61bb1588802ee3", "extract")
    seats = [1557800000 + i for i in
             (6147, 6144, 4672, 4864, 4352, 6464, 6848, 6851, 6850, 6862)]
    counts, mouths = [], {}
    for i, row in enumerate(data["records"]):
        raw = bytes.fromhex(row["row24"])
        key, c, b, lag, reports = struct.unpack("<IHHBH", bytes.fromhex(row["report"]))
        require(key == seats[i] == row["key"] and reports & 3 == raw[0], "home")
        lags = [(lag // 3**j) % 3 - 1 for j in range(5)]
        counts.append([c, c-lags[0], c-lags[1], c-lags[2], b, b-lags[3], b-lags[4]])
        for name, p in zip(row["neighbors"], struct.unpack_from("<HHH", raw, 8)):
            if name in seats and p:
                mouths[i, seats.index(name)] = p
    ranks = [47, 23, 21, 29, 27, 25, 4, 5, 43]
    expected = {(i, i+1): r for i, r in enumerate(ranks)}
    expected[1, 6] = 34
    require(mouths == expected | {(b, a): r for (a, b), r in expected.items()}, "mouths")
    order = sorted(range(9), key=ranks.__getitem__)
    slots = {}
    for j in order:
        slots[j] = 1 + max(slots.get(j-1, -1), slots.get(j+1, -1))
    layers = [[j for j in order if slots[j] == t] for t in range(max(slots.values())+1)]
    compare(layers, [[6, 2], [7, 1, 5], [4, 8, 0], [3]])
    calendars = {}
    for arm, skip in (("registered", 0), ("early", 3), ("late", 7)):
        turns = [list(g) for g in (layers + layers[:3])]
        if skip:
            turns[skip-1].remove(4)
        calendars[arm] = turns
    return dict(campaign=dict(job="20261216-v5-r13952-02", run="level202-r13952",
                              release="20261216-recorded-seam-v5", level=202,
                              seed=2026120202, shot=0),
                sha256=hashes, mounted=False, seats=seats, priority=ranks,
                opening_counts=counts, link_order=order, appointments=layers,
                owner_indices=[sorted(seats).index(x) for x in seats],
                exchange=calendars, electric=[order]*7)


def swap(w, i):
    return w[:i] + w[i+1] + w[i] + w[i+2:]


def mate(w, k):
    return swap(swap(w, 8-k), k)


@cache
def block(e, f, active):
    """Fixed point check via powers of the full 2 by 2 matrix, first column."""
    with localcontext() as ctx:
        ctx.prec = 68
        rate = Decimal("3.141592653589793238462643383279502884197169399375105820974944592308")/4
        r = rate if active else Decimal(0)
        x, y = (r + Decimal(j*j)/108 for j in (e, f))
        a, b = Decimal(1), Decimal(0)
        parts = [a, b, b, b]
        for n in range(1, 96):
            a, b = (x*a-r*b)/n, (y*b-r*a)/n
            sign = (-1, -1, 1, 1)[(n-1) % 4]
            parts[n % 2] += sign*a
            parts[2+n % 2] += sign*b
        return tuple(round(p*SCALE) for p in parts)


def add(out, word, a, b, c, d, scale):
    x, y = out.get(word, (0, 0))
    out[word] = x + (a*c-b*d)//scale, y + (a*d+b*c)//scale


def advance(state, layer, paid):
    # Right and left link readings are opposite. Rebuild E from the left prefix.
    # Reverse disjoint gates, then apply all idle phases on the output words.
    for j in reversed(layer):
        out = {}
        for w, (a, b) in state.items():
            other = swap(w, j)
            if paid:
                e = sum(map(Q.get, w[:j+1]))
                f = sum(map(Q.get, other[:j+1]))
                c, d, u, v = block(e, f, True)
                add(out, w, a, b, c, d, SCALE)
                add(out, other, a, b, u, v, SCALE)
            else:
                add(out, w, a, b, 1, -1, 1)
                add(out, other, a, b, 1, 1, 1)
        state = out
    if paid:
        out = {}
        for w, (a, b) in state.items():
            e = 0
            c, d = SCALE, 0
            for j, name in enumerate(w[:-1]):
                e += Q[name]
                if j not in layer:
                    u, v, _, _ = block(e, e, False)
                    c, d = (c*u-d*v)//SCALE, (c*v+d*u)//SCALE
            add(out, w, a, b, c, d, SCALE)
        return out
    return state


def table(left, right, den, size, paid):
    # den is the squared denominator of ONE column.
    laws = [[0]*(size*size) for _ in range(5)]
    norm_a = norm_b = real = imag = 0
    for w in left.keys() | right.keys():
        a, b = left.get(w, (0, 0))
        c, d = right.get(w, (0, 0))
        norm_a += a*a + b*b
        norm_b += c*c + d*d
        real += a*c + b*d
        imag += a*d - b*c
        i = size*(int(w[0])-1) + int(w[-1])-1
        for row, (x, y) in zip(laws, ((c, d), (-c, -d), (-d, c), (d, -c))):
            row[i] += (a+x)**2 + (b+y)**2
        laws[4][i] += a*a+b*b+c*c+d*d

    def zero(x):
        require(abs(x) <= (den//10**35 if paid else 0), "normalization or overlap")

    for err in (norm_a-den, norm_b-den, real, imag):
        zero(err)
    for row in laws:
        zero(sum(row)-2*den)

    def convert(value, divisor):
        q, r = divmod(value*(TWO if size == 2 else FIVE), divisor)
        require(paid or not r, "nonintegral exact result")
        return q + int(2*r >= divisor)

    def project(p):
        return ([sum(p[i:i+size]) for i in range(0, len(p), size)],
                [sum(p[i::size]) for i in range(size)], p)

    scores = []
    for i in (0, 2):
        s = []
        for p, q in zip(project(laws[i]), project(laws[i+1])):
            best = sum(max(x, y) for x, y in zip(p, q))
            tv = sum(abs(x-y) for x, y in zip(p, q))
            zero(2*best - 4*den - tv)
            s.append(convert(best, 4*den))
        scores.append(s)
    return dict(laws=[[convert(x, 2*den) for x in row] for row in laws], success=scores)


def replay(pair, calendar, size, paid=False):
    start = SCALE if paid else 1
    den = start**2
    a, b = ({w: (start, 0)} for w in pair)
    rows = [table(a, b, den, size, paid)]
    for layer in calendar:
        a, b = (advance(s, layer, paid) for s in (a, b))
        if not paid:
            den *= 4**len(layer)
        rows.append(table(a, b, den, size, paid))
    return rows


def reconstruct():
    instrument = registration()
    calendars = instrument["exchange"]
    words = ["".join(w) for w in product("12", repeat=10) if w.count("1") == 5]
    require(len(words) == 252, "word count")
    witnesses, census = [], []
    for k in range(4):
        a = "1212121212"
        pair = [a, mate(a, k)]
        witnesses.append(dict(words=pair, **{
            arm: replay(pair, cal, 2) for arm, cal in calendars.items()}))
        oriented = [w for w in words if w[k] != w[k+1] and w[8-k] != w[9-k]]
        cases = []
        for w in oriented:
            pair = [w, mate(w, k)]
            if w < pair[1]:
                cases.append(dict(words=pair, **{
                    arm: replay(pair, cal, 2)[-1] for arm, cal in calendars.items()}))
        require(len(oriented) == 80 and len(cases) == 40, "pair count")
        census.append(cases)
    pair = ["3452121543", "3451212543"]
    require(mate(pair[0], 3) == pair[1], "swaps")
    for w in pair:
        require("".join(sorted(w)) == "1122334455", "inventory")
    fields = [sum(map(Q.get, pair[0][:i])) for i in range(1, 11)]
    require(fields == [sum(map(Q.get, pair[1][:i])) for i in range(1, 11)]
            and fields[-1] == 0, "fields")
    transfer = dict(words=pair, cuts=fields, denominator=FIVE)
    for paid, name in ((True, "full"), (False, "price_free")):
        transfer[name] = {arm: replay(pair, cal, 5, paid)
                          for arm, cal in calendars.items()}
    return dict(schema="v5.endpoint.phase.1", instrument=instrument,
                two=dict(denominator=TWO, witnesses=witnesses, census7=census),
                transfer=transfer)


def verify(path):
    data = load(path)
    compare(data, reconstruct())
    scores = data["transfer"]["full"]
    diff = (scores["registered"][7]["success"][0][2]
            - scores["early"][7]["success"][0][2])
    print("All conditional laws, decisions, schedules and input digests agree")
    print(f"Transfer joint difference in [{diff-1}, {diff+1}] / {FIVE}")


if __name__ == "__main__":
    verify(sys.argv[1])
