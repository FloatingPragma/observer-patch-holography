"""Audit the flight by contacts. Read the verdict at U without supplying T."""

from collections import Counter, defaultdict
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
S = run_path(str(HERE.parent / "single_redemption/read.py"))
X, P, Y, T, U, E, V, GUIDE, CLOCK, ROSTER = (
    R[k] for k in ("X", "P", "Y", "T", "U", "E", "V", "GUIDE", "CLOCK", "ROSTER")
)
DIGEST = "91bdd4d872415d59a4fe818fe7c2776d01e8db47542b05bb6814467707d0a3ac"
STRIP = bytes(i % 8 for i in range(256))


def load():
    raw = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def read_u(word, slot):
    assert len(word) == 1 and word[0] % 8 == 3+slot
    tag = word[0] // 8
    assert tag in (1, 2, 3)
    return tag


def read_t(word, priority):
    """Adjudicate two arrivals only by slots and the intervening issues."""
    ops = [q % 8 for q in word]
    assert [q for q in ops if q < 3] == [1, 2]
    heard = [priority[q-3] for q in ops if q >= 3]
    assert sorted(heard) == sorted((Y, CLOCK[-2]))
    if ops[1] >= 3:
        assert ops[0] < ops[1] and ops[2:] == [1, 2]
        return 3
    assert ops[0] >= 3 and ops[1] == 1 and ops[2] >= 3 and ops[3] == 2
    return 1 if heard[0] == Y else 2


def match(chart, pages):
    """Match the whole ordered payload sequence separately on each edge."""
    sent, arrived = defaultdict(list), defaultdict(list)
    for u, word in pages.items():
        out, inc = chart[u]
        for op in word:
            tag, k = divmod(op, 8)
            assert k < 6
            if k < 3:
                sent[u, out[k]].append(tag)
            else:
                arrived[inc[k-3], u].append(tag)
    assert sent == arrived
    return Counter({edge: len(seq) for edge, seq in sent.items()})


def decode(row):
    return {int(u): bytes.fromhex(word) for u, word in row.items()}


def edges(i, vacant):
    guide, clock = R["routes"](i)
    assert set(guide) & set(clock) == {X, T}
    result = Counter(zip(clock, clock[1:]))
    result[T, U] += 1
    if not vacant:
        result.update(zip(guide, guide[1:]))
        result.update([(T, Y), (Y, P), (P, E)])
    return result


def predict(i):
    n = 1 + (i & 3).bit_count() - (i >> 2).bit_count()
    return 3 if n == 0 else 2 if n > 0 else 1


def funded(opening, pages, *, vacant, marked, trigger=False):
    """Check every local balance, door and outgoing label through settlement."""
    for u, word in pages.items():
        stock, hand = opening[str(u)]
        if trigger:
            if u in (GUIDE[1], CLOCK[1]):
                hand = R["PEERS"](u).index(X)
                stock += 1
        elif u == X:
            stock += 2
        if u == X and vacant:
            stock -= 1
        source = 2 if trigger else 1
        tag = (int(u == GUIDE[source])+2*int(u == CLOCK[source])) if marked else 0
        for op in word:
            bits, slot = divmod(op, 8)
            if slot < 3:
                assert stock > 1 and slot == hand and bits == tag
                hand = (hand+1) % 3
                stock -= 1
            else:
                stock += 1
                tag |= bits
        assert stock == int(u != E or not vacant)


def motion(chart, i, row):
    assert row["real"] == row["fresh"]
    panel = decode(row["real"]["books"])
    assert read_u(panel[U], chart[U][1].index(T)) == predict(i)
    for mode in ("real", "reverse", "plain", "vacant"):
        shot = row[mode]
        pages = decode(shot["books"])
        labels = chart
        if mode == "reverse":
            labels = chart | {T: (chart[T][0], chart[T][1][::-1])}
            assert {u: w for u, w in panel.items() if u != T} == {
                u: w for u, w in pages.items() if u != T}
        if mode == "plain":
            assert {u: w.translate(STRIP) for u, w in panel.items()} == pages
        vacant = mode == "vacant"
        assert match(labels, pages) == edges(i, vacant)
        funded(row["opening"], pages, vacant=vacant, marked=mode != "plain")
        assert pages[X] == (bytes([2]) if vacant else bytes([2, 0]))
        if vacant:
            assert read_u(pages[U], chart[U][1].index(T)) == 2
            assert E not in pages
        else:
            assert read_t(pages[T], labels[T][1]) == predict(i)
            assert pages[E][0]//8 == (0 if mode == "plain" else 3)
        if mode == "reverse" and predict(i) == 3:
            assert pages[T][0]//8 != panel[T][0]//8
        price = shot["price"]
        assert price[:-1] == ([{}] if vacant else [])
        assert match(labels, decode(price[-1])) == {(E, V): 1}
    return predict(i)


def signed(chart, guide, isolated, row, columns, weights):
    record = row["signed"]
    prefix, full = decode(record["prefix"]), decode(row["plain"]["books"])
    assert all(full[u].startswith(word) for u, word in prefix.items())
    assert len(prefix[Y]) == 1 and prefix[Y][0] == 3+chart[Y][1].index(P)
    assert match(chart, prefix) >= Counter(zip(guide, guide[1:-1]))
    assert record["held"] == isolated
    # The pending comparison grant may be at one of the paid pilots.
    # Check its local inflow minus outflow before and after isolation.
    cut = record["course"]
    for u in set(cut["pilots"].values()):
        word = prefix.get(u, b"")
        extra = sum(1 if q >= 3 else -1 for q in word)
        assert extra == int(u in record["held"])
    assert cut["site"] == Y and cut["warm"] == S["S"]["WARM"]
    arms = cut["arms"]
    assert arms["fresh"] == arms["redeemed"]
    assert arms["held"]["start"] == arms["redeemed"]["start"]
    held = S["route_prediction"](cut, arms["held"], False)
    loaded = S["route_prediction"](cut, arms["redeemed"], True)
    delta = {v: [x-y for x, y in zip(loaded[v], held[v], strict=True)] for v in S["OUT"]}
    assert all(set(values) <= {0, 1} and sum(values) == 1
               for values in zip(*delta.values(), strict=True))
    tally = {v: sum(delta[v][k] for k in S["SCORED"]) for v in S["OUT"]}
    assert tally == {v: 3*columns[Y][v] for v in S["OUT"]}
    assert set(tally)-weights.keys() == {32676864, 32670726, 33363974}
    assert sum(weights.get(v, 0)*n for v, n in tally.items()) == -3*2466


def compare_widths(a, b):
    # The narrow cut at an unused recipient of the timing pilot changes
    # one slot. Check the actual sender on every receipt before comparing.
    spare, pilot = "33363990", 33363987
    assert a.keys() == b.keys()
    for k in a:
        if k != "trials":
            assert a[k] == b[k]
    for key, row in a["trials"].items():
        other = b["trials"][key]
        assert row.keys() == other.keys()
        for k in row:
            if k != "signed":
                assert row[k] == other[k]
        if "signed" not in row:
            continue
        left, right = row["signed"]["course"], other["signed"]["course"]
        assert row["signed"]["prefix"] == other["signed"]["prefix"]
        for course, slot in ((left, 0), (right, 1)):
            assert course["graph"][spare][1][slot] == pilot
            for arm in course["arms"].values():
                assert bytes.fromhex(arm["books"][spare]) == bytes([slot+3])*(len(S["DONORS"])+1)
        assert spare not in map(str, S["OUT"])
        for k in ("initial", "site", "pilots", "warm"):
            assert left[k] == right[k]
        for mode, arm in left["arms"].items():
            match_arm = right["arms"][mode]
            assert arm["start"] == match_arm["start"]
            assert arm["books"] | {spare: ""} == match_arm["books"] | {spare: ""}


def check():
    raw = load()
    assert set(raw) == {f"{width}/{sense}" for width in (5, 6) for sense in (1, -1)}
    old = S["CAL"]["load"](HERE.parent / "books.json.gz")
    columns, weights = S["standards"]()
    for key, case in raw.items():
        width, sense = key.split("/")
        prior = old[sense+"/4"]
        assert case["source"] == prior["source"] and case["original"] == prior["original"]
        assert R["G"]["CHARGE"]["check"](case["original"]) == -3
        chart = {int(u): pair for u, pair in case["chart"].items()}
        assert chart.keys() == ROSTER
        for u, (out, inc) in chart.items():
            assert out == list(R["PEERS"](u)) and inc == sorted(out)
        trials = case["trials"]
        assert set(trials) == set(map(str, range(64)))
        hist = Counter()
        for name, row in trials.items():
            i = int(name)
            hist[motion(chart, i, row)] += 1
            if i in R["ASSAYS"]:
                isolated = {0: [], 4: [33360898], 12: [32674310]}[i]
                signed(chart, GUIDE, isolated, row, columns, weights)
        assert hist == {1: 22, 2: 22, 3: 20}
        if width == "5":
            compare_widths(case, raw["6/"+sense])
    print("Guide first 22, comparison first 22, same intake 20. All Y assays give -3.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
