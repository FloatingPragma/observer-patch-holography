"""Decode the next trip at each endpoint from two local stages of reports."""

from collections import Counter, defaultdict
from pathlib import Path
from gzip import decompress
from hashlib import sha256
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "post.py"))
OUT = HERE / "direct.json.gz"
RULES = json.loads((HERE / "signals.json").read_text())
DECODER = json.loads((HERE / "listen.json").read_text())
END = P["READERS"]
LENGTHS = (22, 23, 16)
REPORTERS = sorted({row[0] for group in RULES.values() for row in group})


def local(source, second, h):
    return tuple(bytes.fromhex(t.get(str(h), "")).translate(P["ROUTE"]).hex()
                 for t in (source, second))


def auxiliary(h, words):
    assert h in (95, 332)
    return 16 * int(words == ("", "" if h == 95 else "0401"))


def marks(stage, h, words, aux):
    bits = 0
    for i, flag, a, b, bit in RULES[stage]:
        if h == i and (flag, a, b) == (bool(aux), *words):
            bits |= bit
    return bits


def radius(sites, start, targets):
    todo, dist = [start], {start: 0}
    for h in todo:
        for j in sites[h]["near"]:
            if j in sites and j not in dist:
                todo.append(j)
                dist[j] = dist[h] + 1
    return max(dist[h] for h in targets)


def plan():
    sites, _, previous, answers, _ = P["cases"]()
    src = P["load"](P["R"]["FRESH"] / "books.json.gz")["1522"]["arms"]
    assert len(REPORTERS) == 39 and not set(REPORTERS).intersection((*END, 95, 332))
    assert max(radius(sites, h, REPORTERS) for h in (95, 332)) == LENGTHS[0]
    for stage, turns in zip(("early", "late"), LENGTHS[1:], strict=True):
        workers = {row[0] for row in RULES[stage]}
        assert max(radius(sites, h, workers) for h in END) == turns
        assert all(flag in (0, 1) and bit in (1, 2, 4, 8)
                   for _, flag, _, _, bit in RULES[stage])
    tables = {h: {} for h in END}
    examples, seen = {}, {}
    counts = Counter()
    drop = {h: defaultdict(set) for h in END}
    for k, m in sorted(answers):
        v = k, m
        old = src[k]["source"], previous[v]
        aux = auxiliary(95, local(*old, 95)) | auxiliary(332, local(*old, 332))
        low = 0
        for stage in ("early", "late"):
            for h in REPORTERS:
                low |= marks(stage, h, local(*old, h), aux)
            if stage == "early":
                heard = bool(low)
        for h in END:
            key = local(*old, h), heard, low
            assert tables[h].setdefault(key, answers[v]) == answers[v]
            drop[h][key[0], low].add(answers[v])
        counts[bool(aux), heard, low] += 1
        seen.setdefault(answers[v], v)
        examples[v] = aux, heard, low
    assert len(seen) == 17 and sum(counts.values()) == 640
    print("Decoder sizes", {h: len(t) for h, t in tables.items()})
    conflicts = {h: sum(len(s)>1 for s in d.values()) for h, d in drop.items()}
    assert conflicts == {226: 3, 389: 2}
    print("Conflicts without intermediate reading", conflicts)
    print("Examples", list(seen.values()))
    return sites, src, previous, answers, tables, examples, sorted(seen.values())


def flag(h, words):
    n, m = (sum(w >= 3 for w in bytes.fromhex(x)) for x in words)
    return (2 in (n, m)) if h == 226 else (n == m == 0)


def symbol(heard, low, constant=False):
    # Compress only after reading both stages. Labels need not be consecutive.
    fold = {24: 8, 25: 9, 5: 1} if constant else {25: 0, 24: 12, 5: 1, 9: 7}
    raw = 16*int(heard)+low
    return fold.get(raw, raw)


def decode(h, bit, value, mode=False):
    row = DECODER["constant" if mode else "local"][str(value)]
    index = row[2*END.index(h)+int(bit)]
    assert index is not None
    a, b, n = DECODER["answers"][index]
    return tuple(a), tuple(b), n


def alphabet(src, previous, examples, answers):
    flags = defaultdict(set)
    observed = set()
    readers = {(h, mode): {} for h in END for mode in (False, True)}
    unique = {}
    blank = set()
    for (k, m), (_, heard, low) in examples.items():
        old = src[k]["source"], previous[k, m]
        answer = answers[k, m]
        bits = tuple(flag(h, local(*old, h)) for h in END)
        if local(*old, 389) == ("", ""):
            blank.add(answer)
        flags[answer].add(bits)
        observed.add((heard, low))
        for mode in (False, True):
            value = symbol(heard, low, mode)
            for h, bit in zip(END, bits, strict=True):
                assert readers[h, mode].setdefault((bit, value), answer) == answer
                assert decode(h, bit, value, mode) == answer
            if mode:
                assert unique.setdefault(answer, value) == value
    assert len(blank) == 11 and len(observed) == 15
    alone = Counter(next(iter(bits)) for bits in flags.values() if len(bits) == 1)
    assert alone == {(0, 0): 2, (1, 1): 4, (0, 1): 3, (1, 0): 4}
    assert len(flags) == len(unique) == 17
    for mode, size in [(False, 11), (True, 12)]:
        assert len({symbol(*v, mode) for v in observed}) == size
    print("Symbols, ordinary and constant on each answer", 11, 12)
    return readers


def receipt(raw, count):
    words = bytes.fromhex(raw)
    payments = [w >> 3 for w in words if w & 7 >= 3]
    assert len(payments) == 3*count
    bits = 0
    for mark in payments:
        bits |= mark
    return bits


def check():
    _, src, previous, answers, _, predictions, cases = plan()
    readers = alphabet(src, previous, predictions, answers)
    data = decompress(OUT.read_bytes())
    assert sha256(data).hexdigest() == (
        "b9fb62987f257205f963e2c1ec15139fab2f3e133054d0e0bb97e6e2d5f8ebba"
    )
    trips = P["load"](P["ENV"] / "flight/trips.json.gz")
    rows = json.loads(data)
    assert [(k, m) for k, m, *_ in rows] == cases
    a, b, c = LENGTHS
    seen = set()
    for k, m, relay, (early, late), digest in rows:
        old = src[k]["source"], previous[k, m]
        aux, heard, low = predictions[k, m]
        assert len(relay) == len(REPORTERS)
        assert {receipt(w, a) for w in relay} == {aux}
        assert len(early) == len(late) == len(END)
        for h, w, z in zip(END, early, late, strict=True):
            x, y = receipt(w, b) & 15, receipt(z, c) & 15
            assert (bool(x), x | y) == (heard, low)
            bit = flag(h, local(*old, h))
            for mode in (False, True):
                value = symbol(bool(x), x | y, mode)
                assert readers[h, mode][bit, value] == answers[k, m]
        assert digest == P["digest"](trips[k][str(m)]["226"])
        seen.add(answers[k, m])
    assert len(seen) == len(rows) == 17
    print("Native selection covers 17 answers on 17 preparations")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
