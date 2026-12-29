"""Independent detector capacities from local probes of three nested boundaries."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
import gzip
import json
from math import log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(x):
    return json.loads(gzip.decompress(x.read_bytes()))


def apparatus(ann):
    skim = load(ann.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in skim["sites"].items()}
    helper = run_path(str(ann.parent / "read.py"))
    balls = list(helper["rims"](sites, skim["sink"]))
    return sites, balls


def source_hands(base, words):
    hand = base.copy()
    for h, t in words.items():
        hand[int(h)] = (hand[int(h)] + sum((b & 7) < 3 for b in bytes.fromhex(t))) % 3
    return hand


def exit_trace(start, hand, sites, ball):
    h = start
    nextdoor = {}
    path = []
    assert h in ball
    while h in ball:
        k = nextdoor.get(h, hand[h])
        nextdoor[h] = (k + 1) % 3
        v = sites[h]["near"][k]
        path.append((h, v))
        h = v
    return path


def largest_code(lettersets):
    """One grant uses one codeword; its two source settings permit at most two outputs."""
    order = sorted(
        set(map(tuple, (sorted(set(x)) for x in lettersets))), key=lambda x: (len(x), x)
    )
    # Replacing an edge that occupies a realizable singleton by that singleton
    # never costs a message. The remaining two-output symbols form a matching.
    fixed = [t for t in order if len(t) == 1]
    occupied = {x[0] for x in fixed}
    pairs = [t for t in order if len(t) == 2 and occupied.isdisjoint(t)]

    @lru_cache(None)
    def pack(items):
        if not items:
            return ()
        first, *rest = items
        include = (first,) + pack(tuple(t for t in rest if set(t).isdisjoint(first)))
        omit = pack(tuple(rest))
        return include if len(include) >= len(omit) else omit

    chosen = tuple(fixed) + pack(tuple(pairs))
    assert sum(map(len, chosen)) == len(set(k for group in chosen for k in group))
    return chosen


def measure(codes, alphabet, catchers=False):
    x = [
        tuple((maps[h][-1] if catchers else maps[h]) for h in alphabet)
        for maps in codes
    ]
    N = len(alphabet)
    a, b = map(Counter, x)
    changed = sum(left != right for left, right in zip(*x))
    # I(X;E) with equiprobable launch homes X, hidden donor 3 with probability p.
    # q_p=(1-p)q_0+p q_3. A fixed input has entropy H(p) iff its two exits differ.
    p = Fraction(1, 4)
    coeff = {}
    for e in a.keys() | b.keys():
        q = (a[e] * (1 - p) + b[e] * p) / N
        d = Fraction(b[e] - a[e], N)
        coeff[q] = coeff.get(q, Fraction()) - d
    coeff[Fraction(3)] = coeff.get(Fraction(3), Fraction()) - Fraction(changed, N)
    coeff = {k: v for k, v in coeff.items() if v}
    slope = sum(float(v) * log(float(k)) for k, v in coeff.items())
    symbols = [tuple(sorted(set(pair))) for pair in zip(*x)]
    chosen = largest_code(symbols)
    senders = [alphabet[symbols.index(group)] for group in chosen]
    return dict(
        distinct=[len(a), len(b)],
        robustMessages=len(chosen),
        robustCode=senders,
        differingInputs=changed,
        logDerivative={str(k): str(v) for k, v in sorted(coeff.items())},
        mutualInformationSlope=slope,
    )


def decode_walk(u, books, sites, balls):
    tapes = {int(h): bytes.fromhex(w) for h, w in books.items()}
    pos = Counter()

    def take(h):
        b = tapes[h][pos[h]]
        pos[h] += 1
        assert b >> 3 == 31
        return b & 7

    exits = {}
    path = []
    while u in balls[5][0]:
        k = take(u)
        assert k < 3
        v = sites[u]["near"][k]
        incoming = take(v) - 3
        assert 0 <= incoming < 3 and sites[v]["priority"][incoming] == u
        path.append((u, v))
        for r in (3, 4, 5):
            if r not in exits and v not in balls[r][0]:
                assert u in balls[r][0]
                exits[r] = (u, v)
        u = v
    assert set(tapes) == set(pos) and all(pos[h] == len(w) for h, w in tapes.items())
    assert set(exits) == {3, 4, 5}
    return exits, path


def read_turn(words, sites, ball, edges, hand):
    # Bipartite same-lane senders have no incoming payment during their
    # issuing phase. Each individual coordinated row is the solo three-unit row.
    emitters = {u for u, v in edges}
    paid = Counter()
    received = Counter()
    for s, tape in words.items():
        h = int(s)
        codes = [b & 7 for b in bytes.fromhex(tape)]
        assert all(b >> 3 == 31 for b in bytes.fromhex(tape))
        if h in emitters:
            assert codes == [(hand[h] + i) % 3 for i in range(3)]
            for k in codes:
                paid[h, sites[h]["near"][k]] += 1
        else:
            assert all(3 <= k < 6 for k in codes)
            for k in codes:
                received[sites[h]["priority"][k - 3], h] += 1
    assert paid == received and all(v == 1 for v in paid.values())
    assert {edge for edge in paid if edge[1] not in ball} == set(edges)


def hist(w, h):
    return Counter(bytes.fromhex(w.get(str(h), "")))


def check(ann):
    sites, balls = apparatus(ann)
    probe = load(HERE / "probe-books.json.gz")
    openings = probe["openings"]
    prior = load(ann / "books.json.gz")
    minball = sorted(balls[3][0])
    blind = sorted(set(minball) - {0, 3, 4, 6, 9})
    assert len(minball) == 20
    summary = {}
    portmap = {}
    balanced = {}
    native_count = 0
    for r in (3, 4, 5):
        region, edges = balls[r]
        inners = sorted(set(a for a, b in edges))
        assert all((a in region and b not in region) for a, b in edges)
        balanced[r] = dict(
            inner=len(inners), doors=len(edges), catchers=len(set(b for a, b in edges))
        )
    for seed in (1500, 1502):
        base = openings[str(seed)]["initialHands"]
        cases = prior[str(seed)]["arms"]
        for b in range(8):
            arms = [source_hands(base, cases[f"{b}/{d}"]) for d in (0, 3)]
            row = {}
            native_exits = {}
            for j, donor in enumerate((0, 3)):
                exp = probe["cases"][f"{seed}/{b}/{donor}"]
                out = {}
                for h in minball:
                    sensed, path = decode_walk(h, exp["walks"][str(h)], sites, balls)
                    assert path == exit_trace(h, arms[j], sites, balls[5][0])
                    out[h] = sensed
                    native_count += 1
                native_exits[donor] = out
                for r in (3, 4, 5):
                    ball, edges = balls[r]
                    read_turn(exp["turns"][str(r)], sites, ball, edges, arms[j])
            for r in (3, 4, 5):
                exits = [
                    {h: native_exits[donor][h][r] for h in minball} for donor in (0, 3)
                ]
                row[r] = {
                    label: measure(exits, m, coarse)
                    for label, m, coarse in (
                        ("ports20", minball, False),
                        ("catchers20", minball, True),
                        ("offDonorPorts", blind, False),
                    )
                }
                portmap[f"{seed}/{b}/{r}"] = exits
            summary[f"{seed}/{b}"] = row
    assert native_count == 640
    detector = run_path(str(ann / "read.py"))
    kit = run_path(str(ann.parent / "read.py"))
    background = {}
    for seed in (1500, 1502):
        arms = prior[str(seed)]["arms"]
        for donor in (0, 3):
            a, b = [arms[f"{v}/{donor}"] for v in (5, 7)]
            assert all(hist(a, h) == hist(b, h) for h in balls[5][0])
            rim = {v for _, v in balls[5][1]}
            assert {v for v in rim if hist(a, v) != hist(b, v)} == {4}
            old, new = hist(a, 4), hist(b, 4)
            assert (
                not old - new
                and sum((new - old).values()) == 1
                and next(iter(new - old)) % 8 < 3
            )
            # Equality of all compact probe books is stronger than equality of exit counts.
            assert (
                probe["cases"][f"{seed}/5/{donor}"]
                == probe["cases"][f"{seed}/7/{donor}"]
            )
        for value in (5, 7):
            pair = [detector["decode"](arms[f"{value}/{d}"]) for d in (0, 3)]
            survey = detector["compare"](pair, sites, balls, (3, 4, 5), kit)
            background[f"{seed}/{value}"] = [
                int(r["sharedBit"]) for r in survey["cuts"]
            ]
        for r in (3, 4, 5):
            assert portmap[f"{seed}/5/{r}"] == portmap[f"{seed}/7/{r}"]
    assert background == {
        "1500/5": [0, 0, 1],
        "1500/7": [0, 1, 0],
        "1502/5": [1, 1, 1],
        "1502/7": [1, 1, 1],
    }
    assert [balanced[r]["doors"] for r in (3, 4, 5)] == [18, 27, 33]
    assert [balanced[r]["inner"] for r in (3, 4, 5)] == [10, 15, 20]
    examples = {
        f"{s}/{r}": [row[21] for row in portmap[f"{s}/7/{r}"]]
        for s in (1500, 1502)
        for r in (3, 4, 5)
    }
    assert examples["1500/4"] == [(54, 75), (6, 17)]
    return dict(
        exampleLaunch21=examples,
        ensembles=summary,
        activeTurns=balanced,
        alphabet20=minball,
        offDonorAlphabet=blind,
        originalJournalBits=background,
    ), portmap


if __name__ == "__main__":
    a = ArgumentParser(description=__doc__)
    a.add_argument("--area", type=Path)
    a.add_argument("--record", action="store_true")
    o = a.parse_args()
    if not __debug__:
        a.error("Enable assertions.")
    ann = o.area or next(p for p in HERE.parents if p.name == "annular_balance")
    z, _ = check(ann.resolve())
    print(
        "Checked 640 native first-exit flights, 96 rim calibrations and the indistinguishable background pair."
    )
    raw = json.dumps(z, sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if o.record:
        dest.write_text(raw)
    assert dest.read_text() == raw
