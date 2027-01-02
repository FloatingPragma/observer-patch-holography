"""Audit the grant reversals from ordered payments and native reports."""

from hashlib import sha256
from itertools import product
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "audit.py"))
R = run_path(str(HERE.parent / "survey" / "radar.py"))
D = run_path(str(HERE / "detector.py"))
SHA = "df5886862a7afc665bd3efa9a6596e8c6c71f464fc189713592f1f051f1dc219"
PAIR = (4, 19)
CUTS = (98, 92)
PERIODS = (99, 93)
CYCLE = (1, 4, 17, 26, 37, 30, 19, 10)
CODES = ["".join(c) for c in product("AB", repeat=3)]+["ABBABAABBAAB"]


def load():
    raw = lzma.decompress((HERE / "opposed.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def route(data, words, source):
    """Trace one admitted unit using every original receipt on its way."""
    next_byte = [iter(w) for w in words]
    trail = []
    u = source
    while u != data["sink"]:
        issue = next(next_byte[u])
        assert issue % 8 < 3
        v = data["graph"][u][issue % 8]
        if v != data["sink"]:
            credit = next(next_byte[v])
            assert credit % 8 == 3+data["intake"][v].index(u)
            assert credit//8 == issue//8
        trail.append(u)
        u = v
    assert all(next(it, None) is None for it in next_byte)
    return trail


def parts(words, cuts, opening):
    assert all(w.startswith(a) for w, a in zip(words, opening, strict=True))
    previous = list(map(len, opening))
    for ends in cuts:
        assert all(x <= y <= len(w) for x, y, w in zip(previous, ends, words, strict=True))
        yield [w[x:y] for x, y, w in zip(previous, ends, words, strict=True)]
        previous = ends
    assert previous == list(map(len, words))


def block(data, prior, pieces, letter):
    first, second, fill = pieces
    sources = (1, 37) if letter == "A" else (37, 1)
    left = route(data, first, sources[0])
    right = route(data, second, sources[1])
    shift = CYCLE.index(sources[0])
    assert tuple(left[:8]) == CYCLE[shift:]+CYCLE[:shift]
    assert (len(left), len(right)) == ((33, 86) if letter == "A" else (9, 110))
    assert right[-1] == 34 and left[-1] == 37
    assert len(first[19]) == (4 if letter == "A" else 2)
    words = [a+b+c for a, b, c in zip(first, second, fill, strict=True)]
    A["match"](data, words)
    A["match"](data, fill, deposits={u: 3-int(u in sources) for u in range(38)})
    for old, new in zip(prior, words, strict=True):
        last = next(z % 8 for z in reversed(old) if z % 8 < 3)
        issues = [z % 8 for z in new if z % 8 < 3]
        assert issues[0] == (last+1) % 3 and issues[-1] == last
        assert all(z//8 == 31 for z in new)
    assert tuple(D["credits"](words[u]) for u in PAIR) == PERIODS
    return words


def detect(words, columns):
    guesses = []
    for i, u in enumerate(PAIR):
        guesses.append(D["decode"](words[u], columns[i], CUTS[i], CUTS[1-i],
                                   PERIODS[i], PERIODS[1-i], i == 0))
    assert guesses[0] == guesses[1]
    return guesses[0]


def verify(data, flip):
    assert data["law"] == "level_indexed_repair/0.1"
    assert data["options"] == dict(level=0, seed=63452, stock=4,
                                  placement=1, reverse_priority=flip)
    assert data["names"] == [[str(u//2), u % 2] for u in range(38)]
    opening = A["tape"](data)
    A["match"](data, opening)
    assert tuple(D["credits"](opening[u]) for u in PAIR) == CUTS
    assert all(w[-1]//8 == 31 for w in opening)
    trials = data["trials"]
    assert [t["code"] for t in trials] == CODES
    total = 0
    templates = {}
    for trial in trials:
        words = A["tape"](trial)
        columns = trial["columns"]
        guess = detect(words, columns)
        dates = D["check_dates"](columns)
        assert guess == trial["code"]
        pieces = list(parts(words, trial["cuts"], opening))
        assert len(pieces) == 3*len(guess)
        prior = opening
        for k, letter in enumerate(guess):
            x, y = [a+k*b for a, b in zip(CUTS, PERIODS, strict=True)]
            assert (columns[0][x]-y, columns[1][y]-x) == (
                (-2, 1) if letter == "A" else (1, 0))
            assert (dates[0][x] < dates[1][y]) == (letter == "A")
            triple = pieces[3*k:3*k+3]
            prior = block(data, prior, triple, letter)
            assert templates.setdefault(letter, triple) == triple
        # Audit all entries independently, including prior marks crossing a cut.
        _, rebuilt = R["columns"](data, words)
        for i, u in enumerate(PAIR):
            assert [row[PAIR[1-i]] for row in rebuilt[u][1:]] == columns[i]
            total += len(columns[i])
    for u in range(38):
        # Includes full journal expansions with the single named field removed.
        for key in ("tape", "ordinary"):
            variants = {t[key][u] for t in trials[:8]}
            assert len(variants) == (8 if u in (1, 37) else 1)
        if u not in (1, 37):
            assert templates["A"][0][u]+templates["A"][1][u] == (
                templates["B"][0][u]+templates["B"][1][u])
    assert templates["A"][2] == templates["B"][2]
    return total, templates


def check():
    total = 0
    for flip, data in zip((False, True), load(), strict=True):
        n, _ = verify(data, flip)
        total += n
        print("reversed priority", flip, "reports", n)
    print("native reports", total)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
