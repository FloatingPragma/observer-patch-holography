"""Two local reply counts and the compensating work in the bypass."""

from collections import Counter
import gzip
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "read.py"))
runs = run_path(str(HERE / "routes.py"))
PATH, CREDITS = runs["PATH"], runs["CREDITS"]


def missing(a, u, paid):
    unpaid = set(a.near[u]) - set(paid)
    assert len(unpaid) <= 1
    return int(unpaid.pop()) if unpaid else None


def local(book, credit):
    """What one detector can read without the graph or trial identity."""
    cut = 2 * credit + 3
    assert sum((w & 7) >= 3 for w in book[:cut]) == credit
    code = ""
    for _ in range(2):
        n = 0
        while book[cut+n] & 7 >= 3:
            n += 1
        assert n in (2, 3)
        assert all(w & 7 < 3 for w in book[cut+n:cut+2*n])
        cut += 2 * n
        code += str(n)
        if n == 2:
            break
    return code


def observe(a, books):
    """Read the three positive records around each branch with the trial hidden."""
    codes = [local(books[u], c) for u, c in zip(PATH, CREDITS, strict=True)]
    first, use = reader["measure"](a, books, PATH, CREDITS)
    assert all(str(len(p)) == code[0] for (p, _), code in zip(first, codes, strict=True))
    second = []
    if all(len(code) == 2 for code in codes):
        second, extra = reader["measure"](a, books, PATH, [c + 3 for c in CREDITS])
        use = {u: max(use[u], extra[u]) for u in use}
        assert all(str(len(p)) == code[1] for (p, _), code in zip(second, codes, strict=True))
    else:
        assert all(code == "2" for code in codes)

    events, links = {}, {}
    for u, cut in ((7134, 837), (7129, 840), (7131, 840), (7106, 843), (6725, 846)):
        payers, jobs, links[u] = reader["volley"](a, books, u, cut, use)
        events[u] = (missing(a, u, payers), missing(a, u, jobs))
        if u == 7129:
            stop = cut + len(payers) + len(jobs)
            earned = sum((w & 7) >= 3 for w in books[u][:stop])
            spare = int(a.stock[u]) - 1 + 2 * earned - stop
    assert links[7134][7133] == (833, 835)
    assert links[7134][7129] == links[7134][7131] == (837, 840)
    assert links[7129][7106] == (840, 843)
    assert links[7106][6725] == (843, 846)
    return (" ".join(codes), spare), use, events, first, second


def check(raw):
    results, use_by_design, prefixes = {}, {}, {}
    for design, a, books in runs["unpack"](raw):
        case, skip, reverse = design
        result, use, events, first, second = observe(a, books)
        pulse = skip == 7134
        turned = case in ("turn", "spare", "through", "away")
        receiver = 7129 if turned else 7131 if case == "other" else 7133
        assert events[7134] == ((7133, receiver) if pulse else (None, None))
        assert events[7131] == (7134 if pulse and receiver == 7131 else None, None)
        transit = pulse and case in ("through", "away")
        assert events[7129] == (7134 if pulse and turned else None, 7106 if transit else None)
        assert events[7106] == ((7129, 7111 if case == "through" else 6725)
                                if transit else (None, None))
        assert events[6725][0] == (7106 if pulse and case == "away" else None)
        assert result[1] == max(0, int(a.stock[7129]) - 1 - int(pulse and turned))

        for i, (payers, jobs) in enumerate(first):
            u = PATH[i]
            v = PATH[i-1] if i else 7133
            assert missing(a, u, payers) == (v if skip == 7108 else None)
            if i + 1 < len(PATH):
                assert (PATH[i+1] not in jobs) == (skip == 7108)
        assert len(second) == (0 if skip == 7108 else len(PATH))
        for i, (payers, jobs) in enumerate(second):
            u = PATH[i]
            via = PATH[i-1] if i else 7133
            if case == "through" and u == 7111:
                via = 7106
            late = pulse and (case in ("original", "return") or (case == "through" and i > 0))
            assert missing(a, u, payers) == (via if late else None)
            if i + 1 < len(PATH):
                assert (PATH[i+1] not in jobs) == late
            if pulse and case in ("original", "return", "through") and i >= 2:
                end = 2 * (CREDITS[i] + 3) + 3 + len(payers) + len(jobs)
                prefix = bytes(w & 7 for w in books[u][:end])
                assert prefixes.setdefault((reverse, u), prefix) == prefix
        results[design] = result
        use_by_design[design] = use
    return results, use_by_design


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    results, uses = check(gzip.decompress(runs["ARCHIVE"].read_bytes()))
    print(len(results), Counter(code for code, _ in results.values()))
    for (name, skip, reverse), result in results.items():
        if skip == 7134 and not reverse:
            print(name, result)
