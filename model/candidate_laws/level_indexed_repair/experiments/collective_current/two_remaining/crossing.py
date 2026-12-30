"""Read the branch intervention from receipts and verify both sides of each transfer."""

import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
trial = run_path(str(HERE / "crossing_run.py"))
ledger = run_path(str(HERE / "gap_transfer.py"))
contacts = trial["region"]["contacts"]
DIGEST = "06fbd72dd1543713b34240971bb42d8898e02e9b00ef1e32bbd321a4f54cb53f"


def archive():
    raw = gzip.decompress(trial["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return {int(k): v for k, v in json.loads(raw).items()}


def outside(z, start, words):
    """Only Z's own journal. Ignore issues and count payers between them."""
    priority = sorted(contacts(z))
    credit, blocks = 0, []
    for incoming, group in groupby(bytes.fromhex(words), lambda w: w >= 3):
        if incoming:
            slots = list(group)
            assert slots == sorted(set(slots)) and max(slots) < 6
            if credit >= start:
                assert blocks or credit == start
                blocks.append(tuple(priority[w - 3] for w in slots))
                if len(blocks) == 2:
                    return tuple(blocks)
            credit += len(slots)
    raise ValueError("Incomplete outside reading")


def locate(book, credit):
    return next(i for i, t in enumerate(book.intakes) if t.credit == credit)


def delivery(books, u, i, v):
    """Follow one directed ordinal through the two separately supplied books."""
    n = dict(books[u].dispatch[i])[v]
    assert books[u].paid[v][n - 1] == i
    j = books[v].received[u][n - 1]
    assert (u, n) in books[v].intakes[j].tickets
    return j


def payers(book, i):
    return {v for v, _ in book.intakes[i].tickets}


def journals(seed, key, words):
    y, d, e, z, cd, ce, cy, cz = trial["CASES"][seed]
    funds = {u: (credit, key.count(label)) for u, label, credit in
             ((d, "D", cd), (e, "E", ce), (y, "Y", cy)) if label in key}
    books = {}
    for name, tape in words.items():
        u = int(name)
        near = contacts(u)
        assert min(near) >= 0 and max(bytes.fromhex(tape)) < 6
        site = near, sorted(near), tape
        books[u] = ledger["reader"]["Book"](site, after_intake=funds.get(u))
    assert set(books) == {d, e, y, z, *contacts(z)}
    for u, b in books.items():
        for v in set(b.near).intersection(books):
            assert len(b.paid[v]) == len(books[v].received[u])

    return books


def verify(seed, key, words):
    y, d, e, z, cd, ce, cy, cz = trial["CASES"][seed]
    observed = outside(z, cz, words[str(z)])
    books = journals(seed, key, words)
    k = locate(books[z], cz)
    j = delivery(books, z, k, y)
    assert books[y].intakes[j - 1].credit == cy - 1
    assert books[y].intakes[j].reserve == (2 if seed == 83403 else 0)
    assert books[y].intakes[j].credit == cy + int("D" in key) + int("E" in key)
    assert delivery(books, z, k + 1, y) == j + 1
    for v, label, credit in ((d, "D", cd), (e, "E", ce)):
        b = books[v]
        i = locate(b, credit)
        tick = b.intakes[i]
        assert len(tick.tickets) == 2 and tick.reserve == 0 and tick.last == y
        assert set(b.near) - {y} <= payers(b, i + 1)
        for t in (0, 1):
            sent = y in dict(b.dispatch[i + t])
            assert sent == (v in payers(books[y], j + t))
            if sent:
                assert delivery(books, v, i + t, y) == j + t
        assert (v in payers(books[y], j)) == (label in key)
        answer = v in dict(books[y].dispatch[j])
        if answer:
            assert delivery(books, y, j, v) == i + 1
        assert answer == (y in payers(b, i + 1))
        assert (v in payers(books[y], j + 1)) == (label not in key or answer)

    for t, block in enumerate(observed):
        assert set(block) == payers(books[z], k + 1 + t)
        assert set(contacts(z)) - {y} <= set(block)
        assert (y in block) == (z in dict(books[y].dispatch[j + t]))
        if y in block:
            assert delivery(books, y, j + t, z) == k + 1 + t
    return (tuple(books[y].dispatch[j]), len(books[y].intakes[j + 1].tickets),
            tuple(map(len, observed)))


def comparison(seed, row, ordinary):
    assert set(row["copies"]) == set(trial["SETTINGS"])
    results = {}
    for key, suffix in row["copies"].items():
        assert suffix.keys() == row["head"].keys()
        words = {u: s + suffix[u] for u, s in row["head"].items()}
        if key == "none":
            assert all(ordinary[u].startswith(w) for u, w in words.items())
        results[key] = verify(seed, key, words)
    assert results["D"][0] == results["E"][0] == results["Y"][0]
    assert results["DE"][0] == results["YY"][0]
    return {k: (n, *counts) for k, (_, n, counts) in results.items()}


def contrasts(results):
    a, d, e, de, y, yy = [results[k] for k in trial["SETTINGS"]]
    return tuple((w - u - v + t, s - 2 * r + t)
                 for t, u, v, w, r, s in zip(a, d, e, de, y, yy, strict=True))


def audit():
    samples = archive()
    assert samples.keys() == trial["CASES"].keys()
    results = {}
    with gzip.open(trial["physical"]["FILE"], "rb") as f:
        for seed, _, _, raw in map(json.loads, f):
            if seed in samples:
                ordinary = {u: s + t for u, (s, t) in raw.items()}
                results[seed] = comparison(seed, samples[seed], ordinary)
    assert results.keys() == samples.keys()
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for seed, results in audit().items():
        print(seed, results, contrasts(results))
