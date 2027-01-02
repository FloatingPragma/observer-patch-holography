"""Change donor funding on its own outgoing count after the probe at W."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "whole" / "acquire.py"))
reserve, advance = A["reserve"], A["advance_reserved"]
W = 35


def opening(flip):
    return A["Settlement"](
        A["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=flip)
    ).advance()


def trial(parent, t, a, b, reverse=False, sent=0, stop=False):
    bank = reserve(parent, {0: 96 + a, 1: 96 + b, 25: 1, 3: 1, W: 3})

    def dates():
        return (bank.credit[:38] + bank.debit[:38]).tolist()

    def pages(old):
        return [bank.words(u)[k:].tobytes().hex() for u, k in enumerate(old)]

    def until(values, limit):
        while values() < limit:
            assert not bank.settled
            advance(bank, limit=1, reverse=reverse)
        assert values() == limit

    before = dates()
    for u in (25, 3):
        advance(bank, [u], reverse=reverse)
        assert bank.settled
    prep, start = pages(before), dates()
    w0, d0 = int(bank.credit[W]), bank.debit[:2].tolist()
    advance(bank, {0: 96, 1: 96}, limit=0)
    d_w = int(bank.debit[W])
    if sent:
        until(lambda: int(bank.debit[W]) - d_w, t)
    else:
        until(lambda: int(bank.credit[W]) - w0, t)
    probe = dates()
    assert probe[W] - start[W] == 2 * t - 1 + sent
    advance(bank, {W: 3}, limit=0)
    additions = []
    for u, dose in enumerate((a, b)):
        until(lambda: int(bank.debit[u]) - d0[u], 300)
        additions.append(dates())
        if dose:
            advance(bank, {u: dose}, limit=0)
    if stop:
        until(lambda: int(bank.credit[W]) - w0, 88)
        assert not bank.remaining
        keep = (0, 1, 11, 13, 14, 15, 21, 22, 28, 31, W)
        return [pages(start)[u] for u in keep]
    advance(bank, reverse=reverse)
    assert bank.settled and not bank.remaining
    assert bank.stock[:38].tolist() == [1] * 38
    assert bank.stock[parent.a.sink] - parent.stock[parent.a.sink] == 197 + a + b
    cuts = [[x - y for x, y in zip(z, start, strict=True)] for z in (probe, *additions)]
    return prep, cuts, pages(start)


def cases():
    # All marked contacts and the interventions reached after a wait.
    for j in range(25):
        for a, b in ((0, 0), (1, 0), (0, 1), (1, 1), (6, 6)):
            yield j, a, b
    for j in range(25, 35):
        if j % 2 == 0 or j <= 27:
            for a in (0, 6):
                yield j, a, a
    for j in (24, 25, 26, 27, 28, 30, 32, 34):
        yield j, 12, 12


def collect():
    dictionary, rows = {}, []
    for flip in (False, True):
        parent = opening(flip)
        for j, a, b in cases():
            t, sent = 25 + j // 2, j % 2
            sample = trial(parent, t, a, b, False, sent)
            assert sample == trial(parent, t, a, b, True, sent)
            prep, cuts, release = sample
            records = [
                [dictionary.setdefault(w, len(dictionary)) for w in pages]
                for pages in (prep, release)
            ]
            rows.append([flip, j, a, b, cuts, *records])
        print("Reversed", flip, "cumulative cases", len(rows), flush=True)
    return json.dumps([list(dictionary), rows], separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent file.")
    raw = collect()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert raw == decompress(file.read_bytes())
    print("Uncompressed SHA-256", sha256(raw).hexdigest())
