"""Native source removal and dated first-arrival chains on the default opening."""

from collections import deque
from pathlib import Path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import Cut, Settlement, prepare  # noqa: E402

BITS = (1, 2, 4, 8, 16)
KINDS = ("local", "quietRim", "globalOne")


def name(op, u):
    return str(2 * int(op.names[u // 2]) + u % 2)


def census(bank):
    op = bank.a
    count = {k: {"windows": 0, "A": [0] * 5, "B": [0] * 5, "new": 0} for k in KINDS}
    examples = {}

    def cut():
        return Cut.read(bank), bank.mask.copy()

    history = deque([cut()], maxlen=5)
    while not bank.settled:
        bank.advance(limit=1)
        history.append(cut())
        if len(history) < 5:
            continue
        c, f, g, h, k = [x[0] for x in history]
        j = np.flatnonzero(
            (c.stock[:-1] == 2)
            & (f.debit[:-1] == c.debit[:-1] + 1)
            & (k.debit[:-1] == c.debit[:-1] + 2)
            & (k.credit[:-1] == c.credit[:-1] + 2)
        )
        a, b = op.near[j, c.hand[j]], op.near[j, (c.hand[j] + 1) % 3]
        ok = (
            (a != b)
            & (g.debit[a] == f.debit[a] + 1)
            & (h.debit[j] == g.debit[j] + 1)
            & (k.debit[b] == h.debit[b] + 1)
        )
        for v in (a, b):
            ok &= (
                (v != op.sink)
                & (c.stock[v] == 1)
                & (k.debit[v] == c.debit[v] + 1)
                & (k.credit[v] == c.credit[v] + 1)
                & (op.near[v, c.hand[v]] == j)
            )
        for J, A, B in zip(j[ok].tolist(), a[ok].tolist(), b[ok].tolist()):
            core = (J, A, B)
            before, after = history[0][1], history[-1][1]
            diffs = [int(after[v]) & ~int(before[v]) for v in (A, B)]
            rim = {int(v) for u in core for v in op.near[u]} - set(core) - {op.sink}
            quiet = all(
                k.credit[v] == c.credit[v] and k.debit[v] == c.debit[v] for v in rim
            )
            last = c.stock[-1] + int(op.active.sum()) + 1 == int(op.stock.sum())
            for kind, meets in zip(KINDS, (True, quiet, last), strict=True):
                if not meets:
                    continue
                item = count[kind]
                item["windows"] += 1
                item["new"] += int(any(diffs))
                for v, d in zip(("A", "B"), diffs, strict=True):
                    for i, bit in enumerate(BITS):
                        item[v][i] += int(bool(d & bit))
                which = kind + (f"/new/{item['new']}" if any(diffs) else "/old")
                if which not in examples:
                    examples[which] = (core, c, k, int(bank.progress[0]))
    return count, examples


def page(bank, u, n, start=0):
    op = bank.a
    return {
        "name": name(op, u),
        "out": [None if v == op.sink else name(op, int(v)) for v in op.near[u]],
        "in": [None if v < 0 else name(op, int(v)) for v in op.priority[u]],
        "raw": bank.words(u)[:n].tobytes().hex(),
        "cut": start,
    }


def first_arrivals(bank):
    op = bank.a
    learned = [{} for _ in BITS]
    edges = [{} for _ in BITS]
    for u in np.flatnonzero(op.active).tolist():
        words = bank.words(u)
        contacts = words & 7
        for i, bit in enumerate(BITS):
            if op.mask[u] & bit:
                continue
            seen = np.flatnonzero(words & (bit << 3))
            if not len(seen):
                continue
            s = int(seen[0])
            side = int(contacts[s])
            assert 3 <= side < 6
            parent = int(op.priority[u, side - 3])
            learned[i][u] = parent
            edges[i][u] = s, int(np.count_nonzero(contacts[:s] == side))

    best = None
    for i, pred in enumerate(learned):
        source = op.sources[i]
        for u in pred:
            chain = [u]
            while chain[-1] != source:
                chain.append(pred[chain[-1]])
                assert len(chain) <= len(pred) + 1
            key = (-len(chain), int(name(op, u)), BITS[i])
            if best is None or key < best[0]:
                best = key, i, chain[::-1]
    assert best
    _, i, chain = best
    bit = BITS[i]
    enrolled = {u: 0 for u in chain}
    for a, v in zip(chain, chain[1:]):
        s, idx = edges[i][v]
        side = int(np.flatnonzero(op.near[a] == v)[0])
        sent = bank.words(a)
        d = int(np.flatnonzero((sent & 7) == side)[idx])
        assert sent[d] >> 3 == bank.words(v)[s] >> 3 and sent[d] & (bit << 3)
        enrolled[a] = max(enrolled[a], d + 1)
        enrolled[v] = max(enrolled[v], s + 1)
    return (
        {
            "bit": bit,
            "path": [name(op, u) for u in chain],
            "pages": [page(bank, u, enrolled[u]) for u in chain],
        },
        [len(p) for p in learned],
    )


def run(level):
    bank = Settlement(prepare(level))
    count, examples = census(bank)
    op = bank.a
    result = {
        "sources": [name(op, u) for u in op.sources],
        "windows": count,
        "examples": {},
    }
    for key, (core, c, k, _) in examples.items():
        result["examples"][key] = [
            page(bank, u, int(k.credit[u] + k.debit[u]), int(c.credit[u] + c.debit[u]))
            for u in core
        ]
    if level == 202:
        chosen = {
            key: row for key, row in examples.items() if key.startswith("local/new/")
        }
        sites = sorted(
            set(op.sources) | {u for core, *_ in chosen.values() for u in core}
        )
        ends = {key: row[3] for key, row in chosen.items()}
        early = Settlement(prepare(level))
        lengths = [[0] * len(sites)]
        for t in range(1, max(ends.values()) + 1):
            early.advance(limit=1)
            assert early.progress[0] == t
            lengths.append((early.credit[sites] + early.debit[sites]).tolist())
        per_service = np.diff(np.array(lengths), axis=0).T
        result["timing"] = {
            "ends": ends,
            "increments": {
                name(op, u): bytes(map(int, lens)).hex()
                for u, lens in zip(sites, per_service, strict=True)
            },
            "sourceFirst": {name(op, u): int(early.words(u)[0]) for u in op.sources},
        }
    result["chain"], firsts = first_arrivals(bank)
    result["receivers"] = firsts
    result["issues"] = int(bank.debit.sum())
    print(level, count, "chain", len(result["chain"]["path"]) - 1, flush=True)
    for i, bit in enumerate(BITS):
        muted = prepare(level)
        assert np.array_equal(muted.mask, op.mask)
        muted.mask[muted.sources[i]] = 0
        other = Settlement(muted).advance()
        for k in ("stock", "hand", "sent", "credit", "debit", "start"):
            assert np.array_equal(getattr(bank, k), getattr(other, k))
        assert np.array_equal(bank.tape & (255 ^ (bit << 3)), other.tape)
        sites = set()
        for pages in result["examples"].values():
            for row in pages:
                sites.add((row["name"], len(row["raw"]) // 2))
        if bit == result["chain"]["bit"]:
            for row in result["chain"]["pages"]:
                sites.add((row["name"], len(row["raw"]) // 2))
        lookup = {name(op, u): u for u in np.flatnonzero(op.active).tolist()}
        result.setdefault("controls", {})[str(bit)] = {
            f"{u}/{n}": other.words(lookup[u])[:n].tobytes().hex()
            for u, n in sorted(sites)
        }
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    result = {str(level): run(level) for level in (0, 1, 202)}
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
