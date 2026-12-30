"""Follow fresh local choices and separate their receipts from the grant response."""

from collections import deque
from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from engine import Settlement  # noqa: E402
from opening import prepare, _geometry  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402

SEED = 87491
BITS = (0, 8, 16)


def distances(graph, source):
    d = {source: 0}
    visit = deque([source])
    while visit:
        u = visit.popleft()
        for raw in graph[u]:
            v = int(raw)
            if 0 <= v < len(graph) and v not in d:
                d[v] = d[u] + 1
                visit.append(v)
    return d


def digest(b, low_only):
    s = sha256()
    for i in range(0, len(b.tape), 4_000_000):
        a = b.tape[i : i + 4_000_000]
        s.update((a % 8 if low_only else a).tobytes())
    return s.hexdigest()


def causal_route(b, bit, firsts, receiver, offset):
    steps = []
    seen = set()
    v = receiver
    while v != 0:
        i = firsts[v]
        assert i is not None and v not in seen
        seen.add(v)
        wd = b.words(v)
        op = int(wd[i]) % 8
        assert 3 <= op < 6 and wd[i] // 8 & bit
        u = int(b.priority[v, op - 3])
        assert 0 <= u < b.a.sink
        port = list(b.near[u]).index(v)
        occurrence = int(np.count_nonzero(wd[: i + 1] % 8 == op))
        j = int(np.flatnonzero(b.words(u) % 8 == port)[occurrence - 1])
        assert int(b.words(u)[j]) // 8 == int(wd[i]) // 8
        assert j >= (offset if u == 0 else firsts[u] + 1)
        steps.append([u, j + 1, v, i + 1])
        v = u
    return list(reversed(steps))


def snapshot(b, bit, start, targets):
    firsts = {}
    cuts = [None] * b.a.sink
    for u in range(b.a.sink):
        if not b.a.active[u] or not bit:
            continue
        words = b.words(u)
        offset = int(start[u])
        after = words[offset:]
        hits = np.flatnonzero(((after // 8) & bit) != 0)
        if not len(hits):
            continue
        pos = offset + int(hits[0])
        if u == 0:
            continue
        assert words[pos] % 8 >= 3
        firsts[u] = pos
        cuts[u] = [pos + 1, int(np.count_nonzero((words[: pos + 1] % 8) >= 3))]
    paths = {}
    for u in targets:
        if u in firsts:
            paths[str(u)] = causal_route(b, bit, firsts, u, int(start[0]))
    return cuts, paths


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    ordinary = prepare(5, placement=1, seed=SEED, stock=4)
    assert ordinary.names == list(range(20 * 4**5))
    mask = ordinary.mask.copy()
    mask &= 7
    base = replace(ordinary, mask=mask)
    assert list(np.flatnonzero(ordinary.mask != mask)) == sorted(ordinary.sources[-2:])
    geo = distances(_geometry(5)[1], 0)
    work = distances(base.near[:-1], 0)
    far = max(geo[u // 2] for u in work)
    targets = [min(u for u in work if geo[u // 2] == d) for d in (96, far)]
    print(
        "Geometry-selected targets",
        targets,
        "distances",
        [geo[u // 2] for u in targets],
        flush=True,
    )
    b = Settlement(ordinary).advance()
    oldpaid = b.sent.copy()
    credit = b.credit.copy()
    past_count = digest(b, True)
    del b
    funds = ordinary.stock.copy()
    funds[0] += 1
    plus = Settlement(replace(ordinary, stock=funds)).advance()
    delta = (plus.credit - credit)[:-1]
    assert np.all(delta >= 0)
    totals_plus = plus.sent.copy()
    del plus
    full = {}
    select = set(targets) | {0}
    prefix = None
    results = {}
    for bit in BITS:
        run = Settlement(base)
        while not run.credit[0]:
            run.advance(limit=1)
        start = run.credit + run.debit
        source = run.words(0).tobytes().hex()
        assert not (run.mask & 24).any()
        if prefix is None:
            prefix = source
        assert prefix == source
        run.mask[0] |= bit
        run.advance()
        assert np.array_equal(run.credit, credit) and np.array_equal(run.sent, oldpaid)
        assert digest(run, True) == past_count
        cuts, paths = snapshot(run, bit, start, targets)
        if bit:
            previous = results.get("firsts")
            if previous is not None:
                assert previous == cuts
            results["firsts"] = cuts
        if bit == 8:
            for path in paths.values():
                for u, j, v, i in path:
                    select.update([u, v])
        full[str(bit)] = dict(
            paths=paths,
            books={str(u): run.words(u).tobytes().hex() for u in select},
            source_cut=dict(
                credit=int(sum(w % 8 >= 3 for w in bytes.fromhex(source))),
                debit=int(sum(w % 8 < 3 for w in bytes.fromhex(source))),
                book=source,
            ),
        )
        if not bit:
            # Marking a cleared site without new funds cannot issue a job.
            saved = run
        print("early", bit, len([v for v in cuts if v]), flush=True)
        del run
    late = {}
    settle = saved.credit + saved.debit
    for bit in (8, 16):
        bank = reserve(saved, [0])
        bank.mask[0] |= bit
        # No funding admitted yet. Reopen ordinary service and check that both
        # lanes clear with no new job; no output from the freshly marked source.
        bank.progress[1] = 0
        bank.advance()
        assert bank.settled and np.array_equal(bank.credit + bank.debit, settle)
        advance_reserved(bank, [0])
        assert bank.settled and np.array_equal(bank.sent, totals_plus)
        assert np.array_equal(bank.credit[:-1] - credit[:-1], delta)
        cuts, paths = snapshot(bank, bit, settle, targets)
        trace = {
            str(u): bank.words(int(u))[settle[u] :].tobytes().hex()
            for u in np.flatnonzero(bank.credit + bank.debit != settle)
        }
        late[str(bit)] = dict(
            books=trace, paths=paths, receivers=sum(c is not None for c in cuts)
        )
        del bank
    schema = dict(
        targets=targets,
        far=far,
        sources=ordinary.sources,
        mask=ordinary.mask[ordinary.sources].tolist(),
        windows=full,
        late=late,
        grants=delta.tolist(),
        initial=base.hand[:-1].tolist(),
        firsts=results["firsts"],
        mechanical_sha256=past_count,
        ordinary_issues=int(oldpaid.sum()),
        rooted_u=int(base.near[0, 0]),
        level=5,
        seed=SEED,
    )
    # The withheld source run predates readout of the held paths. Capture those
    # reporters' complete blank journals now, retaining their actual opening labels.
    schema["windows"]["0"]["books"] = {
        str(u): saved.words(u).tobytes().hex() for u in select
    }
    raw = json.dumps(schema, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "One grant",
        int(delta.sum()),
        "affected registers",
        int(np.count_nonzero(delta)),
        "work reach",
        max(geo[u // 2] for u in np.flatnonzero(delta)),
        "late settled receivers",
        late["8"]["receivers"],
        flush=True,
    )


if __name__ == "__main__":
    main()
