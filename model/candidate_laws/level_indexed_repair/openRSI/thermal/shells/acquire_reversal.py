"""Native two-episode acquisition and door restoration. See REVERSALS.md."""

from collections import Counter, deque
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A, B, R = 1348, 1128, 1235
F, G = 1140, 1021


def restoration(links):
    # Compute a whole-turn schedule dominating the two grants, with two
    # more forced at 732 so that neither observer requires direct funding.
    demand = Counter([F, G, 732, 732])
    owed = demand.copy()
    k = Counter()
    pending = deque(demand)
    while pending:
        u = pending.popleft()
        assert owed[u] > 0
        k[u] += 1
        owed[u] -= 3
        for v in links[u]:
            if v in links:
                owed[v] += 1
                if owed[v] == 1:
                    pending.append(v)
    add = {u: 3 * k[u] - sum(k[v] for v in links[u]) - int(u in (F, G)) for u in links}
    assert min(add.values()) == 0 and add[A] == add[B] == 0 and add[732] >= 2
    return {u: n for u, n in add.items() if n}, k


def capture():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    law = run_path(str(HERE / "radial.py"))
    match = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    sink, links, hand, _, _ = law["read"]()
    same, books, _ = law["pair_data"]()
    assert links == same
    fill, k = restoration(links)
    joint = {732: 8192, 2124: 8192}

    def state(b):
        # Fields that can influence further service or the carried payloads.
        assert b.settled
        assert all(b.stock[u] == 1 for u in links)
        h = bytearray([int(b.progress[0]) % 2])
        for attr in (
            "stock",
            "hand",
            "sent",
            "credit",
            "debit",
            "mask",
            "page",
            "known",
            "direct",
            "first",
            "offer",
            "ack",
        ):
            h.extend(np.asarray(getattr(b, attr), dtype="<i8").tobytes())
        return bytes(h)

    def pulse(b, home, back):
        # Sample the payload before the sender pays, even if it will be discarded.
        initial = b.credit + b.debit
        advance_reserved(b, {home: 1}, limit=0, reverse=back)
        path = []
        carried = {u: [] for u in (A, B, R)}
        u = home
        while u != sink:
            assert b.stock[u] == 2
            path.append(u)
            v = links[u][int(b.hand[u])]
            if v in carried:
                carried[v].append(
                    [u, int(b.mask[u]), *b.known[u].tolist(), *b.page[u].tolist()]
                )
            visits = 1 + (int(b.progress[0]) % 2 != u % 2)
            advance_reserved(b, limit=visits, reverse=back)
            assert b.stock[u] == 1
            u = v
        advance_reserved(b, reverse=back)
        assert b.settled and path == match(b, initial, home)
        return [path, [carried[u] for u in (A, B, R)]]

    result = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and op.bea == 5
        assert all(
            list(op.near[u]) == links[u] and hand[u] == op.hand[u] for u in links
        )
        for back in (False, True):
            base = Settlement(op)
            base.advance(reverse=back)
            assert base.settled and not len(base.tape)
            base = reserve(base, joint)
            advance_reserved(base, joint, reverse=back)
            assert all(
                list(base.sent[u]) == books[2][u][:3]
                and int(base.credit[u]) == sum(books[2][u][3:])
                for u in links
            )
            rows = []
            first_cuts = None
            extensions = []
            for first, other in ((F, G), (G, F)):
                b = reserve(base, Counter(fill) + Counter([F, G, F, G]))
                blocks = []
                cuts = []
                for left, right in ((first, other), (other, first)):
                    if blocks:
                        advance_reserved(b, fill, reverse=back)
                        assert b.settled
                        assert all(
                            b.debit[u] - base.debit[u] == 3 * k[u]
                            and b.hand[u] == base.hand[u]
                            for u in links
                        )
                    cuts.append(state(b))
                    blocks.append([pulse(b, left, back), pulse(b, right, back)])
                    cuts.append(state(b))
                assert not b.remaining
                assert not any(u in (A, B) for u, n in b.funding_log)
                # Equality is checked on the complete bytes, before hashing for storage.
                if first_cuts is None:
                    first_cuts = cuts
                assert cuts == first_cuts
                rows.append(
                    [
                        [sha256(c).hexdigest() for c in cuts],
                        blocks,
                        [b.words(u).tobytes().hex() for u in (A, B, R)],
                    ]
                )
                # Keep the archived cut. Test a common pair of launches on a copy.
                c = reserve(b, [F, G])
                first_path = pulse(c, F, back)
                second_path = pulse(c, G, back)
                assert [len(first_path[0]), len(second_path[0])] == [484, 1893]
                assert [i for i, v in enumerate(second_path[0]) if v == R][:2] == [
                    8,
                    80,
                ]
                assert second_path[0][81] == A
                assert not c.remaining
                extensions.append(
                    (
                        first_path,
                        second_path,
                        c.words(A).tobytes(),
                        c.words(B).tobytes(),
                    )
                )
            assert extensions[0] == extensions[1]
            assert rows[0][0] == rows[1][0] and rows[0][2][:2] == rows[1][2][:2]
            if back:
                assert result[-1] == [rev, rows]
            else:
                result.append([rev, rows])
            print(rev, back, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "reversal.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
