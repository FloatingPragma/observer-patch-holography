"""Record complete delivered inputs for the workers in RELAY_PAIR.md."""

from collections import defaultdict
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def capture(root):
    sys.path.insert(0, str(root.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    common = run_path(str(root / "common_rates.py"))
    sink, links, hand, book = common["N"]["read"]()
    match = run_path(str(root / "acquire_843.py"))["payment_chain"]
    joint = {732: 8192, 2124: 8192}
    paths = json.loads(decompress((root / "common_rates.json.gz").read_bytes()))
    selected = [row for row in paths if row.count(4720) >= 6]
    assert len(selected) == 43
    out = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and op.bea == 5
        assert all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in (False, True):
            base = Settlement(op).advance(reverse=back)
            q = reserve(base, joint)
            advance_reserved(q, joint, reverse=back)
            assert q.settled and all(
                list(q.sent[u]) == book[u][:3]
                and q.credit[u] == sum(book[u][3:])
                and q.stock[u] == 1
                for u in links
            )
            initial = q.credit + q.debit
            series = []
            for row in selected:
                h = row[0]
                b = reserve(q, [h])
                advance_reserved(b, {h: 1}, limit=0, reverse=back)
                reads = defaultdict(list)
                for pos, u in enumerate(row):
                    assert b.stock[u] == 2
                    v = links[u][b.hand[u]]
                    assert v == (row[pos + 1] if pos + 1 < len(row) else sink)
                    if v != sink:
                        # The receiver can inspect the entire packet before any discard.
                        reads[v].append(
                            [
                                u,
                                int(b.mask[u]),
                                *b.known[u].tolist(),
                                *b.page[u].tolist(),
                            ]
                        )
                    visits = 1 + (int(b.progress[0]) % 2 != u % 2)
                    advance_reserved(b, limit=visits, reverse=back)
                    assert b.stock[u] == 1
                advance_reserved(b, reverse=back)
                assert b.settled and not b.remaining and match(b, initial, h) == row
                series.append(
                    [
                        h,
                        [
                            [u, b.words(u)[initial[u] :].tobytes().hex(), reads[u]]
                            for u in sorted(set(row))
                        ],
                    ]
                )
            if back:
                assert series == out[-1]
            else:
                out.append(series)
            print("Reverse intake and traversal", rev, back, flush=True)
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    args = sys.argv[1:]
    if args not in ([], ["--record"]):
        raise SystemExit("--record writes an absent archive.")
    record = bool(args)
    raw = json.dumps(capture(HERE), separators=(",", ":")).encode()
    path = HERE / "relay_pair.json.gz"
    if record:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
