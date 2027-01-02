"""Single-unit purchases with complete receiver records. See NESTED_GAPS.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
READERS = (5170, 4720, 4509, 4945)
CONTROL = (1754, 1756)
HOMES = (
    3142,
    3321,
    3323,
    3506,
    3508,
    3697,
    3699,
    3892,
    3894,
    4085,
    4089,
    4093,
    4095,
    4290,
    4294,
    4298,
    4300,
    4501,
    4513,
    4728,
    4949,
    5636,
    5638,
    5162,
    5393,
    5628,
    5873,
    6114,
)


def capture():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    law = run_path(str(HERE / "radial.py"))
    match = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    sink, links, hand, _, _ = law["read"]()
    same, books, _ = law["pair_data"]()
    assert links == same
    joint = {732: 8192, 2124: 8192}

    def pulse(b, home, back, readers):
        # Sample the payload before the sender pays, even if it will be discarded.
        initial = b.credit + b.debit
        advance_reserved(b, {home: 1}, limit=0, reverse=back)
        path = []
        carried = {u: [] for u in readers}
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
        return [path, [carried[u] for u in readers]]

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
            row = []
            for readers, homes in [(READERS, HOMES), (CONTROL, (1891, 1627))]:
                initial = [base.words(v).tobytes().hex() for v in readers]
                trials = []
                reference = None
                for home in homes:
                    b = reserve(base, [home])
                    path, arrivals = pulse(b, home, back, readers)
                    assert not b.remaining and not any(
                        u in readers for u, n in b.funding_log
                    )
                    words = [
                        b.words(v)[len(initial[i]) // 2 :].tobytes().hex()
                        for i, v in enumerate(readers)
                    ]
                    journals = [list(b.journal(v)) for v in readers[:2]]
                    if reference is None:
                        reference = journals
                    assert journals == reference
                    trials.append([home, path, words, arrivals])
                row.append([initial, trials])
            if back:
                assert result[-1] == [rev, row]
            else:
                result.append([rev, row])
            print("Priority, traversal", rev, back, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "nested_gaps.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
