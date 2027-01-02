"""Native signed local postings on the full RECEIVER_843 sequence."""

from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
A, B = 381, 2013


def acquire():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from opening import prepare
    from engine import Settlement

    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    old = run_path(str(HERE / "receiver_843.py"))
    raw = decompress((HERE / "receiver_843.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == old["DIGEST"]
    sink, links, hand, _, _ = old["R"]["read"]()
    allrows = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and all(
            list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links
        )
        assert all(list(a.priority[u]) == sorted(links[u], reverse=rev) for u in (A, B))
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            trials = []
            for donor, paths in json.loads(raw):
                b = reserve(clean, {donor: 8192, 843: 23})
                advance_reserved(b, {donor: 8192}, reverse=back)
                assert b.settled
                start = {u: int(b.credit[u] + b.debit[u]) for u in (A, B)}
                mids = {u: b.page[u].copy() for u in (A, B)}
                assert all(b.mask[u] == 31 for u in (A, B))
                for path in paths:
                    pre = b.credit + b.debit
                    advance_reserved(b, {843: 1}, reverse=back)
                    assert b.settled and chain(b, pre) == path
                    assert all((b.page[u] == mids[u]).all() for u in (A, B))
                assert not b.remaining
                trials.append(
                    [
                        donor,
                        [
                            [u, start[u], b.words(u)[start[u] - 4 :].tobytes().hex()]
                            for u in (A, B)
                        ],
                    ]
                )
            if back:
                assert allrows[-1] == [rev, trials]
            else:
                allrows.append([rev, trials])
    return allrows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Recording creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    path = HERE / "intervening.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
