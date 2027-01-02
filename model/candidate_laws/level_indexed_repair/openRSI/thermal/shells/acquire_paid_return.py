"""Test a triggered grant at 4720. See PAID_RETURN.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A, B = 5170, 4720


def capture():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    selected = [
        p[0]
        for p in json.loads(decompress((HERE / "common_rates.json.gz").read_bytes()))
        if p.count(B) >= 6
    ]
    joint = {732: 8192, 2124: 8192}
    sink, links, hand, book = run_path(str(HERE / "nested_gaps.py"))["read"]()
    out = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and op.bea == 5
        assert all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in (False, True):
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and list(base.sent[u]) == book[u][:3]
                and int(base.credit[u]) == sum(book[u][3:])
                for u in links
            )
            size = base.credit + base.debit
            assert base.credit[A] == 215 and base.credit[B] == 329
            data = []
            for home in selected:
                cases = [(2, 1), (3, 1), (4, 1), (5, 1), (0, 1)]
                if home in (4505, 4716):
                    cases.extend([(2, 2), (0, 2)])
                if home in (5873, 3142):
                    cases.extend([(1, 1), (6, 1)])
                for where, n in cases:
                    lab = reserve(base, [home] + [B] * n)
                    advance_reserved(lab, [home], limit=0, reverse=back)
                    if where:
                        while lab.credit[B] - base.credit[B] < where:
                            assert not lab.settled
                            advance_reserved(lab, limit=1, reverse=back)
                        assert lab.credit[B] - base.credit[B] == where
                    else:
                        advance_reserved(lab, reverse=back)
                        assert lab.settled
                    cut = int(lab.credit[B] + lab.debit[B] - size[B])
                    advance_reserved(lab, [B] * n, reverse=back)
                    assert lab.settled and not lab.remaining
                    assert lab.funding_log[B, int(size[B]) + cut] == (n,)
                    end = lab.credit + lab.debit
                    suffix = [
                        [int(u), lab.words(u)[size[u] :].tobytes().hex()]
                        for u in np.flatnonzero((end > size) & op.active)
                    ]
                    data.append([home, where, n, cut, suffix])
            print("Priority, traversal, probes", rev, back, len(data), flush=True)
            if back:
                assert out[-1] == [rev, data]
            else:
                out.append([rev, data])
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "paid_return.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
