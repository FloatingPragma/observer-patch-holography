"""Native check of every changed release in TRANSFER_PLAN.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[6]
SHELLS = LAW / "openRSI/thermal/shells"
B = 4720


def capture(selected):
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    payment_chain = run_path(str(SHELLS / "acquire_843.py"))["payment_chain"]
    sink, links, hand, book = run_path(str(SHELLS / "nested_gaps.py"))["read"]()
    joint = {732: 8192, 2124: 8192}
    rows = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        base = reserve(Settlement(op).advance(), joint)
        advance_reserved(base, joint)
        assert base.settled and not base.remaining
        assert all(
            base.stock[u] == 1
            and list(base.sent[u]) == book[u][:3]
            and int(base.credit[u]) == sum(book[u][3:])
            for u in links
        )
        for primer, changed in selected:
            ready = reserve(base, [primer])
            advance_reserved(ready, [primer])
            assert ready.settled and not ready.remaining
            assert ready.hand[B] == base.hand[B]
            start = ready.debit + ready.credit
            for h in sorted(changed):
                plain = reserve(ready, [h])
                advance_reserved(plain, [h])
                assert plain.settled and not plain.remaining
                chain = payment_chain(plain, start, h)
                visits = [i for i, v in enumerate(chain) if i and v == B]
                assert len(visits) >= 6
                assert tuple(b - a for a, b in zip(visits[:4], visits[1:5])) == tuple(
                    2 * n for n in changed[h]
                )
                words = []
                for where in (2, 4):
                    lab = reserve(ready, [h, B])
                    advance_reserved(lab, [h], limit=0)
                    while lab.credit[B] - ready.credit[B] < where:
                        assert not lab.settled
                        advance_reserved(lab, limit=1)
                    assert lab.credit[B] - ready.credit[B] == where
                    cut = int(lab.credit[B] + lab.debit[B])
                    assert cut - start[B] == 2 * where - 1
                    advance_reserved(lab, [B])
                    assert lab.settled and not lab.remaining
                    assert lab.funding_log[B, cut] == (1,)
                    words.append(lab.words(B)[start[B] :].tobytes().hex())
                rows.append([rev, primer, h, chain, *words])
                print("Priority, primer, release", rev, primer, h, flush=True)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes an absent archive.")
    trials = run_path(str(HERE / "transfer.py"))["selected"]()
    raw = json.dumps(capture(trials), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "confirmed_all.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
