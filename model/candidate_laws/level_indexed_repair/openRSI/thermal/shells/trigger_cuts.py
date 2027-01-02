"""Test one extra unit at every signed posting of 4720. See PAID_RETURN.md."""

from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
B = 4720
HOMES = (4505, 4716)


def check():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, book = run_path(str(HERE / "nested_gaps.py"))["read"]()
    joint = {732: 8192, 2124: 8192}
    records = []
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
            size = len(base.words(B))
            assert base.credit[B] == 329 and size == 658
            # None means no extra unit. Zero admits it with the original grant.
            # At every other cut pay immediately after the named local posting.
            unpaid = b""
            for cut in (None, *range(13)):
                pair = []
                for home in HOMES:
                    funding = [home] if cut is None else [home, B]
                    lab = reserve(base, funding)
                    if cut:
                        advance_reserved(lab, [home], limit=0, reverse=back)
                        while lab.credit[B] + lab.debit[B] < size + cut:
                            assert not lab.settled
                            advance_reserved(lab, limit=1, reverse=back)
                        assert lab.words(B)[size:].tobytes() == unpaid[:cut]
                        advance_reserved(lab, [B], reverse=back)
                    else:
                        advance_reserved(lab, funding, reverse=back)
                    assert lab.settled and not lab.remaining
                    grants = [
                        (i - size, n) for (u, i), n in lab.funding_log.items() if u == B
                    ]
                    assert grants == ([] if cut is None else [(cut, (1,))])
                    pair.append(lab.words(B)[size:].tobytes())
                longer, shorter = pair
                if cut is None:
                    assert len(longer) == 12 and longer == shorter
                    unpaid = longer
                else:
                    assert len(shorter) == 13 and len(longer) == 19
                    assert longer.startswith(shorter)
                records.append([rev, back, cut, longer.hex(), shorter.hex()])
            print(
                "Reverse intake and traversal",
                rev,
                back,
                "all 13 proper prefixes",
                flush=True,
            )
    # Compact JSON rows list the flags, cut, 4505 bytes and 4716 bytes in hex.
    data = json.dumps(records, separators=(",", ":")).encode("ascii")
    digest = sha256(data).hexdigest()
    assert digest == "c9177346b398896504bc24d3cc61e1b0680e461f5ba09629f23e7e18828a4ef2"
    print(len(records), "pairs, SHA-256", digest)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
