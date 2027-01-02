"""Acquire opposite-corner receipts from the five additional rings."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
LAB = LAW / "openwave/anchor_test/full_opening/exits/rhythm/second_choice/echoes"
PLAN = "88b9e4cb4f59aea8154dcc8015e9ec4bf5bcd56e6cb8700942efa87d2206667c"
RINGS = [
    (4509, 4720, 4941, 5166, 4945, 4724),
    (4945, 5166, 5397, 5632, 5401, 5170),
    (5401, 5632, 5873, 6118, 5877, 5636),
    (4947, 5170, 5401, 5636, 5403, 5172),
    (5397, 5628, 5869, 6114, 5873, 5632),
]


def trials(links, start):
    assert sha256((HERE / "FIVE_RINGS_PLAN.md").read_bytes()).hexdigest() == PLAN
    for ring in RINGS:
        assert len(set(ring)) == 6
        for i in range(6):
            r = ring[i:] + ring[:i]
            arms = ((1, 2), (5, 4), (2, 3), (4, 3))
            need = {r[u]: (links[r[u]].index(r[v]) - start[r[u]]) % 3 for u, v in arms}
            yield r, "full", {v: 2 for v in need}
            yield r, "minimum", need
            for v in r[2], r[4]:
                if need[v]:
                    yield r, "withhold", {**need, v: 0}
                    break


def run():
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from opening import prepare
    from engine import Settlement

    sink, links, hand, book, start, *_ = run_path(str(LAB / "acquire.py"))["settings"]()
    joint = {732: 8192, 2124: 8192}
    data = []
    for rev in False, True:
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert sink == op.sink and all(
            list(op.near[v]) == links[v] and op.hand[v] == hand[v] for v in links
        )
        for back in False, True:
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and int(base.credit[u]) == sum(book[u][3:])
                and list(base.sent[u]) == book[u][:3]
                for u in links
            )
            size = base.credit + base.debit
            panel = []
            for r, kind, top in trials(links, start):
                u = r[0]
                copy = reserve(base, {u: 3, **top})
                advance_reserved(copy, {u: 3}, limit=1, reverse=back)
                if copy.debit[u] == base.debit[u]:
                    advance_reserved(copy, limit=1, reverse=back)
                assert copy.debit[u] == base.debit[u] + 3
                for pair in ((r[1], r[5]), (r[2], r[4])):
                    assert all(
                        copy.credit[v] == base.credit[v] + 1
                        and copy.debit[v] == base.debit[v]
                        for v in pair
                    )
                    advance_reserved(
                        copy, {v: top[v] for v in pair}, limit=1, reverse=back
                    )
                assert not copy.remaining
                prefix = [copy.words(v)[size[v] :].tobytes() for v in r]
                advance_reserved(copy, limit=1, reverse=back)
                v = r[3]
                assert copy.debit[v] > base.debit[v]
                prefix[3] = copy.words(v)[
                    size[v] : size[v] + len(prefix[3]) + 1
                ].tobytes()
                panel.append(
                    [list(r), kind, list(top.values()), [w.hex() for w in prefix]]
                )
            if back:
                assert data[-1] == panel
            else:
                data.append(panel)
            print(
                "Reversed priority",
                rev,
                "backwards",
                back,
                len(panel),
                "experiments",
                flush=True,
            )
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the missing archive.")
    raw = json.dumps(run(), separators=(",", ":")).encode()
    archive = HERE / "five_rings.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest())
