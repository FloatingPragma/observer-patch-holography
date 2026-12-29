"""Mount native Ada and Bea, price two cuts, and return a paid page offer."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = run_path(str(HERE.parent / "acquire.py"))
SOURCE, LAB, X, L, D = (W[k] for k in ("SOURCE", "LAB", "X", "L", "D"))
RING, SPINE = W["RING"], W["SPINE"]
MOUNT = run_path(
    str(HERE.parents[1] / "converted_pair/rest_probe/phase_survey/acquire.py")
)["mount_readers"]
PARENT = LAB["load"](HERE.parent / "books.json.gz")
NEAR = LAB["peers"]


def cash(parent, ids, site):
    # Tag-aware native payment. Refusals are tested before each new grant.
    b = LAB["reserve"](parent, [ids[site]] * 5)
    grants, jobs = 0, []
    while True:
        if not LAB["ATTEMPT"](b, ids[site]):
            assert grants < 5
            LAB["admit"](b, [ids[site]], limit=0)
            grants += 1
            continue
        out = int(b.words(ids[site])[-1])
        v = NEAR(site)[out & 7]
        jobs.append([out, int(b.words(ids[v])[-1])])
        if int(b.hand[ids[site]]) == 0 and int(b.stock[ids[site]]) == 1:
            break
    # Verify the final holding and all three next doors with actual bids.
    check = LAB["reserve"](b, [ids[site]] * 3)
    confirm = []
    for _ in range(3):
        assert not LAB["ATTEMPT"](check, ids[site])
        LAB["admit"](check, [ids[site]], limit=0)
        assert LAB["ATTEMPT"](check, ids[site])
        out = int(check.words(ids[site])[-1])
        v = NEAR(site)[out & 7]
        confirm.append([out, int(check.words(ids[v])[-1])])
    return dict(grants=grants, jobs=jobs, confirm=confirm)


def stamp(b, word):
    if not word:
        return None
    t, h = divmod(int(word), 1 << 32)
    home, lane = b.a.address(h - 1)
    return [2 * int(home) + lane, t]


def challenge(parent, ids):
    b = LAB["reserve"](parent, [ids[L]] * 2 + [ids[X]] * 3)

    def snap():
        return dict(
            credit=[int(b.credit[ids[u]]) for u in (L, X)],
            retained=[stamp(b, b.page[ids[u], 0]) for u in (L, X)],
            offer=stamp(b, b.offer[0]),
            ack=int(b.ack[0]),
        )

    records = [snap()]
    tickets = []
    LAB["admit"](b, [ids[L]] * 2 + [ids[X]] * 3, limit=0)
    for u in (L, X, X, X):
        assert LAB["ATTEMPT"](b, ids[u])
        out = int(b.words(ids[u])[-1])
        v = NEAR(u)[out & 7]
        tickets.append([u, v, out, int(b.words(ids[v])[-1])])
        records.append(snap())
    assert not b.remaining
    witnessed = []
    for event in b.journal(ids[L]):
        if "acknowledged" in event:
            witnessed.append(
                [event["clock"]["credit"], event["packetLabels"], event["acknowledged"]]
            )
    assert len(b.witnesses()) == len(witnessed)
    return dict(cuts=records, tickets=tickets, witnessed=witnessed)


def take(width):
    rows = {}
    for optical in (-1, 1):
        for case in ("flight", "blank"):
            mesh, orig_ids, starts = SOURCE["DRIVE"]["mount"](
                width, optical, case, "V-first"
            )
            rest, _ = SOURCE["flight"](width, optical, case, X, assay=False)
            original = LAB["book"](rest)
            for sense in (-1, 1):
                path = W["itinerary"](sense)
                for tags in ("ordered", "quiet", "joined"):
                    hand, stock, mask = (
                        mesh.hand.copy(),
                        mesh.stock.copy(),
                        mesh.mask.copy(),
                    )
                    for u, v in [(D, X), *zip(path, path[1:]), (X, L), (L, X)]:
                        hand[orig_ids[u]] = NEAR(u).index(v)
                    stock[orig_ids[L]] = 0
                    if tags == "ordered":
                        for u, bits in ((RING[2], 1), (RING[4], 2), (RING[0], 4)):
                            mask[orig_ids[u]] = bits
                    if tags == "joined":
                        mask[orig_ids[SPINE[len(SPINE) // 2]]] = 7
                    mounted, ids = MOUNT(
                        replace(mesh, hand=hand, stock=stock, mask=mask), orig_ids, L, X
                    )
                    cold = LAB["SP"]["Settlement"](mounted).advance()
                    funds = [ids[u] for u in starts]
                    captured = LAB["reserve"](cold, funds)
                    LAB["admit"](captured, funds)
                    assert captured.settled and LAB["book"](captured) == original
                    pre = {u: cash(captured, ids, u) for u in (X, L)}
                    for opening in (
                        ("source", "short", "off") if tags == "ordered" else ("source",)
                    ):
                        ref = PARENT[str(optical)][f"{case}/{sense}/{tags}/{opening}"]
                        donor = ref["source"]
                        funds = [] if donor is None else [ids[donor]]
                        b = LAB["reserve"](captured, funds)
                        LAB["admit"](b, funds)
                        assert b.settled
                        for name, (credit, debit, raw) in ref["events"].items():
                            i = ids[int(name)]
                            assert [
                                int(captured.credit[i]),
                                int(captured.debit[i]),
                            ] == [credit, debit]
                            assert b.words(i)[credit + debit :].tobytes().hex() == raw
                        assert int((b.debit - captured.debit).sum()) * 4 == sum(
                            len(a[2]) for a in ref["events"].values()
                        )
                        rows[f"{optical}/{case}/{sense}/{tags}/{opening}"] = dict(
                            capture=ref["capture"],
                            before=pre,
                            after={u: cash(b, ids, u) for u in (X, L)},
                            **challenge(b, ids),
                        )
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert take(4) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Paid acknowledgements and two local work probes agree on both physical collars."
    )
