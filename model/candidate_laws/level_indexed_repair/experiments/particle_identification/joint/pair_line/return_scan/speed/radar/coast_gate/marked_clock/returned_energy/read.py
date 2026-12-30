"""Decode paid slots independently of the simulator or its scheduler."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
W, V, K, J, X = 32670726, 32670725, 32670748, 32676876, 32676889
H, S = 32670723, 32670721
COAST = (V, 32676866, 32676871, 32676868, 32674307, 32674310, 32674305, 32676864, S, W)


def read_file(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(words, charts):
    out, inc = {}, {}
    for station, stream in words.items():
        u = int(station)
        out[u], inc[u] = [], []
        for op in bytes.fromhex(stream):
            slot, tag = op % 8, op // 8
            assert slot < 6
            peer = charts[station][slot // 3][slot % 3]
            (out if slot < 3 else inc)[u].append((peer, tag))
    sends = Counter((u, v, t) for u, events in out.items() for v, t in events)
    receives = Counter((v, u, t) for u, events in inc.items() for v, t in events)
    assert sends == receives
    return out, inc, sends


def counted(events):
    return Counter((a, b, m) for _, a, b, m in events)


def check_cut(source, sense, row, old):
    ref = old[f"{sense}/{source}/clock"]
    assert all(ref["pages"][u].startswith(word) for u, word in row["prefix"].items())
    out, inc, _ = contacts(row["prefix"], ref["charts"])
    assert [q for q in out.get(W, ())] == [(V, 0)]
    assert sum(u == H for u, _ in inc[W]) == 7
    assert all(u != V for u, _ in inc[W])
    if source == "miss":
        assert not row["hold"] and not any(u == K for u, _ in inc[V])
        assert out.get(X, []) == [] and inc[X] == [(J, 1)]
    else:
        tag, turn = (1, 4) if source == "direct" else (3, 5)
        assert row["hold"] == [["hold", turn]]
        assert [(u, t) for u, t in inc[V] if u == K] == [(K, tag)]
        if source == "direct":
            assert not inc.get(X) and not out.get(X)
        else:
            assert inc[X] == [(J, 1)] and out[X] == [(J, 3)]


def inspect(key, row):
    out, inc, all_paid = contacts(row["words"], row["chart"])
    retired = row["retired"]
    assert not (counted(retired) - all_paid)
    marked = Counter()
    for kind, a, b, tag in retired:
        if kind == "clock":
            assert a in (H, S)
        elif kind == "V-side":
            assert a == V and b in (W, K)
        elif kind == "X-probe":
            assert a == X
        else:
            assert kind == "W-job" and a == W
        marked[kind] += 1
    quiet = key.startswith("quiet-")
    assert row["reserve"] == ({str(H): 30, str(S): 24} if quiet else {})
    assert marked["clock"] == (0 if quiet else 54)
    assert (
        row["sink_delta"] == len(retired) + sum(row["reserve"].values()) - row["escrow"]
    )
    assert sum(row["changed_stock"].values()) + row["sink_delta"] == sum(
        row["external"]
    )
    stripped = all_paid - counted([r for r in retired if r[0] == "clock"])
    assert not (counted([r for r in retired if r[0] == "W-job"]) - stripped)
    return out, inc, stripped, marked


def check():
    old = read_file(HERE.parent / "books.json.gz")
    archive = read_file(HERE / "coasts.json.gz")
    for sense in (-1, 1):
        summaries = {}
        for source in ("direct", "mirror", "miss"):
            row = archive[f"{sense}/{source}"]
            check_cut(source, sense, row, old)
            arms = row["arms"]
            for key, shot in arms.items():
                out, inc, science, counts = inspect(key, shot)
                fresh, x_bid = shot["external"]
                released = shot["escrow"]
                n = fresh + released
                tag = {"direct": 1, "mirror": 3, "miss": 0}[source]
                assert [v for v, _ in out.get(V, ())] == [COAST[1], W, K][:n]
                assert counts["V-side"] == max(n - 1, 0)
                marked_at_R = source == "direct" and x_bid == 3
                end_tag = 3 if marked_at_R else tag
                for u, v in zip(COAST, COAST[1:]):
                    expected = end_tag if u != V else tag
                    assert science[u, v, expected] == int(n > 0)
                job = [(b, t) for kind, a, b, t in shot["retired"] if kind == "W-job"]
                assert len(job) == int(n > 0) and all(t == end_tag for _, t in job)
                assert shot["final_receipts"] == ([[S, W, end_tag]] if n else [])
                # Account for every non-motor issue: the nine coast tickets,
                # V's extra outlets, the X probe and W's spent last payment.
                assert sum(science.values()) == 9 * int(n > 0) + sum(
                    counts[k] for k in ("W-job", "V-side", "X-probe")
                )
                x0, x1, h0, h1 = shot["target"]
                assert x0 == 1
                assert counts["X-probe"] == max(x0 + x_bid - 1, 0)
                assert x1 == x0 + x_bid - counts["X-probe"]
                assert h1 == (h0 + counts["X-probe"]) % 3
                if x_bid:
                    ring = [J, 32676894, COAST[1]]
                    offset = int(source == "mirror")
                    assert [v for v, _ in out[X]] == (ring + ring)[
                        offset : offset + x_bid
                    ]
                if marked_at_R:
                    assert ["X-probe", X, COAST[1], 2] in shot["retired"]
                    assert (
                        science[V, COAST[1], 1] == science[COAST[1], COAST[2], 3] == 1
                    )
                if key == "single" or key == "quiet-single":
                    assert job == [(S, tag)]
                if n and not x_bid:
                    summaries[source, key] = job[0][0]
            if source != "miss":
                # Substituting local funding produces the identical signed books.
                for a, b in (("single", "replace"), ("quiet-single", "quiet-local")):
                    for field in (
                        "words",
                        "retired",
                        "target",
                        "final_receipts",
                        "changed_stock",
                    ):
                        assert arms[a][field] == arms[b][field]
        assert len(set(summaries.values())) == 1
        print(
            sense,
            "direct, returned and missed-source replacement: same paid W job; parked 0; extra V doses reach two separately counted side outlets.",
        )
    print(
        "Full bilateral and work ledgers, budget-closed controls and both source histories passed."
    )


def source_doses():
    data = read_file(HERE / "source.json.gz")
    main = read_file(HERE / "coasts.json.gz")
    old = read_file(HERE.parent / "books.json.gz")
    for sense in (-1, 1):
        for source in ("direct", "mirror"):
            key = f"{sense}/{source}"
            tag = 1 if source == "direct" else 3
            payees = []
            for dose in range(4):
                r = data[f"{key}/{dose}"]
                ref = old[key + "/clock"]
                out, inc, _ = contacts(r["prefix"], ref["charts"])
                side = [port for _, port, _ in r["side"]]
                assert len(side) == max(0, dose - 1) and set(side) <= {H, S}
                assert out.get(W, []) == [(v, 0) for v in ([V] + side)[:dose]]
                assert sum(u == H for u, _ in inc[W]) == 7
                assert r["holds"] == ([tag] if dose else [])
                assert [t for u, t in inc.get(V, ()) if u == K] == r["holds"]
                if source == "mirror" and dose:
                    assert inc[X] == [(J, 1)] and out[X] == [(J, 3)]
                else:
                    assert not inc.get(X) and not out.get(X)
                qa = r["arm"]
                _, _, remaining, count = inspect("quiet-single", qa)
                assert qa["escrow"] == int(dose > 0) and qa["external"] == [0, 0]
                assert qa["final_receipts"] == ([[S, W, tag]] if dose else [])
                assert count["W-job"] == int(dose > 0) and sum(
                    remaining.values()
                ) == 10 * int(dose > 0)
                for u, v in zip(COAST, COAST[1:]):
                    assert remaining[u, v, tag] == int(dose > 0)
                for kind, a, b, m in qa["retired"]:
                    assert kind == "W-job" and (a, m) == (W, tag)
                    payees.append(b)
                if dose == 1:
                    assert r["prefix"] == main[key]["prefix"]
                    assert qa == main[key]["arms"]["quiet-single"]
            assert payees == [S, H, V], payees
    print(
        "Zero through three upstream grants: X sees at most one incident paid ticket, the quiet coast delivers at most one W job, and both surplus source doors are witnessed."
    )


if __name__ == "__main__":
    assert __debug__
    check()
    source_doses()
