"""Read P's closing intervals without inspecting the source or D's page."""

from collections import Counter
from copy import deepcopy
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
OPT, load, peers, P, K = (BASE[k] for k in ("OPT", "load", "peers", "P", "K"))
ORD = run_path(str(OPT / "order_probe_read.py"))
HAND = run_path(str(OPT / "first_handoff_read.py"))
JOIN = HAND["JOIN"]
B, D, X, N, Z, T = (ORD[k] for k in "BDXNZT")
ARM = ((0, 2), (1, 2), (2, 2), (2, 1), (1, 0))


def classify(trials):
    """From unmarked incoming tickets at P alone, in the fixed inquiry order."""
    incoming = [bytes(t % 8 for t in bytes.fromhex(trial["book"])) for trial in trials]
    return "".join({bytes([3]): "0", bytes([5, 3]): "1"}[s] for s in incoming)


def priced(ledger, panel):
    out = {}
    for label, shots in panel.items():
        u = int(label)
        rescue = shots[-1][0]
        assert rescue in (1, 2) and (rescue == 1 or len(shots) == 1)
        door = shots[0][1] % 8
        assert door < 3
        for i, (cost, issue, receipt) in enumerate(shots):
            assert cost == (0 if i < len(shots) - 1 else rescue)
            k = (door + i) % 3
            v = peers(u)[k]
            assert issue == 8 * ledger.mask[u] + k
            assert receipt == 8 * ledger.mask[u] + JOIN["J"]["COLD"]["from_payer"](u, v)
        out[u] = (len(shots) + 1 - rescue, door)
    return out


def inquiry(ledger, panel, trial, arm, relay, page):
    ledger = deepcopy(ledger)
    limit, dose = arm
    grants = {D: dose, T: 2 - dose, N: relay, Z: 4 - relay, K: 4}
    assert sum(grants.values()) == 10
    stock = Counter({u: p[0] for u, p in panel.items()}) + Counter(grants)
    doors = {u: p[1] for u, p in panel.items()}
    trace = iter(trial["trace"])
    messages = []
    for u, n in ((D, limit), (N, relay), (Z, 4 - relay), (K, 3)):
        for _ in range(n):
            line = next(trace)
            if stock[u] < 2:
                assert line == [u]
                continue
            v = peers(u)[doors[u]]
            assert line[:2] == [u, v]
            ledger.pay(*line)
            stock[u] -= 1
            stock[v] += 1
            doors[u] = (doors[u] + 1) % 3
            if v == P:
                messages.append(line[-1])
    assert not list(trace) and bytes(messages).hex() == trial["book"]
    assert ledger.pages[D][0] == trial["page"] == page


def verify():
    prior = load(OPT / "first_handoff.json.gz")
    HAND["verify"](prior)
    paired = load(OPT / "paired_star.json.gz")["trials"]
    expected = {
        (B, "before"): "00110",
        (N, "before"): "01111",
        (X, "before"): "00000",
        (B, "after"): "01110",
        (N, "after"): "11111",
        (X, "after"): "00100",
    }
    groups = Counter()
    for relay, filename in ((2, "five.json.gz"), (3, "unresolved.json.gz")):
        data = load(HERE / filename)
        assert len(data) == 24
        for sense, case, marked, v in product(
            (-1, 1), ("flight", "last"), (0, 1), peers(D)
        ):
            key = f"{sense}/{case}/{D}/{v}"
            ref = prior["rows"][key]
            row = data[f"{key}/{marked}"]
            raw = bytes.fromhex(row["prefix"])
            assert bytes(x % 8 for x in raw).hex() == ref["prefix"]
            assert [x if i < 2 else x % 8 for i, x in enumerate(row["arrival"])] == ref[
                "arrive"
            ]
            assert [x if i < 2 else x % 8 for i, x in enumerate(row["pay"])] == ref[
                "pay"
            ]
            path = JOIN["J"]["COLD"]["BASE"]["BASE"]["decode_prefix"](
                ref["prefix"], ref["source"]
            )
            ledger = ORD["Ledger"](case, "plain")
            if marked:
                ledger.mask.update({path[0]: 1, D: 2})
            page = [D, 1] if marked else None
            for a, b, i, j in zip(
                path[:-1], path[1:], raw[::2], raw[1::2], strict=True
            ):
                ledger.pay(a, b, i, j)
            assert row["arrival"] == [B, D, *raw[-2:]]
            old = paired[f"{sense}/{case}"]["prices"]["at_D"]
            seven = BASE["STAR"]["price_panel"](old)
            seven[D] = (2, peers(D).index(v))
            openings = []
            for when, original in (("before", "available"), ("after", "after")):
                if when == "after":
                    ledger.pay(*row["pay"])
                    seven[D] = (1, (seven[D][1] + 1) % 3)
                    if v == N:
                        seven[N] = (1, seven[N][1])
                panel = row[when]
                assert panel["page"] == ledger.pages[D][0] == page
                actual = priced(ledger, panel["prices"])
                assert set(actual) == {D, N, Z, K, P, v}
                assert {u: actual[u] for u in (D, v)} == JOIN["FLUX"]["priced"](
                    ref[original], (D, v)
                )
                assert all(actual[u] == seven[u] for u in (D, N, Z))
                assert ledger.credits[P] == 0
                assert (actual[P][0], actual[K][0]) == (0, 1)
                answer = classify(panel["trials"])
                assert answer == (expected[v, when] if relay == 2 else "0000")
                for arm, trial in zip(ARM[: len(answer)], panel["trials"], strict=True):
                    inquiry(ledger, actual, trial, arm, relay, page)
                groups[relay, v, when, answer] += 1
                openings.append(BASE["clear"](seven, BASE["SITES"]))
            # Closing the original aperture consumes the pending issue.
            assert openings[0] == openings[1]
    assert len(groups) == 12 and set(groups.values()) == {8}
    words = sorted(expected.values())
    assert len(set(words)) == 6
    assert all(
        a <= b for x, y in zip(words, words[1:]) for a, b in zip(x, y, strict=True)
    )
    assert all((w[2:4] == "10") == (k == (X, "after")) for k, w in expected.items())
    for i in range(5):
        assert len({w[:i] + w[i + 1 :] for w in words}) == 5

    # In the one-way D to N to Z test, each preparation has a threshold
    # in both the funded grants and permitted issues. N may already be paid.
    def threshold(v, when):
        skip = (peers(D).index(N) - peers(D).index(v)) % 3
        if when == "before":
            return skip + 1, skip
        return skip, skip

    assert sorted(threshold(*k) for k in expected) == [
        (0, 0),
        (1, 0),
        (1, 1),
        (2, 1),
        (2, 2),
        (3, 2),
    ]
    for key, word in expected.items():
        turns, funds = threshold(*key)
        assert word == "".join(str(int(s >= turns and g >= funds)) for s, g in ARM)
        # A balanced split then a choice of one or two remaining questions.
        third = 0 if word[1] == "1" else 2
        codes = [w for w in words if (w[1], w[third]) == (word[1], word[third])]
        assert len(codes) == 1 or (
            len(codes) == 2 and len({w[4 if word[1] == "1" else 3] for w in codes}) == 2
        )
    assert all(
        (w[1] == "0") == (k == (X, "after"))
        for k, w in expected.items()
        if k[1] == "after"
    )
    # Archive the four original questions independently of the follow-up.
    five = load(HERE / "five.json.gz")
    for row in five.values():
        for phase in ("before", "after"):
            row[phase]["trials"].pop()
    assert five == load(HERE / "payout.json.gz")
    # P cannot recover whether the incoming path started at 1940 or B.
    for sense, marked, v in product((-1, 1), (0, 1), peers(D)):
        for datafile in ("five.json.gz", "unresolved.json.gz"):
            dataset = load(HERE / datafile)
            a, b = (
                dataset[f"{sense}/{case}/{D}/{v}/{marked}"]
                for case in ("flight", "last")
            )
            for k in ("arrival", "pay", "before", "after"):
                assert a[k] == b[k]
    replay = json.loads((HERE / "payout_replay.json").read_text())
    assert replay["id"] == "optical-payout" and replay["rows"] == ["OW-01", "OW-12"]
    frames = replay["frames"]
    assert len(frames) == 3 and all(f["evidence"] == "PAYOUT.md" for f in frames)
    assert [[item["value"] for item in f["values"]] for f in frames] == [
        ["192", "2 each", "10"],
        [expected[v, "after"][2:4] for v in (B, N, X)],
        [expected[v, "before"] + " / " + expected[v, "after"] for v in (B, N, X)],
    ]
    return expected


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
    print("Six distinct answers. Checked 240 inquiries and 192 controls.")
