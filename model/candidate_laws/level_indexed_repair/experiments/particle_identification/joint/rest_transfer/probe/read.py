"""Decode both endpoints of the target/probe trials without the native engine."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "read.py"))
book, panel, q = (parent[k] for k in ("book", "panel", "Q"))


def decode(cut, roster, traffic, clocks):
    sent, received = Counter(), Counter()
    words = defaultdict(list)
    for key, raw in cut.items():
        site = int(key)
        doors, payers = roster[key]
        for word in bytes.fromhex(raw):
            assert 0 <= word < 6
            if word < 3:
                peer = doors[word]
                sent[site, peer] += 1
                words[site].append(("out", peer, clocks[site]))
            else:
                peer = payers[word - 3]
                received[peer, site] += 1
                clocks[site] += 1
                words[site].append(("in", peer, clocks[site]))
    assert sent == received
    traffic.update(sent)
    return words


def read():
    data = book(HERE / "books.json.gz")
    original = book(HERE.parent / "books.json.gz")
    assert len(data["guides"]) == 6 and data["guides"] == original["guides"]
    scores = {}
    recovered_sign = Counter()
    for i, g in enumerate(data["guides"]):
        s, u, t, b, w = g[:5]
        recovered_sign[q[s]] += 1
        for p, roster in enumerate(data["rosters"]):
            (x,) = set(roster[str(u)][0]) - {s, t}
            for orientation, aim in (("B", b), ("U", u)):
                cuts = []
                for rest in (0, 1):
                    case = data["cases"][f"{i}/{p}/{rest}/{orientation}"]
                    ref = original["cases"][f"{i}/{p}/{rest}/both"]
                    # Verify the original sign/holding checkpoint independently.
                    old = parent["read"](ref, original["rosters"][p], g, rest)
                    stock, inventory, original_prices, _ = old["two"]
                    if rest:
                        empty = parent["read"](
                            original["cases"][f"{i}/{p}/0/both"],
                            original["rosters"][p],
                            g,
                            0,
                        )
                        assert parent["diff"](old["two"], empty["two"]) == (
                            {u: 1},
                            {u: q[s]},
                        )
                    assert set(case["arms"]) == {"0", "1", "4"}
                    prefix = case["prefix"]
                    assert prefix == [c["entries"] for c in ref["cuts"][: len(prefix)]]
                    assert str(t) not in {key for cut in prefix for key in cut}
                    traffic, clock = Counter(), Counter()
                    for cut in prefix:
                        assert clock[u] < 2
                        decode(cut, roster, traffic, clock)
                    assert clock[u] == 2 and traffic[s, u] == traffic[x, u] == 1
                    # Ready doors advance once per outgoing ticket. Check the
                    # full set of touched sites, including those outside panels.
                    issued, received = Counter(), Counter()
                    for (payer, payee), count in traffic.items():
                        issued[payer] += count
                        received[payee] += count
                    balance = received.copy()
                    balance.subtract(issued)
                    balance[s] += rest
                    cuts.append((issued, balance))
                    before = panel(case["before"], roster, traffic, clock)
                    assert before[u] == original_prices[u] and stock[u] == 2 + rest
                    assert before[t] == (0, roster[str(t)][0].index(aim))
                    # T's new setting is held fixed in its matching cold control.
                    # Absolute offset at T may differ; all occupied-minus-vacant
                    # differences are unchanged because the same T never acted.
                    assert stock[t] == inventory[t] == q.get(u, 0) == 0
                    for n in (0, 1, 4):
                        arm = case["arms"][str(n)]
                        branch, times = traffic.copy(), clock.copy()
                        launch = decode(arm["launch"], roster, branch, times)
                        sides = roster[str(t)][0]
                        payees = [sides[(sides.index(aim) + j) % 3] for j in range(n)]
                        assert launch[t] == [("out", v, 0) for v in payees]
                        assert (
                            sum(v[0] == "out" for vs in launch.values() for v in vs)
                            == n
                        )
                        if orientation == "B" and n == 0:
                            assert arm["flight"] == [
                                c["entries"] for c in ref["cuts"][len(prefix) :]
                            ]
                        books = defaultdict(list)
                        first = []
                        for cut in arm["flight"]:
                            words = decode(cut, roster, branch, times)
                            for site, lines in words.items():
                                books[site].extend(lines)
                            if not first and any(k == "out" for k, _, _ in words[u]):
                                first = [v for k, v, _ in words[u] if k == "out"]
                        assert first and len(first) == len(set(first))
                        scores[f"{i}/{p}/{rest}/{orientation}/{n}"] = dict(
                            firstU=first,
                            T=books[t],
                            W=books[w],
                            TfromU=sum(k == "in" and v == u for k, v, _ in books[t]),
                            Tissues=sum(k == "out" for k, _, _ in books[t]),
                            Wreceipts=sum(k == "in" for k, _, _ in books[w]),
                        )
                (old_out, old_bal), (new_out, new_bal) = cuts
                assert {
                    v: (new_out[v] - old_out[v]) % 3
                    for v in new_out.keys() | old_out.keys()
                    if (new_out[v] - old_out[v]) % 3
                } == {u: 2}
                assert {
                    v: new_bal[v] - old_bal[v]
                    for v in new_bal.keys() | old_bal.keys()
                    if new_bal[v] != old_bal[v]
                } == {u: 1}
    assert recovered_sign == {1: 3, 2: 3}
    assert len(data["cases"]) == 48 and len(scores) == 144
    return scores


def check_contrasts(scores):
    data = book(HERE / "books.json.gz")
    counts = defaultdict(Counter)
    for i, g in enumerate(data["guides"]):
        s, u, t = g[:3]
        (x,) = set(data["rosters"][0][str(u)][0]) - {s, t}
        for p in range(2):
            for o in ("B", "U"):
                for n in (0, 1, 4):
                    a, b_ = [scores[f"{i}/{p}/{r}/{o}/{n}"] for r in (0, 1)]
                    diff = (
                        b_["TfromU"] - a["TfromU"],
                        b_["Tissues"] - a["Tissues"],
                        b_["Wreceipts"] - a["Wreceipts"],
                    )
                    counts[o, n][diff] += 1
                    if n == 0:
                        assert a["firstU"] == [t] and b_["firstU"] == [s, t]
                        assert a["T"] == b_["T"] == [("in", u, 1)]
                        assert a["W"] == b_["W"] == []
                    if n == 1:
                        extra = [x] if o == "U" else []
                        assert (
                            a["firstU"] == [t] + extra
                            and b_["firstU"] == [s, t] + extra
                        )
                        assert a["TfromU"] == 1 and a["Wreceipts"] == 1
                        assert a["T"] == b_["T"] and a["W"] == b_["W"]
                    if n == 4:
                        assert a["firstU"] == ([t, x, s] if o == "U" else [t, x])
                        assert b_["firstU"] == [s, t, x]
                        assert a["TfromU"] == 1 and b_["TfromU"] == 1 + (i != 5)
                        assert (a["T"] == b_["T"]) == (i == 5)
                        assert a["Wreceipts"] == 1 and b_["Wreceipts"] == (
                            3 if i in (2, 3) else 1
                        )
                        assert (a["W"] == b_["W"]) == (i not in (2, 3))
    for key, values in counts.items():
        print(key, dict(values))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    scores = read()
    check_contrasts(scores)
    path = HERE / "readings.json"
    raw = json.dumps(scores, sort_keys=True, separators=(",", ":")) + "\n"
    if args.record:
        with path.open("x") as f:
            f.write(raw)
    assert path.read_text() == raw
    print("144 decoded outcomes and controls checked.")
