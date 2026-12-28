"""Read paired mechanical words, grants, refusals and independent sign assays."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
parent = runpy.run_path(str(HERE.parent / "check.py"))
read_books, assay, meter, signed = (
    parent[k] for k in ("read_books", "assay", "meter", "signed")
)
P, M, J, K = 32676884, 32676894, 32676891, 32676874


def unpack(path):
    with gzip.open(path) as source:
        return json.load(source)


def decode(actions, roster):
    log = defaultdict(list)
    holdings = Counter()
    acts = []
    for op in actions:
        if "grant" in op:
            u, n = op["grant"]
            assert n > 0 and set(op) == {"grant"}
            holdings[u] += n
            acts.append(("grant", u, n))
            continue
        u = op["tryPay"]
        detail, paid = read_books(op["books"], roster)
        if op["status"] == 8:
            assert not paid and not detail
            acts.append(("refused", u))
        else:
            assert op["status"] == 0 and len(paid) == 1
            (((payer, v, label), count),) = paid.items()
            assert payer == u and label == 0 and count == 1
            assert detail == {u: [("out", v, 0)], v: [("in", u, 0)]}
            holdings[u] -= 1
            holdings[v] += 1
            acts.append(("ticket", u, v))
            for address, events in detail.items():
                log[address].extend(events)
    return acts, {u: n for u, n in holdings.items() if n}, dict(log)


def inverse_inventory(frame, old):
    priority = frame["priority"]
    roster = old["rosters"][priority]
    q, offsets = meter(roster, old["support"], old["reporters"])
    assert len(q) == 36 and len(offsets) == 85
    values = {
        key: assay(block, roster, offsets) for key, block in frame["assays"].items()
    }
    blank = values.pop("blank")
    out = {}
    for key, probes in values.items():
        holdings = {K: 1} if "+" not in key else {K: 1, J: 1}
        value = sum(
            probes[u] - blank[u] + q.get(u, 0) * holdings.get(u, 0) for u in probes
        )
        out[key] = signed(value)
    assert out == {str(P): 1, str(M): -1, f"{P}+{M}": 0, f"{M}+{P}": 0}
    return out


def check():
    frames = unpack(HERE / "books.json.gz")
    old = unpack(HERE.parent / "books.json.gz")
    assert [f["priority"] for f in frames] == [0, 1]
    panel = {}
    signs = None
    for frame in frames:
        r, pacer = frame["roster"], frame["pacer"]
        measured = inverse_inventory(frame, old)
        assert signs is None or measured == signs
        signs = measured
        histories = defaultdict(dict)
        seen = Counter()
        for t in frame["trials"]:
            first, asked, mode, ops = (
                t[k] for k in ("first", "asked", "mode", "actions")
            )
            assert first in (P, M) and asked in (P, M)
            seen[first, asked, mode] += 1
            other = M if first == P else P
            prefix, delta, _ = decode(ops[:3], r)
            assert prefix == [
                ("grant", first, 1),
                ("ticket", first, J),
                ("ticket", J, K),
            ] and delta == {K: 1}
            actions, _, log = decode(ops, r)
            if mode in ("fixed", "report"):
                assert asked == other
                moved, hold, history = decode(ops[:5], r)
                assert moved[-2:] == [
                    ("grant", other, 1),
                    ("ticket", other, J),
                ] and hold == {J: 1, K: 1}
                histories[mode][first] = history
                early = mode == "fixed" or first == P
                assert actions[5:7] == [("grant", J, 2), ("grant", pacer, 4)]
                expected = (J, pacer) if early else (pacer, J)
                assert len(actions[7:]) == 6
                assert [a[:2] for a in actions[7:]] == [
                    ("ticket", u) for u in expected for _ in range(3)
                ]
                receipts = [u for op, u, _ in log[K] if op == "in"]
                assert receipts == [J, *expected]
                row = dict(
                    first=first,
                    second=asked,
                    mode=mode,
                    sourceAssay=measured[f"{first}+{asked}"],
                    secondAndThirdPayers=receipts[1:],
                    grantsAtJ=2,
                    grantsAtPacer=4,
                )
            else:
                parts = actions[3:]
                question = None
                if mode != "empty":
                    assert parts.pop(0) == ("grant", asked, 1)
                if mode == "empty":
                    assert parts.pop(0) == ("refused", asked)
                elif mode == "open":
                    question = parts.pop(0)
                    side = r[str(asked)][0]
                    target = side[(side.index(J) + 1) % 3] if asked == first else J
                    assert question == ("ticket", asked, target)
                else:
                    assert mode == "hold"
                gifts = sum(a == ("grant", J, 1) for a in parts)
                assert gifts == 3 - int(mode == "open" and first != asked)
                assert [a[-1] for a in parts if a[:2] == ("ticket", J)] == [P, M, K]
                assert (
                    sum(a == ("refused", J) for a in parts) == gifts
                    and len(parts) == 3 + 2 * gifts
                )
                for i, item in enumerate(parts):
                    if item == ("refused", J):
                        assert parts[i + 1] == ("grant", J, 1) and parts[i + 2][:2] == (
                            "ticket",
                            J,
                        )
                assert log[K] == [("in", J, 0)] * 2
                row = dict(
                    first=first,
                    asked=asked,
                    mode=mode,
                    sourceAssay=measured[str(first)],
                    questionPaidTo=question[-1] if question else None,
                    grantsAtJ=gifts,
                    closingCreditAtK=2,
                )
            key = (first, asked, mode)
            assert panel.setdefault(key, row) == row
        for f in (P, M):
            for a in (P, M):
                for mode in ("empty", "hold", "open"):
                    assert seen[f, a, mode] == 1
            for mode in ("report", "fixed"):
                assert seen[f, M if f == P else P, mode] == 1
        assert seen.total() == 16
        for equal in histories.values():
            s, t = equal[P], equal[M]
            assert set(s) == set(t) == {P, M, J, K}
            assert {u for u in s if s[u] != t[u]} == {J}
            assert Counter(s[J]) == Counter(t[J])
            assert s[J] == [("in", P, 0), ("out", K, 0), ("in", M, 0)]
            assert t[J] == [("in", M, 0), ("out", K, 0), ("in", P, 0)]
    return dict(
        collars=[5, 9],
        priorities=[0, 1],
        trialsPerCollar=32,
        reporters=85,
        pacer=pacer,
        signs=signs,
        readings=list(panel.values()),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    body = json.dumps(check(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(body)
    assert body == path.read_text()
    print(
        "Matched every gate and task and the four independent 85-reporter signed assays."
    )
