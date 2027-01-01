"""Pair each probe issue with its receipt and compare first reports on three continuations."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE.parent / "transfer.py"))
S = T["S"]
DIGESTS = {
    270: ("books", "9a05aa8d66493a47190f8e93ecb939141bef968991b5426796d3fa5e4a9d7748"),
    268: ("second", "62434c0fdb655c3b3f0bfd534dbd904bfa2858d563814c1195a731d8923d5894"),
}


def archive(payer):
    name, digest = DIGESTS[payer]
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == digest
    data = json.loads(raw)
    assert data["original"] == data["replaced"]
    return data


def response(payer, row, books, start, buyer, path, roster):
    # Only this relay issues before the probe. Its free issue turns the door again.
    payee, end, op, length = (221, 327, 1, 12) if payer == 270 else (219, 323, 2, 18)
    grant = [payer, 1, 1]
    assert row["parked"] == dict(grant=grant, parked=grant, books={})
    assert row["paid"] == dict(
        grant=grant,
        parked=[payee, length, 1],
        books={str(payer): f"{op:02x}", str(payee): "05"},
    )
    near, _, word = books[str(payer)]
    assert word == "03" and near[op] == payee and near[(op + 1) % 3] == end
    assert books[str(payee)][1][2] == payer and str(end) not in books
    begin = {h: v.copy() for h, v in start.items()}
    S["deliver"](begin, payee, begin[payer])
    # Predict the whole path from the original one before reading the new probe.
    if payer in path:
        cut = path.index(payer)
        assert path[cut + 1] == payee and end not in path[:cut]
        prediction = list(path[: cut + 1]) + [end]
    else:
        cut = len(path)
        prediction = list(path)
    new = row["trials"][str(buyer)]
    marked = new["books"]
    plain = {h: bytes(x & 7 for x in bytes.fromhex(w)).hex() for h, w in marked.items()}
    # All recorded endpoints here are working registers.
    actual, _ = T["SOURCE"]["ROUTE"](buyer, plain, roster, -1)
    assert actual == prediction and all(h in roster for h in actual)
    three = {
        h: bytes(x & 63 for x in bytes.fromhex(w)).hex() for h, w in marked.items()
    }
    seen = T["read"](actual, begin, dict(new, books=three), marked)
    return new, seen, cut


def maximum(hist):
    return sum(
        max(n for (k, _), n in hist.items() if k == record)
        for record in {k for k, _ in hist}
    )


def check():
    data = {payer: archive(payer) for payer in DIGESTS}
    pre = T["load"](HERE.parent / "past.json.gz")
    roster = {
        int(h): v
        for h, v in T["load"](HERE.parent / "census.json.gz")["roster"].items()
    }
    counts = {payer: Counter() for payer in data}
    missing = Counter()
    grouped, flag, three = Counter(), Counter(), Counter()
    handled = set()
    for _, buyer, arm, price, path, start, trial, extra in T["panels"]():
        if 31 not in path or path[path.index(31) - 1] != 14:
            continue
        j = path.index(31)
        handled.add((arm, str(buyer)))
        orig = T["read"](path, start, trial, extra)
        before = S["result"](orig)
        ctrl = extra.get("31", trial["books"]["31"])
        bits = int(ctrl[:2], 16) >> 3
        record = (bits, *trial["readings"]["31"][0])
        assert T["decoder"](orig[31][0][1], bits) == before
        assert orig[31][0][1][25] == 111 + price
        for payer, lab in data.items():
            new, seen, cut = response(
                payer, lab[arm], pre["at25/" + arm], start, buyer, path, roster
            )
            assert new["purchase"] == trial["purchase"]
            after = S["result"](seen)
            if cut < j:
                assert payer == 270 and buyer == 104 and not seen[31]
                assert after == "neither" and before == "46 alone"
                missing[arm] += 1
                continue
            assert not set(path[: j + 2]) & ({270, 221} if payer == 270 else {268, 219})
            assert new["books"]["31"][:2] == ctrl[:2]
            assert path[j + 1] == 46
            for h in (31, 46):
                assert orig[h][0] == seen[h][0]
                assert new["readings"][str(h)][0] == trial["readings"][str(h)][0]
            counts[payer][before, after] += 1
            # Retrospective rules for the cases where a call arrives.
            if payer == 270:
                assert after == (
                    "46 alone" if bits == 13 else ("neither" if bits == 5 else before)
                )
                for paid, target in ((0, before), (1, after)):
                    grouped[record, target] += 1
                    flag[(record, paid), target] += 1
                    three[(record, 270 * paid), target] += 1
            else:
                assert after == (
                    "14 alone" if bits == 5 and record[2] == 156 else "neither"
                )
                if buyer != 104:
                    three[(record, 268), after] += 1
            if buyer in (7, 52) and arm == "original":
                assert j == (20 if buyer == 7 else 15)
                assert record == (5, 105, 157 if buyer == 7 else 156, 113)
                assert before == ("46 first" if buyer == 7 else "14 first")
                if payer == 270:
                    assert cut == (45 if buyer == 7 else 40)
                    assert new["books"]["327"] == "eb" and after == "neither"
                else:
                    assert cut == (125 if buyer == 7 else 132)
                    assert new["books"]["323"] == ("fb" if buyer == 7 else "eb")
                    assert after == ("neither" if buyer == 7 else "14 alone")
    for lab in data.values():
        assert handled == {(arm, k) for arm, row in lab.items() for k in row["trials"]}
    assert missing == dict(original=1, parked=1, replaced=1)
    assert counts[270] == {
        ("neither", "neither"): 33,
        ("14 first", "neither"): 16,
        ("14 alone", "neither"): 8,
        ("46 first", "46 alone"): 6,
        ("46 first", "neither"): 4,
        ("46 first", "46 first"): 2,
    }
    assert counts[268] == {
        ("neither", "neither"): 33,
        ("14 first", "14 alone"): 16,
        ("14 alone", "14 alone"): 8,
        ("46 first", "neither"): 12,
        ("46 alone", "neither"): 3,
    }
    assert maximum(grouped) == 104 and maximum(flag) == 138 and maximum(three) == 207
    print(
        "At 31: 69 matched calls after 270, 34 changes. All 72 after 268, 31 changes."
    )
    print(
        "Both physical route forecasts pass. Best two-program scores:",
        maximum(grouped),
        maximum(flag),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
