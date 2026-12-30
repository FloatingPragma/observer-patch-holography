"""Decode two bits at Z solely from the two registered pairs of receipt slots."""

from collections import defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
L, U, Z, V = 32676876, 32670739, 32670748, 32670751
EARLY, LATE = 32673408, 32677859


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def contacts(row, roster):
    sent, received = defaultdict(list), defaultdict(list)
    for key, page in row.items():
        u = int(key)
        for word in bytes.fromhex(page):
            mark, op = divmod(word, 8)
            assert op < 6
            if op < 3:
                v = roster[key][0][op]
                assert v is not None
                sent[u, v].append(mark)
            else:
                v = roster[key][1][op - 3]
                assert v is not None
                received[v, u].append(mark)
    assert sent == received
    return sent


def decode(spec, old, mode):
    roster = spec["roster"]
    listener, u, z, v = [spec["initial"][str(h)] for h in (L, U, Z, V)]
    assert (
        old["receiver"] == listener
        and listener["stock"] == 2
        and listener["marks"] == 15
    )
    f = contacts(spec["forward"], roster)
    a = spec["accepted"]
    if mode == "shutter":
        assert not f and u == a and not a["pages"]
    else:
        assert f == {(L, U): [15]}
        assert bytes.fromhex(a["words"])[-1] // 8 == 15
        assert a["pages"] == listener["pages"] and a["stock"] == u["stock"] + 1
    # These two questions read only U's acquired pair pages. The experiment
    # labels are used strictly after the two compact measurement bits are read.
    ab = a["pages"].get("3")
    ac = a["pages"].get("5")
    local = (
        ab is not None and (ac is None or ac[0] not in (EARLY, LATE)),
        any(p and p[0] == LATE for p in (ab, ac)),
    )
    results = []
    accumulated = ""
    for row in spec["rounds"]:
        offered = contacts(row, roster)
        for payer in (U, V):
            assert {t for t in offered if t[0] == payer} == {
                (payer, w) for w in roster[str(payer)][0]
            }
        assert len(offered) == 6 and all(len(v) == 1 for v in offered.values())
        # Z uses its own receipt window, with no page, clock synchronization
        # or upstream author available to the decoder.
        seg = bytes.fromhex(row[str(Z)])
        assert len(seg) == 2 and all(3 <= s % 8 < 6 for s in seg)
        seen = [roster[str(Z)][1][s % 8 - 3] for s in seg]
        assert seen in ([U, V], [V, U])
        results.append(seen[0] == U)
        accumulated += row[str(Z)]
    assert spec["final"]["words"] == z["words"] + accumulated
    assert tuple(results) == (local if mode != "constant" else (True, True))
    return tuple(results)


def main():
    data = load(HERE / "books.json.gz")
    archives = {
        k: load(HERE.parent / path)
        for k, path in (("ordinary", "books.json.gz"), ("held", "singleton.json.gz"))
    }
    groups = defaultdict(dict)
    latest = {}
    for key, row in data.items():
        width, sense, setting, bit, spot = key.split("/")
        original = archives["held" if setting == "BC" else "ordinary"][sense]["rows"][
            f"{setting}/{bit}/{spot}"
        ]
        assert set(row) == {"active", "shutter", "constant"}
        signs = {mode: decode(arm, original, mode) for mode, arm in row.items()}
        assert signs["shutter"] == (False, False) and signs["constant"] == (True, True)
        groups[width, sense, setting][bit, spot] = signs["active"]
        # Normalize registered physical payers, marks and tickets across widths.
        normalized = {}
        for mode, arm in row.items():
            normalized[mode] = (
                arm["initial"],
                arm["accepted"],
                arm["final"],
                contacts(arm["forward"], arm["roster"]),
                [contacts(r, arm["roster"]) for r in arm["rounds"]],
                signs[mode],
            )
        subkey = (sense, setting, bit, spot)
        if subkey in latest:
            assert normalized == latest[subkey]
        latest[subkey] = normalized
    assert len(data) == 80 and len(groups) == 20 and len(latest) == 40
    for width in ("3", "4"):
        for sense in ("-1", "1"):
            for setting, n in (
                ("empty", 4),
                ("AB", 3),
                ("AC", 3),
                ("both", 1),
                ("BC", 4),
            ):
                scores = groups[width, sense, setting]
                assert set(scores) == {
                    (b, s) for b in ("2", "4") for s in ("early", "late")
                }
                assert len(set(scores.values())) == n
                assert (scores["2", "early"] == scores["2", "late"]) == (
                    setting in ("AB", "both")
                )
                assert (scores["4", "early"] == scores["4", "late"]) == (
                    setting in ("AC", "both")
                )
            print(
                width, sense, "4,3,3,1,4 distinguishable histories from Z's payments."
            )
    print(
        "All shutter and constant-report controls reproduced on the same prepared catches."
    )


if __name__ == "__main__":
    assert __debug__
    main()
