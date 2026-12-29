"""Verify all upfront budgets against paid paths and read the exterior receiver alone."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parents[1] / "read.py"))
READER = run_path(str(HERE.parent / "read.py"))


def audit(words, roster):
    issues, receipts = Counter(), Counter()
    for name, tape in words.items():
        h = int(name)
        for byte in bytes.fromhex(tape):
            j = byte % 8
            assert j < 6
            if j < 3:
                peer = roster[name]["doors"][j]
                issues[h, peer, byte // 8] += 1
            else:
                peer = roster[name]["incoming"][j - 3]
                receipts[peer, h, byte // 8] += 1
    assert issues == receipts
    return issues


def check():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    a, b, c = data["homes"]
    left, right = data["witnesses"]
    roster = data["roster"]
    bench, depth = BASE["inputs"]()
    assert not data["collectors"]
    donors = data["donors"]
    for i, donor in enumerate(donors):
        target, other = ((b, c), (c, b))[i]
        receiver = (left, right)[i]
        row = data["rows"][str(donor)]
        for name, codes in (
            ("plain", {b: 0, c: 0}),
            ("tags", {b: 2, c: 4}),
            ("swapped", {b: 4, c: 2}),
        ):
            loaded = {h for h, s in bench.items() if s[0]} | {a}
            used = {b: 1, c: 1, 30: 2}
            counts = Counter()
            for n in range(4):
                if n:
                    one = row["split"][name][n - 1]
                    trail = BASE["FLIGHT"](donor, one, roster, [])
                    assert [(u, v) for u, v, _ in trail] == BASE["predict"](
                        bench, loaded, used, donor
                    )
                    if n == 1:
                        assert trail[-1][1] == target and all(
                            depth[v] < 6 for _, v, _ in trail
                        )
                    if n == 2:
                        assert (
                            trail[-1][1] not in (left, right)
                            and depth[trail[-1][1]] == 6
                        )
                    if n == 3:
                        assert trail[-1][1:] == (
                            receiver,
                            codes[target],
                        ) and target in [u for u, _, _ in trail]
                    counts += audit(one["words"], roster)
                arm = row["budgets"][str(n)]
                shot = arm["shots"][name]
                words = shot["words"]
                assert shot["loss"] == 0 and audit(words, roster) == counts
                for cut, prices in arm["prices"].items():
                    assert BASE["quote"](prices, a, roster) == 1
                    assert BASE["quote"](prices, target, roster) == (1 if n else 2)
                    assert BASE["quote"](prices, other, roster) == 2
                    for w in (left, right):
                        cost = BASE["quote"](prices, w, roster)
                        if cut == "end":
                            assert cost == (1 if w == receiver and n == 3 else 2)
                dest = 118 if target == b and n == 3 else 124
                assert BASE["FLIGHT"](115, arm["probe"], roster, []) == [(115, dest, 0)]
                if n < 3:
                    assert all(not words.get(str(h)) for h in (left, right))
                else:
                    assert READER["decode"](words, {left: b, right: c}, codes) == target
                    readings = bytes.fromhex(words[str(target)])
                    assert [u % 8 >= 3 for u in readings] == [True, True, False]
                    assert readings[-1] >> 3 == codes[target]
                    assert not words.get(str(other))
                    assert len(bytes.fromhex(words[str(receiver)])) == 1
        split = row["split"]["plain"]
        homes = {h for shot in split for h in shot["words"]}
        joined = {h: "".join(shot["words"].get(h, "") for shot in split) for h in homes}
        same = joined == row["budgets"]["3"]["shots"]["plain"]["words"]
        assert same == (target == c)
        print(
            f"Three upfront grants at …{str(donor)[-6:]}: …{str(target)[-6:]} pays on receipt 2; "
            f"…{str(receiver)[-6:]} receives its report on receipt 1."
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
