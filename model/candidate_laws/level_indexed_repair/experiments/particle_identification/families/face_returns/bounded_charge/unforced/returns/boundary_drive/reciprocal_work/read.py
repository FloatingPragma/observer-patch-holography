"""Check all grant balances, four local journals and the field-reversal comparison."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import struct

HERE = Path(__file__).resolve().parent
BONDS = ((3225, 3048), (3046, 2875))
WATCH = (*BONDS[0], *BONDS[1])


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def audit():
    home = HERE.parents[3]
    sites, rows, outlets = run_path(str(home / "outlet_fraction/read.py"))["graph"]()
    prior = load(HERE.parent / "same_history/books.json.gz")
    index = {u: i for i, u in enumerate(sites)}
    peers = {u: sorted(v for v in rows[u] if v in index) for u in sites}
    natural = [(3048, 769), (3048, 771), (3046, 808), (2875, 846)]
    all_arms = {}
    for biased, file in ((False, "books.json.gz"), (True, "biased.json.gz")):
        d = load(HERE / file)
        assert d["sites"] == sites
        expected = (253, 254) if biased else (247, 251, 253, 254)
        assert set(d["gates"]) == set(map(str, expected))
        for j, (owner, credit) in zip((247, 251, 253, 254), natural, strict=True):
            if j not in expected:
                continue
            gate = d["gates"][str(j)]
            assert gate["owner"] == owner and gate["gate"][-1] == credit == gate["before"][str(owner)][1]
            if j in (247, 251):
                assert gate["hand"] == prior["cuts"][str(j)]["prefix"]["hand"]
            if j in (253, 254):
                if biased:
                    assert gate["gate"] == unbiased["gates"][str(j)]["gate"]
                    assert gate["hand"] == unbiased["gates"][str(j)]["hand"]
                if j == 254:
                    assert gate["gate"][2] % 8 == rows[3046].index(2875)
                    assert gate["gate"][3] % 8 - 3 == peers[2875].index(3046)
            if biased:
                programs = {(u, n, k) for u in BONDS[0] for n in (128, 512) for k in (0, 1)}
            elif j in (247, 251):
                programs = {(u, n, 1) for u in WATCH for n in (1, 128, 512)}
            else:
                programs = {(u, 128, k) for u in BONDS[0] for k in (0, 1)} | {
                    (owner, 0, k) for k in (0, 1)}
            assert set(gate["panel"]) == {f"{u}/{n}/{k}" for u, n, k in programs}
            for key, arm in gate["panel"].items():
                source, dose, keep = map(int, key.split("/"))
                funding = Counter({source: dose})
                if biased:
                    funding[2388] += dose
                raw = bytes.fromhex(arm["paid"])
                assert len(raw) == len(sites) * 12
                paid = dict(zip(sites, struct.iter_unpack("<III", raw), strict=True))
                assert sum(paid[u][k] for u, k in outlets) == funding.total() + keep
                for i, u in enumerate(sites):
                    issued = sum(paid[u])
                    full, rest = divmod(issued, 3)
                    hand = gate["hand"][i]
                    assert paid[u] == tuple(full + ((k - hand) % 3 < rest) for k in range(3))
                    received = sum(paid[v][rows[v].index(u)] for v in peers[u])
                    assert issued - received == funding[u] + keep * (u == owner)
                words = {int(u): bytes.fromhex(a) for u, a in arm["local"].items()}
                assert set(words) == set(WATCH)
                for u, w in words.items():
                    hand, stock = gate["hand"][index[u]], 1 + funding[u] + keep * (u == owner)
                    tally = Counter()
                    for b in w:
                        k = b % 8
                        tally[k] += 1
                        if k < 3:
                            assert k == hand and stock >= 2
                            hand, stock = (hand + 1) % 3, stock - 1
                        else:
                            assert 3 <= k < 3 + len(peers[u])
                            stock += 1
                    assert stock == 1 and tuple(tally[k] for k in range(3)) == paid[u]
                    for k, v in enumerate(peers[u]):
                        assert tally[k + 3] == paid[v][rows[v].index(u)]
                current = []
                for a, b in BONDS:
                    for u, v in ((a, b), (b, a)):
                        out = rows[u].index(v)
                        inc = 3 + peers[v].index(u)
                        assert [x // 8 for x in words[u] if x % 8 == out] == [
                            x // 8 for x in words[v] if x % 8 == inc]
                    current.append(paid[a][rows[a].index(b)] - paid[b][rows[b].index(a)])
                all_arms[biased, j, source, dose, keep] = tuple(current), paid
        if not biased:
            unbiased = d

    for j in (247, 251):
        for n, expect in ((1, 0), (128, 14), (512, 58)):
            ca, cb, cc, cd = [all_arms[False, j, u, n, 1][0] for u in WATCH]
            assert ca[1] - cb[1] == cc[0] - cd[0] == expect
            expected = {1: (1, 1, 0, 0), 128: (20, 6, 20, 6), 512: (81, 23, 83, 25)}
            assert (ca[1], cb[1], cc[0], cd[0]) == expected[n]

    for n, abs_field, response in ((128, 7, 0), (512, 29, 1)):
        for j in (253, 254):
            source_effect = []
            for u, sign in zip(BONDS[0], (1, -1), strict=True):
                off, on = [all_arms[True, j, u, n, keep][0] for keep in (0, 1)]
                assert off[1] == sign * abs_field
                source_effect.append(on[0] - off[0])
            assert source_effect == [response, 0]
        for u in BONDS[0]:
            before, after = [all_arms[True, j, u, n, 1][1] for j in (253, 254)]
            for h in sites:
                for k in range(3):
                    assert before[h][k] - after[h][k] == int((h, rows[h][k]) == BONDS[1])
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "reciprocal-bond-charge" and deck["rows"] == ["OW-01", "OW-12", "OW-20"]
    values = [[item["value"] for item in frame["values"]] for frame in deck["frames"]]
    assert values == [["14 / 14", "58 / 58"], ["+7 / −7", "+29 / −29"], ["0 / 0", "+1 / 0"]]
    return all_arms


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    arms = audit()
    print("Swapped working bonds at both gates: 0/0, 14/14 and 58/58.")
    for n in (128, 512):
        for u in BONDS[0]:
            off, on = [arms[True, 253, u, n, k][0] for k in (0, 1)]
            print(n, u, "parked-unit target current", off[1], "extra source work", on[0] - off[0])
