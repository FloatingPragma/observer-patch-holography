"""Which comparison can X make on its first two incoming payments?"""

from collections import Counter
from gzip import decompress
import json
from hashlib import sha256
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "disclosure.py"))
DIGEST = "83ee41c5555d4d7041776abd130377fdc30bbda45edc30f667e1121a225fc56b"
signs = D["signs"]
DOSES = {"311", "221", "211", "401", "301", "310"}


def check_panel(base, panel, turn, device):
    assert (panel["mount"], panel["turn"]) == (base["mount"], turn)
    c = base["cells"][turn]
    e, g, v, u, x, j = panel["sites"]
    assert [e, g, v, u, x] == [c[k] for k in (f"e{1 - turn}", "g", "v", "u", "x")]
    assert j == base["root"]
    assert (x, j) == (
        ((1565, 17)[turn], 1028)
        if panel["mount"][0] == 4
        else ((32674417, 33363993)[turn], 32674306)
    )
    assert set(panel["changes"]) == DOSES
    data = {}
    controls = {}
    by_cell = {}
    exterior_books = {}
    endpoint = None
    private = {
        str(site)
        for cell in base["cells"]
        for key, site in cell.items()
        if key not in ("x", "y")
    }
    assert len(private) == 39
    for tag, cfg, t in device["programs"]():
        if t != turn:
            continue
        record = panel["trials"][tag]
        control = tag[1] == "0" and int(tag[0]) in (0, 1 << turn)
        assert set(record) == {"direct"} | (DOSES if control else {"311"})
        old = base["records"][tag + "0"]
        pre = record["direct"]
        assert pre == dict(
            e=old[str(e)], r=old[str(x)], j=old[str(j)], emarks=[0], rmarks=[0]
        )
        y = signs(pre["j"])
        assert len(y) == 3 and signs(pre["r"]) == (y[1 - t if j == 1028 else t],)
        for key, out in record.items():
            if key == "direct":
                continue
            delta = panel["changes"][key]
            for name, site in (("e", e), ("r", x), ("j", j)):
                assert out[name] == pre[name] + delta.get(str(site), "")
            assert out["j"] == pre["j"]
            for letter in delta.values():
                assert all(b // 8 == 7 for b in bytes.fromhex(letter))
            for name in ("r", "e"):
                assert len(out[name + "marks"]) == len(signs(out[name]))
                assert out[name + "marks"][0] == 0
            if control:
                controls.setdefault(key, []).append((out["r"], out["rmarks"]))
        post = record["311"]
        bit = post["rmarks"][1]
        assert bit in (0, 1) and bit == cfg[t][2 - t]
        assert post["rmarks"] == [0, bit] + ([2] if turn and x != 17 else [])
        parity = signs(post["r"])[0] * (-1) ** bit
        z, m, n = [prod(signs(base["records"][tag + s][str(j)])) for s in "047"]
        assert parity == z * n
        ext = {k: s for k, s in old.items() if k not in private}
        assert exterior_books.setdefault(y, ext) == ext
        counts = {}
        for site in private:
            tokens = bytes.fromhex(old[site])
            credit = sum(b % 8 >= 3 for b in tokens)
            counts[site] = (credit, len(tokens) - credit)
            mask = 0
            for b in tokens:
                mask |= b // 8
            assert mask == 7
        if endpoint is None:
            endpoint = counts
        assert counts == endpoint
        assert by_cell.setdefault((y, n), record["311"]) == post
        data[int(tag[0]), int(tag[1])] = (z, m, n, parity, y, bit, post["r"], pre["j"])
    assert len(data) == len(panel["trials"]) == 64 and len(by_cell) == 16
    for dose, (left, right) in controls.items():
        assert left[0] == right[0]
        assert (left[1] != right[1]) == (dose == "311")
        if dose == "311":
            assert (left[1][1], right[1][1]) == (0, 1)
    pools = []
    for a, axis in enumerate((0, 1, 2) if turn else (0, 4, 7)):
        pool = []
        for s in (1, -1):
            pole = [data[ticket] for ticket in device["enroll"](axis, s < 0)]
            assert len(pole) == 32
            pool.extend(pole)
            if a != 1:
                pair = Counter((z, n) for z, m, n, *_ in pole)
                split = (s, -s) if a == 0 else (-s, s)
                assert pair == Counter({(s, s): 8, split: 24})
                assert sum(m == -s for z, m, *_ in pole) == 24
                assert Counter((y, n) for z, m, n, p, y, *_ in pole) == Counter(
                    {cell: pair[prod(cell[0]), cell[1]] // 4 for cell in by_cell}
                )
        pools.append(pool)
    # Remove either ingredient at X. The stamp alone and the bare words tie.
    for indices in ((6, 7), (5,), (7,)):
        tables = [Counter(tuple(r[i] for i in indices) for r in pool) for pool in pools]
        assert tables[0] == tables[1] == tables[2]
    assert [sum(r[3] < 0 for r in pool) for pool in pools] == [48, 32, 48]
    for indices in ((5, 6), (2, 4)):
        a, b, c = [
            Counter(tuple(r[i] for i in indices) for r in pool) for pool in pools
        ]
        assert a == c and sum((a | b).values()) == 80
    print(
        panel["mount"],
        turn,
        x,
        "64/64 predictions, 311 separates, five controls tie. Z:M 80, Z:N 64 of 128.",
    )


def check_opening(base, late, opening):
    assert opening["mount"] == late["mount"] and opening["turn"] == late["turn"]
    assert opening["trials"].keys() == late["trials"].keys()
    e, _, _, _, x, j = late["sites"]
    seen = {}
    identical = 0
    for tag, grants in opening["trials"].items():
        recorded = late["trials"][tag]
        assert set(grants) == set(recorded) - {"direct"}
        original = base["records"][tag + "0"]
        for dose, trial in grants.items():
            words = original | trial["changed"]
            reply = trial["reply"]
            assert [reply[k] for k in ("e", "r", "j")] == [
                words[str(i)] for i in (e, x, j)
            ]
            if len(grants) > 1:
                seen.setdefault(dose, []).append((reply["r"], reply["rmarks"]))
        reply = grants["311"]["reply"]
        assert all(reply[key] == recorded["311"][key] for key in ("r", "rmarks"))
        y = signs(reply["j"])
        u = signs(reply["r"])[0]
        p = u * (-1) ** reply["rmarks"][1]
        if x == 33363993:
            assert y == (-1, signs(original[str(j)])[0], signs(original[str(j)])[2])
            rebuilt = (y[1], u, y[2])
        else:
            assert reply["j"] == original[str(j)]
            rebuilt = y
        assert rebuilt == signs(original[str(j)])
        identical += prod(y) == prod(rebuilt)
        assert prod(rebuilt) * p == prod(signs(base["records"][tag + "7"][str(j)]))
    assert identical == (32 if x == 33363993 else 64)
    for dose, (left, right) in seen.items():
        assert (left != right) == (dose == "311")
    print(
        x,
        "all grants at launch. J product preserved",
        identical,
        "of 64, restored with X 64.",
    )


def main():
    path = D["SOURCE"] / "device.py"
    assert sha256(path.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(path))
    base = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    panels = D["archive"](HERE, DIGEST)
    raw = decompress((HERE / "opening.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "e21569543964aeafacc2eeb21d7b5796be1bc85423c3f204e838fe4f3da5dcf0"
    )
    openings = json.loads(raw)
    assert len(openings) == len(panels)
    assert [b["mount"] for b in base] == [[4, 1], [5, 1], [6, -1]]
    assert len(panels) == 6
    for i, panel in enumerate(panels):
        check_panel(base[i // 2], panel, i % 2, device)
        check_opening(base[i // 2], panel, openings[i])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
