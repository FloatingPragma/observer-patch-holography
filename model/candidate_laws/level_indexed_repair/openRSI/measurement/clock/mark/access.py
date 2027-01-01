"""Verify the blind decision bounds and the N-first grant on both gate orders."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE.parent / "disclosure.py"))
DIGEST = "f5692a039fe37bfc21f519a5ffa2e57c043231cfe809ddf559db531ad02a6a2e"
signs = D["signs"]


def project(base, lab, device, turn):
    assert lab["mount"] == base["mount"] and lab["turn"] == turn
    e, g, x, y, j = lab["sites"]
    c = base["cells"][turn]
    assert [e, g, x, y, j] == [c[f"e{1 - turn}"], c["g"], c["x"], c["y"], base["root"]]
    for pair in base["cells"]:
        assert pair["u"] % 2 == 0 and pair["v"] % 2 == 1
        for sender, receiver in ("uv", "vu"):
            assert pair[receiver] in base["chart"][str(pair[sender])][0]
    seen = {}
    for tag, trial in lab["trials"].items():
        old = base["records"][tag + "7"]
        before = trial["direct"]
        assert before == dict(e=old[str(e)], r="", j=old[str(j)], emarks=[0], rmarks=[])
        less, full = trial["2"], trial["3"]
        assert less["r"] == "" and less["rmarks"] == []
        assert signs(full["r"]) == (-1,)
        assert full["y"].startswith(old[str(y)])
        b = signs(full["y"])[0]
        (stamp,) = full["rmarks"]
        assert (b, stamp) not in seen
        seen[b, stamp] = full["r"]
    assert set(seen) == set(product((-1, 1), (0, 1))) and len(set(seen.values())) == 1
    rows = {}
    for tag, cfg, t in device["programs"]():
        if t != turn:
            continue
        v, first = map(int, tag[:2])
        split = device["rotate"](v) if turn else v
        a = cfg[turn][0]
        chosen = cfg[turn][1 + t]
        bit = cfg[turn][2 - t]
        assert a ^ bit == split.bit_count() % 2
        assert chosen ^ bit == (split & ~(1 << turn)).bit_count() % 2
        n = base["records"][tag + "7"]
        assert not n[str(x)] and signs(n[str(y)]) == ((-1) ** chosen,)
        if tag in lab["trials"]:
            assert lab["trials"][tag]["3"]["rmarks"] == [bit]
        rows[v, first] = (split, a ^ bit, chosen ^ bit)
    assert len(rows) == 64 and len(lab["trials"]) == 4
    return rows


def counts(device, turn, rows):
    pools = []
    for axis in (0, 1, 2) if turn else (0, 4, 7):
        tickets = [
            ticket
            for minus in (False, True)
            for ticket in device["enroll"](axis, minus)
        ]
        assert len(tickets) == 64
        # Conditional on every nonempty split all orientations are equiprobable.
        pop = Counter(tickets)
        assert all(len({pop[v, x] for x in range(8)}) == 1 for v in range(8))
        pools.append([rows[t] for t in tickets])
    assert [sum(u for d, u, v in pool) for pool in pools] == [48, 32, 48]
    assert [sum(v for d, u, v in pool) for pool in pools] == [16, 24, 24]
    assert [sum(d >> 2 for d, u, v in pool) for pool in pools] == [48, 48, 32]
    if turn == 0:
        # All choices of the first payer, with the C writer made public.
        for mask in range(8):
            tables = []
            for axis in (0, 4):
                table = Counter(
                    (x ^ (v & mask), (x ^ v) >> 2)
                    for minus in (False, True)
                    for v, x in device["enroll"](axis, minus)
                )
                tables.append(table)
            assert tables[0] == tables[1]


def main():
    raw = decompress((HERE / "other.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    books = json.loads(raw)
    path = D["SOURCE"] / "device.py"
    assert sha256(path.read_bytes()).hexdigest() == D["DEVICE_DIGEST"]
    device = run_path(str(path))
    base = D["archive"](D["SOURCE"], D["SOURCE_DIGEST"])
    assert len(books) == 6 and len(base) == 3
    for k, lab in enumerate(books):
        rows = project(base[k // 2], lab, device, k % 2)
        counts(device, k % 2, rows)
        print(lab["mount"], k % 2, "N first, four controls. Z:N 72/128 at X and Y.")
    print("Active C, straight. Both Z:M pools agree on each first-payer menu.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
