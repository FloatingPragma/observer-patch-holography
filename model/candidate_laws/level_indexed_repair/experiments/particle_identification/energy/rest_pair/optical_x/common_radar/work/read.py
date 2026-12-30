"""Check the paid work ruler, the radar books and each exposed collar boundary."""

from collections import defaultdict
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE.parents[4] / "levels.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def radar_ticks(archive, endpoint):
    a = str(archive["sites"][0])
    row = archive["shots"][str(endpoint)]
    dates = []
    now = 0
    for word in bytes.fromhex(row["pages"][a]):
        op = word % 8
        if op < 3:
            dates.append(now)
        elif row["priority"][a][op - 3] == archive["motor"]:
            now += 1
    assert len(dates) == 2
    return dates[1] - dates[0]


def column(data, buyer, row):
    sites, chart = data["sites"], data["roster"]
    assert set(data["meter"]) == set(chart) and set(row["words"]) <= set(chart)
    sent, received = defaultdict(bytearray), defaultdict(bytearray)
    issues = {}
    losses = [0, 0]
    inventory_change = 0
    for key, (opening, hand, credit, debit) in data["meter"].items():
        u = int(key)
        stock = opening + (96 if u == buyer else 0)
        doors, incoming = chart[key]
        n = 0
        for word in bytes.fromhex(row["words"].get(key, "")):
            mask, op = divmod(word, 8)
            if op < 3:
                assert hand == op and stock > 1
                stock -= 1
                n += 1
                debit += 1
                hand = (hand + 1) % 3
                v = doors[op]
                physical = G["door"](202, u, op)[0]
                if v is None:
                    losses[int(not G["drains"](202, physical))] += 1
                else:
                    assert physical == v
                    sent[u, v].append(mask)
            else:
                assert 3 <= op < 6
                stock += 1
                credit += 1
                received[incoming[op - 3], u].append(mask)
        assert stock in (0, 1)
        if u == sites[0]:
            assert [stock, hand, credit, debit] == row["closing"]
            assert row["returned"] == stock + 1
        inventory_change += stock - opening
        issues[u] = n
    assert sent == received and sum(losses) == row["loss"]
    assert inventory_change + sum(losses) == (96 if buyer is not None else 0)
    return issues, losses


def read():
    archive = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")
    assert len(archive) == 10 and len(parent) == 5
    results = {}
    for key, data in archive.items():
        arm, width = key.rsplit("/", 1)
        radar = parent[arm]
        sites = data["sites"]
        assert sites == radar["sites"] and data["path"] == radar["path"]
        prev = defaultdict(bytearray)
        route, raw = data["path"], bytes.fromhex(radar["prefix"])
        for u, v, s, r in zip(route[:-1], route[1:], raw[::2], raw[1::2], strict=True):
            prev[u].append(s)
            prev[v].append(r)
        assert data["prefix"] == {str(u): p.hex() for u, p in prev.items()}
        ticks = [radar_ticks(radar, n) for n in (1, 2, 3)]
        assert ticks == [1, 2, 3]
        rows = data["rows"]
        blank, loss = column(data, None, rows["off"])
        assert not any(blank.values()) and loss == [0, 0]
        a, b, c, d = sites
        next_words = rows["off"]["next"]
        assert set(next_words) == {str(a), str(b)}
        depart, arrive = [bytes.fromhex(next_words[str(v)]) for v in (a, b)]
        assert len(depart) == len(arrive) == 1 and depart[0] // 8 == arrive[0] // 8
        assert data["roster"][str(a)][0][depart[0] % 8] == b
        assert data["roster"][str(b)][1][arrive[0] % 8 - 3] == a
        cols, boundaries = {}, []
        for u in sites:
            counts, losses = column(data, u, rows[str(u)])
            cols[u] = {v: counts[v] - blank[v] for v in sites}
            boundaries.append(tuple(losses))

        def squared(u, v):
            return cols[u][u] + cols[v][v] - cols[u][v] - cols[v][u]

        radial = [squared(a, v) for v in (b, c, d)]
        edges = [squared(a, b), squared(b, c), squared(c, d)]
        assert min(radial + edges) > 0
        # Times in a common motor period. Launch phase is shared between
        # mirror copies; the two closing phases vary independently. This
        # affine contrast attains its extrema on the closed unit cube.
        n_b, _, n_d = ticks
        contrasts = [
            2 * (n_d + stop_d - start) - 3 * (n_b + stop_b - start)
            for start, stop_b, stop_d in product((0, 1), repeat=3)
        ]
        assert min(contrasts) == 0 and 4 * radial[2] < 9 * radial[0]
        assert all(radial[j] != radial[0] * ticks[j] ** 2 for j in (1, 2))
        assert len(set(boundaries)) == 1
        results[key] = (radial, edges, boundaries[0])
    scale = results["gravity/blank/14"][0][0]
    assert scale == 196 and all(
        r[1] != 4 * scale and r[2] != 9 * scale for r, _, _ in results.values()
    )
    for arm in ("blank", "C3", "direct"):
        assert results[f"gravity/{arm}/14"] == results[f"gravity/{arm}/18"]
    for width in (3, 4):
        assert results[f"optical/1/{width}"] == results[f"optical/-1/{width}"]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, (radial, edges, losses) in read().items():
        print(
            key,
            "endpoint and consecutive-link squares × 288:",
            radial,
            edges,
            "physical/collar losses per 96:",
            losses,
        )
