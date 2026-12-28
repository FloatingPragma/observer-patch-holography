"""Acquire four independent hand preparations and two honest serial order controls."""

from dataclasses import replace
from functools import cache
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from pilot import DRAIN, DETECTORS, SOURCES, WORDS, collar, hands_for, neighbours
from engine import Settlement
from continuation import reserve, advance_reserved


@cache
def origin(device):
    name = "held-books.json.gz" if device == "held" else "books.json.gz"
    return json.loads(gzip.decompress((HERE.parent / name).read_bytes()))


def archived(device, opening, source):
    label = "" if device == "held" else "/blank"
    return origin(device)["shots"][f"{opening}/{source}{label}"]["books"]


@cache
def geometry(radius):
    mesh, index, _ = collar(DRAIN, radius)
    loc = {
        2 * h + l: 2 * i + l for h, i in index.items() if h % 257 != 139 for l in (0, 1)
    }
    near = {u: tuple(2 * h + 1 - u % 2 for h in neighbours(u // 2)) for u in loc}
    return mesh, loc, near


def instrument(radius, device, opening, first, configuration):
    mesh, loc, near = geometry(radius)
    hand, mask = mesh.hand.copy(), mesh.mask.copy()
    for u, h in hands_for(near, opening).items():
        hand[loc[u]] = h
    if device == "held":
        hand[loc[1285]] = (hand[loc[1285]] + 1) % 3
        for i, src in enumerate(SOURCES):
            mask[loc[src]] = 1 << i
    for name, tape in archived(device, opening, first).items():
        u = int(name)
        selected = configuration[0 if u in DETECTORS else 1] == "1"
        if selected:
            issues = sum((w & 7) < 3 for w in bytes.fromhex(tape))
            hand[loc[u]] = (hand[loc[u]] + issues) % 3
    return replace(mesh, hand=hand, mask=mask), loc, near


def words(bank, loc, near):
    books = {}
    for u, i in loc.items():
        if not (bank.debit[i] or bank.credit[i]):
            continue
        tape = bank.words(i).tobytes()
        for w in tape:
            if (w & 7) < 3:
                v = near[u][w & 7]
                assert v in loc or (v // 2 == DRAIN and u in DETECTORS)
        books[str(u)] = tape.hex()
    return books


def run(radius, device, opening, first, second, mode):
    mesh, loc, near = instrument(
        radius,
        device,
        opening,
        first,
        mode if mode in ("00", "10", "01", "11") else "00",
    )
    bank = Settlement(mesh)
    if mode == "dark":
        bank.advance()
        assert bank.settled and bank.stock[mesh.sink] == 0
    else:
        a, b = (loc[SOURCES["AB".index(x)]] for x in (first, second))
        bank = reserve(bank, [a, b] if mode == "serial" else [b])
        if mode == "serial":
            advance_reserved(bank, [a])
            assert bank.stock[mesh.sink] == 1 and words(bank, loc, near) == archived(
                device, opening, first
            )
            assert all(bank.stock[i] == 1 for i in loc.values())
        advance_reserved(bank, [b])
        assert bank.settled and bank.stock[mesh.sink] == (2 if mode == "serial" else 1)
    result = words(bank, loc, near)
    if mode == "00":
        assert result == archived(device, opening, second)
    if mode == "serial" and first == "B":
        assert result == archived(device, opening, "clear")
    return result


def record():
    cases = {}
    for device in ("primary", "held"):
        for opening in WORDS:
            for first, second in (("A", "B"), ("B", "A")):
                menu = ["00", "10", "01", "11", "serial"]
                if first == "A":
                    menu.append("dark")
                for mode in menu:
                    args = device, opening, first, second, mode
                    key = f"{device}/{opening}/{first}{second}/{mode}"
                    cases[key] = run(12, *args)
                    assert cases[key] == run(13, *args)
    sites = {int(u) for books in cases.values() for u in books}
    near = geometry(13)[2]
    return dict(cases=cases, doors={u: near[u] for u in sorted(sites)})


if __name__ == "__main__":
    cases = record()
    data = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if "--record" in sys.argv:
        path.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert data == gzip.decompress(path.read_bytes())
    print(f"Matched {len(cases['cases'])} native exposures on collars 12 and 13.")
