"""Add paid clocks and a local command/acknowledgement to the existing optical pilot."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import ctypes
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
RADAR = run_path(str(HERE.parent / "acquire.py"))
PI = next(p for p in HERE.parents if p.name == "particle_identification")
DRIVE = run_path(str(PI / "energy/rest_pair/optical_x/common_radar/acquire.py"))
FORK = DRIVE["fork"]
W, V, K, B, J = RADAR["PILOT"]
S = RADAR["SCIENCE"][-2]
H, G = 32670723, 32670742
LAB = RADAR["LAB"]
ORIGINAL = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def cut(width, sense, source):
    """Recover the original settled X preparation and actual W launch configuration."""
    _, ids, _ = RADAR["mount"](width, sense, "flight", "V-first")
    admit = LAB["admit"]
    copies = []

    def capture(bank, funds, *args, **kwargs):
        if kwargs.get("limit") == 0 and list(funds) == [ids[W]]:
            copies.append(FORK(bank))
        return admit(bank, funds, *args, **kwargs)

    LAB["admit"] = capture
    try:
        sample = RADAR["shot"](width, sense, 16, source, "pilot", 0)
    finally:
        LAB["admit"] = admit
    assert json.loads(json.dumps(sample)) == ORIGINAL[f"{sense}/16/{source}/pilot/0"]
    (bank,) = copies
    return bank, ids


def shot(original, ids, priority, wait, command):
    bank = FORK(original)
    names = {int(i): int(u) for u, i in ids.items()}
    motor = (ids[H], ids[G])
    ports = {m: list(map(int, bank.near[m])) for m in motor}
    assert all(len(set(v)) == 3 and bank.a.sink not in v for v in ports.values())
    assert ids[W] in ports[ids[H]] and ids[B] in ports[ids[G]]
    bank.priority = bank.priority.copy()
    bank.priority[ids[W]] = [ids[t] for t in priority]
    bank.a = replace(bank.a, priority=bank.priority)
    for m in motor:
        bank.stock[m] = 1 + 3 * 19
    bank.stock[ids[W]] += 1
    bank.progress[1] = 0
    backend = DRIVE["native"]().advance
    buffers = DRIVE["View"](*(getattr(bank, k).ctypes.data for k in DRIVE["FIELDS"]))
    origin = bank.credit + bank.debit
    held = sent = landed = False
    missing = False
    retirement, grants = {}, []
    phases = {}
    turns = 0
    total = int(bank.stock.sum())
    for _ in range(37):
        old = bank.credit + bank.debit
        err = backend(
            ctypes.byref(buffers), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        )
        assert err == 0, err
        fresh = {}
        for i in np.flatnonzero(old != bank.credit + bank.debit):
            fresh[int(i)] = list(map(int, bank.words(i)[old[i] :]))
        for m in motor:
            if any(n < 3 for n in fresh.get(m, ())):
                words = [n for n in fresh[m] if n < 3]
                assert sorted(words) == [0, 1, 2]
                for t in ports[m]:
                    assert bank.stock[t] >= 1
                    bank.stock[t] -= 1
                    bank.stock[bank.a.sink] += 1
                    key = f"{names[m]}/{names[t]}"
                    retirement[key] = retirement.get(key, 0) + 1
                if m == ids[H]:
                    turns += 1

        def received(at, sender):
            return any(
                n >= 3 and bank.priority[ids[at], n - 3] == ids[sender]
                for n in fresh.get(ids[at], [])
            )

        if not held and not sent and received(V, K):
            # K pays V only on its homeward route. Withdraw the movable unit in escrow.
            assert bank.stock[ids[V]] == 2
            bank.stock[ids[V]] -= 1
            bank.stock[bank.a.sink] += 1
            held = True
            phases["hold"] = [turns, int(bank.credit[ids[V]])]
        if (
            (held or (command == 2 and not sent))
            and command
            and turns == 8 + wait
            and any(n < 3 for n in fresh.get(ids[H], ()))
        ):
            # W has paid the original pilot through its V-facing door. The next
            # full turn includes a fresh issue to V and two monitored withdrawals.
            assert bank.stock[ids[W]] == 1
            bank.stock[ids[W]] += 3
            total += 3
            sent = True
            missing = not held
            held = False
            grants.append([W, 3, turns])
        elif sent and received(V, W) and "released" not in phases:
            if not missing:
                bank.stock[bank.a.sink] -= 1
                bank.stock[ids[V]] += 1
            for other in (H, S):
                assert received(other, W)
                bank.stock[ids[other]] -= 1
                bank.stock[bank.a.sink] += 1
            assert bank.stock[ids[V]] == (2 if missing else 3)
            phases["released"] = [turns, int(bank.credit[ids[V]])]
        elif sent and received(W, V):
            # Retire the dedicated acknowledgement before it can fund a new issue at W.
            bank.stock[ids[W]] -= 1
            bank.stock[bank.a.sink] += 1
        if received(W, S):
            landed = True
        assert bank.stock.min() >= 0 and int(bank.stock.sum()) == total
        if landed or turns == 16 + wait:
            break
    changed = np.flatnonzero(bank.credit + bank.debit != origin)

    def chart(arr, i):
        return [names.get(int(h)) for h in arr[i]]

    return dict(
        pages={names[i]: bank.words(i)[origin[i] :].tobytes().hex() for i in changed},
        charts={
            names[i]: [chart(bank.near, i), chart(bank.priority, i)] for i in changed
        },
        retired=retirement,
        phases=phases,
        grants=grants,
    )


def campaign(width):
    result = {}
    for sense in (-1, 1):
        for source in ("direct", "mirror", "side", "miss"):
            opened, ids = cut(width, sense, source)
            variants = (
                [(0, 0, 1), (1, 0, 1)] if source != "miss" else [(0, 0, 1), (0, 0, 2)]
            )
            if source == "mirror":
                variants += [(0, 1, 1), (0, 0, 0)]
            for mode, wait, command in variants:
                priority = [V, H, S] if mode == 0 else [V, S, H]
                row = shot(opened, ids, priority, wait, command)
                result[f"{sense}/{source}/{mode}/{wait}/{command}"] = row
    return result


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    a = campaign(8)
    assert a == campaign(9)
    raw = json.dumps(a, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"Both collars agree on {len(a)} paid clock and coast histories.")
