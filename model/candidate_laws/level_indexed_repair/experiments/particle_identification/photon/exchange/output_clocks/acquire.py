"""Read the native reporting clock delivered to each output of the exchange circuit."""

import argparse
from dataclasses import replace
from functools import cache
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "memory"))
from native import (  # noqa: E402
    DETECTORS,
    SOURCES,
    WORDS,
    Settlement,
    advance_reserved,
    instrument,
    origin,
    reserve,
    words,
)
from pilot import J  # noqa: E402


@cache
def mounted(radius, device, opening, receiver, writer):
    mesh, loc, near = instrument(radius, device, opening, "A", "00")
    index = loc[writer]
    assert index % 2 == 0 and loc[receiver] % 2 == 1
    # Native Ada occupies array slot zero. Move both lanes together, retaining
    # the physical intake order on each station, including all missing slots.
    perm = np.arange(mesh.sink + 1, dtype=np.int32)
    if index:
        perm[[0, 1, index, index + 1]] = (index, index + 1, 0, 1)
    names = mesh.names.copy()
    names[0], names[index // 2] = names[index // 2], names[0]
    ranked = mesh.priority[perm]
    physical = {u: int(perm[k]) for u, k in loc.items()}
    new = replace(
        mesh,
        names=names,
        bea=physical[receiver],
        near=perm[mesh.near[perm]],
        priority=np.where(ranked < 0, -1, perm[ranked]),
        stock=mesh.stock[perm],
        hand=mesh.hand[perm],
        active=mesh.active[perm],
        mask=np.zeros_like(mesh.mask),
        sources=[int(perm[k]) for k in mesh.sources],
    )
    assert physical[writer] == 0
    assert new.address(0) == [str(writer // 2), writer % 2]
    assert new.address(new.bea) == [str(receiver // 2), receiver % 2]
    return new, physical, near


@cache
def original_words(device, opening, mode):
    key = f"{opening}/{mode}" if device == "held" else f"{opening}/{mode}/blank"
    row = origin(device)["shots"][key]
    muted = {
        home: bytes(w & 7 for w in bytes.fromhex(tape)).hex()
        for home, tape in row["books"].items()
    }
    return muted, row["delay"]


def shot(radius, device, opening, mode, receiver, writer):
    mesh, loc, near = mounted(radius, device, opening, receiver, writer)
    a, b = (loc[u] for u in SOURCES)
    grants = {"A": [a], "B": [b]}.get(mode, [a, b])
    bank = reserve(Settlement(mesh), grants)
    target, delay = original_words(device, opening, mode)
    if mode in ("apart", "clear"):
        if mode == "apart":
            advance_reserved(bank, [b], limit=0)
            while bank.credit[loc[J]] == 0:
                assert not bank.settled
                advance_reserved(bank, limit=1)
        else:
            advance_reserved(bank, [b])
            assert bank.settled
        assert delay == dict(
            atJCredit=int(bank.credit[loc[J]]),
            atJDebit=int(bank.debit[loc[J]]),
            secondSourceEntry=int(bank.credit[a] + bank.debit[a]),
            priorCollections=int(bank.stock[mesh.sink]),
        )
        advance_reserved(bank, [a])
    else:
        assert delay is None
        advance_reserved(bank, grants)
    assert bank.settled and bank.stock[mesh.sink] == len(grants)
    assert not bank.mask.any() and not bank.page.any()
    assert words(bank, loc, near) == target
    if writer == 0:
        assert bank.credit[0] == bank.debit[0] == 0
    return bank.front[1, : bank.credit[mesh.bea]].tolist()


def acquire():
    output = {}
    for device in ("primary", "held"):
        for opening in WORDS:
            for mode in ("same", "apart", "clear", "A", "B"):
                for receiver in DETECTORS:
                    for writer in (J, 0):
                        args = device, opening, mode, receiver, writer
                        key = "/".join(map(str, args))
                        output[key] = shot(12, *args)
                        assert output[key] == shot(13, *args)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = acquire()
    target = HERE / "delivered.json"
    encoded = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.record:
        with target.open("x") as stream:
            stream.write(encoded)
    assert target.read_text() == encoded
    print(
        f"{len(data)} clock placements and exposures reproduced on both physical collars."
    )
