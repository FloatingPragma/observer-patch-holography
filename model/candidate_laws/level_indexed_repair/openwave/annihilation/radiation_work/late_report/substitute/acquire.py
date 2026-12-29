"""Offer a late copy to 7296 on the same analyzer after two other local grants."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
Q = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB = Q["LAB"]
AUTHOR, LOCAL, MIXER, PASS = 1666, 1285, 1676, 1671


def experiment(radius, marker, prime, remove, *, inspect=None):
    """Optionally inspect the distinct pre-launch and cleared banks before inquiry."""
    mesh, loc, near = LAB["instrument"](radius, "held", 2, "A", "00")
    mask = mesh.mask.copy() * 0
    assigns = {AUTHOR: 1, marker: 2, PASS: 4}
    if remove:
        assigns.pop(remove)
    for site, bits in assigns.items():
        mask[loc[site]] = bits
    stock = mesh.stock.copy()
    if prime:
        assert marker == MIXER and set(near[LOCAL]) == {AUTHOR, 1286, 1308}
        for site in near[LOCAL]:
            stock[loc[site]] = 0
    cold = LAB["Settlement"](replace(mesh, mask=mask, stock=stock))
    first = LAB["reserve"](cold, {loc[LOCAL]: 3} if prime else {})
    LAB["advance_reserved"](first, {loc[LOCAL]: 3} if prime else {})
    assert first.settled and not first.stock[mesh.sink]
    assert all(
        first.stock[i] == mesh.stock[i]
        and first.hand[i] == mesh.hand[i]
        and first.mask[i] == mask[i]
        for i in loc.values()
    )
    primer = LAB["words"](first, loc, near)
    grants = [loc[LOCAL], loc[AUTHOR]]
    bank = LAB["reserve"](first, grants)
    LAB["advance_reserved"](bank, grants)
    assert bank.settled and bank.stock[mesh.sink] == 2
    assert all(bank.stock[i] == 1 for i in loc.values())
    science = LAB["words"](bank, loc, near)
    if inspect is not None:
        inspect(first, bank, loc, near)
    query, pages = Q["query"](bank, loc, near, science)
    return dict(
        initialMarks=assigns,
        primer=primer,
        science=science,
        query=query,
        originals=pages,
    ), near


def acquire(radius):
    cases = {}
    doors = {}
    for name, marker, prime in (
        ("near", LOCAL, False),
        ("mixer", MIXER, False),
        ("primed", MIXER, True),
    ):
        for role, u in (
            ("live", 0),
            ("no-first", AUTHOR),
            ("no-second", marker),
            ("no-passage", PASS),
        ):
            cases[name + "/" + role], near = experiment(radius, marker, prime, u)
            row = cases[name + "/" + role]
            for k in row["science"].keys() | row["query"].keys():
                doors[k] = near[int(k)]
    return dict(cases=cases, doors=doors)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--record", action="store_true")
    if not __debug__:
        p.error("Enable assertions.")
    args = p.parse_args()
    result = acquire(12)
    assert result == acquire(13)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "Reproduced all 12 free local-source and deletion trials on both physical collars."
    )
