"""Read stocks at four sources before and after science, on separate copies."""

from dataclasses import replace
from pathlib import Path
import argparse
import gzip
import json
import runpy

HERE = Path(__file__).resolve().parent
LATE = runpy.run_path(str(HERE.parent / "acquire.py"))
LOCAL = runpy.run_path(str(HERE.parent / "substitute/acquire.py"))
WORK = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
LAB = LATE["LAB"]
SITES = (1679, 1689, 1285, 1666)
MODES = ("together", "B-intake", "B-cleared")
CONTROLS = (("near", 1285, False), ("mixer", 1676, False), ("primed", 1676, True))


def price(parent, loc, near, site, extra):
    pilot = near[site][0]
    u, p = loc[site], loc[pilot]
    branch = LAB["reserve"](parent, {p: 6, u: extra})
    LAB["advance_reserved"](branch, {p: 6, u: extra}, limit=0)
    touched = {site, pilot, *near[site], *near[pilot]} & loc.keys()
    start = WORK["snapshot"](branch, loc, touched)
    WORK["PAY"](branch, [p] * 3)
    for _ in range(2):
        status = WORK["MOUNT"](branch, u)
        if status not in (0, 8):
            raise RuntimeError(f"Unknown service response {status}")
    WORK["PAY"](branch, [p] * 3)
    return WORK["new_words"](branch, loc, start)


def acquire(radius):
    cases, contacts = {}, {}

    def survey(first, final, loc, near):
        interval = {}
        for u in SITES:
            head = first.words(loc[u]).tobytes()
            tape = final.words(loc[u]).tobytes()
            assert tape.startswith(head)
            interval[str(u)] = dict(science=tape[len(head) :].hex(), pilot=near[u][0])
            for when, cut in (("start", first), ("end", final)):
                windows = [price(cut, loc, near, u, extra) for extra in (0, 1)]
                interval[str(u)][when] = windows
                for window in windows:
                    contacts.update({k: near[int(k)] for k in window})
        return interval

    mesh, loc, near = LAB["instrument"](radius, "held", 2, "A", "00")
    masks = mesh.mask.copy() * 0
    for u, m in LATE["MASKS"]["distinct"].items():
        masks[loc[u]] = m
    initial = LAB["Settlement"](replace(mesh, mask=masks))
    for timing in MODES:
        final, loc, near, _, _ = LATE["discharge"](
            radius, "held", 2, "distinct", timing
        )
        cases[timing] = survey(initial, final, loc, near)
    for name, marker, prime in CONTROLS:

        def snapshot(first, final, loc, near):
            cases[name] = survey(first, final, loc, near)

        LOCAL["experiment"](radius, marker, prime, 0, inspect=snapshot)
    standards = {}
    for stock in range(4):
        inventory = mesh.stock.copy()
        inventory[loc[1666]] = stock
        control = LAB["Settlement"](replace(mesh, stock=inventory, mask=masks))
        standards[str(stock)] = price(control, loc, near, 1666, 0)
        contacts.update({k: near[int(k)] for k in standards[str(stock)]})
    return dict(cases=cases, doors=contacts, calibration=standards)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    data = acquire(12)
    assert data == acquire(13)
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / "books.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(
        "96 marked source assays and four stock calibrations reproduced on both collars."
    )
