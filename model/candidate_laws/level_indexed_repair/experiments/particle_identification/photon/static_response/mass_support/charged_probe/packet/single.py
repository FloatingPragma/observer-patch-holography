"""Test a simple grant against every disjoint, one-contact receiving region on the aperture."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def count(source, weights, doors, targets):
    reached = 0

    def search(at, hand, signed):
        nonlocal reached
        support = {i for i, x in enumerate(signed) if x} | {at}
        assert all(not support <= b for b in targets)
        if at >= 12:
            reached += 3 ** hand.count(None)
            return
        options = range(3) if hand[at] is None else (hand[at],)
        for side in options:
            v = doors[at][side]
            updated = hand.copy()
            updated[at] = (side + 1) % 3
            charge = signed.copy()
            charge[at] = (charge[at] - weights[v]) % 3
            charge[v] = (charge[v] + weights[v]) % 3
            search(v, updated, charge)

    signed = [0] * 24
    signed[source] = weights[source]
    search(source, [None] * 12, signed)
    assert reached == 3**12


def main():
    old = run_path(str(HERE.parent / "read.py"))
    q, _ = run_path(str(old["CHARGE"] / "read.py"))["calibrate"](
        old["load"](old["CHARGE"] / "books.json.gz")
    )
    data = old["load"](HERE / "books.json.gz")
    sites, chart = data["sites"], data["chart"]
    weights = [q.get(u, 0) for u in sites]
    doors = [[sites.index(v) for v in chart[str(u)][0]] for u in sites[:12]]
    full = [{h, *chart[str(h)][0]} for h in sites]
    for s in range(12):
        if not weights[s]:
            continue
        remote = [
            {i for i, v in enumerate(sites) if v in b}
            for b in full
            if full[s].isdisjoint(b)
        ]
        count(s, weights, doors, remote)
    print(
        "A lone ordinary grant never brings all work and sign into a disjoint one-contact aperture, for any of the 2,125,764 signed-source openings."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
