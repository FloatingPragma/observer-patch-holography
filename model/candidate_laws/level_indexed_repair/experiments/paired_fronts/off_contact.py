"""Lower bounds from direct tickets, with clocks fed only by other neighbours."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
TRAIN = runpy.run_path(str(HERE / "calendars.py"))
D = TRAIN["TRAINS"]
READ = TRAIN["REFERENCE"]["load"]

# Each signed combination cancels the origin and each directional delay.
# The last vector attains the lower bound on the same-direction spread.
PROOFS = {
    "1507/3/3": ({(34, 676): 109, (34, 646): -8, (34, 662): -16, (34, 682): -85},
                 (14, 40, 0, 55)),
    "1507/5/3": ({(34, 657): 2, (34, 678): 83, (34, 646): -4, (34, 682): -81,
                  (57, 678): 8, (57, 661): -8}, (14, 32, 8, 39)),
}


def stamps(sites, run):
    def side(key, contact):
        words = run["records"]["metered"][key]
        counts = run["starts"][key]["counters"][:]
        own = int(key)
        local = Counter()
        for word in bytes.fromhex(words):
            slot = word & 7
            counts[slot] += 1
            payer = sites[key]["priority"][slot-3] if slot >= 3 else own
            if payer != own and payer != contact:
                local[payer] += 1
            if payer == contact or (payer == own and sites[key]["near"][slot] == contact):
                yield (payer, counts[slot], word >> 3), local.copy()

    rows = {}
    for (ticket, a), (confirm, b) in zip(side("57", 34), side("34", 57), strict=True):
        assert ticket == confirm and ticket[:2] not in rows
        assert set(a) <= {36, 82} and set(b) <= {19, 53}
        rows[ticket[:2]] = (a[36], a[82], -b[19], -b[53])
    assert Counter(payer for payer, _ in rows) == {34: 44, 57: 44}
    return rows


def bound(rows, terms, weights):
    for payer in (34, 57):
        assert sum(c for (u, _), c in terms.items() if u == payer) == 0
    mass = sum(c for c in terms.values() if c > 0)
    assert mass > 0
    coefficients = tuple(sum(c*rows[ticket][k] for ticket, c in terms.items())
                         for k in range(4))
    lower = Fraction(min(coefficients), mass)
    # Check sharpness for the spread alone on every ticket.
    assert min(weights) >= 0 and sum(weights[:2]) > 0 and sum(weights[2:]) > 0
    spans = []
    for payer in (34, 57):
        skews = [sum(w*x for w, x in zip(weights, row, strict=True))
                 for (u, _), row in rows.items() if u == payer]
        spans.append(max(skews)-min(skews))
    assert Fraction(max(spans), sum(weights)) == lower
    return coefficients, lower, tuple(spans)


def check():
    sites = READ(D.parents[3] / "books-202-1500.json.gz")["sites"]
    runs = READ(D / "held.json.gz")
    return {name: bound(stamps(sites, runs[name]), terms, weights)
            for name, (terms, weights) in PROOFS.items()}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
