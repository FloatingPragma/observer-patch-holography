"""Four-outcome load records from settled inboxes. No simulator fields or launches."""
import argparse
import json
from collections import Counter
from itertools import product
from math import comb, log
from pathlib import Path

from ..chime import sphere
from ..unison.round_screen import receive
from .law import RUNS

LN2 = log(2)
CLASSES = {"central": 0.5, "inside_tip": 1.0, "outside_tip": 0.0}


def stock(p):
    """p is a preparation weight on the inside side after the central comparison."""
    if not 0 <= p <= 1:
        raise ValueError("invalid weight")
    h = -sum(x * log(x) for x in (p, 1 - p) if x)
    return dict(p=p, inside_nats=h + p * LN2, outside_nats=(1 - p) * LN2,
                slack_nats=LN2 - h, outside_change=(1 - p) / 2)


def enumerate_signs(start):
    """Structural check only. Slots (i, a, j, b), sides (i, a) and (j, b)."""
    if start not in range(4):
        raise ValueError("unknown opening")
    answers = Counter()
    for middle, inside, outside in product(range(2), repeat=3):
        # A single excess goes to the indicated end of each active pair.
        site = 2 * middle if start in (0, 2) else start
        dest = inside if site < 2 else 2 + outside
        answers[dest] += 1
    return [answers[i] for i in range(4)]


def sites(log):
    """Use opening labels and the announced appointments, never a later outcome."""
    if log["stop_flags"][0] != 3:
        return
    rows, initial = log["partners"], log["initial_loads"]
    used = set()
    for i, row in enumerate(rows):
        j, a = row[:2]
        b = rows[j][1]
        if i >= j or rows[j][0] != i or rows[a][0] != i or rows[b][0] != j:
            continue
        homes = (i, a, j, b)
        if len(set(homes)) != 4 or used.intersection(homes):
            raise ValueError("overlapping first contacts")
        used.update(homes)
        opening = [initial[k] for k in homes]
        counts = Counter(opening)
        if sorted(counts.values()) == [1, 3] and max(opening) - min(opening) == 1:
            yield homes, opening, counts.most_common()[0][0]


def motifs(log):
    codes = sphere._codes(log)
    for homes, opening, base in sites(log):
        i, a, j, b = homes
        # Read the two terminal comparisons at each centre's own second count.
        mid, left, right = int(codes[i, 0]), int(codes[i, 1]), int(codes[j, 1])
        end = [left // 3 % 3, left % 3, right // 3 % 3, right % 3]
        if sorted(end) != sorted(opening):
            raise ValueError("unexpected endpoint loads")
        start = next(k for k, x in enumerate(opening) if x != base)
        dest = next(k for k, x in enumerate(end) if x != base)
        group = {1: "inside_tip", 3: "outside_tip"}.get(start, "central")
        if not enumerate_signs(start)[dest]:
            raise ValueError("unreachable destination")
        changed = [int(c // 27 != c // 3 % 3) for c in (left, right)]
        yield dict(homes=list(homes), opening=opening, group=group,
                   event_codes=[mid, left, right], end=end, dest=dest, moved=changed)


def fair_tail(k, n):
    """Exact equal-tail diagnostic under n fair, independent comparisons."""
    if not n:
        return None
    return min(1.0, 2 * sum(comb(n, j) for j in range(min(k, n - k) + 1)) / (2**n))


def summary(rows, group):
    r = [m for m in rows if m["group"] == group]
    n = len(r)
    hits = [sum(m["dest"] == k for m in r) for k in range(4)]
    moves = [sum(m["moved"][k] for m in r) for k in range(2)]
    p = CLASSES[group]
    return dict(n=n, destinations=hits, moves=moves,
                expected_destinations=[n * p / 2] * 2 + [n * (1 - p) / 2] * 2,
                central_side_fair_tail=fair_tail(sum(hits[:2]), n) if group == "central" else None,
                terminal_transfer_fair_tail=fair_tail(sum(moves), n),
                predicted_outside_nats=stock(p)["outside_nats"],
                from_outer_moves_nats=2 * LN2 * moves[1] / n if n else None,
                outer_standard_error_nats=(
                    2 * LN2 * ((1 - p) * (1 + p) / (4 * n))**0.5 if n else None
                ))


def trial(folder, level, seed):
    log, tape, receipts = receive.both(seed, folder=folder)
    if log["level"] != level or "lab" not in tape or log["stop_flags"][-1] == 3:
        raise ValueError("expected a stopped Dwell packet")
    if tape["rate"][:, :, 3].any():
        raise ValueError("unexpected launch")
    # both() has verified the lab column in the seal. The load check uses
    # precisely the comparisons it requires, including the lo-hi signs.
    receive.loads(log, {k: v for k, v in tape.items() if k != "lab"})
    return dict(level=level, seed=seed, passes=log["passes"], receipts=receipts,
                motifs=list(motifs(log)))


def audit(root, *, counter=False):
    if counter:
        from .counter import FRESH
        bookings = FRESH
    else:
        bookings = [(level, seed) for level, seed, enabled in RUNS if enabled]
    runs = [trial(Path(root) / f"L{level}-{seed}", level, seed)
            for level, seed in bookings]
    rows = [m for run in runs for m in run["motifs"]]
    counts = {g: summary(rows, g) for g in CLASSES}
    # Equal mixture of the central class with a chosen tip. No changed ballot.
    mixtures = []
    for g in ("outside_tip", "central", "inside_tip"):
        p = (0.5 + CLASSES[g]) / 2
        estimates = [counts[k]["from_outer_moves_nats"] for k in ("central", g)]
        mixtures.append(dict(second_class=g, prediction=stock(p),
                             from_outer_moves_nats=None if None in estimates else sum(estimates) / 2))
    return dict(
        law=("Unison Dwell, Counter, no launch" if counter else
             "Unison Dwell, enabled, no launch"), runs=runs,
        slot_order=["inside_centre", "inside_tip", "outside_centre", "outside_tip"],
        sign_enumeration_by_start=[enumerate_signs(k) for k in range(4)],
        measured_classes=counts, conditional_mixtures=mixtures,
        full_stock_nats=log(4), reference_slope_nats=LN2,
        hide_outer_destination=dict(completions=[1, 1, 1],
                                    slack_nats=log(3) - stock(0.5)["inside_nats"]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path, help="parent folder of the Dwell packets")
    parser.add_argument("--counter", action="store_true")
    args = parser.parse_args()
    print(json.dumps(audit(args.root, counter=args.counter), indent=2, allow_nan=False))
