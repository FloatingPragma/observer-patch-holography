"""Reconstruct the same-source fair lottery, the actual observer task and its cap error."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_pairs import (  # noqa: E402
    DONORS,
    after_source,
    bits_match,
    book,
    compare,
    incidence,
    load,
    source_archive,
    regional_check,
)  # noqa: E402


def one_arm(cold, archive, arm):
    masks = arm["masks"]
    states = arm["stages"]
    st = after_source(cold, book(archive[str(masks[0])]["words"]))
    original = bits_match(st, masks[0])
    history = []
    for mask, stage in zip(masks[1:], states, strict=True):
        gate = after_source(st, book(stage["separator"]))
        following = after_source(gate, book(stage["source"]))
        current = bits_match(following, mask, st)
        regional_check(gate, stage["source"], current)
        diff = {h: original[h] ^ current[h] for h in DONORS}
        st, agree, _ = compare(following, stage["comparison"], diff)
        history.append((stage["role"], bool(agree)))
        if "clear" in stage:
            st = after_source(st, book(stage["clear"]))
    # Decode the stop solely from the shared-door comparison, respecting both
    # members' roles in every rejected or accepted coin pair.
    it = iter(history)
    role, same = next(it)
    assert role == "science2"
    paid = not same
    rejected = 0
    outcome = "unused"
    if same:
        while True:
            left_role, left = next(it)
            right_role, right = next(it)
            assert (left_role, right_role) == ("coinFirst", "coinSecond")
            if left != right:
                break
            rejected += 1
        outcome = "continue" if right else "stop"
        if right:
            role, same = next(it)
            assert role == "science3"
            paid = not same
    assert next(it, None) is None

    words = book(arm["final"])
    rows, _, _, issued, got, _, _ = incidence(st, words)
    assert issued.keys() == got.keys()
    assert set(t[0] for t in got) == ({15, 51} if paid else {51})
    assert len(got) == (6 if paid else 3)
    at30 = sorted((rows[idx], t) for t, idx in got.items() if rows[idx][0] == 30)
    assert [t[0] for _, t in at30] == ([15, 51] if paid else [51])
    before = st[30]["credit"] + st[30]["debit"]
    assert arm["localAt30"] == [before, before + len(at30)]
    return dict(
        recordedComparisons=history,
        rejectedCoins=rejected,
        decision=outcome,
        paidBeforeMark=int(paid),
        ticketsAt30=[list(t) for _, t in at30],
        receiptCreditsAt30=[r[2] for r, _ in at30],
    )


def finite_law(p, horizon):
    q = 1 - p
    paid = Q(0)
    for n in range(2, horizon + 1):
        # Exact elementary probability of each stopped science prefix.
        for signs in product((False, True), repeat=n):
            if len(set(signs[:-1])) == 1 and signs[-1] != signs[0]:
                ones = sum(signs)
                paid += p**ones * q ** (n - ones) / (n - 1)
    analytic = sum((q * p**j + p * q**j) / j for j in range(1, horizon))
    assert paid == analytic
    return paid


def slope_certificate(p, horizon):
    q = 1 - p
    slope = sum(
        ((q**j - p**j) / j + q * p ** (j - 1) - p * q ** (j - 1)) / 2
        for j in range(1, horizon)
    )
    bound = (
        abs(p ** (horizon - 1) - q ** (horizon - 1))
        + p**horizon / (horizon * q)
        + q**horizon / (horizon * p)
    ) / 2
    return dict(taskSlope=str(slope), absoluteSlopeErrorAtMost=str(bound))


def check():
    raw = source_archive(1502)
    cold = {int(k): v for k, v in raw["sites"].items()}
    results = {
        name: one_arm(cold, raw["modes"]["location"]["runs"], arm)
        for name, arm in load(HERE / "budget-books.json.gz").items()
    }
    assert {r["decision"] for r in results.values()} == {"continue", "stop", "unused"}
    assert results["rejectedThenContinues"]["rejectedCoins"] == 1
    rates = {}
    for t in (Q(-1, 2), Q(0), Q(1, 2)):
        p = (1 + t) / 2
        rates[str(t)] = str(finite_law(p, 3))
        assert finite_law(p, 3) == Q(5, 2) * p * (1 - p)
    return dict(
        heldOpening=1502,
        tests=results,
        capThreeEarlyTaskProbability=rates,
        positiveHalfSlope={
            str(m): slope_certificate(Q(3, 4), m) for m in (3, 8, 16, 32)
        },
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    data = json.dumps(check(), indent=2) + "\n"
    target = HERE / "budget-readings.json"
    if args.record:
        target.write_text(data)
    assert data == target.read_text()
    print(
        "Shared reports, rejected lottery pairs and the paid one-unit signal before 51's closing marker all replayed."
    )
