"""Can a fresh offer distinguish two histories at 22? Native comparison."""

from itertools import product
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
D = run_path(str(HERE / "dual.py"))
from engine import FIELDS  # noqa: E402


def response(bank):
    """Every ordinary-service input except the two write-only archives."""
    assert not bank.remaining and not hasattr(bank, "instrument")
    assert {
        key for key, value in vars(bank).items() if isinstance(value, np.ndarray)
    } == set(FIELDS) | {"opening_stock"}
    return [
        getattr(bank, k)
        for k in (*FIELDS, "opening_stock")
        if k not in ("tape", "front")
    ]


def addresses(bank):
    # The next journal key depends on the previous directed counts.
    return tuple(
        tuple((bank.words(u) & 7).tobytes().count(code) for code in range(6))
        for u in range(38)
    )


def identical(left, right):
    assert all(
        np.array_equal(a, b)
        for a, b in zip(response(left), response(right), strict=True)
    )
    assert addresses(left) == addresses(right)
    # A grant logged immediately after the last entry can appear on the next entry.
    for bank in (left, right):
        assert all(v < bank.credit[u] + bank.debit[u] for u, v in bank.funding_log)


def continue_with(bank, dose, reverse):
    lengths = bank.debit + bank.credit
    if dose:
        bank = D["reserve"](bank, {0: 1})
    D["advance"](bank, {0: 1} if dose else (), reverse=reverse)
    assert bank.settled
    return [list(bank.journal(u))[1 + lengths[u] :] for u in range(38)]


def check():
    pairs = 0
    for f in (False, True):
        base = D["prepare"](0, placement=1, seed=5007, stock=4, reverse_priority=f)
        new, p = D["register"](base)
        parent = D["Settlement"](new).advance()
        for k, a, b in product((0, 1, 4), (0, 1), (0, 1)):
            arms = [D["stopped"](parent, p, k, t, a, b, False) for t in (39, 40)]
            (left, x, _, _), (right, y, _, _) = arms
            assert len(x) == len(y) == 266 + 18 * k
            assert x[-132:] == y[-132:]
            assert x[-133]["kind"] == "credit" and y[-133]["kind"] == "debit"
            for local in (x, y):
                assert int(local[-133]["kind"] == "credit") == int(
                    local[117 + 18 * k]["kind"] == "credit"
                )
                assert (
                    local[-1]["latestForeignCredit"] - local[-6]["latestForeignCredit"]
                    == 3 + a
                )
            identical(left, right)
            for dose in (0, 1):
                # Branch from the same decision. The copy operation does not advance service.
                wx, wy = [
                    continue_with(D["reserve"](u, {}), dose, False)
                    for u in (left, right)
                ]
                assert wx == wy
                group = wx[35]
                assert group[0]["kind"] == "credit"
                assert int(group[1]["kind"] == "debit") == a ^ dose
            pairs += 1
    print(
        "Matched decisions", pairs, "identical final entries", 132, "distinct at", 133
    )
    print("Equal new journals at all 38 workers under both choices", 2 * pairs)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
