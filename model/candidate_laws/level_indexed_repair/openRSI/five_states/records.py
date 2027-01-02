"""Compare P's binary and joint readings on the same eighteen-grant releases."""

from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PLATE = (
    HERE.parents[1]
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/pause/eighteen"
)
P = run_path(str(PLATE / "read.py"))
DC = run_path(str(HERE / "screen.py"))["dc"]
B = Q(4, 11)
S = "10010100"
C = "00100101"


def distinct(w, states):
    # Among the first states+1 suffixes, every pair conflicts
    # within fewer emissions than the gap between starting positions.
    assert len(w) > states
    for i, j in combinations(range(states + 1), 2):
        assert any(w[i + r] != w[j + r] for r in range(min(j - i, len(w) - j)))


def phase_check():
    assert len({(S * 2)[i : i + 7] for i in range(8)}) == 8
    assert DC(C) == 6 and DC("0100100101") == 8
    for i in range(8):
        tail = (S * 8)[i : i + 57]
        assert len(tail) == 57
        assert tail[(4 - i) % 8 :].startswith("0100100101" + C * 5)


def check():
    phase_check()
    for index, (sites, chart, runs) in enumerate(P["series"]()):
        p = sites[0]
        assert p == (662994, 1728332)[index]
        calls = P["forecast"](sites, chart, runs[:-1])
        P["compare"](sites, chart, runs[-1], calls)
        pairs = "".join(str(2 * a + b) for a, b in calls[0])
        assert pairs == ("30131211", "13013121")[index] * 6
        # Same F-without-S detector. Shift the start one H receipt.
        only_f = "".join(str(int(symbol == "1")) for symbol in pairs)
        for j in range(5):
            first = 5 + index + 8 * j
            a, b = only_f[first : first + 7], only_f[first + 1 : first + 8]
            assert a == "0110010" and b == "1100101"
            assert DC(a) == DC(b) == 5
        slow = "".join(str(int(u) // 2) for u in pairs)
        fast = "".join(str(int(u) % 2) for u in pairs)
        assert (DC(fast), DC(slow), DC(pairs)) == (4, 8, 8)
        assert slow[6 + index :].startswith(C * 5)
        for j in range(0, 48, 8):
            distinct(pairs[j : j + 8], 6)
        for j in range((7, 0)[index], 40, 16):
            distinct(pairs[j : j + 9], 7)
        assert len(range((7, 0)[index], 40, 16)) == 3
        print(
            p,
            "slow alone up to five states",
            B**5,
            "joint up to six",
            Q(1, 4) ** 6,
            "up to seven",
            Q(1, 4) ** 3,
        )
    print(
        "After seven phase readings, next 57 slow answers at five states at most", B**6
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
