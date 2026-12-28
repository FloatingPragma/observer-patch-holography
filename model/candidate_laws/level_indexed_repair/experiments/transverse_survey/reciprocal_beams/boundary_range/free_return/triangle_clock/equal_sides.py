"""Which common equilateral rulers survive observer 47's return inequalities?"""

from fractions import Fraction as Q
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_triangle import load, site_books  # noqa: E402


def shared_limits():
    data = load(HERE / "triangle-readings.json.gz")
    limits = {}
    for mode in ("jointPerimeter", "acrossGrants"):
        for opening in range(1499, 1504):
            for placement in range(16):
                books = site_books(opening, placement)
                parity = (
                    sum(
                        books[h]["debit"] - books[h]["credit"] - 3 for h in (0, 2, 4, 6)
                    )
                    % 2
                )
                bounds = data[f"{opening}/{placement}"][mode]["inequalities"]
                cap = min(Q(span, sum(m)) for m, span in bounds)
                key = mode, parity
                best = cap, opening, placement
                limits[key] = min(limits.get(key, best), best)
                # Both choices satisfy every row, including swapping their source labels.
                for side in (Q(1, 6), Q(1, 3)):
                    assert all(sum(m) * side <= span for m, span in bounds)
    for (mode, parity), result in limits.items():
        assert result == (Q(1, 3), 1501, 4 if parity else 5)
    # Equilateral area in units sqrt(3)*(cT)^2.
    assert (Q(1, 3) ** 2 - Q(1, 6) ** 2) / 4 == Q(1, 48)
    return limits


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Assertions required")
    for key, result in shared_limits().items():
        print(key, result)
