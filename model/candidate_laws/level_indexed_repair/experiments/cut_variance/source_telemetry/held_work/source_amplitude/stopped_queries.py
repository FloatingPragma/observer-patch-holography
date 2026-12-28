"""Check a supplied stopping protocol using the four delivered source readings."""

from fractions import Fraction
import json
from math import comb, sqrt
from pathlib import Path


def capped_protocol(u, cap):
    # Reach is the probability of asking the next query.
    reach = Fraction(1)
    success = Fraction(0)
    queries = Fraction(0)
    for k in range(1, cap + 1):
        queries += reach
        success += reach * u
        reach *= (1 - u) * (1 - Fraction(1, 2 * k))
    assert success == u * queries
    assert reach == (1 - u) ** cap * Fraction(comb(2 * cap, cap), 4 ** cap)
    # Forcing a stop after cap queries discards at most the whole remaining arm.
    assert success ** 2 <= u <= (success + reach) ** 2
    return success, reach


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("enable assertion checks")
    archive = json.loads(Path(__file__).with_name("readings.json").read_text())
    # At p=1/10 the two mirrored product menus have weights
    # (9,1,81,9)/100 and (9,81,1,9)/100 in mask order 0,4,8,12.
    weights = [Fraction(n, 100) for n in (9, 41, 41, 9)]
    for opening in archive.values():
        arms = opening["arms"]
        assert [a["mask"] for a in arms] == [0, 4, 8, 12]
        reported = [sum(a["sourceAnswers"]) for a in arms]
        assert reported == [a["boundaryOut"] - a["boundaryIn"] for a in arms]
        u = sum(w for q, w in zip(reported, weights, strict=True) if q != 1)
        assert u == Fraction(9, 50)
        success, bound = capped_protocol(u, 32)
    for control in (Fraction(0), Fraction(1, 2)):
        capped_protocol(control, 32)
    print(f"32 queries: success {float(success):.9f}, missing probability at most "
          f"{float(bound):.9f} (exact rational checks).")
    print(f"Unlimited stopping protocol: success {sqrt(u):.9f}, "
          f"mean source queries {1 / sqrt(u):.9f}.")
