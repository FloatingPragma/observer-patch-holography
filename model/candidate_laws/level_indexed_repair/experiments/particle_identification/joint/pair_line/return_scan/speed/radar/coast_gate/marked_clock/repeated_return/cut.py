"""Audit the momentum cut against the repeated signed exposure and exact controls."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LONG = run_path(str(HERE / "lepton_comparison/read.py"))
SIGNS = run_path(str(HERE / "bearings/read.py"))


def margin(x, a, b, gamma):
    """Positive is necessary. A zero lower-speed margin also excludes."""
    return x*x - (a+b)*x - a*b*gamma


def check_cut(x, a, b, gamma, s, energy, p, transverse_sq):
    """Verify the two identities in CUT.md over the rationals."""
    assert gamma*gamma - s*s == 1 and gamma > 1
    assert energy*energy == x*x + p*p + transverse_sq
    excess = ((x + a*gamma - energy)**2 - (a*s - p)**2 - transverse_sq - a*a)
    scale = x + a*gamma
    assert excess == 2*(a*s*p - scale*(energy - x))
    surplus = gamma*energy - s*p - x - b*(gamma-1)
    assert (gamma-1)*margin(x, a, b, gamma) == (
        scale*surplus + gamma*excess/2 + x*s*(p - a*s)
    )


def one_backward_only():
    # Two equal-velocity inputs pass straight through in each cycle. Reverse
    # the third elastically in its centre of momentum with the moving target.
    x, gamma, s = F(9, 2), F(5, 4), F(3, 4)
    energy, p = x, F(0)
    for cycle in (1, 2):
        speed = (p+s)/(energy+gamma)
        outgoing = ((1+speed**2)*gamma - 2*speed*s)/(1-speed**2)
        recoil = (2*speed*gamma - (1+speed**2)*s)/(1-speed**2)
        assert outgoing > 0 and outgoing**2 - recoil**2 == 1
        assert recoil < 0 < recoil + 2*s
        energy += gamma - outgoing
        p += s - recoil
        assert energy > 0 and energy**2 - p**2 == x*x
        if cycle == 1:
            check_cut(x, 3, 1, gamma, s, energy, p, 0)
            assert p < 3*s and gamma*energy - s*p > x + gamma - 1
    assert x > 2 and margin(x, 3, 1, gamma) == -F(3, 2)


def first_excluded(x):
    for n in range(2, 4097):
        a = 3*(n//2)
        if margin(x, a, 3*n - a, 1) <= 0:
            return n
    raise AssertionError("Beyond the recorded exposure")


def check():
    # Reconcile the raw contacts before applying the extra interpretation.
    LONG["main"]()
    SIGNS["check"]()
    row = LONG["R"]["load"](HERE / "lepton_comparison/books.json.gz")
    n = row["cycles"]
    assert n == 4096
    assert LONG["X"] == SIGNS["X"] and LONG["J"] == SIGNS["J"]
    one_backward_only()
    # Nonzero transverse momentum and a physically possible all-backward
    # prefix. Three identical outputs share an on-shell aggregate equally.
    gamma, s = F(5, 4), F(3, 4)
    x, a = F(12), F(3)
    p = F(3)
    energy = x + a*s*p/(x + a*gamma)
    transverse_sq = energy**2 - x**2 - p**2
    assert transverse_sq > 0 and p > a*s and x + a*gamma > energy
    check_cut(x, a, 3, gamma, s, energy, p, transverse_sq)
    assert (x + a*gamma - energy)**2 - (a*s - p)**2 - transverse_sq == a*a
    assert gamma*energy - s*p > x + 3*(gamma-1)

    # Bracket the positive root at gamma=1 without rounding it upwards.
    for count, thousandths in [(32, 115882), (207, 749610), (4096, 14832928)]:
        a = 3*(count//2)
        b = 3*count - a
        assert margin(F(thousandths, 1000), a, b, 1) < 0
        assert margin(F(thousandths + 1, 1000), a, b, 1) > 0
    assert margin(F("4251.760"), 96, n-32, 1) < 0 < margin(F("4251.761"), 96, n-32, 1)
    for ratio, uncertainty, cuts in [
        ("206.7682827", "0.0000046", (58, 58, 58)),
        ("3477.23", "0.23", (960, 961, 961)),
    ]:
        assert tuple(first_excluded(F(ratio) + i*F(uncertainty)) for i in (-10, 0, 10)) == cuts
    return 58, 961


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print("Sufficient prefix lengths for the two heavier targets:", check())
