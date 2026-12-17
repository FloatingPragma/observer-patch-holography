"""Compare a seven-receiver radial prediction with the guide's later records."""

from ..baryons.guide import PATH
from .frames import frames, read


def radii(versions):
    centre = min(versions.values())
    return {name: count - centre for name, count in versions.items()}


def decode(r, charges):
    if charges.keys() != r.keys():
        raise ValueError("Charge and radius need the same named registration")
    return [sum(charges[h] for h in r if r[h] == k) for k in range(max(r.values()) + 1)]


def report():
    homes, _ = frames()
    names = PATH[:-1]
    # Predict the radius of the held nine from each observer separately.
    guesses = [radii({s: homes[s]["versions"][j] for s in names}) for j in range(7)]
    radius = guesses[0]
    assert all(r == radius for r in guesses)
    # A different, two-ended charge experiment supplies both range tables.
    left, right = read("baryons/ruler.json")["nine"]["trials"]

    def measured(trial):
        return {
            trial["sender"]: 0,
            **{a["mirror"]: int(a["visits"]) for a in trial["results"]},
        }

    a, b = map(measured, (left, right))
    via = {s: abs(a[s] - b[s]) // 2 for s in a}
    assert all((a[s] - b[s]) % 2 == 0 for s in a)
    assert via == radius
    profile = read("row_14/profile.json")
    comparison = {}
    for arm in ("N", "P"):
        trial = profile[arm]
        charges = dict(zip(names, trial["profile"][:9], strict=True))
        sums = decode(radius, charges)
        assert all(abs(x - y) <= 1 for x, y in zip(sums, trial["shell"], strict=True))
        comparison[arm] = sums
    assert sum(comparison["N"][:2]) < 0 < comparison["N"][0]
    return {
        "unit": profile["unit"],
        "radius": radius,
        "shells": comparison,
        "matches": sum(r[s] == via[s] for r in guesses for s in names),
        "same_radius": sum(
            i < j and radius[i] == radius[j] for i in names for j in names
        ),
    }
