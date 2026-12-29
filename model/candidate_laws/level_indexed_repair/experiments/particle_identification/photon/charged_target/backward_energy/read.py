"""Verify named same-contact returns and the conditional energy thresholds."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPTICAL = run_path(str(HERE.parent / "read.py"))


def compare():
    """Re-read both directions, source circulations, shutters and substitutes."""
    optical_files = HERE.parent
    source_files = OPTICAL["PI"]
    load = OPTICAL["load"]
    panels = OPTICAL["panel"]
    path_of = OPTICAL["path_of"]
    target = OPTICAL["T"]
    q, offsets = OPTICAL["CHARGE"]["calibrate"](
        load(source_files / "charge/books.json.gz")
    )
    faces = load(optical_files.parent / "field_release/books.json.gz")["faces"]
    held = load(optical_files / "held.json.gz")
    returns = []
    for donor, target_sign in ((OPTICAL["A"], 1), (OPTICAL["B"], 0)):
        group = held[str(donor)]
        OPTICAL["check"](group, donor)

        def census(raw):
            _, stock, doors = panels(raw, group["reporters"], faces, offsets)
            return tuple(
                ((q.get(site, 0) * stock[site] + doors[site]) % 3, stock[site])
                for site in (target, donor)
            )

        for circulation in (1, -1):
            prefix = f"{circulation}/{target_sign}/"
            flight, direct, miss, blank = (
                group["trials"][prefix + name]
                for name in ("flight", "direct", "miss", "blank")
            )
            assert path_of(flight["science"], 1940)[-3:] == [donor, target, donor]
            assert path_of(direct["science"], donor) == [donor, target, donor]
            assert str(target) not in miss["science"] and not blank["science"]
            word = flight["science"][str(target)]
            assert word == direct["science"][str(target)]
            receipt, issue = bytes.fromhex(word)
            assert OPTICAL["inbound"](target)[receipt - 3] == donor
            assert OPTICAL["neighbours"](target)[issue] == donor
            before, arrival, after = (
                census(raw)
                for raw in (blank["panel"], flight["inlet"], flight["panel"])
            )
            assert (before[0][1], arrival[0][1], after[0][1]) == (1, 2, 1)
            assert (before[1][1], arrival[1][1], after[1][1]) == (1, 1, 2)
            assert (
                before[0][0] == target_sign
                and arrival[0][0] == after[0][0] == (target_sign + 1) % 3
            )
            assert (
                census(direct["inlet"]) == arrival and census(direct["panel"]) == after
            )
            returns.append((donor, circulation, word))
    return returns


def limits():
    mass = Fraction(511)
    ideal = mass / 2
    floor_cosine = Fraction(99, 100)
    nuisance = Fraction(2)
    upper = (mass + nuisance) / (1 + floor_cosine)
    lower = Fraction(258)
    assert ideal == Fraction(511, 2) and upper == Fraction(51300, 199)
    assert (1 + floor_cosine) * lower - (mass + nuisance) == Fraction(21, 50)
    # A separate, elastic and isolated held comparison at a measured E = 200 keV.
    incident = Fraction(200)
    elastic = mass * incident / (mass + 2 * incident)
    assert 1 / elastic - 1 / incident == 2 / mass
    return ideal, upper, elastic


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions to verify the records.")
    print("Incident payer, circulation and target word:", compare())
    print(
        "Exact return ceiling, finite-aperture ceiling, elastic held energy (keV):",
        limits(),
    )
