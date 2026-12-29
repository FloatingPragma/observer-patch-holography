"""Work-scale and coasting-speed predictions under the terrestrial lepton hypothesis."""

from fractions import Fraction as F
from math import sqrt
from pathlib import Path
import runpy


def scales(light, middle, heavy):
    k = (heavy - middle) / (middle - light)
    low = 2 * (heavy / middle - k) / (k * k - 1)
    assert k > 1 and low > 0
    high = k * low

    def candidate(x, y):
        return y / x + (y * y - x * x) / (2 * x)

    assert (
        candidate(high, low) == light / middle
        and candidate(low, high) == heavy / middle
    )
    assert candidate(low, low) == candidate(high, high) == 1
    return low, high


def beta_squared(y):
    return y * (2 + y) / (1 + y) ** 2


def direct_capture():
    """Check the local past, emission and first priced capture in both orders."""
    here = Path(__file__).resolve().parent
    reader = runpy.run_path(str(here / "read.py"))
    data = reader["BASE"]["load"](here / "books.json.gz")
    for group in data["groups"]:
        for i, single in ((3, "A"), (4, "B")):
            payer, catcher = (str(sites[i]) for sites in (data["ring"], data["rim"]))
            local_records = []
            for schedule in ("AB", "BA", single):
                before = []
                for row in group["cases"][schedule]:
                    if int(payer) in row["grants"]:
                        break
                    before.extend(row["cuts"])
                else:
                    raise AssertionError("Missing emission")
                assert all(
                    not {payer, catcher}.intersection(c["entries"]) for c in before
                )
                first = row["cuts"][0]
                outs = bytes.fromhex(first["entries"][payer])
                payees = group["roster"][payer][0]
                received = bytes.fromhex(first["entries"][catcher])
                assert len(outs) == 2 and all(k < 3 for k in outs)
                assert int(catcher) in [payees[k] for k in outs]
                assert (
                    len(received) == 1
                    and 3 <= received[0] < 6
                    and group["roster"][catcher][1][received[0] - 3] == int(payer)
                )
                pre, post = (panel[catcher] for panel in (row["cold"], first["panel"]))
                assert [p[0] for p in pre[:3]] == [2, 3, 4] and [
                    p[0] for p in post[:3]
                ] == [1, 2, 3]
                local_records.append((row["grants"], first["entries"], pre, post))
            assert local_records[0] == local_records[1] == local_records[2]


def main():
    direct_capture()
    # Rest energies in MeV, PDG 2026. Only dimensionless ratios enter.
    e, m, t = map(F, ("0.51099895069", "105.6583755", "1776.93"))
    de, dm, dt = map(F, ("0.00000000016", "0.0000023", "0.09"))
    low, high = scales(e, m, t)
    assert scales(11 * e, 11 * m, 11 * t) == (low, high)
    k_min = (t - dt - m - dm) / (m + dm - e + de)
    k_max = (t + dt - m + dm) / (m - dm - e - de)
    min_low = 2 * ((t - dt) / (m + dm) - k_max) / (k_max**2 - 1)
    max_low = 2 * ((t + dt) / (m - dm) - k_min) / (k_min**2 - 1)
    min_high, max_high = k_min * min_low, k_max * max_low
    assert 0 < min_low < low < max_low < min_high < high < max_high
    cases = (
        ("low reference", low, min_low, max_low, "0.12035", "0.12060"),
        ("high reference", high, min_high, max_high, "0.44455", "0.44533"),
        (
            "heavy candidate",
            low * m / t,
            min_low * (m - dm) / (t + dt),
            max_low * (m + dm) / (t - dt),
            "0.02949",
            "0.02957",
        ),
        (
            "light candidate",
            high * m / e,
            min_high * (m - dm) / (e + de),
            max_high * (m + dm) / (e - de),
            "0.99920",
            "0.99922",
        ),
    )
    for name, target, lower, upper, left, right in cases:
        assert (
            F(left) ** 2
            < beta_squared(lower)
            <= beta_squared(target)
            <= beta_squared(upper)
            < F(right) ** 2
        )
        print(
            name,
            "speed/c",
            f"{sqrt(beta_squared(target)):.8f}",
            "enclosed by",
            left,
            right,
        )
    # Either crossed pair independently gives equal squared momentum in units of R²/c².
    for mass, x, y in ((e / m, high, low), (t / m, low, high)):
        assert x * (x + 2 * mass) == y * (y + 2)
    # At fixed physical length in the same frame, the travel time varies inversely with speed.
    ratio_a = beta_squared(high * m / e) / beta_squared(high)
    ratio_b = beta_squared(low) / beta_squared(low * m / t)
    assert F("2.24") ** 2 < ratio_a < F("2.25") ** 2
    assert F("4.07") ** 2 < ratio_b < F("4.09") ** 2
    print(
        "Required longer / shorter flight duration at fixed length:",
        sqrt(ratio_a),
        sqrt(ratio_b),
    )
    print(
        "Kinetic energies / reference rest energy, low and high:",
        float(low),
        float(high),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
