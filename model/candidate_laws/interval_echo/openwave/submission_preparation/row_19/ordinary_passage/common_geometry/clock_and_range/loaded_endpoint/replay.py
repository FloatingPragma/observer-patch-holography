"""Predict the complete-launch current from measured publications and insertion clocks."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
if __package__:
    from .. import calibration as cal
    from .. import astronomy
else:
    sys.path.insert(0, str(HERE.parent))
    import calibration as cal
    import astronomy

DELTA = Fraction(51, 1024)
WIDTH = 150


def interval(a):
    return [a[0] - a[1], a[0] + a[1]]


def sub(a, b):
    return a[0] - b[0], a[1] + b[1]


def includes(a, truth):
    assert abs(a[0] - truth) <= a[1], (a, truth)
    return interval(a)


def ratio(a, b):
    lo, hi = interval(b)
    assert lo > 0
    possible = [v / w for v in interval(a) for w in (lo, hi)]
    return [min(possible), max(possible)]


def energy(hist, n, k, timing):
    assert cal.count_total(list(hist.values())) == n
    width = 4 * k + 1
    assert all(0 <= int(i) < 64 for i in hist)
    mean = sum(min(int(i), width) * c for i, c in hist.items()) / n
    # On an energy eigenline the ideal Fourier register is one certain bin.
    # A timing error ε changes its amplitude vector by at most width*ε.
    # The probability of any wrong bin is therefore at most its square.
    return mean, width * (cal.radius(n) + 64 * cal.GRID + (width * timing) ** 2)


def check_assignment(table, setting, n):
    assert len(table) == 4 and all(len(r) == 3 for r in table)
    assert sum(map(cal.count_total, table)) == n
    if "/" in setting:
        wire, arm = setting.split("/")
        for word, row in enumerate(table):
            fixed = (307, 205, 205, 307)[word] / 1024 if arm == "sparse" else 0.25
            marginal = sum(row) / n
            assert abs(marginal - fixed) <= cal.radius(n)
            p = 0.5 if wire == "independent" else int(word % 2 == int(wire == "linked"))
            probs = (p / 2, 1 - p, p / 2)
            for hits, target in zip(row, probs, strict=True):
                assert abs(hits / n - fixed * target) <= cal.radius(n)
                if target == 0:
                    assert hits == 0
    else:
        assert sum(table[0]) == n
        probs = {
            "blank": (0, 1, 0),
            "ordinary": (0.5, 0, 0.5),
            "ordinary+": (0, 0, 1),
            "ordinary-": (1, 0, 0),
        }[setting]
        assert all(
            abs(v / n - p) <= cal.radius(n)
            for v, p in zip(table[0], probs, strict=True)
        )


def source_read(board, n, k, spectral_timing):
    read = {}
    for name, bank in board["source"].items():
        tab = bank["source_and_stock"]
        check_assignment(tab, name, n)
        if "/" in name:
            assert len(bank["by_delay"]) == 9
            assert [sum(r) for r in tab] == [
                sum(col) for col in zip(*bank["by_delay"], strict=True)
            ]
        for i, row in enumerate(bank["recovered"]):
            assert row == [0, tab[i][1] if i >= 2 else 0, 0]
        m, dm = energy(bank["energy"], n, k, spectral_timing)
        read[name] = (6 * m, 6 * dm)
    banks = board["source"]
    a, b = (
        sum(banks[f"linked/{arm}"]["source_and_stock"][3]) / n
        for arm in ("sparse", "dense")
    )
    d = a - b, 2 * cal.radius(n)
    includes(d, float(DELTA))
    source = sub(read["linked/sparse"], read["linked/dense"])
    standard = sub(read["ordinary"], read["blank"])
    includes(source, float(3 * k * DELTA))
    includes(standard, 6 * k + 3)
    heat = {}
    for wire, sign in (("linked", 1), ("inverted", -1), ("independent", 0)):
        heat[wire] = includes(
            sub(read[f"{wire}/sparse"], read[f"{wire}/dense"]),
            float(sign * 3 * k * DELTA),
        )
    # Measure the interaction of source deposition and the probe on independent
    # supported preparations. All three ordinary stock signs enter this prediction.
    insert = {
        name: energy(h, n, k, spectral_timing)
        for name, h in board["insertions"].items()
    }
    predictions = {}
    for s in (-1, 1):
        changes = []
        for t in (-1, 0, 1):
            costs = [
                sub(insert[f"{bit}/{s}/{t}"], insert[f"{bit}/0/{t}"]) for bit in (0, 1)
            ]
            changes.append(sub(*costs))
        mix = tuple((changes[0][j] + changes[2][j]) / 2 for j in (0, 1))
        gain = sub(mix, changes[1])
        includes(gain, 4 * k - 0.25)
        predictions[str(s)] = (
            d[0] * gain[0],
            abs(d[0]) * gain[1] + d[1] * (abs(gain[0]) + gain[1]),
        )
    return predictions, dict(
        above_independent_coincidences=interval(d),
        source_energy_changes=heat,
        ordinary_energy=interval(standard),
        ordinary_energy_equivalents=ratio(source, standard),
        predicted_twice_current_slopes={s: interval(v) for s, v in predictions.items()},
    )


def phase_series(frames, name, n, times, time_error):
    values = []
    for t, runs in zip(times, frames, strict=True):
        signs = []
        for strata in runs:
            check_assignment([[sum(hist) for hist in row] for row in strata], name, n)
            assert all(
                len(hist) == 3 and cal.count_total(hist) >= 0
                for row in strata
                for hist in row
            )
            signs.append(sum(hist[0] - hist[1] for row in strata for hist in row) / n)
        val = (signs[0] - signs[1]) / 2
        # A configuration has ≤12 swaps of modulus 1/2. Diagonal phases are exact.
        # All paths up to five hops are present, for the full and compressed flights.
        tail = 4 * math.exp(6 * t) * (6 * t) ** 6 / math.factorial(6)
        values.append((val, 2 * cal.radius(n) + WIDTH * time_error + tail + 2e-10))
    includes(values[0], 0)
    h = times[1]
    assert times[:3] == [0, h, 2 * h]
    u, v = values[1:3]
    deriv = (
        (8 * u[0] - v[0]) / (6 * h),
        (8 * u[1] + v[1]) / (6 * h) + WIDTH**5 * h**4 / 18,
    )
    return deriv, values


def receiver(raw, curves, n, k, orientation, s, prediction, time_error):
    panels = {
        name: phase_series(frm, name, n, raw["times"], time_error)
        for name, frm in curves.items()
    }
    base = panels["blank"][0]
    stand = sub(panels["ordinary"][0], base)
    applies = int(orientation == "outside")
    includes(stand, 0.75 * applies)
    for t, label in ((-1, "ordinary-"), (1, "ordinary+")):
        ell = 2 * k * s * t + (1 if s == t else 0.5)
        includes(sub(panels[label][0], base), applies * ell)
    slopes = {}
    finite = {}
    diff = None
    for wire, sign in (("linked", 1), ("inverted", -1), ("independent", 0)):
        sparse, dense = (panels[f"{wire}/{a}"] for a in ("sparse", "dense"))
        delta = sub(sparse[0], dense[0])
        slopes[wire] = includes(delta, sign * float(DELTA) * (4 * k - 0.25))
        finite[wire] = []
        for t, va, vb in zip(
            raw["times"][3:], sparse[1][3:], dense[1][3:], strict=True
        ):
            v, e = sub(va, vb)
            band = interval((v / 2, e / 2))
            if sign:
                assert sign * v > e, (k, s, t, wire, band)
            else:
                assert abs(v) <= e
            finite[wire].append(band)
        if wire == "linked":
            diff = delta
            assert abs(delta[0] - prediction[0]) <= delta[1] + prediction[1]
    assert slopes["linked"][0] > 0 and slopes["inverted"][1] < 0
    return dict(
        twice_current_slope=slopes,
        ordinary_contrast=interval(stand),
        equivalent_at_outside=ratio(diff, stand) if applies else None,
        finite_inward_current=finite,
    )


def ordinary_bounds(board, k, n, source, seen):
    """All spatial placements of ordinary stock, including correlations between its signs."""
    census = board["census"]
    assert census["active_contacts"] - census["complement_contacts"] == 6
    counts = []
    rare = -math.expm1(-math.log(2 * cal.COMPARISONS / cal.ALPHA) / n) + 64 * cal.GRID
    for arm in ("sparse", "dense"):
        bank = census["reads"][f"linked/{arm}"]
        hist = bank["port_words"]
        assert cal.count_total(list(hist.values())) == n
        assert set(hist) == {"uniform", f"{board['stock']}=0", f"{board['stock']}=2"}
        one = 1 - hist["uniform"] / n
        assert abs(one - 0.5) <= cal.radius(n)
        counts.append(one + cal.radius(n) + board["ports"] * rare)
        assert bank["complementary_energy"] == {"0": n}
    max_from_census = 0.75 * sum(counts)
    work = source["source_energy_changes"]["linked"]
    # With no nonzero outcome in either complement cohort, its mean energy lies
    # in [0, bound] for each preparation, hence the difference lies in ±bound.
    comp = census["complement_contacts"] * (4 * k + 1) * rare
    global_work = [work[0] - comp, work[1] + comp]
    max_from_energy = 0.75 * global_work[1] / (k + 0.5)
    lower = {}
    for name, bank in seen.items():
        lo = sum(v["twice_current_slope"]["linked"][0] for v in bank.values()) / 2
        assert lo > max(max_from_census, max_from_energy)
        lower[name] = lo
    return dict(
        upper_mean_deviant_ports_sparse_dense=counts,
        current_ceiling_from_enrolled_ordinary_inventory=max_from_census,
        whole_active_source_work=global_work,
        current_ceiling_for_an_ordinary_addition_of_that_work=max_from_energy,
        measured_charge_even_current_slope_lower=lower,
    )


def reduce(raw):
    n = raw["starts"]
    assert n == 2**46 and raw["columns"] == {
        "blank_word_columns": 9,
        "written_word_and_parity_columns": 18,
        "ordinary_spectator_operator_identities": 4,
    }
    timing = cal.clock_error(raw["clocks"], raw["times"], raw["clock_starts"])
    result = {}
    for name, board in raw["boards"].items():
        owners, k = map(int, name.split("_"))
        assert board["ports"] == owners * 12 and board["degrees"][1] == 6
        assert (
            board["delivery_route"][-1] == board["stock"]
            and board["x"] not in board["delivery_route"]
        )
        spectral_time = cal.clock_error(
            raw["spectral_clock"], raw["spectral_times"], raw["clock_starts"]
        )
        pred, source = source_read(board, n, k, spectral_time)
        source["spectrometer_clock_error"] = spectral_time
        seen = {
            direction: {
                s: receiver(raw, curves, n, k, direction, int(s), pred[s], timing)
                for s, curves in bank.items()
            }
            for direction, bank in board["current"].items()
        }
        a = seen["outside"]
        common = float(DELTA) * (16 * k - 1) / 3
        for s in ("-1", "1"):
            ci = a[s]["equivalent_at_outside"]
            assert (
                ci[0] <= common <= ci[1]
                and ci[0] > source["ordinary_energy_equivalents"][1]
            )
            # Test the ordinary-equivalent scale from this arm against a second
            # direction, retaining both calibration and response uncertainties.
            shared = seen["shared"][s]
            null_max = max(abs(x * y) for x in ci for y in shared["ordinary_contrast"])
            assert shared["twice_current_slope"]["linked"][0] > null_max
        result[name] = dict(
            source=source,
            free_release=seen,
            exact_current_equivalent=common,
            exact_energy_equivalent=float(3 * k * DELTA / (6 * k + 3)),
            all_ordinary_placements=ordinary_bounds(board, k, n, source, seen),
        )
    return dict(
        simultaneous_coverage_lower=0.99,
        source_excess_11=float(DELTA),
        source_entropy_nats=float(2 * DELTA) * math.log(307 / 205),
        clock_error=timing,
        finite_times=raw["times"][3:],
        boards=result,
    )


def lensing(data, table):
    previous = astronomy.compare(table)
    mass = data["boards"]["20_8"]["exact_current_equivalent"]
    gain = (16 * 8 - 1) / 3
    assert abs(mass - float(DELTA) * gain) < 1e-14
    # P(11) cannot exceed either fair marginal. Dense is the fixed quarter.
    fair_mass_cap = gain / 4
    fair_work_cap = 3 * 8 / (4 * (6 * 8 + 3))
    work = data["boards"]["20_8"]["exact_energy_equivalent"]
    assert abs(mass / work - float(Fraction(2159, 24))) < 1e-12
    cases = {}
    for case, info in previous["cases"].items():
        required = [r["minimum_total_in_ordinary_budgets"] for r in info["rows"]]
        ref = [r["minimum_total_in_ordinary_budgets"] for r in info["at_291"]]
        cases[case] = dict(
            compared_bins=len(required),
            above_ceiling=sum(x > 1 + mass for x in required),
            minimum_total_at_291_kpc=ref,
            required_coincidence_excess_at_291_kpc=[max(0, x - 1) / gain for x in ref],
            above_arbitrary_fair_cadence=[
                [r["radius_kpc"], r["bin"]]
                for r in info["rows"]
                if r["minimum_total_in_ordinary_budgets"] > 1 + fair_mass_cap
            ],
            above_arbitrary_fair_work_ceiling=sum(
                x > 1 + fair_work_cap for x in required
            ),
        )
    return dict(
        one_partner_total_ceiling=1 + mass,
        arbitrary_fair_cadence_total_ceiling=1 + fair_mass_cap,
        arbitrary_fair_work_total_ceiling=1 + fair_work_cap,
        additive_population_current_to_work_mass_ratio=mass / work,
        cases=cases,
        table_sha256=previous["table_sha256"],
        reference=previous["paper"],
    )


def localized_flights(raw, *, check_blank_reference=True):
    n = raw["starts"]
    assert n == 2**46 and raw["depth"] == 8 and raw["times"] == [1 / 32, 1 / 16, 1 / 8]
    clk = cal.clock_error(raw["clocks"], raw["times"], raw["clock_starts"])
    boards = {}
    for name, by_arm in raw["boards"].items():
        directions = {}
        for orientation, by_sign in by_arm.items():
            signs = {}
            for s, pair in by_sign.items():
                changes = {}
                for i, t in enumerate(raw["times"]):
                    arms = {}
                    for mode, settings in pair.items():
                        for setting, frames in settings.items():
                            row = frames[i]
                            check_assignment(row["source"], setting, n)
                            hits = row["arrived"]
                            assert len(hits) == 4 and all(len(r) == 3 for r in hits)
                            for cs, rs in zip(hits, row["source"], strict=True):
                                assert all(
                                    type(c) is int and 0 <= c <= m
                                    for c, m in zip(cs, rs, strict=True)
                                )
                            p = sum(map(sum, hits)) / n
                            # In a purification of the source mixture the norm error
                            # is bounded before applying the inner-port projector.
                            norm = WIDTH * clk + 2 * math.exp(6 * t) * (
                                6 * t
                            ) ** 9 / math.factorial(9)
                            sampling = cal.radius(n)
                            err = (
                                sampling
                                + 2 * norm * math.sqrt(p + sampling)
                                + norm**2
                                + 1e-10
                            )
                            arms[mode, setting] = (p, err)

                    def effect(setting):
                        return sub(
                            arms["released", setting], arms["source_only", setting]
                        )

                    diff = {
                        w: sub(effect(f"{w}/sparse"), effect(f"{w}/dense"))
                        for w in ("linked", "inverted", "independent")
                    }
                    includes(diff["independent"], 0)
                    assert (
                        abs(diff["linked"][0] + diff["inverted"][0])
                        <= diff["linked"][1] + diff["inverted"][1]
                    )
                    changes[str(t)] = {w: interval(v) for w, v in diff.items()}
                    standard = sub(effect("ordinary"), effect("blank"))
                    bounds = interval(standard)
                    changes[str(t)]["ordinary"] = bounds
                    if bounds[0] * bounds[1] > 0:
                        quotients = [
                            a / b for a in interval(diff["linked"]) for b in bounds
                        ]
                        changes[str(t)]["response_over_ordinary"] = [
                            min(quotients),
                            max(quotients),
                        ]
                signs[s] = changes
            directions[orientation] = signs
        if check_blank_reference and name.endswith("_8"):
            late = directions["outside"]
            a = late["-1"]["0.125"]["response_over_ordinary"]
            b = late["1"]["0.125"]["response_over_ordinary"]
            assert a[1] < b[0]
        boards[name] = directions
    return dict(times=raw["times"], clock_error=clk, boards=boards)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    p.add_argument("--table", type=Path)
    args = p.parse_args()
    raw = (HERE / "records.json").read_bytes()
    result = reduce(json.loads(raw))
    result["records_sha256"] = sha256(raw).hexdigest()
    pos = (HERE / "position_records.json").read_bytes()
    result["localized_release"] = localized_flights(json.loads(pos))
    result["position_records_sha256"] = sha256(pos).hexdigest()
    result["lensing"] = lensing(result, args.table or astronomy.find_table())
    out = HERE / "analysis.json"
    if args.write:
        out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(out.read_bytes()) == result
    print(
        "Verified both complete-launch currents, both directions, source work, reversed and independent deliveries, and 40 lensing bins."
    )
