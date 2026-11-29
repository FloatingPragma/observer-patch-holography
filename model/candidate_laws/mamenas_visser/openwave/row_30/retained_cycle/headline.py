"""Independent standard-library reduction of the archived counts and exact stencil."""
import json
import math
from fractions import Fraction
from pathlib import Path

PATH = Path(__file__).resolve().parent / "records.json"
FACTORS = {0: 1, 1: Fraction(3, 4), -1: Fraction(3, 4),
           2: Fraction(1, 4), -2: Fraction(1, 4), 3: 0}


def check():
    data = json.loads(PATH.read_bytes())
    starts = data["shots_per_setting"]
    radius = math.sqrt(2 * math.log(204800) / starts)

    def contrast(bank):
        plus, minus, *_ = bank["counts"]
        return (plus - minus) / starts

    def valid(bank):
        counts = bank["counts"]
        assert all(isinstance(i, int) and i >= 0 for i in counts)
        assert sum(counts) == starts
        marks = bank["first_three_trials"]
        assert all(counts[i] >= marks.count(i) for i in marks)

    def near(a, b):
        assert abs(a - b) < radius, (a, b)

    reports = []
    for lab in data["labs"]:
        for m, item in lab["modes"].items():
            q = 2 * math.pi * int(m) / len(FACTORS)
            eigenvalue = FACTORS[int(m)]
            for name, forecast in (("X", math.cos(q)), ("Y", math.sin(q))):
                bank = item["spatial"][name]
                valid(bank)
                near(contrast(bank), forecast / 3)
            for arm, stops in item["temporal"].items():
                for n, axes in stops.items():
                    for bank in axes.values():
                        valid(bank)
                    if arm == "sharp":
                        near(contrast(axes["X"]), eigenvalue**int(n))
                        near(contrast(axes["Y"]), 0)
                    elif n == "1":
                        near(contrast(axes["X"]), eigenvalue)
                        near(contrast(axes["Y"]), (1 - eigenvalue) / 2)
        # Exact rational localized amplitudes. Each entry is a complete dimer.
        pulse = [Fraction(i == 0) for i in range(6)]
        for n in range(1, 5):
            pulse = [(pulse[(j-1) % 6] + 2 * pulse[j] + pulse[(j+1) % 6]) / 4
                     for j in range(6)]
            if str(n) in lab["localized"]["sharp"]:
                observed = lab["localized"]["sharp"][str(n)]["terminal_by_cycle_site"]
                for j, amp in enumerate(pulse):
                    near(sum(observed[2*j:2*j+2]) / starts, amp**2)
        for arm in lab["localized"].values():
            for bank in arm.values():
                valid(bank)
        one = {arm: stops["1"]["terminal_by_cycle_site"]
               for arm, stops in lab["localized"].items()}
        near(sum(one["location"][:2]) / starts, Fraction(1, 8))
        near(sum(one["sharp"][:2]) / starts, Fraction(1, 4))
        assert sum(one["fresh"][2:]) == 0
        saved = {}
        for m in ("1", "2"):
            stops = lab["modes"][m]["temporal"]["sharp"]
            x1, x2 = contrast(stops["1"]["X"]), contrast(stops["2"]["X"])
            low = 1 + x2 - radius - 2 * (abs(x1) + radius)**2
            high = 1 + x2 + radius - 2 * max(abs(x1) - radius, 0)**2
            assert low > 0
            assert all(abs(x-y) < 5.1e-9 for x, y in
                       zip((low, high), lab["modes"][m]["cosine_residual_99"]))
            saved[m] = [round(low, 4), round(high, 4)]
        reports.append({"seed": lab["seed"], "sharp_away": sum(one["sharp"][2:]),
                        "fresh_away": sum(one["fresh"][2:]), "recurrence": saved})
    return reports


if __name__ == "__main__":
    for result in check():
        print(json.dumps(result, sort_keys=True))
