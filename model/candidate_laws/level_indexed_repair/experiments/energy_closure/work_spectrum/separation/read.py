"""Predict minimum separation work and a permanent aperture bound from paid local-work books."""

from fractions import Fraction as F
import gzip
import json
from math import ceil
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LOCAL = run_path(str(HERE.parent / "read.py"))
METER_ERR = LOCAL["ENERGY_ERROR"]
GAIN = LOCAL["GAIN"]
# Half a conversion digit plus the propagated solve and numerical allowance.
POP_ERR = F(1, 2 * GAIN) + F(3, 10**8)
QUALIFIED = F(99, 100)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def interval(a, r):
    return a - r, a + r


def work(words):
    full, half = words
    return interval(F(8192 * (8 * half - full), 3 * GAIN), METER_ERR)


def aperture(word):
    lo, hi = interval(F(word, GAIN), POP_ERR)
    return max(0, lo), min(1, hi)


def forecast(panels, observer, weight, opening):
    blocks = LOCAL["matrix_blocks"](panels, observer)
    # Round the subtracted penalty upwards, then take the lower bound for
    # either sector. The stipulated energy and detector are block diagonal.
    shift = ceil(weight * LOCAL["DEN"])
    floors = []
    for diagonal, bond in blocks:
        adjusted = [n - (shift if j >= 511 else 0) for j, n in enumerate(diagonal)]
        floors.append(LOCAL["lowest"]((adjusted, bond), 1)[0][0])
    floor = min(floors)
    return dict(
        floor=floor,
        lower_cost=floor + weight * QUALIFIED - opening[1],
        max_outside=(opening[1] - floor) / weight,
    )


def audit():
    previous = load(HERE.parent / "books.json.gz")
    new = load(HERE / "books.json.gz")
    optics = load(HERE / "line-books.json.gz")
    assert set(optics) == {f"{arm}/{lv}" for arm in ("A", "B") for lv in (4, 202)}
    assert set(new) == {
        f"{arm}/{level}" for arm in ["A", "B", "free"] for level in [4, 202]
    }
    results = {}
    for arm in ("A", "B", "free"):
        copies = []
        for level in (4, 202):
            key = f"{arm}/{level}"
            for observer in ("Ada", "Bea"):
                packet = new[key]["books"][observer]
                words = LOCAL["DECODE"](packet)
                assert len(words) == 13 and len(packet["wordCompleteEntries"]) == 13
                opening, away, back = (work(words[k : k + 2]) for k in [0, 3, 6])
                assert opening == back and words[2] == words[8] == words[9] == 0
                assert aperture(words[5])[0] > QUALIFIED
                price = away[0] - opening[1], away[1] - opening[0]
                observed = [aperture(x) for x in words[9:]]
                result = dict(
                    opening=opening, away=away, price=price, observed=observed
                )
                if arm != "free":
                    weight = F(31 if arm == "A" else 43, 64)
                    prediction = forecast(
                        previous[key]["work"], observer, weight, opening
                    )
                    assert 0 < prediction["lower_cost"] < price[1]
                    assert all(hi < prediction["max_outside"] for _, hi in observed)
                    result.update(prediction)
                    line_words = LOCAL["DECODE"](optics[key]["books"][observer])
                    assert len(line_words) == 10
                    previously_measured = LOCAL["peaks"](
                        previous[key]["lines"], observer
                    )[:2]
                    escape_floor = prediction["floor"] + weight * QUALIFIED
                    line_results = []
                    for i, (freq, power) in enumerate(previously_measured):
                        f, intensity, w1, w2, outside = line_words[5 * i : 5 * i + 5]
                        assert (
                            f == int(freq * 1024)
                            and intensity == power
                            and intensity > 0
                        )
                        energy = work((w1, w2))
                        margin = escape_floor - energy[1]
                        assert margin > 0
                        ceiling = (energy[1] - prediction["floor"]) / weight
                        outer = aperture(outside)
                        assert outer[1] < ceiling and ceiling < QUALIFIED
                        line_results.append(
                            dict(
                                frequency=freq,
                                energy=energy,
                                margin=margin,
                                outside=outer,
                            )
                        )
                    result["lines"] = line_results
                copies.append(result)
        assert all(v == copies[0] for v in copies)
        results[arm] = copies[0]
    a, b, free = (results[k] for k in ["A", "B", "free"])
    assert max(v["opening"][0] for v in results.values()) <= min(
        v["opening"][1] for v in results.values()
    )
    assert a["price"][1] < b["lower_cost"] and free["price"][1] < 0
    assert free["observed"][-1][0] > max(a["max_outside"], b["max_outside"])
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for arm, r in audit().items():
        if "lines" in r:
            print(
                arm,
                "optics",
                [
                    (float(v["frequency"]), float(v["margin"]), float(v["outside"][1]))
                    for v in r["lines"]
                ],
            )
        for key in (
            "opening",
            "away",
            "price",
            "observed",
            "lower_cost",
            "max_outside",
        ):
            if key in r:
                v = r[key]
                if isinstance(v, list):
                    v = [(float(lo), float(hi)) for lo, hi in v]
                elif isinstance(v, tuple):
                    v = tuple(map(float, v))
                else:
                    v = float(v)
                print(arm, key, v)
