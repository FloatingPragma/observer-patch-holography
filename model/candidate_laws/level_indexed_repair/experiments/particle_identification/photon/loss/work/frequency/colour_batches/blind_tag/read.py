"""Blind channel efficiencies, rejected power, held mixture reconstruction and band purity."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PULSED = HERE.parents[7] / "openwave/chamber/line_weights/pulsed"
UP = run_path(str(PULSED / "read.py"))
GAIN = 2**23 - 1


def audit():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert set(data) == {"4", "202"}
    observations = []
    for level, rows in data.items():
        for who in ("Ada", "Bea"):
            words = {}
            for label, bank in rows.items():
                book = bank["books"][who]
                words[label] = UP["PREVIOUS"]["decode"](book)
                times = UP["CLOCK"](book)
                assert len(words[label]) == len(times["read"]) == len(times["sample"]) == 8
                assert max(times["sample"]) < min(times["read"])
                assert bank["level"] == int(level)
                if level == "202":
                    assert bank["paid"] == 164614
                    assert times["read"][-1] == {"Ada": 18013, "Bea": 36858}[who]
            observations.append(words)
    all_words = observations[0]
    assert all(same == all_words for same in observations)
    words = {name: codes[:4] for name, codes in all_words.items()}
    assert set(words) == {"red", "higher", "level 5", "level 6", "higher d reversed",
                          "blank", "raw red", "raw higher", "quarter red", "quarter higher",
                          "balanced", "balanced reversed", "red-rich", "higher-rich"}
    assert all(min(row) >= 0 and abs(row[0] - sum(row[1:])) <= 2 for row in words.values())
    assert words["blank"] == [0] * 4 and words["level 5"] == words["level 6"] == [GAIN, 0, 0, GAIN]
    assert words["red"] == [GAIN, 3265038, 0, 5123569]
    assert words["higher"] == words["higher d reversed"] == [GAIN, 0, 2121631, 6266976]
    upstream = UP["open_books"]("books.json.gz")["202"]
    for label, slot in (("red", 1), ("higher", 2)):
        raw = words["raw " + label]
        intensity = UP["PREVIOUS"]["decode"](upstream[label]["books"]["Ada"])[0]
        assert raw[0] == intensity
        assert raw[3 - slot] == 0 and abs(raw[slot] - F(intensity * words[label][slot], GAIN)) <= 2
        assert all(abs(4 * a - b) <= 3 for a, b in zip(words["quarter " + label], words[label], strict=True))

    # Use only the two pure standards and the received powers to recover the
    # unannounced blend. Check the known inputs only after reconstruction.
    for label, target in (("balanced", F(1, 2)), ("balanced reversed", F(1, 2)),
                          ("red-rich", F(4, 5)), ("higher-rich", F(1, 5))):
        red, high = (F(words[label][k], words[ref][k]) for k, ref in ((1, "red"), (2, "higher")))
        estimate = red / (red + high)
        assert abs(red + high - 1) < F(1, 10**6)
        assert abs(estimate - target) < F(1, 10**6)
        print(label, "red share reconstructed from ports", float(estimate))

    red = F(853, 16384)
    gap, gamma = F(4, 3) * red * F(7, 20), F(1, 16384)
    allowance = (1 + (gap / (2 * gamma))**2)**-3
    width = F(4, 3) * F(24, 65536)
    assert width == 8 * gamma and 0 < allowance < F(2, 10**14)
    outside = 1 / ((1 + allowance) * (1 + (width / gamma)**2)**3)
    # The independent residual bound for each of two filtered components is
    # <2e-8 on the offered arrays. For a field of norm <=1 the combined
    # square-norm bias is <5.66e-8, below half a converter count.
    bias = 2 * F(283, 10**10) + F(283, 10**10)**2
    assert F(2) * F(2, 10**8)**2 < F(283, 10**10)**2
    assert bias + F(1, 2 * GAIN) < F(1, GAIN)
    for label, k in (("red", 1), ("higher", 2)):
        eta = F(words[label][k], GAIN)
        purity = 1 - outside / (eta - F(1, GAIN))
        assert purity > (F("0.9999906") if k == 1 else F("0.9999855"))
        print(label, "efficiency", float(eta), "raw tagged power", words["raw " + label][k] / GAIN,
              "minimum own-window share of tagged power", float(purity))
    energies(all_words, upstream)
    return all_words


def energies(books, upstream):
    # Each channel's own transmitted spatial codes and the original p reference.
    # The two shared gradient/potential gains are calibrated on earlier books.
    kinetic, attraction = (F("255.12"), F("256.76")), (F("15.85"), F("16.15"))
    prior = json.loads((PULSED.parents[1] / "books.json").read_bytes())["arms"]
    decode = UP["PREVIOUS"]["decode"]
    for row in prior:
        if row["label"] == "original" and row["level"] in (4, 202):
            for book in row["books"].values():
                calibrated = UP["PREVIOUS"]["estimate"](row["settings"], decode(book))
                for key, bounds in (("stencilKinetic", kinetic), ("stencilAttraction", attraction)):
                    lo, hi = calibrated[key]
                    assert bounds[0] <= lo <= hi <= bounds[1]
    p_ref = decode(upstream["p reference"]["books"]["Ada"])[1:3]
    assert p_ref == decode(upstream["p reference"]["books"]["Bea"])[1:3]
    interval, add, scale, times = (UP[k] for k in ("interval", "add", "scale", "times"))

    def energy(terms):
        gradients, radial = [add(*(scale(interval(pair[k], gain), n) for n, pair in terms))
                             for k, gain in enumerate((2**30, 2**28))]
        return add(times(kinetic, gradients), scale(times(attraction, radial), -1))

    for name, row in books.items():
        for k in (1, 2):
            pair = row[2 * k + 2:2 * k + 4]
            if row[k] == 0:
                assert pair == [0, 0]
            else:
                assert row[k] / GAIN > 1e-6 and min(pair) > 0
    # Both ports on one initially balanced field and on its phase-reversed
    # control are read independently of either emitting setting.
    pure = (books["red"][4:6], books["higher"][6:8])
    for name in ("balanced", "balanced reversed", "red-rich", "higher-rich"):
        row = books[name]
        assert (row[4:6], row[6:8]) == pure
        normalized_net = energy([(4, row[6:8]), (-5, row[4:6]), (1, p_ref)])
        assert F("0.0271") < normalized_net[0] < normalized_net[1] < F("0.0285")
    red, high = [energy([(1, pair), (-1, p_ref)]) for pair in pure]
    assert books["raw red"][4:6] == pure[0] and books["raw higher"][6:8] == pure[1]
    weighted = add(scale(times(interval(books["raw higher"][2], GAIN), high), 4),
                   scale(times(interval(books["raw red"][1], GAIN), red), -5))
    assert weighted[1] < 0
    for label, bounds in (("red-port gap", red), ("higher-port gap", high),
                          ("4 higher - 5 red per normalized accepted field", normalized_net),
                          ("4 higher - 5 red per original incident field", weighted)):
        print(label, tuple(round(float(v), 9) for v in bounds))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
