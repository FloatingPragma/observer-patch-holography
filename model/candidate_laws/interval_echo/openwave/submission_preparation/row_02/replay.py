"""Recompute the threshold and both recoils from the signed contact-ring clock records."""

import json
from math import isclose
from pathlib import Path


def main():
    receipt = json.loads(Path(__file__).with_name("contact_spectrum.json").read_bytes())
    thresholds = []
    assert [r["length"] for r in receipt["ring_measurements"]] == [4, 8]
    for ring in receipt["ring_measurements"]:
        length = ring["length"]
        plus, minus = ring["sign_banks"]
        assert (plus["sign"], minus["sign"]) == (1, -1)
        for line in plus["lines"]:
            k = line["q_index"]
            hole = minus["lines"][(k + length // 2) % length]
            assert isclose(line["transfer"] - hole["transfer"], 1, abs_tol=1e-10)
            assert isclose(
                line["transfer"] - 0.5, hole["transfer"] + 0.5, abs_tol=1e-10
            )
        for bank in (plus, minus):
            assert [r["q_index"] for r in bank["lines"]] == list(range(length))
            levels = [line["transfer"] - bank["sign"] * 0.5 for line in bank["lines"]]
            k = length // 4
            assert min(levels) >= levels[k] - 1e-10
            left, right = levels[k - 1] - levels[k], levels[k + 1] - levels[k]
            assert min(left, right) > 0 and abs(left - right) > 0.002
            print(
                f"{length} sites, sign {bank['sign']:+}, threshold {levels[k]:.9f}, "
                f"equal-offset recoils {left:.9f} and {right:.9f}"
            )
        thresholds.append(min(line["transfer"] - 0.5 for line in plus["lines"]))
    assert thresholds[0] > thresholds[1]
    print(
        f"Relative four-to-eight-site threshold shift: {(1 - thresholds[1] / thresholds[0]):.3%}"
    )


if __name__ == "__main__":
    main()
