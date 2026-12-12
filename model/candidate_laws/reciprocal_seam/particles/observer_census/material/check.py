"""Offline count checks and paired pulse replay on the four named routes."""

import json
from math import ceil, log, sqrt

import numpy as np

from detector import (
    HERE,
    LAW,
    MANIFEST,
    RUN,
    TABLE,
    check,
    checked,
    probabilities,
    require_copy,
)

WORDS = 2**53
MASK = 2**64 - 1
HISTOGRAM = "17135e41b16c4c1e487a5e20d908e338a5a8750f6c06f2a6ce6bf181f7325765"


def mix(x):
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & MASK
    return x ^ (x >> 31)


def pulse_control(seed, routes, table):
    """Reproduce the native outcome and switch the pulse with the draw fixed."""
    check(
        set(routes) == {f"port_{p}_{s}" for p in (4, 8) for s in ("plus", "minus")},
        "Missing route",
    )
    changed = []
    for label, w in routes.items():
        key = w["issuer_offset"]
        chart, trial, b = w["chart"], w["trial"], w["blade"]
        require_copy(w["raw"], w["corrected"], w["receiver_copy"])
        for arm, name in enumerate(("raw", "corrected")):
            draw = (
                mix(
                    seed
                    ^ mix(key + 0x9E3779B97F4A7C15)
                    ^ mix(50 + arm + 0xD1B54A32D192ED03)
                )
                >> 11
            )
            check(
                w[name] == int(draw / WORDS < table[chart, trial, b, arm]),
                "Wrong archived comparison",
            )
        # A native comparison is uniform_word / 2^53 < p. Count the exact
        # words below the two thresholds on this corrected arm.
        other = trial + 1 if trial % 2 else trial - 1
        thresholds = [ceil(WORDS * table[chart, t, b, 1]) for t in (trial, other)]
        toggled = int(draw < thresholds[1])
        if toggled != w["corrected"]:
            changed.append(key)
        print(
            label,
            "observed",
            w["corrected"],
            "paired replay",
            toggled,
            "distinguishing words",
            abs(thresholds[1] - thresholds[0]),
            "of",
            WORDS,
        )
    check(changed == [1359241735], "Paired control changed")
    check(
        np.all(table[:, 1:25, 22:, :] == 0.5),
        "A forced blind control can distinguish signs",
    )


def main():
    directory = LAW / "runs" / RUN
    checked(directory / "manifest.json", MANIFEST)
    manifest = json.loads((directory / "manifest.json").read_bytes())
    checked(LAW / "coupled/coupled_run.cpp", manifest["native_kernel_sha256"])
    receipt = json.loads((HERE / "signed.json").read_bytes())
    check(
        receipt["manifest_sha256"] == MANIFEST
        and receipt["calibration_sha256"] == TABLE
        and receipt["run"] == RUN
        and receipt["shot"] == 0
        and receipt["family_confidence"] == 0.95
        and receipt["flipped_copy_rejected"],
        "Wrong input",
    )
    for name, digest in receipt["material_sha256"].items():
        check(
            manifest["files"][f"{RUN}/material/{name}"]["sha256"] == digest,
            "Changed material reference",
        )
    path = directory / "signed-detector-counts.npz"
    checked(path, HISTOGRAM)
    with np.load(path, allow_pickle=False) as data:
        total = data["held"].sum(axis=0).reshape(12, 2, 24, 3)
    counts = receipt["counts"]
    check(
        total[..., 0].sum() == counts["held_signed_core_issuers"],
        "Incorrect parent count",
    )
    check(receipt["comparisons"] == len(receipt["panel"]) == 288, "Missing comparisons")
    table = probabilities()
    selected = resolved = blind = missed = 0
    for i, (port, b, n, x, m, y, d, e, predicted) in enumerate(receipt["panel"]):
        check((port, b) == divmod(i, 24), "Repeated or missing setting")
        for j, (trials, plus) in enumerate(((n, x), (m, y))):
            all_trials, _, all_plus = total[port, j, b]
            check(
                trials > 0
                and 0 <= plus <= all_plus
                and 0 <= trials - plus <= all_trials - all_plus,
                "Subset exceeds issued count",
            )
            selected += trials
        signed = table[30:32, 1 + 2 * port, b, 1] - table[30:32, 2 + 2 * port, b, 1]
        check(np.all(np.abs(signed - predicted) < 6e-11), "Wrong calibration")
        check(abs(x / n - y / m - d) < 6e-11, "Wrong reading")
        check(
            abs(sqrt((n + m) * log(2 * 288 / 0.05) / (2 * n * m)) - e) < 6e-11,
            "Wrong bound",
        )
        if b == 2 and port in (4, 8):
            check(d > e, "Positive control failed")
        resolved += int(abs(d) > e)
        blind += int(b >= 22 and abs(d) > e)
        missed += int(abs(d - predicted) > e)
    check(
        selected
        == counts["matched_zero_pairs"]
        == counts["chart_30"] + counts["chart_31"]
        == sum(counts[f"equal_charge_{q}"] for q in (-3, 0, 1)),
        "Wrong conditional count",
    )
    check((resolved, blind, missed) == (49, 0, 0), "Published contrast summary differs")
    print(
        selected,
        "pairs,",
        resolved,
        "resolved,",
        blind,
        "blind controls resolved,",
        missed,
        "outside calibration",
    )
    pulse_control(manifest["seed"], receipt["first_by_native_offset"], table)


if __name__ == "__main__":
    main()
