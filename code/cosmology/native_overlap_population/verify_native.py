"""Read-only rebuilding of the primitive native source evolution and bounds."""

import json

import numpy as np

from . import modular_forecast as native


def main():
    receipt = json.loads((native.HERE / "modular_results.json").read_text())
    assert receipt["sha256"] == native.fingerprints()
    fresh, groups, diagnostics, route, ports = native.native_channels()
    assert groups == receipt["groups"]
    assert route == receipt["native_source_route"] and ports == receipt["ports"]
    maximum = 0.0
    with np.load(native.HERE / "modular_channels.npz") as saved:
        for charge in ("-1", "1"):
            for parity in (0, 1):
                key = f"{charge}/{parity}"
                old = receipt["complete_instrument_diagnostics"][key]
                new = diagnostics[key]
                allowance = (
                    sum(
                        row["independent_Taylor_validation"][
                            "expm_four_column_error_bound"
                        ]
                        for row in (old, new)
                    )
                    + 64 * np.finfo(float).eps
                )
                for appointment in (0, 1, 2):
                    a, b = (
                        saved[charge][appointment, parity],
                        fresh[charge][appointment, parity],
                    )
                    overlap = np.vdot(a, b)
                    assert abs(overlap) > 3.9
                    # One common phase has no effect in this declared block algebra.
                    difference = float(np.linalg.norm(b - (overlap / abs(overlap)) * a))
                    maximum = max(maximum, difference)
                    assert difference <= allowance
    print(
        "Rebuilt all four primitive native generators and complete arrival Kraus maps."
    )
    print(
        "Independent scaled-Taylor checks passed; largest saved/new Frobenius difference:",
        maximum,
    )
    print("Deposited channels and receipts were not replaced.")


if __name__ == "__main__":
    main()
