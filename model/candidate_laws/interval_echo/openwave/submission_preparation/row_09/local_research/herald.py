"""Transfer the computed wide-clock result to all native parent rail heralds."""

import argparse
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
import json
from math import inf, nextafter
from pathlib import Path
import sys

import certify_parent


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "confirmation"))
import run as confirmation


def rescale(bound, allowance):
    return nextafter(bound / 2 - 2 * allowance, -inf)


def transfer(source, data_path):
    sys.path.insert(0, str(source))
    import instrument as native

    code = HERE.parent / "parent_preparation" / "read.py"
    spec = spec_from_file_location("native_parent_herald", code)
    module = module_from_spec(spec)
    spec.loader.exec_module(module)
    meter = module.calibrate()
    assert len(meter["four_initial_records"]) == 4
    assert all(r["probability_from_lower_parent"] == 0.25 for r in meter["four_initial_records"])
    old = meter["per_exchange_and_later_event_probability_allowance"]
    proof = certify_parent.certificate(native, meter)
    wrong = certify_parent.certificate(native, meter, 1 / 128)
    assert any(lo > 1e-3 for lo, _ in
               wrong["operator_error_interval_after_best_common_phase_by_branch"].values())
    allowance = proof["subnormalized_later_event_allowance_for_each_exchange_sign"]
    assert allowance < old
    study = json.loads(data_path.read_text())
    outputs = {}
    for n, r in study["panels"].items():
        if "geometry_refusal" in r:
            outputs[n] = {"geometry_refusal": r["geometry_refusal"]}
            continue
        board, rails, degrees, pins, _, _ = native.geometry(int(n))
        assert tuple(degrees[:2]) == (6, 6) and board.degree[pins[0]] == 5
        assert pins[0] in board.neighbours[rails[0]]
        bath_splittings = [native.verify.private(l, 2) - native.verify.private(r, 2)
                           for l, r in zip(degrees[2::2], degrees[3::2], strict=True)]
        assert len(bath_splittings) == int(n) - 1 and max(abs(v) for v in bath_splittings) == 0
        full = r["1"]
        resolution = full["clock_resolution_rule"]["labels"]
        entries = {}
        for hold, groups in full["holds"].items():
            entries[hold] = {}
            for stock, cell in groups.items():
                cases = cell["complete_scope_comparisons"]
                clock, proofs = {}, {}
                for settings, mouths in cases.items():
                    rows = [case["computed_and_synthetic_excesses"]["parent_only"]["main"]["computed"]
                            for case in mouths.values()]
                    value = min(rows)
                    clock[settings] = {
                        "computed_comparison_per_hot_start": value,
                        "bound_per_original_rail_herald_with_inherited_allowance": rescale(value, old),
                        "bound_per_original_rail_herald_with_directed_meter_bound": rescale(value, allowance),
                    }
                for width, test in cell["all_origins"].items():
                    proofs[width] = {
                        labels: {
                            "computed_all_origin_comparison_per_hot_start": v,
                            "all_origin_bound_per_original_rail_herald_with_inherited_allowance": rescale(v, old),
                            "all_origin_bound_per_original_rail_herald_with_directed_meter_bound": rescale(v, allowance),
                        }
                        for labels, v in test[
                            "all_origins_lower_excess_across_dyadic_resolutions"
                        ].items()
                    }
                entries[hold][stock] = {"sampled_clock_origins": clock, "all_origins": proofs}
        outputs[n] = {
            "resolved_labels": resolution,
            "source_address_and_guard_pin": [*rails[:2], pins[0]],
            "max_shuttered_bath_private_splitting": max(abs(v) for v in bath_splittings),
            "holds": entries,
        }
    return {
        "scope": "Computed transfer by the native parent meter, including both initial rail signs. "
        "The receiver count tape itself starts after a deterministic parent preparation.",
        "wide_clock_digest": sha256(data_path.read_bytes()).hexdigest(),
        "native_herald_source_digest": sha256(code.read_bytes()).hexdigest(),
        "directed_certificate_source_digest": sha256(Path(certify_parent.__file__).read_bytes()).hexdigest(),
        "meter": meter,
        "same_native_meter_recomputed_with_outward_errors": proof,
        "added_one_128th_private_wait_control": wrong,
        "studies": outputs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rer", type=Path, default=confirmation.default_checkout())
    parser.add_argument("--receipt", type=Path, default=HERE / "results.json")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = transfer(args.rer.resolve(), args.receipt)
    text = json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    if args.output:
        with args.output.open("x") as out:
            out.write(text)
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
