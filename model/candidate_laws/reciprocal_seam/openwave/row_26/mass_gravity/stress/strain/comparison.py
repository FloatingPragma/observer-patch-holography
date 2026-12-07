"""Match independent dimer energy and range readers by owners and contact settings."""

import argparse
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def subtract_intervals(after, before):
    a, b = map(lambda v: Decimal(str(v)), after)
    c, d = map(lambda v: Decimal(str(v)), before)
    return [str(a - d), str(b - c)]


def compare():
    paths = {
        n: HERE / (n + ".json")
        for n in ("spectroscopy", "ranging", "source-work", "ruler")
    }
    spectral, timing, energy, ruler = (
        json.loads(p.read_bytes()) for p in paths.values()
    )
    assert (
        spectral["release"]
        == timing["release"]
        == energy["release"]
        == ruler["release"]
    )
    assert (
        spectral["manifests"]
        == timing["run_manifest_sha256"]
        == energy["manifests"]
        == ruler["manifest_sha256"]
    )
    results = {}
    for panel, source in spectral["panels"].items():
        times = timing["panels"][panel.removeprefix("level202-r")]
        if "matches" in times:
            times = timing["panels"][times["matches"]]
        work = energy["panels"][panel]
        assert (
            source["dimer"]
            == times["dimer"]
            == work["dimer"]
            == ruler["geometry"][panel]["dimer"]
        )
        left, right = source["withdrawn_contacts"]
        assert [left, right] == work["withdrawn_spectator_load_contacts"]
        arms = {}
        for setting, book, edges in [
            ("intact", "baseline", []),
            ("left", "left", [left]),
            ("right", "right", [right]),
            ("symmetric", "both", [left, right]),
        ]:
            read = times["settings"][book]["material_only"]
            assert (
                read["material_bonds_held"] == edges
                and read["electrically_withdrawn"] == []
            )
            assert (
                read["calibrated_phase_pair_available"]
                and read["both_private_windings"]
            )
            trips = [r["back"] for r in read["reciprocal_measurement"]]
            assert trips == [2, 2]
            closed = times["settings"][book]["withdraw_electric_seams_too"]
            assert not edges or not closed["both_private_windings"]
            intervals = source["settings"][setting]["intervals"]
            arms[setting] = dict(
                spectator_load_contacts_withdrawn=edges,
                frequency_interval=intervals["frequency"],
                exchange_interval=intervals["exchange"],
                detuning_interval=intervals["detuning"],
                two_sender_round_trips=trips,
            )
        delayed = times["hold_reflector_one_more_phase"]
        assert all(r["back"] == 3 and r["turn"] - r["first"] == 1 for r in delayed)
        difference = subtract_intervals(
            arms["symmetric"]["frequency_interval"],
            arms["intact"]["frequency_interval"],
        )
        results[panel] = dict(
            owners=source["dimer"],
            settings=arms,
            symmetric_minus_intact_gap_interval=difference,
            immediate_round_trip_ratio=[1, 1],
            extra_wait_raw_ratio="3/2",
            complete_material_work=work["nominal_half_and_removed"],
            resolved_proper_length_secant=None,
        )
    return dict(
        release=spectral["release"],
        manifest_sha256=spectral["manifests"],
        receipt_sha256={
            key: sha256(path.read_bytes()).hexdigest() for key, path in paths.items()
        },
        panels=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the cross-reader checks")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    path = HERE / "comparison.json"
    encoded = json.dumps(compare(), indent=2, allow_nan=False) + "\n"
    if args.write:
        path.write_text(encoded)
    elif path.read_text() != encoded:
        raise RuntimeError("The matched dimer observations changed")
    print(
        "Verified matched owners, interventions, spectral bounds, energy and two-way timing records."
    )
