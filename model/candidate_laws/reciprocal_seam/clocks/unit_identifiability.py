"""Reproduce two dimensional assignments to the same native v3 readouts."""

import json
import math
from fractions import Fraction
from pathlib import Path


def main():
    folder = Path(__file__).resolve().parent
    timing = json.loads((folder / "results.json").read_text())
    photon = json.loads((folder.parent / "observer_tests/photon/results.json").read_text())
    separate_clock = timing["separately_instrumented_readout_comparison"]
    revolutions_per_pulse = separate_clock["one_pulse_in_hand_revolutions"]
    predicted_gap = timing["native_terminal_spectroscopy"]["predicted_gap"]
    assert math.isclose(revolutions_per_pulse, predicted_gap / 12)
    speed_of_light = 299792458

    # Grant the stronger premises as hypothetical measurements to expose the
    # residual SI ambiguity even if the same hand and cone were later joined.
    for nanoseconds_per_pulse in (1, 2):
        seconds_per_pulse = Fraction(nanoseconds_per_pulse, 10**9)
        metres_per_hop = speed_of_light * seconds_per_pulse
        print(f"{nanoseconds_per_pulse} ns/pulse, {float(metres_per_hop):.9f} m/hop, "
              f"{1 / seconds_per_pulse} pulses/s, "
              f"{revolutions_per_pulse / float(seconds_per_pulse):.3f} hand cycles/s")
        for source in photon["remote_source_tests"]:
            for receiver, observed in source["receivers"].items():
                hops = observed["distance"]
                versions = observed["initial_load_report_version"]
                arrival_arms = photon["swapped_initial_sharp_load_control"][receiver][str(source["source"])]
                assert all(arm["version"] == versions for arm in arrival_arms)
                assert len({arm["sharp_load"] for arm in arrival_arms}) == 2
                assert observed["changed_entire_material_rows"] == 0
                distance = hops * metres_per_hop
                elapsed = versions * seconds_per_pulse
                assert distance / elapsed == speed_of_light
                print(f'  {source["source"]} to {receiver}: {hops} hops, version {versions}, '
                      f'{float(distance):.9f} m, {nanoseconds_per_pulse * versions} ns')


if __name__ == "__main__":
    main()
