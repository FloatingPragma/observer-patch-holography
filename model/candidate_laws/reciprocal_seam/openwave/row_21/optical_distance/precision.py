"""Bound independent seam read errors at the two held optical-distance stations."""
import json
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).parent
FLOOR = Fraction(1, 10**7)


def decode_with_intervals(branch, face_id, *, echo, after, expected, max_error):
    """Use exact decimal receipt values. Intervals cover every independent bounded read error."""
    face = branch["faces"][face_id]
    trial = branch["trials"][0]
    readings = [sample for sample in trial["outward_samples"] if str(sample["face"]) == face_id]
    orientations = [port["boundary_orientation"] for port in face["ports"]]
    weight = Fraction(2, face["area_sixths"])
    report_count = len(orientations) * (2 if echo else 1)
    value = Fraction(0)
    largest_possible_early = None
    for index, reading in enumerate(readings, 1):
        assert reading["stamp"] == index
        # In the sender's difference the two identical launch drives cancel.
        # The remote station has applied no drive up to its first trigger.
        for orientation, (active, parked) in zip(orientations, reading["outward_active_and_parked"], strict=True):
            observed = active - parked if echo else active
            value -= weight * orientation * observed
        if index <= after:
            continue
        error = weight * report_count * index * max_error
        if index == expected:
            return largest_possible_early, value - error
        upper = value + error
        largest_possible_early = upper if largest_possible_early is None else max(upper, largest_possible_early)
    raise ValueError("The saved boundary reports end before the expected trigger.")


def earliest_sender_with_polarized_errors(branch, max_error):
    """Oppositely bias the active and parked arms in the adverse direction on every seam."""
    face = branch["faces"]["1"]
    trial = branch["trials"][0]
    active_minus_parked = Fraction(0)
    for row in trial["outward_samples"]:
        if row["face"] != 1:
            continue
        for port, (active, parked) in zip(face["ports"], row["outward_active_and_parked"], strict=True):
            orientation = port["boundary_orientation"]
            active -= orientation * max_error
            parked += orientation * max_error
            active_minus_parked -= Fraction(2, face["area_sixths"]) * orientation * (active - parked)
        if row["stamp"] > trial["remote_host_read"] and active_minus_parked >= FLOOR:
            return row["stamp"]
    raise ValueError("No sender trigger on the biased reports.")


def main():
    branch = json.loads((HERE / "boundary.json").read_text(), parse_float=Fraction)["branches"][0]
    trial = branch["trials"][0]
    for face_id, echo, after, expected in [
        ("24", False, trial["launch"], trial["remote_field_stamp"]),
        ("1", True, trial["remote_host_read"], trial["home_echo_field_stamp"]),
    ]:
        early, at_trigger = decode_with_intervals(
            branch, face_id, echo=echo, after=after, expected=expected, max_error=Fraction(1, 10**9)
        )
        assert early < FLOOR < at_trigger
        print(f'Owner {branch["faces"][face_id]["host"]}: early upper {float(early):.9g}, '
              f'trigger lower {float(at_trigger):.9g} at stamp {expected}.')
    early = earliest_sender_with_polarized_errors(branch, Fraction(3, 10**9))
    assert early == 12
    print(f'Adverse 3e-9 errors advance the sender trigger to stamp {early}.')


if __name__ == "__main__":
    main()
