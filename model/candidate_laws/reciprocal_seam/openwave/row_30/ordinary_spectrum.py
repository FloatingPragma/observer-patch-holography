"""Exact observer comparison under random ordinary contacts on the Level 202 rim."""

import argparse
from collections import Counter
from itertools import product
import json
from pathlib import Path

from ...electric import repair_terms, swap_term

HERE = Path(__file__).resolve().parent
LOAD = (0, 1, 1, 1, 1, 1, 2)


def contact_reads():
    table = {}
    for left, right in product(range(len(LOAD)), repeat=2):
        incoming = LOAD[left], LOAD[right]
        outputs = {(LOAD[t.left], LOAD[t.right]) for t in repair_terms(left, right)}
        assert len(outputs) == 1
        outgoing = outputs.pop()
        assert table.setdefault(incoming, outgoing) == outgoing
    return table


def transition_counts(site_count):
    table = contact_reads()
    diagonal = Counter()
    changed_rows = 0
    for word in product(range(3), repeat=site_count):
        unchanged = 0
        for left in range(site_count):
            right = (left + 1) % site_count
            incoming = word[left], word[right]
            outgoing = table[incoming]
            if incoming == outgoing:
                unchanged += 1
            else:
                assert sum(x != 1 for x in incoming) == 2 and outgoing == (1, 1)
        diagonal[unchanged] += 1
        changed_rows += unchanged < site_count
    return diagonal, changed_rows


def booked_control():
    # Two booked exchanges on adjacent edges permute the three possible
    # positions of a neutral tag. Both edges occur on the audited rim.
    positions = []
    for origin in range(3):
        material = [4 if i == origin else 0 for i in range(3)]
        for left, right in [(0, 1), (1, 2)]:
            branch = swap_term(material[left], material[right])
            assert branch.flux == 0
            material[left], material[right] = branch.left, branch.right
        positions.append(material.index(4))
    assert positions == [2, 0, 1]
    return positions


def measure():
    face = json.loads((HERE / "active-face.json").read_bytes())
    station_count = len(face["face"])
    diagonal, changed = transition_counts(station_count)
    assert sum(diagonal.values()) == 3**station_count
    return {
        "preparation": "fresh sharp load patterns on the authenticated rim",
        "ranks_and_stations": list(zip(face["archivedRanks"], face["face"], strict=True)),
        "one_appointment": "select one rim edge uniformly and apply ordinary service",
        "shape": [3**station_count, 3**station_count],
        "rows_with_nonzero_change_probability": changed,
        "diagonal_numerator_over_rim_size_with_multiplicity": sorted(diagonal.items()),
        "booked_control_initial_to_final_tag_position": booked_control(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = json.dumps(measure(), indent=2) + "\n"
    if args.verify:
        assert result == (HERE / "ordinary-spectrum.json").read_text()
        print("Verified the ordinary material eigenweights and the booked cycle control.")
    else:
        print(result, end="")
