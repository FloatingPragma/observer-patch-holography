"""Find every clocked, source-born lower booked into a vacancy on four complete spheres."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled.spin_test.archive import (
    check_copy_origins, check_grants, check_spin_clocks,
)
from model.candidate_laws.reciprocal_seam.runs.replay import DEFAULT_SEED, digest


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
RELEASE = "20261203-electric-seams-v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def check_births(rows, electric, neighbors, reverse):
    """Verify formation at both ends, including pairs without a terminal acquisition."""
    owners = np.arange(len(rows), dtype=np.uint32)
    keys = np.column_stack((owners, neighbors))
    require(np.all(rows[:, 47] == 1), "Missing dependency certificate on a complete sphere")
    words = rows[:, 4:7]
    enabled = (words >> 4) != 3
    complementary = np.isin(words & 15, [2, 8])
    require(np.array_equal((words >> 4) == 1, enabled & complementary),
            "Strict service disagrees with incident loads")
    check_grants(keys, rows, mouths=None)

    formed = np.flatnonzero(rows[:, 2] == 2)
    slots = rows[formed, 3]
    partners = neighbors[formed, slots]
    back = reverse[formed, slots]
    require(np.all(partners < len(rows)) and np.all(back < 3)
            and np.array_equal(neighbors[partners, back], formed)
            and np.array_equal(reverse[partners, back], slots)
            and np.array_equal(rows[partners, 3], back),
            "Unmatched formed pair")
    require(np.array_equal(words[partners, back], np.where(words[formed, slots] == 18, 24, 18)),
            "Reciprocal strict service words disagree")
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    require(np.all(ranks[formed, slots] > 0) and np.array_equal(ranks[formed, slots], ranks[partners, back]),
            "Strict service dependency ranks disagree")
    initial = np.where(rows[formed, 0] == 2, -3, 0)
    charge = electric[formed, 6]
    require(np.array_equal(electric[formed, 5], initial)
            and np.array_equal(electric[formed, slots], charge - initial)
            and np.all(np.isin(charge, [-3, 0]))
            and np.all(electric[partners, 6] + charge == -3),
            "Strict service charge readings disagree")
    return keys


def bookings(rows, electric, neighbors, reverse, seed):
    """Compare independent material, charge and clock cohorts at identical bookings."""
    keys = check_births(rows, electric, neighbors, reverse)
    senders = np.flatnonzero(rows[:, 22] == 1)
    check_spin_clocks(senders, rows[senders], seed)

    def opposite(owner, slot):
        require(0 <= slot < 3, "Missing gateway slot")
        peer = int(neighbors[owner, slot])
        back = int(reverse[owner, slot])
        require(0 <= peer < len(rows) and peer != owner and 0 <= back < 3
                and neighbors[peer, back] == owner and reverse[peer, back] == slot,
                "Nonreciprocal address")
        return peer, back

    born = (rows[:, 2] == 2) & (rows[:, 1] == 1) & (electric[:, 6] == -3)
    counts = Counter(owners=len(rows), acquired=len(senders), born_lower=int(born.sum()))
    records = []
    for source in senders.tolist():
        row = rows[source]
        slot = int(row[23])
        receiver, back = opposite(source, slot)
        q, other_q = int(electric[source, 6]), int(electric[receiver, 6])
        current = other_q - q
        for owner, port, delta in ((source, slot, current), (receiver, back, -current)):
            primary = int(electric[owner, port])
            require(primary != -128 and electric[owner, 7] == port
                    and int(electric[owner, 3]) == primary + delta
                    and electric[owner, 4] == primary, "Forward or return electric record disagrees")
        observed_increment = int(electric[source, 3]) - int(electric[source, slot])
        returned_increment = int(electric[source, 4]) - int(electric[source, slot])
        require(electric[source, slot] == -int(electric[receiver, back]), "Primary seam mismatch")
        formed = row[2] == 2
        if formed:
            partner = int(neighbors[source, row[3]])
            own_axis, held_axis = int(row[34]) & 3, int(row[34]) >> 2
            outcomes = row[35:37]
            require(own_axis < 3 and held_axis < 3 and np.all(outcomes < 4),
                    "Invalid formed detector settings or outcomes")
            held_copy = (int(outcomes[0]) >> 1) | ((int(outcomes[1]) >> 1) << 1)
            require(rows[partner, 45] == held_axis and rows[partner, 46] == held_copy,
                    "Original partner detector copy disagrees with sender")
            raw, corrected = int(row[35]) & 1, int(row[36]) & 1
            expected_copy = 16 + 2 * raw + corrected
        else:
            require(row[2] == 1, "Acquired sender has no one-stock preparation")
            partner = None
            expected_copy = 8 + 2 * int(row[31]) + int(row[32])
        require(rows[receiver, 37 + back] == expected_copy, "Receiver copy disagrees with sender")
        clean = bool(born[source] and rows[receiver, 1] == 0 and other_q == 0)
        counts["clocked_born_lower"] += int(born[source])
        counts["clocked_born_lower_into_vacancy"] += int(clean)
        records.append(dict(source=source, receiver=receiver, birth_partner=partner,
                            source_load=int(row[1]), receiver_load=int(rows[receiver, 1]),
                            charge_thirds=[q, other_q], outward_increment_thirds=observed_increment,
                            returned_increment_thirds=returned_increment, chart=int(row[24]), trial=int(row[29]),
                            exposure=[int.from_bytes(row[i:i+2], "little") for i in (40, 42)],
                            clock_bits=int(row[33]), receiver_copy=expected_copy, clean=clean))

    check_copy_origins(keys, rows)

    def clock_settings(record):
        return record["chart"], record["trial"], record["exposure"]

    witnesses = []
    for arrival in (record for record in records if record["clean"]):
        controls = [record for record in records if record["source"] != arrival["source"]
                    and clock_settings(record) == clock_settings(arrival)]
        witnesses.append(dict(arrival=arrival, other_bookings_at_same_settings=controls))
    return {"counts": dict(counts), "vacant_receiver_bookings": witnesses}


def survey(runs=RUNS):
    manifest = json.loads((runs / "manifest.json").read_bytes())
    require(manifest["release"] == RELEASE and [r["level"] for r in manifest["runs"]] == [1, 2, 3, 4],
            "Expected the four complete electric-release spheres")
    result = {}
    for entry in manifest["runs"]:
        archive = runs / entry["archive"]
        require(digest(archive) == entry["archive_sha256"], "Archive bytes differ from run manifest")
        with np.load(archive, allow_pickle=False) as data:
            level, seed = int(data["level"]), int(data["seed"])
            rows, electric = data["primary_rows"], data["electric"]
            require(level == entry["level"] and seed == entry["seed"] == DEFAULT_SEED
                    and len(rows) == 20 * 4**level
                    and sha256(rows.tobytes()).hexdigest() == entry["primary_rows_sha256"]
                    and sha256(electric.tobytes()).hexdigest() == entry["electric_summary"]["electric_sha256"],
                    "Wrong preparation or native arrays")
            result[f"level{level}"] = bookings(rows, electric, data["neighbors"], data["reverse"], seed)
    return result


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
