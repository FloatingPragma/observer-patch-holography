"""Find every clocked, source-born lower booked into a vacancy on four complete spheres."""

import json
from collections import Counter
from hashlib import sha256
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.coupled.spin_test.archive import check_spin_clocks
from model.candidate_laws.reciprocal_seam.runs.replay import DEFAULT_SEED, digest


HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
RELEASE = "20261203-electric-seams-v1"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def bookings(rows, electric, neighbors, reverse, seed):
    """Compare independent material, charge and clock cohorts at identical bookings."""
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
            partner, return_slot = opposite(source, int(row[3]))
            require(rows[partner, 3] == return_slot and rows[partner, 2] == 2
                    and rows[partner, 1] == row[1] == 1
                    and sorted([q, int(electric[partner, 6])]) == [-3, 0],
                    "Unmatched formed pair")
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

    def dial(record):
        return (record["chart"], record["trial"], record["exposure"], record["clock_bits"])

    witnesses = []
    for arrival in (record for record in records if record["clean"]):
        controls = [record for record in records if dial(record) == dial(arrival)
                    and record["outward_increment_thirds"] == 0]
        witnesses.append(dict(arrival=arrival, equal_clock_zero_net_current=controls))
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
