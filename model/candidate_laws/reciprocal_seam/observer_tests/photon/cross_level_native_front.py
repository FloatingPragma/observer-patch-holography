"""Blinded native idle versus terminal-word release on both archived leads."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ...coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ...experiments.neutral_current.native_preparation import TABLE_HASH
from ...openwave.row_30.cross_level import RUNS, level13_rows, level202_rows, require
from ...level202_observer import file_hash
from .full_history_intervention import JOURNAL_COLUMNS, prepared_rows
from .native_flight_timing import clock_bits, sources_draws, time_exposures

OUT = Path(__file__).with_name("cross-level-native-front.json")
CLOCK = (33, 40, 41, 42, 43)
CONTROL_SOURCES = {'l13': 2530, 'l202': 1430275828}
LEADS = {
    "l13": (7796, 2598, 2604, 2599),
    "l202": (4290827250, 1430275750, 1430275929, 1430275751),
}


def scan(reader, board, seed, data):
    spin, probs, lengths = data
    footprint, source, partner, booked = LEADS[board]
    psource, x = reader(source)
    ppartner, y = reader(partner)
    pbooked, z = reader(booked)
    require(x[47] == y[47] == z[47] == 1, "Uncertified booking")
    require(x[2] == y[2] == 2 and x[22] == 1 and y[22] == 3, "Not an active/untouched pair")
    require(psource[int(x[3])] == partner and ppartner[int(y[3])] == source, "Different original pair")
    require(psource[int(x[23])] == booked, "Different receipt destination")
    slot = pbooked.index(source)
    chart, word, analyzer = map(int, x[[24, 29, 30]])
    uniform, choice = sources_draws(seed, source)
    require((word, analyzer) == (choice(32, 157), choice(33, 24)), "Original settings did not replay")
    a, b = choice(52, 3), choice(53, 3)
    own = (choice(54, 2), choice(56, 2))
    equal_draw = (uniform(55), uniform(57))

    def replay(w):
        sx, sy, sz = x.copy(), y.copy(), z.copy()
        sx[29], sx[34] = w, a+4*b
        times = time_exposures(lengths[chart], w)
        sx[33] = clock_bits(times, uniform)
        sx[40:44] = list(b"".join(t.to_bytes(2, "little") for t in times))
        for arm in range(2):
            q = own[arm] if equal_draw[arm] < (1 + spin[chart, w, a, b, arm])/2 else 1-own[arm]
            sx[35+arm] = own[arm] + 2*q
        sy[45:47] = (b, int(sx[35])//2 + 2*(int(sx[36])//2))
        sz[37+slot] = 16 + 2*own[0] + own[1]
        return sx, sy, sz

    require(all(np.array_equal(new, prior) for new, prior in zip(replay(word), (x, y, z))),
            "Matched replay differs from original 48-byte rows")
    idle = replay(0)
    counts = Counter()
    for trial in range(1, 157):
        sx, sy, sz = replay(trial)
        counts["source_hand_or_exposure"] += not np.array_equal(sx[list(CLOCK)], idle[0][list(CLOCK)])
        counts["reference_partner"] += not np.array_equal(sy, idle[1])
        counts["booked_receiver"] += not np.array_equal(sz, idle[2])
        counts["journal_inputs"] += any(not np.array_equal(now[JOURNAL_COLUMNS], off[JOURNAL_COLUMNS])
                                        for now, off in zip((sx, sy, sz), idle))
    require(counts["source_hand_or_exposure"] and not counts["booked_receiver"] and not counts["journal_inputs"],
            "Native comparison changed")
    require(all(np.all(q[list(CLOCK)] == 255) for q in (y, z)), "Unexpected clock fields at endpoints")
    # Independent sensitivity control on the closest valid held-stock terminal
    # booking nearby in the archived native addresses.
    shells = [[source]]
    visited = {source}
    for _ in range(4):
        fringe = set()
        for j in shells[-1]:
            peers, row = reader(j)
            for s, k in enumerate(peers):
                if (int(row[7]) >> s) & 1 and k not in visited:
                    opposite, peer = reader(k)
                    require(peer[47] == 1, "Uncertified rim")
                    if (int(peer[7]) >> opposite.index(j)) & 1:
                        fringe.add(k)
        shells.append(sorted(fringe))
        visited.update(fringe)
    key = CONTROL_SOURCES[board]
    peers, q = reader(key)
    require(q[2] == q[22] == q[47] == 1, "Held control is not a booked single stock")
    peer_id = peers[int(q[23])]
    back, v = reader(peer_id)
    cv = back.index(key)
    k, t, blade = map(int, q[[24, 29, 30]])
    draw, _ = sources_draws(seed, key)
    uniforms = {j: draw(j) for j in (34, 35, 36, 37, 50, 51)}

    def control_replay(drive):
        return prepared_rows(q, v, cv, drive, blade, lengths[k], probs[k], uniforms)

    require(all(np.array_equal(m, n) for m, n in zip(control_replay(t), (q, v))), "Held control does not replay")
    bytes_read = {i: int(control_replay(i)[1][37+cv]) for i in range(157)}
    idle_b = bytes_read[0]
    item = next(((i, val) for i, val in bytes_read.items() if val != idle_b), None)
    require(item is not None, "Missing booked response positive control")
    control = {"source": key, "receiver": peer_id, "receiver_slot": cv, "nonidle_word": item[0],
               "idle_and_changed_copy_bytes": [idle_b, item[1]]}
    return {"board": board, "footprint": footprint, "source_partner_booked": [source, partner, booked],
            "source_original_partner_slots": [int(x[3]), int(y[3])],
            "source_booked_receiver_slots": [int(x[23]), slot],
            "source_booked_receiver_mouths": x[25:27].tolist(),
            "test_words": 156, "changed_records": dict(counts), "untimed_booked_receiver_byte": int(z[37+slot]),
            "enrolled_shell_sizes": [len(s) for s in shells[1:]],
            "held_stock_receiver_control": control, "clock_at_native_arrival": None,
            "carrier_free_native_arrival": None}


def run(l13, l202, tables):
    require(file_hash(tables) == TABLE_HASH, "Native response tables differ")
    blob = tables.read_bytes()
    probs = np.frombuffer(blob, dtype="<f8", offset=NUMERIC_OFFSET, count=PROBABILITIES).reshape(120, 157, 24, 2)
    spin = np.frombuffer(blob, dtype="<f8", offset=NUMERIC_OFFSET+8*PROBABILITIES).reshape(SPIN_SHAPE)
    length = blob[NUMERIC_OFFSET - 120*13:NUMERIC_OFFSET - 120*12]
    r13 = json.loads((RUNS/"level13-observer0.json").read_text())
    r202 = json.loads((RUNS/"level202-r3000/level202-central.json").read_text())
    read13, shards = level13_rows(l13, l13/"manifest.json", RUNS.parent.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json")
    report13 = scan(read13, "l13", r13["base_seed"], (spin, probs, length))
    report202 = scan(level202_rows(l202, r202), "l202", r202["base_seed"], (spin, probs, length))
    return {"scope": "Matched idle and non-idle terminal-word replays on original registered formed optical leads. Same booking, settings, preparations and random draws. A reference partner's correlated bit is not a local signal. Only sharp home readings are redistributed in the versioned journal. Terminal bookings are written once and no downstream detector feeds another booking.",
            "l13_shard_sha256": shards, "l202_native_input_sha256": r202["inputs_sha256"],
            "native_table_sha256": TABLE_HASH, "comparisons": [report13, report202]}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("l13", type=Path, help="Checksum-pinned manifest and unpacked material shard")
    p.add_argument("l202", type=Path, help="Certified radius-3000 material directory")
    p.add_argument("tables", type=Path, help="Native response tables")
    p.add_argument("--verify", action="store_true")
    a = p.parse_args()
    raw = json.dumps(run(a.l13, a.l202, a.tables), indent=2) + "\n"
    if a.verify:
        require(OUT.read_text() == raw, "Held cross-level front receipts changed")
        print("Both native front receipts reproduced.")
    else:
        print(raw, end="")
