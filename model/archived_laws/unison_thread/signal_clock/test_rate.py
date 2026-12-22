"""Cross-check the per-launch calculation by updating all exposure counters."""

from collections import defaultdict
import json
from pathlib import Path
import numpy as np

from . import rate


def test_counters():
    info, data = rate.link.packet.load()
    words, signs = data["words"], data["sign"]
    mates = rate.link.certify.mates(data["labels"], words, signs)
    pending = [[] for _ in info["neighbors"]]
    endpoints = defaultdict(list)
    for t, (codes, pairs, values) in enumerate(
        zip(words, mates, signs, strict=True), 1
    ):
        if 18 <= t <= 188:
            for h in (1033, 1038):
                pending[h].append((t, h))
        a, b, c = (codes.astype(int) // k % 3 for k in (27, 9, 3))
        swaps = ((a + b) % 2 == 1) & (a != c)
        # Go through the slots at each home in order. Move the two queues
        # when the second endpoint is ready. See below for a topological pass.
        next_slot = np.zeros(len(pending), int)
        left = int(swaps.sum())
        while left:
            old = left
            for h in np.flatnonzero(next_slot < 3):
                while next_slot[h] < 3:
                    j = next_slot[h]
                    if swaps[h, j]:
                        g, k = divmod(int(pairs[h, j]), 3)
                        if next_slot[g] != k:
                            break
                        assert swaps[g, k]
                        pending[h], pending[g] = pending[g], pending[h]
                        next_slot[g] += 1
                        left -= 2
                    next_slot[h] += 1
            assert left < old or np.any(next_slot)
            if left == old:
                assert any(
                    next_slot[g] == k
                    for h in np.flatnonzero(next_slot < 3)
                    for g, k in [divmod(int(pairs[h, next_slot[h]]), 3)]
                )
        for h in np.flatnonzero(values):
            if pending[h]:
                endpoints[t, int(h), int(values[h])] = pending[h]
                pending[h] = []
    for h, turns in enumerate(pending):
        if turns:
            endpoints[None, h, None] = turns
    result = rate.analyze()
    assert {
        (row["write"], row["home"], row["sign"]): row["turns"]
        for row in result["endpoints"]
    } == endpoints
    assert result["shared"]["turns"] == 325
    assert result["with_private"]["sum_squares"] == 7710
    saved = json.loads(Path(rate.__file__).with_suffix(".json").read_text())
    for key in ("shared", "at_station", "with_private"):
        for metric in ("affinity_min", "tv_max", "best_success_max"):
            assert abs(result[key].pop(metric) - saved[key].pop(metric)) < 1e-13
    assert json.loads(json.dumps(result)) == saved


def test_stationary_pulse_segments():
    from . import pulse_rate as meter
    from ...chime import ports
    from ...unison_spindle import law as clock

    result = meter.report()
    assert json.loads(json.dumps(result)) == json.loads(
        Path(meter.__file__).with_suffix(".json").read_bytes()
    )
    info, data = rate.link.packet.load()
    edges, layout = meter.addresses(info, data)
    slow = (
        clock.BASIS * np.exp(-1j * clock.THETA * clock.FREQUENCIES * 170 / 171)
    ) @ clock.BASIS.conj().T
    with np.load(meter.FILE) as z:
        angles = np.subtract(*np.moveaxis(z["opening"], 2, 0)) / np.sqrt(12)
    assert result["tracked"] == 35
    for row in result["records"]:
        if not row["segment"]:
            continue
        start, home, first, last = row["segment"]
        assert data["sign"][start - 1, home]
        assert not data["sign"][start : last - 1, home].any()
        a = b = meter.loom.RESET
        for u in range(start, last):
            a = clock.STEP @ a
            b = (slow if u + 1 >= first else clock.STEP) @ b
            if u + 1 == last:
                break
            for slot, neighbor in enumerate(data["labels"][u, home]):
                word = int(data["words"][u, home, slot])
                assert word not in rate.link.SWAP
                i = next(
                    i
                    for i, e in enumerate(edges)
                    if home in layout.pair[e] and neighbor in layout.pair[e]
                )
                pulse = ports.pulse(
                    layout.port[edges[i]], angles[u, i] * (1 if home < neighbor else -1)
                )
                a, b = pulse @ a, pulse @ b
        assert (
            abs(abs(np.vdot(a, b)) - row["affinity_floor"] * result["units"]) < 1.01e-10
        )
