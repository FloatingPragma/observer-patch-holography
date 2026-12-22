"""Compare the reduced native instrument against every scheduled service of the full L6 board."""

import argparse
import hashlib
import json
import numpy as np
from apparatus import HERE, SEAMS, rotations
from formation import reference
from long_geometry import survey
from wide_board import material


def check():
    _, _, nb, ext = material()
    _, _, rooms = survey()
    room = rooms[0]
    members = np.array(room["cell_ids"])
    source = int(members[room["source"]])
    c = len(nb)
    slot = {
        int(12 * v + p): j * 12 + p for j, v in enumerate(members) for p in range(12)
    }
    live = {
        tuple((12 * members[a // 12] + a % 12, 12 * members[b // 12] + b % 12))
        for a, b in room["local_edges"]
    }
    sector = np.zeros(c * 12, int)
    sector[12 * source] = 1
    vec = np.zeros((12 * c, 3))
    vec[:, 0] = 1
    high = np.zeros((len(slot), 6, 6), complex)
    for g, local_index in slot.items():
        high[local_index, 3 * sector[g], 3 * sector[g]] = 1
    rnd = np.random.default_rng(202611292150)
    count = agree = on_cut = 0
    max_error = 0.0
    ear = np.ones((12 * len(members), 2), int) * 1000
    records = hashlib.sha256()
    bases = 12 * np.arange(c)
    ext_groups = []
    for p, q in np.unique(ext % 12, axis=0):
        pairs = ext[((ext[:, 0] % 12) == p) & ((ext[:, 1] % 12) == q)]
        kept = np.array([j for j, (a, b) in enumerate(pairs) if (a, b) in live], int)
        incident = np.array(
            [j for j, (a, b) in enumerate(pairs) if (a in slot) != (b in slot)], int
        )
        ext_groups.append((int(p), int(q), pairs[:, 0], pairs[:, 1], kept, incident))

    def service(p, q, a, b, index, boundary, internal):
        nonlocal count, agree, on_cut, max_error
        draws = rnd.random(len(a))
        inner = np.sum(vec[a] * vec[b], axis=1)
        prob = np.where(
            sector[a] != sector[b], 0.5, np.clip((1 - inner * inner) / 2, 0, 0.5)
        )
        mark = draws < prob
        count += len(a)
        on_cut += int(mark[boundary].sum())
        records.update(np.packbits(mark, bitorder="little").tobytes())
        # The independent chamber uses the literal six-level density rule.
        for j in index:
            la, lb = slot[a[j]], slot[b[j]]
            ov = float(np.trace(high[la] @ high[lb]).real)
            scalar = np.clip((1 - ov) / 2, 0, 0.5)
            max_error = max(max_error, abs(scalar - prob[j]))
            assert (draws[j] < scalar) == mark[j]
            for v in (la, lb):
                if mark[j]:
                    kraus = reference.operators(p, q, 1, 1)
                    high[v] = sum(K @ high[v] @ K.conj().T for K in kraus)
                    col = 0 if internal else 1
                    if ear[v, col] > sweep:
                        ear[v, col] = sweep
            agree += 1
        for ix in (a[mark], b[mark]):
            if len(ix):
                vec[ix] = np.einsum(
                    "nij,nj->ni", rotations(p, q)[8, sector[ix]], vec[ix]
                )

    for sweep in range(1, 17):
        for p, q in SEAMS if sweep % 2 else SEAMS[::-1]:
            service(p, q, bases + p, bases + q, members, [], True)
        for p, q, a, b, idx, boundary in ext_groups:
            for _ in range(4):
                service(p, q, a, b, idx, boundary, False)
    for g, local_index in slot.items():
        b = 3 * sector[g]
        h = np.zeros((6, 6))
        h[b : b + 3, b : b + 3] = np.outer(vec[g], vec[g])
        np.testing.assert_allclose(h, high[local_index], atol=3e-13)
    outside = np.ones(c, bool)
    outside[members] = False
    assert np.array_equal(
        vec.reshape(c, 12, 3)[outside],
        np.broadcast_to([1.0, 0.0, 0.0], (outside.sum(), 12, 3)),
    )
    assert on_cut > 0 and max_error < 1e-12
    return dict(
        cells=c,
        sweeps=16,
        whole_comparisons=count,
        joint_chamber_comparisons=agree,
        negative_cut_words=on_cut,
        unaltered_outside_cells=int(outside.sum()),
        full_board_signs_sha256=records.hexdigest(),
        max_probability_error_below_1e_minus_12=bool(max_error < 1e-12),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    value = check()
    dest = HERE / "full_board_check.json"
    if p.parse_args().write:
        dest.write_text(json.dumps(value, indent=2) + "\n")
    else:
        assert value == json.loads(dest.read_text())
    print(value)
