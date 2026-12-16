"""Finite v4 checks. Reproduce from the deposited spheres or verify mounted inputs too."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.sparse.csgraph import shortest_path

from model.executable_model import carrier, rotations
from ..reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from ..reciprocal_seam.engine import native_inputs, simulate
from . import booked_hand
from .dynamics import Sector
from .runner import check
from .source import ARCHIVE, DIGEST, MANIFEST, RELEASE, RUNS, SEED, check_chart, digest

FILE = Path(__file__).with_suffix(".json")
PINS = {
    1: (DIGEST, ARCHIVE),
    2: (
        "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594",
        "81382f8608b0123fc68cf1fec7362bd68a2737022b863e8cd95cf8e94ba8cdeb",
    ),
}
LOAD = (0, 1, 1, 1, 1, 1, 2)
STOCKS = tuple(product(range(7), repeat=2))
EDGES = ((16, 12), (0, 16))


def near(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=2e-12, rtol=0)


def booked_records(words):
    """Replay every granted clock bit, including both return arms.

    Use full matrix propagation and the acquisition's registered bit streams.
    The second replay flips the generator sign at fixed detector settings.
    """
    from ..reciprocal_seam.coupled.spin_test.archive import random_words

    h = booked_hand.generator(carrier.cell())
    values, vectors = np.linalg.eigh(h)
    band = vectors[:, 1:4]
    bright = 2 * band @ band[0, :]
    uniform = np.ones(12) / np.sqrt(12)
    launch = np.column_stack([uniform + bright, uniform + 1j * bright]) / np.sqrt(2)
    owners = np.flatnonzero(words[:, 22] == 1)
    assert len(owners) and np.all(words[owners, 33] < 16)
    exposures = np.ascontiguousarray(words[owners, 40:44]).view("<u2")
    assert np.all(exposures > 0)
    bits = (words[owners, 33, None] >> np.arange(4)) & 1
    draws = np.column_stack(
        [
            (random_words(SEED, owners.astype(np.uint64), k) >> 11) * 2.0**-53
            for k in range(34, 38)
        ]
    )

    def predict(sign):
        phase = np.exp(-1j * sign * exposures[:, :, None] * np.pi / 6 * values)
        amplitude = (phase * vectors[0]) @ (vectors.T @ launch)
        return (abs(amplitude) ** 2).reshape(-1, 4)

    live = predict(1)
    near(draws < live, bits)
    reverse = predict(-1)
    near(reverse[:, ::2], live[:, ::2])
    changes = np.count_nonzero((draws < reverse) != bits, axis=0)
    assert sum(changes) > 0
    # The signed collar control is an independent cohort of the same bookings.
    collar = words[owners, 44]
    assert np.all(collar < 8)
    stored = np.bincount(collar, minlength=8)
    assert stored[0] == stored[5] == 0
    return dict(
        grants=len(owners),
        first_owner=int(owners[0]),
        first_exposures=exposures[0].tolist(),
        first_bits=bits[0].tolist(),
        clicks=bits.sum(axis=0).tolist(),
        matched_bits=int(bits.size),
        reversed_disagreements=changes.tolist(),
        collar_counts=stored.tolist(),
    )


def primary(level, mounted):
    manifest, archive = PINS[level]
    name = f"level{level}-seed{SEED}.npz"
    row = next(
        r
        for r in json.loads((RUNS / "manifest.json").read_bytes())["runs"]
        if r["level"] == level and r["seed"] == SEED
    )
    assert digest(RUNS / name) == archive == row["archive_sha256"]
    if mounted:
        path = MANIFEST.parent.parent / f"level{level}" / "manifest.json"
        assert digest(path) == manifest
        meta = json.loads(path.read_bytes())
        assert meta["release"] == RELEASE and meta["seed"] == SEED
        assert (
            digest(path.parent / name)
            == meta["files"][f"level{level}/{name}"]["sha256"]
            == archive
        )
    with np.load(RUNS / name, allow_pickle=False) as data:
        graph, reverse, words = (
            data[k] for k in ("neighbors", "reverse", "primary_rows")
        )
        ports, loads = native_inputs(graph, reverse, words)
        # Each endpoint stores its own sharp result and the peer's result.
        counts = Counter(int(x >> 4) for x in words[:, 4:7].flat)
        corrupt = words.copy()
        owner = next(i for i, p in enumerate(ports) if p)
        corrupt[owner, 4 + ports[owner][0][0]] ^= 1
        try:
            native_inputs(graph, reverse, corrupt)
        except ValueError as error:
            assert "sharp readings" in str(error)
        else:
            raise AssertionError("accepted a changed one-ended report")
    result = simulate(ports, loads, observer=0)
    assert result["journal_sha256"] == row["journal_sha256"]
    for schedule in ("ascending", "descending"):
        trial = simulate(ports, loads, schedule=schedule, observer=0)
        assert trial["journal_sha256"] == result["journal_sha256"]
        assert trial["observer_journal"] == result["observer_journal"]
    assert result["terminal_seals"] == len(loads)
    # The home seal is a retained byte, distinct from the settled load.
    # Requery the actual entry after the replay and test the local trace rule.
    with np.load(RUNS / name, allow_pickle=False) as data:
        reread = data["primary_rows"][:, 0].tolist()
    assert reread == loads
    bins = np.bincount(reread, minlength=3)
    assert np.all(bins > 0)
    rho = np.diag(bins / len(loads))
    for mask in product((0, 1), repeat=3):
        event = np.diag(mask)
        near(np.trace(rho @ event), sum(mask[x] for x in loads) / len(loads))
    assert any(a != b for a, b in zip(reread, words[:, 1], strict=True))
    return dict(
        level=level,
        booked=booked_records(words),
        manifest_sha256=manifest,
        archive_sha256=archive,
        owners=len(loads),
        home_counts=bins.tolist(),
        components=sorted(result["component_sizes"]),
        origin_memberships=result["origin_memberships"],
        sealed=result["terminal_seals"],
        journal_sha256=result["journal_sha256"],
        observer_0_seal=result["observer_journal"]["seal_version"],
        strict=counts[1] // 2,
        quiet=counts[0] // 2,
        abstained=counts[3] // 2,
        one_ended_change_rejected=True,
    )


def seam_kraus(edge, contrast):
    """Joint material channel at fixed incoming directed flux, tracing collar and link.

    The full input includes all five load contrasts together. The harness varies
    the initial electric difference in thirds. Both endpoint labels are retained.
    """
    if tuple(sorted(edge)) not in carrier.CELL_SEAMS:
        raise ValueError("not a native seam")
    blocks = defaultdict(lambda: np.zeros((49, 49)))
    for j, (a, b) in enumerate(STOCKS):
        for t in repair_terms(a, b, contrast):
            blocks[t.collar, t.flux][7 * t.left + t.right, j] += float(t.amplitude)
    return tuple(blocks.values())


def writes():
    drops, odd = Counter(), 0
    columns = []
    for a, b in STOCKS:
        x, y = LOAD[a], LOAD[b]
        terms = repair_terms(a, b)
        assert sum(t.amplitude**2 for t in terms) == 1
        reverse = repair_terms(b, a)
        dist = Counter()
        for t in terms:
            i, j = LOAD[t.left], LOAD[t.right]
            assert i + j == x + y and abs(i - j) <= 1
            assert t.flux == CHARGE_THIRDS[t.left] - CHARGE_THIRDS[a]
            assert -t.flux == CHARGE_THIRDS[t.right] - CHARGE_THIRDS[b]
            assert any(
                (s.left, s.right, s.flux, s.amplitude**2)
                == (t.right, t.left, -t.flux, t.amplitude**2)
                for s in reverse
            )
            drop = x * x + y * y - i * i - j * j
            assert drop == (x - y) ** 2 // 2
            if t.collar is not None:
                assert t.collar[1] == x - y
                dist[t.collar[0]] += t.amplitude**2
        if drop:
            assert dist[0] == dist[1] and 2 * dist[0] == 1
        drops[drop] += 1
        if (x + y) % 2:
            assert len(terms) == 1 and (t.left, t.right) == (a, b)
            odd += 1
        columns.append(
            [
                [
                    t.left,
                    t.right,
                    int(2 * t.amplitude),
                    *(t.collar or (-1, 0)),
                    int(t.flux),
                ]
                for t in terms
            ]
        )
    ks = seam_kraus(carrier.CELL_SEAMS[0], 0)
    near(sum(k.T @ k for k in ks), np.eye(49))
    assert np.linalg.norm(sum(k.T @ k for k in ks[:-1]) - np.eye(49)) > 0.2
    return dict(
        columns=columns,
        kraus=len(ks),
        quiet=drops[0],
        strict=drops[2],
        odd_totals_unchanged=odd,
    )


def assisted_tie():
    """Diagnostic with an extra booked exchange, never part of the primary run."""
    # On an independent copy of the 0–16 pair, 16 reports colour 2 or 1.
    bit = Sector(((0, 16),), {0: 2, 16: 1}, (0,))
    near(abs(bit.evolve(1)) ** 2, [0.5, 0.5])
    failures = []
    for a, b in STOCKS:
        total = LOAD[a] + LOAD[b]
        lo, hi = total // 2, (total + 1) // 2
        for choose_left in (False, True):
            target = (hi, lo) if choose_left else (lo, hi)
            for t in repair_terms(a, b):
                pair = LOAD[t.left], LOAD[t.right]
                if pair != target:
                    assert total % 2 and t.collar is None
                    failures.append([a, b])
                    t = swap_term(t.left, t.right, t.flux)
                assert (LOAD[t.left], LOAD[t.right]) == target
                assert t.flux == CHARGE_THIRDS[t.left] - CHARGE_THIRDS[a]
                assert -t.flux == CHARGE_THIRDS[t.right] - CHARGE_THIRDS[b]
    assert len(failures) == 20
    return dict(
        sharp_input_and_bit_cases=2 * len(STOCKS),
        cases_requiring_extra_exchange=len(failures),
        worst_odd_tie_error_without_exchange=0.5,
    )


def cell():
    results = carrier.run((0, 1, 2))
    assert not carrier.check(results)
    # Opposite orientations and proper maps act on the selected edge as well.
    c = carrier.cell()
    lap = c.laplacian().toarray() / 2
    dist = shortest_path(c.adjacency(), directed=False, unweighted=True).astype(int)
    p = np.array([1, 1 / np.sqrt(5), -1 / np.sqrt(5), -1])[dist] / 4
    near(p @ p, p)
    near(lap @ p, (5 - np.sqrt(5)) / 2 * p)
    assert np.linalg.matrix_rank(p) == 3
    turns = list(rotations())
    assert len(set(map(tuple, turns))) == 60
    for g in turns:
        near(p[np.ix_(g, g)], p)
    # Single occupied upper, a vacancy, E=0. One release gives a fair
    # endpoint report. The completed primary service returns the incoming word.
    mean = np.zeros_like(lap)
    primary_mean = np.zeros_like(lap)
    for i, j in c.seams:
        for a, b in ((i, j), (j, i)):
            s = Sector(((a, b),), {a: 4, b: 0}, (0,))
            moved = abs(s.evolve(1)[1]) ** 2
            near(moved, 0.5)
            mean[[a, b], a] += [-moved, moved]
            quiet = sum(
                float(t.amplitude**2) * LOAD[t.right] for t in repair_terms(4, 0)
            )
            primary_mean[[a, b], a] += [-quiet, quiet]
    near(mean, -lap)
    near(primary_mean, 0)
    near(-mean, booked_hand.generator(c))
    # The occupation map has one column per balanced input. Transpose the
    # moment equation to test all three lifted observables at once.
    balanced = np.array(
        [w for w in product((0, 1), repeat=12) if sum(w) == 6], dtype=float
    )
    centered = balanced - 0.5
    lift = centered @ p
    drift = np.zeros_like(lift)
    for i, j in c.seams:
        exchanged = centered.copy()
        exchanged[:, [i, j]] = centered[:, [j, i]]
        drift += 0.5 * (exchanged @ p - lift)
    near(drift, -(5 - np.sqrt(5)) / 2 * lift)
    assert np.linalg.matrix_rank(lift) == 3
    return dict(
        boards=[results[f"level{i}"]["cells"] for i in range(3)],
        external_seams=[results[f"level{i}"]["external_seams"] for i in range(3)],
        rotations=len(turns),
        gram_rank=3,
        balanced_inputs=len(balanced),
        primary_binary_drift_rank=0,
        summed_release_drift_rank=int(np.linalg.matrix_rank(mean)),
    )


def wedge():
    # Observer words ordered 12,16,0. Test every double and each labelled
    # two-single word at both priorities, holding the other neighbours idle.
    inputs = [w for w in product(range(7), repeat=3) if sum(LOAD[x] for x in w) == 2]

    def service(w, order):
        for i in order:
            a, b = w[i : i + 2]
            ts = repair_terms(a, b)
            if ts[0].collar is not None:
                for t in ts:
                    new = w[:i] + (t.left, t.right) + w[i + 2 :]
                    assert (
                        sum(LOAD[v] ** 2 for v in w) - sum(LOAD[v] ** 2 for v in new)
                        == 2
                    )
                    assert all(
                        repair_terms(*new[j : j + 2])[0].collar is None for j in (0, 1)
                    )
                return i, ts
        return None, w

    counts = []
    for priority in ((0, 1), (1, 0)):
        panel = []
        for arrival in ((0, 1), (1, 0)):
            order = sorted(arrival, key=priority.index)
            panel.append([service(w, order) for w in inputs])
        assert panel[0] == panel[1]
        counts.append([sum(t[0] == i for t in panel[0]) for i in (0, 1, None)])
    changed = [list(w) for w in inputs if service(w, (0, 1)) != service(w, (1, 0))]
    assert changed == [[0, 6, 0]]
    return dict(
        sharp_inputs=len(inputs), A_B_quiet=counts, first_arrival_changes=changed
    )


def contact():
    # Fixed tree exterior. Nonzero detuning tests the diagonal too.
    s = Sector(((0, 16),), {0: 5, 16: 0}, (0,))
    h = s.hamiltonian
    eye = np.eye(2)
    near(h, h.conj().T)

    def u(t):
        return expm(-1j * t * h)

    near(u(0), eye)
    near(u(-0.3) @ u(1.3), u(1))
    near(u(1).conj().T @ u(1), eye)
    for v in eye:
        near(u(1) @ v, s.evolve(1, v))
    # A disjoint, idle two-level reference. Test the whole matrix basis.
    ks = [np.diag(p) @ u(1) for p in eye]
    near(sum(k.conj().T @ k for k in ks), eye)

    def remote(x, ops):
        y = sum(np.kron(k, eye) @ x @ np.kron(k.conj().T, eye) for k in ops)
        return np.trace(y.reshape(2, 2, 2, 2), axis1=0, axis2=2)

    for x in np.eye(16).reshape(16, 4, 4):
        near(remote(x, ks), remote(x, [eye]))
    bell = np.eye(2).flatten() / np.sqrt(2)
    kept = remote(np.outer(bell, bell), ks[:1])
    near(np.trace(kept), 0.5)
    near(np.linalg.norm(2 * kept - eye / 2), 1 / np.sqrt(2))
    # One local pointer with three mutually orthogonal home-load records.
    p = [np.diag(v) for v in np.eye(3)]
    near(sum(p), np.eye(3))
    for i, j in product(range(3), repeat=2):
        near(p[i] @ p[j], p[i] if i == j else 0)
    # The two signs of the exchange test form a second complete reader.
    swap = eye[s.swaps[0]]
    signs = [(eye + z * swap) / 2 for z in (1, -1)]
    near(sum(k.T @ k for k in signs), eye)
    for v in (eye[0], eye[1], u(1)[:, 0]):
        for ops in (signs, ks):
            near(sum(np.linalg.norm(k @ v) ** 2 for k in ops), 1)
    # A persistent fixed-home clock on an equal-charge swap, including a
    # motion-off comparator. Clock phases agree on the two endpoint readers.
    clock = Sector(((0, 16),), {0: 2, 16: 1}, (0,))
    hand = [round(float(abs(clock.evolve(n)[1]) ** 2), 12) for n in range(9)]
    near(hand, [0, 0.5, 1, 0.5, 0, 0.5, 1, 0.5, 0])
    off = expm(-1j * np.diag(clock.electric))
    held = [
        float(abs((np.linalg.matrix_power(off, n) @ clock.launch())[1]) ** 2)
        for n in range(len(hand))
    ]
    near(held, 0)
    return dict(
        matrix_units=16,
        reference_keep_probability=0.5,
        hand_at_16=hand,
        held_hand=held,
        charged_transfer=round(float(abs(s.evolve(1)[1]) ** 2), 12),
    )


def projection():
    # R = shared report of 16. Fresh copies supply two private bits at
    # each end. R is the only common record available to these two readers.
    for i, j in EDGES:
        s = Sector(((i, j),), {i: 2, j: 1}, (0,))
        near(abs(s.evolve(1)) ** 2, [0.5, 0.5])
    joint = Counter()
    for order in ((12, 0), (0, 12)):
        trial = Counter()
        for r, a, b, c, d in product(range(2), repeat=5):
            bits = {12: (a, b), 0: (c, d)}
            out = {i: r ^ (bits[i][0] & bits[i][1]) for i in order}
            trial[r, out[12], out[0]] += 1
        if joint:
            assert joint == trial
        joint = trial
    # A common mismatch coin changes the joint law without changing either view.
    copied = Counter()
    for r, a, b in product(range(2), repeat=3):
        y = r ^ (a & b)
        copied[r, y, y] += 4

    def marginal(table, i):
        return [
            sum(n for k, n in table.items() if (k[0], k[i]) == pair)
            for pair in product(range(2), repeat=2)
        ]

    for i in (1, 2):
        assert marginal(joint, i) == marginal(copied, i) == [12, 4, 4, 12]
    assert sum(n for (_, x, y), n in joint.items() if x != y) == 12
    assert sum(n for (_, x, y), n in copied.items() if x != y) == 0
    return dict(
        branches_per_order=32,
        patch_counts=marginal(joint, 1),
        joint_counts=[joint[k] for k in product(range(2), repeat=3)],
        private_disagreements=[12, 0],
    )


def run(mounted=False):
    assert [tuple(c["edge"]) for c in check_chart(mounted)["contacts"]] == list(EDGES)
    return dict(
        release=RELEASE,
        seed=SEED,
        spheres=[primary(i, mounted) for i in PINS],
        cell=cell(),
        writes=writes(),
        assisted_tie=assisted_tie(),
        wedge=wedge(),
        contact=contact(),
        projection=projection(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(data, indent=2) + "\n")
    check(data, json.loads(FILE.read_bytes()))
    print("Verified both spheres and the finite v4 checks.")
