"""A charge supported on two terminal contacts of the complete Level 4 enrollment."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path

from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from . import field

LAW = Path(__file__).resolve().parents[3]
JOURNAL = LAW / "runs/level4-seed2026120113.npz"
JOURNAL_SHA = "bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593"
MANIFEST_SHA = "c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6"
EXPECTED = ((726, 727, 732), (1598, 1586, 1593), (2080, 2083, 2272))


def source(archive=None):
    """Read both ends of all primary links before looking for paired leaves."""
    if sha256(JOURNAL.read_bytes()).hexdigest() != JOURNAL_SHA:
        raise ValueError("Expected the complete Level 4 electric release.")
    with np.load(JOURNAL, allow_pickle=False) as data:
        peers, back, rows, electric = (data[key].astype(int) for key in
                                       ("neighbors", "reverse", "primary_rows", "electric"))
        if archive is not None:
            raw = (Path(archive) / "level4/manifest.json").read_bytes()
            if sha256(raw).hexdigest() != MANIFEST_SHA:
                raise ValueError("Wrong Level 4 manifest.")
            record = json.loads(raw)
            if (record["release"] != "20261203-electric-seams-v1"
                    or record["files"][record["journal"]]["sha256"] != JOURNAL_SHA
                    or sha256(data["electric"].tobytes()).hexdigest() != record["electric_sha256"]
                    or sha256(data["primary_rows"].tobytes()).hexdigest() !=
                    record["files"]["level4/material/rows.u8"]["sha256"]):
                raise ValueError("Different Level 4 readings.")
        wiring = dict(owners=len(rows), seed=int(data["seed"]), level=int(data["level"]),
                      peers=peers, back=back)
    status = rows[:, 4:7] >> 4
    active = status != 3
    wiring["enrolled"] = active
    own, slot = np.indices(peers.shape)
    np.testing.assert_array_equal(peers[peers, back], own)
    np.testing.assert_array_equal(back[peers, back], slot)
    np.testing.assert_array_equal(active, active[peers, back])
    np.testing.assert_array_equal(active, electric[:, :3] != -128)
    np.testing.assert_array_equal(electric[:, :3][active], -electric[peers, back][active])
    np.testing.assert_array_equal(np.where(active, electric[:, :3], 0).sum(axis=1),
                                  electric[:, 6]-electric[:, 5])
    degree = active.sum(axis=1)
    pairs = []
    for i in np.flatnonzero(degree == 3):
        leaves = sorted(int(j) for j in peers[i] if degree[j] == 1)
        if len(leaves) == 2:
            pairs.append((int(i), *leaves))
    if tuple(pairs) != EXPECTED or active.sum() != 13578:
        raise ValueError("Unexpected fork census.")
    strict = []
    for center, a, b in pairs:
        for tip in (a, b):
            k = int(np.flatnonzero(peers[center] == tip).item())
            if status[center, k] == 1 and status[tip, back[center, k]] == 1:
                strict.append((center, tip))
    if strict != [(726, 732)]:
        raise ValueError("Expected exactly one strict source at the paired leaves.")
    np.testing.assert_array_equal(rows[[726, 727, 732], :2], [[0, 1], [1, 1], [2, 1]])
    np.testing.assert_array_equal(electric[[726, 727, 732], 5:7], [[0, 0], [0, 0], [-3, -3]])
    if (len(repair_terms(0, 6)) != 4 or
            sum(2*t.amplitude**2 for t in repair_terms(0, 6) if (t.left, t.right) == (4, 5)) != 1):
        raise ValueError("The charged leaf herald changed.")
    return wiring, tuple(pairs)


def graph(wiring):
    n = wiring["owners"]
    rows, slots = np.where(wiring["enrolled"])
    cols = wiring["peers"][rows, slots]
    return sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))


def background(wiring):
    """Three separate screened source sets with the full electrical graph active."""
    from scipy.sparse.linalg import splu

    adjacency = graph(wiring)
    laplacian = sparse.diags(adjacency.sum(axis=1).A1) - adjacency
    keep = laplacian.diagonal() > 0
    keep[0] = False
    rhs = np.zeros((wiring["owners"], 3))
    for k, (center, _, _) in enumerate(EXPECTED):
        rhs[center, k] = -3
        rhs[3*k+1:3*k+4, k] = 1
    potentials = np.zeros_like(rhs)
    grounded = laplacian.tocsr()[keep][:, keep].tocsc()
    potentials[keep] = splu(grounded).solve(rhs[keep])
    residual = laplacian @ potentials - rhs
    # Ground error via the spanning-tree bound ||L_ground^-1|| <= (n-1)^2.
    norm = np.linalg.norm(residual[keep], axis=0)
    error = (keep.sum()**2/36) * np.outer(np.linalg.norm(rhs, axis=0), norm)
    gram = rhs.T @ potentials / 36
    if np.max(error) > 1e-4:
        raise ArithmeticError("The solve does not resolve the shared support work.")
    return potentials, gram, error


def response_word(wiring, count, label=5, odd=True):
    """Apply the exchange generator to the unnormalized signed words.

    Keys include the mobile destinations. Every nontrivial hop from a term
    in the trial word is a bridge hop. The endpoints then determine its field.
    """
    from collections import defaultdict
    from itertools import product

    if not 1 <= count <= len(EXPECTED) or label not in (4, 5):
        raise ValueError("Use one to three weak stocks.")
    forks = EXPECTED[:count]
    words = {tuple(sorted(tips)): (-1)**sum(tip == b for tip, (_, _, b) in zip(tips, forks))
             if odd else 1 for tips in product(*(t[1:] for t in forks))}
    residual = defaultdict(int)
    for word, amplitude in words.items():
        for tip in word:
            center, = wiring["peers"][tip, wiring["enrolled"][tip]]
            moved = swap_term(label, 0)
            if (moved.left, moved.right, moved.flux) != (0, label, -CHARGE_THIRDS[label]):
                raise ValueError("Unexpected bridge flux.")
            dest = tuple(sorted(set(word)-{tip} | {int(center)}))
            residual[word] += amplitude
            residual[dest] -= amplitude
    residual = {word: value-count*words.get(word, 0) for word, value in residual.items()
                if value != count*words.get(word, 0)}
    return sum(a*a for a in residual.values())/len(words)


def phase_energy(count, gain=1., charge=-3):
    """Independent energy reader on the settled cuts and activated contacts."""
    if abs(charge) not in (0, 3) or gain < 0:
        raise ValueError("Unsupported weak calibration.")
    # Each leaf is occupied with probability half. On that leaf-root pair
    # the sharp singleton gives an odd output with conditional probability half.
    return count*2*(.5*charge**2/36 + gain*.5*.5)


def collider_stepper(wiring, collider):
    """Bind the full Level 4 face step to the audited LDC files."""
    import sys

    home = Path(collider).resolve()/"science/sphere_light"
    for filename in ("chart.py", "light.py"):
        raw = (home / filename).read_text(encoding="utf-8").encode()
        if sha256(raw).hexdigest() != field.SOURCES["sphere_light/"+filename]:
            raise ValueError("Use the registered Collider revision.")
    old = {name: sys.modules.pop(name, None) for name in ("chart", "light")}
    sys.path.insert(0, str(home))
    try:
        import chart
        import light
        mesh = chart.build(wiring)
        stepper = light.Stepper(mesh, h=field.H)
    finally:
        sys.path.pop(0)
        for name, module in old.items():
            if module is not None:
                sys.modules[name] = module
            else:
                sys.modules.pop(name, None)
    if mesh.S != 6789 or mesh.F != 1678 or mesh.summary()["bridges"] != 263:
        raise ValueError("Unexpected field enrollment.")
    return mesh, stepper


def verify_collider(wiring, collider, potential):
    """Check the six fork and five mobile control impulses on the Collider step."""
    mesh, stepper = collider_stepper(wiring, collider)
    legs = [(i, j, 3) for i, *tips in EXPECTED for j in tips]
    legs.extend((i, j, -1) for i, j in ((483, 480), (483, 481), (481, 290),
                                       (290, 291), (291, 288)))
    impulses = np.zeros((mesh.S, len(legs)))
    for k, (start, end, amount) in enumerate(legs):
        lo, hi = sorted((start, end))
        row, = np.flatnonzero((mesh.seam_a == lo) & (mesh.seam_b == hi))
        impulses[row, k] = amount if lo == start else -amount
    np.testing.assert_array_equal(mesh.C.T @ impulses, 0)
    shared = potential[mesh.seam_a] - potential[mesh.seam_b]
    np.testing.assert_allclose(shared.T@impulses, 0, atol=1e-10)
    # Test with a live radiation pulse, independently of the longitudinal solve.
    e = shared.sum(axis=1)
    e[np.flatnonzero(mesh.C.getnnz(axis=1))[0]] += 1
    electric = np.column_stack((e, e[:, None]+impulses))
    magnetic = np.zeros((mesh.F, electric.shape[1]))
    for _ in range(54):
        stepper.step(electric, magnetic)
        np.testing.assert_allclose(electric[:, 1:]-electric[:, :1], impulses, atol=2e-13)
        np.testing.assert_allclose(magnetic[:, 1:]-magnetic[:, :1], 0, atol=2e-13)
    if np.linalg.norm(magnetic) < .1:
        raise ValueError("Expected the common exterior pulse to propagate.")
    return mesh.summary()


DELAYS = np.array([0, 1, 2, 4, 8, 16, 32, 54, 108, 216, 432, 864])
RETAINED = 2**14
CONDITIONS = 3*2*2  # one to three copies, two charges and two gains


def even_control(gain, charge, duration=field.H):
    """Rayleigh ceiling below the odd line and a finite bound on centre arrival."""
    alpha = phase_energy(1, gain, charge)
    central = 1.5*gain
    coupling = gain/np.sqrt(2)
    floor_trial = np.linalg.eigvalsh([[alpha, -coupling], [-coupling, central]])[0]
    spread = np.sqrt((central-alpha)**2 + .75*gain**2)
    minimum = (duration*coupling*max(0., 1-duration*spread/2))**2
    return float(floor_trial), float(minimum)


def encode_line(count, gain=1., charge=-3):
    """Project two matched routing controls at each fork and return the arm overlap."""
    if charge not in (0, -3) or count not in (1, 2, 3):
        raise ValueError("Check the two calibrated loads and the registered copies.")
    # Each successful projection costs amplitude 1/sqrt(2), both on
    # the parked and on the active arm. These costs cancel in visibility.
    selectors = np.array([1., -1.])/2
    active = np.array([[charge**2/36+gain/2, 0., -gain/2],
                       [0., charge**2/36+gain/2, -gain/2],
                       [-gain/2, -gain/2, 3*gain/2]])
    # The zero on the central position is checked separately on all words.
    # This numerical readout only needs the invariant odd column.
    values, states = np.linalg.eigh(active)
    weights = (selectors@states[:2, :])**2
    release = np.exp(1j*field.H*np.outer(DELAYS, values))@weights
    release *= np.exp(1j*field.H*charge**2/36)  # one extra step on leaf during loading
    park = .5
    np.testing.assert_allclose(abs(release), park, atol=1e-12)
    return (release/park)**count, park**(2*count)


def decode(counts, n=RETAINED, risk=.01, norm_error=0.):
    """A simultaneous signed-panel bound with a measured zero-duration phase."""
    from math import asin, log, pi, sqrt

    counts = np.asarray(counts)
    if counts.shape != (len(DELAYS), 2) or np.any((counts < 0) | (counts > n)):
        raise ValueError("Check all delays and both sign counters.")
    panels = CONDITIONS*counts.size
    radius = 2*sqrt(log(2*panels/risk)/n) + norm_error
    if not 0 <= radius < .4:
        raise ValueError("Counts cannot identify successive turns.")
    delta = 2*asin(radius)
    x, y = (2*counts/n-1).T
    visibility = x+1j*y
    if np.max(abs(abs(visibility)-1)) > radius:
        raise ValueError("Counts reject a single persistent phase.")
    phases = np.angle(visibility * visibility[0].conjugate())
    last = previous = 0.
    for i, t in enumerate(DELAYS[1:], 1):
        angle = phases[i]
        if i == 1:
            if abs(angle)+delta >= pi:
                raise ValueError("First delay crosses a phase cut.")
        else:
            ratio = t/previous
            angle += 2*pi*round((last*ratio-angle)/(2*pi))
            if abs(last*ratio-angle) > (1+ratio)*delta:
                raise ValueError("Inconsistent successive clock readings.")
        last, previous = angle, t
    return (last-delta)/(field.H*previous), (last+delta)/(field.H*previous)


def comparisons(wiring):
    rng = np.random.default_rng(726732)
    adjacency = graph(wiring)
    dist = shortest_path(adjacency, directed=False, unweighted=True, indices=[726, 1598, 2080])
    np.testing.assert_array_equal(dist[:, [726, 1598, 2080]],
                                  [[0, 62, 47], [62, 0, 74], [47, 74, 0]])
    # Keep every selected exit in the mobile component even with the whole
    # union of remote material reservations. The electrical graph stays open.
    vacant = np.arange(adjacency.shape[0]) >= 12
    active = sparse.diags(vacant.astype(float)) @ adjacency @ sparse.diags(vacant.astype(float))
    if not np.isfinite(shortest_path(active, indices=726)[[1598, 2080]]).all():
        raise ValueError("The charged comparison no longer uses one connected graph.")
    for count in (1, 2, 3):
        for label in (5, 4):
            if (response_word(wiring, count, label) != 0 or
                    response_word(wiring, count, label, False) != 2*count):
                raise ValueError("Cancellation or the even leakage control failed.")
            charge = CHARGE_THIRDS[label]
            for gain in (1., .5):
                unit_phase, success = encode_line(count, gain, charge)
                probabilities = (1+np.column_stack((unit_phase.real, unit_phase.imag)))/2
                shots = rng.binomial(RETAINED, np.clip(probabilities, 0, 1))
                lo, hi = decode(shots)
                direct = phase_energy(count, gain, charge)
                ceiling, minimum = even_control(gain, charge)
                if ceiling >= direct/count or minimum <= 0:
                    raise ValueError("No lower comparison or failed exit control.")
                if not lo < direct < hi:
                    raise ArithmeticError("Seeded control disagrees with the contact reader.")
                yield dict(copies=count, thirds=charge, gain=gain, direct=direct,
                           interval=[float(lo), float(hi)], herald=success)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--collider", required=True, type=Path)
    args = parser.parse_args()
    wiring, pairs = source(args.archive)
    potential, gram, error = background(wiring)
    mesh = verify_collider(wiring, args.collider, potential)
    print("Paired contacts", pairs, "bridges", mesh["bridges"])
    print("Parked energies and inner products", gram, "error ceiling", np.max(error))
    print(json.dumps(list(comparisons(wiring)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
