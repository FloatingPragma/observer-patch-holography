"""Release a material tracer and compare passive two-sector clocks on its native word."""

import math
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta
from common import result
from weak_release import EDGES, SHELL, ROT
from model.candidate_laws.mamenas_visser import candidate as law

N = 4096
CUTS = (1, 2, 4)
ROUNDS = 512  # Independent pointer preparations for each serviced stop.
EYE = np.eye(3)
POINTER = np.zeros((2, len(EDGES)))
for i, edge in enumerate(EDGES):
    for sector, op in enumerate(law.seam_kraus(edge, math.sqrt(2))):
        s = slice(3 * sector, 3 * sector + 3)
        gamma = Rotation.from_matrix(op[s, s].real).magnitude()
        POINTER[sector, i] = math.sin(gamma) ** 2
np.testing.assert_allclose(
    POINTER, np.repeat(POINTER[:, :1], len(EDGES), axis=1), atol=2e-15
)


def sample(load, launch, rng):
    preparation = EYE[np.arange(12) % 2 * 2]  # x,z alternating on live material
    preparation[launch] = EYE[1]
    rho = np.einsum("pi,pj->pij", preparation, preparation)
    rho[0] = np.diag([1 - load, 0, load])
    frames = np.broadcast_to(EYE, (N, 12, 3, 3)).copy()
    current = np.broadcast_to(rho, (N, 12, 3, 3)).copy()
    clock = np.zeros((N, 12), dtype=np.int16)
    rows = []
    for t in range(1, 5):
        for a, b in EDGES if t % 2 else reversed(EDGES):
            gram = np.einsum("nij,nij->n", current[:, a], current[:, b])
            active = rng.random(N) < np.clip((1 - gram) / 2, 0, 1)
            for site in (a, b):
                r = ROT[a, b]
                current[active, site] = r @ current[active, site] @ r.T
                frames[active, site] = r @ frames[active, site]
                clock[active, site] += 1
        if t not in CUTS:
            continue
        # Local effects are constructed from the public word, independently of the detector stock.
        carried = np.swapaxes(frames, -1, -2) @ current @ frames
        recovered = carried[:, :, 1, 1]
        np.testing.assert_allclose(
            recovered,
            np.broadcast_to(rho[:, 1, 1], recovered.shape),
            rtol=0,
            atol=2e-14,
        )
        np.testing.assert_allclose(carried[:, 0, 2, 2], load, rtol=0, atol=2e-14)
        actual = rng.random((N, 12)) < np.clip(recovered, 0, 1)
        assert np.all(actual[:, launch]) and np.sum(actual) == N
        src = int(np.sum(rng.random(N) < carried[:, 0, 2, 2]))
        active_count = int(clock[:, launch].sum())
        pointer_hits = []
        for p in POINTER[:, 0]:
            hits = int(rng.binomial(ROUNDS * active_count, p))
            # Simultaneous over every bank incl. both hands, conditional on the measured word.
            bound = math.sqrt(ROUNDS * active_count * math.log(2 * 36 / 0.01) / 2) / (
                p * N * ROUNDS
            )
            reading = hits / (p * N * ROUNDS)
            assert abs(reading - active_count / N) <= bound
            pointer_hits.append(
                dict(hits=hits, mean_ticks=reading, conditional_99_halfwidth=bound)
            )
        rows.append(
            dict(
                sweeps=t,
                source_z_yes=src,
                signed_source_probability=load,
                initial_launch_port=launch,
                full_detector_counts=actual.sum(axis=0).tolist(),
                complete_position_records=N,
                inward_displacements=0,
                outward_displacements=0,
                native_ticks_per_port=clock.sum(axis=0).tolist(),
                launch_ticks=active_count,
                launch_squared_ticks=int(np.sum(clock[:, launch].astype("int64") ** 2)),
                passive_pointer_banks=pointer_hits,
            )
        )
    return rows


def run():
    rng = np.random.default_rng(26027067)
    arms = []
    for sites in SHELL:
        launch = int(sites.min())
        for m in (0.0, 0.25):
            arms.append(dict(launch=launch, load=m, records=sample(m, launch, rng)))
    zero_error_upper = float(beta.ppf(1 - 0.01 / (6 * len(CUTS)), 1, N))
    return dict(
        seed=26027067,
        screens_per_arm=N,
        pointer_copies_per_word_stop=ROUNDS,
        zero_displacements_empirical_familywise_99_upper=zero_error_upper,
        tick_click_probabilities=POINTER[:, 0].tolist(),
        arms=arms,
    )


if __name__ == "__main__":
    result("transported-probe", run())
