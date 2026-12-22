"""Count optical marks on actual formed sphere singletons after a challenged free contact."""

import argparse
import gzip
import json

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.number_closure.measure import (
    conversion,
    rotations,
)
from .measure import HERE, READY, SHOTS, clock, encoded


def terminal(pair, ref):
    xyz = pair[:, :, None] * ref[None, None, :]
    result = np.zeros((2, 3, 3, 3))
    for sign in range(2):
        out = (xyz + (1 - 2 * sign) * xyz.transpose(2, 1, 0)) / 2
        chunks = abs(out.reshape(2, 3, 2, 3, 2, 3)) ** 2
        weights = chunks.sum(axis=(1, 3, 5))
        for (a, b, c), w in np.ndenumerate(weights):
            for i, pi in ((a, READY), (2, 1 - READY)):
                for j, pj in ((b, READY), (2, 1 - READY)):
                    for k, pk in ((c, READY), (2, 1 - READY)):
                        result[sign, i, j, k] += w * pi * pj * pk
    np.testing.assert_allclose(result.sum(), 1, rtol=0, atol=2e-12)
    return result


def acquire():
    source = json.loads(gzip.decompress((HERE / "formation.json.gz").read_bytes()))
    gate = conversion(rotations())
    seeds = (473089, 473093)
    rngs = [np.random.default_rng(seed) for seed in seeds]
    out = {}
    for level, d in source["levels"].items():
        for cell in d["cells"]:
            word = clock.rest.sphere.first_word(cell)
            if sum(word) != 1:
                continue
            p = word.index(1)
            q = min(b if a == p else a for a, b in law.LABELLING if p in (a, b))
            tape = clock.rest.sphere.steps(cell)
            u, _ = clock.rest.material(tape, p, 1, np.sqrt(2.0))
            v, _ = clock.rest.material(tape, q, 0, np.sqrt(2.0))
            left = np.r_[[0.0] * 3, u[:, 0].real]
            right = np.r_[v[:, 0].real, [0.0] * 3]
            outputs = {}
            for arm in ("native", "quarter_exchange", "conversion", "reset"):
                stages = []
                for active, contrast in enumerate(law.CONTRAST_RANGE):
                    rot = sum(law.seam_kraus(tuple(sorted((p, q))), contrast)).real
                    pair = np.outer(rot @ left, rot @ right)
                    if arm == "reset" and active:
                        pair = np.zeros_like(pair)
                        pair[0, 0] = 1
                    if arm == "conversion" and active:
                        pair = (gate @ pair.ravel()).reshape(6, 6)
                    probs = terminal(pair, left)
                    if arm == "quarter_exchange":
                        probs = 0.75 * probs + 0.25 * terminal(pair.T, left)
                    stages.append(probs / 2)
                pr = np.stack(stages)
                draws = [rng.multinomial(SHOTS, pr.ravel()).tolist() for rng in rngs]
                # Conditional exact physical probabilities before receiver deadlines, by service setting.
                eff = []
                for stage in pr:
                    clean = 2 * stage[:, :2, :2, :2].sum(axis=0) / READY**3
                    eff.append(
                        [
                            sum(
                                float(v)
                                for ix, v in np.ndenumerate(clean)
                                if sum(ix) == total + 1
                            )
                            for total in range(3)
                        ]
                    )
                outputs[arm] = {
                    "draws": draws,
                    "exact_number_given_idle_active": np.round(eff, 12).tolist(),
                }
            out[f"{level}/{cell['cell']}/{p}"] = {"neighbor": q, "arms": outputs}
    return {"seeds": seeds, "shots": SHOTS, "sources": out}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    raw = encoded(acquire())
    file = HERE / "contact_counts.json.gz"
    if args.write:
        file.write_bytes(gzip.compress(raw, mtime=0))
    elif gzip.decompress(file.read_bytes()) != raw:
        raise ValueError("Sphere contact counts changed")
    print(
        "Verified the complete contact, clock and three optical reads for the two singleton cohorts."
    )
