"""Measure the polarization response across a cut crossed by one fresh source booking."""
from itertools import product
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..clock_readout import angle_read, material_hand, run_cli, signed_error
from ..row_02.acquisition import histogram

PATH = (0, 1, 8, 3)
EDGES = tuple(zip(PATH[:-1], PATH[1:], strict=True))
ACTIVE = math.sqrt(2)
SHOTS = 2**26
COMPARISONS = 4096
SEEDS = (49291, 49292)
TRIPLES = tuple(product((1, -1), repeat=3))


def basis():
    a, b = law.port_vectors()[0][list(EDGES[0])]
    z = (b - a) / np.linalg.norm(b - a)
    x = (a + b) / np.linalg.norm(a + b)
    return np.array([x, np.cross(z, x), z])


def analyzers(axis):
    spin = 1j * law.hat(axis)
    square = spin @ spin
    return np.array([(square - spin) / 2, np.eye(3) - square, (square + spin) / 2, np.zeros((3, 3))])


def booking(source, host):
    plus = np.array([(1 + np.trace(a @ b).real) / 2
                     for a, b in ((source, source), (host, host), (source, host))])
    micro = np.array([np.prod(np.where(np.array(t) == 1, plus, 1 - plus)) for t in TRIPLES])
    active = [a + b - 2 * c > 0 for a, b, c in TRIPLES]
    return micro, (micro[~np.array(active)].sum(), micro[active].sum())


def output_law(source, host, exchange, meters):
    branches = [("", 1.0, source)]
    words, conditional = [], {}
    def detector(word, rho, weight):
        p = np.einsum("amij,ji->am", meters, rho).real
        return word, weight * p
    words.append(dict([detector("", host, 1)]))
    for edge in EDGES:
        children = []
        turn = law.seam_kraus(edge, ACTIVE)[0][:3, :3]
        for prefix, weight, arriving in branches:
            micro, aggregate = booking(arriving, host)
            conditional[prefix or "start"] = micro.round(13).tolist()
            entering = arriving if exchange else host
            for active, chance in enumerate(aggregate):
                output = turn @ entering @ turn.conj().T if active else entering
                children.append((prefix + str(active), weight * chance, output))
        words.append(dict(detector(w, rho, p) for w, p, rho in children))
        branches = children
    return words, conditional


def response(moments):
    # First index selects the input axis. The observer reads minus and plus launches separately.
    return (moments[:, 1, :] - moments[:, 0, :]).T


def spectrum(matrix):
    return np.linalg.svd(matrix, compute_uv=False)


def measure(rng, medium):
    axes = basis()
    meters = np.array([analyzers(v) for v in axes])
    direction = np.array([1, 2, 3]) @ axes / math.sqrt(14)
    host = np.eye(3) / 3 if medium == "uniform" else analyzers(direction)[2]
    trials = {}
    exact = np.zeros((len(PATH), 3, 2, 3))
    observed = np.zeros_like(exact)
    for axis, meter in enumerate(meters):
        for sign, source in enumerate(meter[[0, 2]]):
            laws, conditional = output_law(source, host, medium == "exchange", meters)
            stops = []
            for n, by_word in enumerate(laws):
                counts = []
                joint = np.array(list(by_word.values()))  # public-word order is lexicographic
                for analyzer in range(3):
                    dist = joint[:, analyzer, :]
                    bank = histogram(rng, dist, SHOTS)
                    counts.append(bank["draws"])
                    blind = np.asarray(bank["draws"]).sum(axis=0) / SHOTS
                    observed[n, axis, sign, analyzer] = blind[2] - blind[0]
                    exact[n, axis, sign, analyzer] = dist[:, 2].sum() - dist[:, 0].sum()
                stops.append({"public_words": list(by_word), "word_by_spin_counts_per_axis": counts})
            trials[f"{axis},{sign}"] = {"conditional_swap_triples_by_prefix": conditional, "stops": stops}
    reads = []
    for n in range(len(PATH)):
        matrix, estimate = response(exact[n]), response(observed[n])
        # Bound the operator norm of the component errors by their Frobenius norm.
        err = signed_error(SHOTS, COMPARISONS)
        bands = {}
        for name, columns in (("transverse", 2), ("all_axes", 3)):
            expected = spectrum(matrix[:, :columns])
            measured = spectrum(estimate[:, :columns])
            radius = 2 * math.sqrt(3 * columns) * err
            if max(abs(measured - expected)) > radius:
                raise ArithmeticError("sample singular values miss the predicted response")
            bands[name] = {"computed": expected.tolist(), "read": measured.tolist(),
                           "simultaneous_radius": radius}
        if medium != "exchange" and bands["transverse"]["computed"][1] > 1e-12:
            raise ArithmeticError("two independent polarizations traversed the one-bit cut")
        if medium == "exchange" and n and bands["transverse"]["read"][1] <= bands["transverse"]["simultaneous_radius"]:
            raise ArithmeticError("moving polarization control failed to resolve the second component")
        reads.append({"hops": n, "computed_response": matrix.tolist(), "read_response": estimate.tolist(),
                      "singular_values": bands, "longitudinal_response_norm": np.linalg.norm(matrix[:, 2])})
    return {"counts": trials, "reads": reads}


def run():
    """Replay the one-contact response, spin clocks and full exchange comparison."""
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        media = {name: measure(rng, name) for name in ("native", "exchange", "uniform")}
        clocks = []
        for edge in EDGES:
            records = []
            for s in (0.0, ACTIVE):
                banks = material_hand(edge, 1, s, 1, rng, SHOTS, reference_contrast=ACTIVE)
                records.append({"s": s, "banks": banks, "radians_99": angle_read(banks, COMPARISONS)})
            clocks.append({"edge": edge, "settings": records})
        labs.append({"seed": seed, "media": media, "receiver_hand": clocks})
    summary = {name: [r["singular_values"]["transverse"]["computed"]
                      for r in labs[0]["media"][name]["reads"]] for name in ("native", "exchange", "uniform")}
    return {"schema": "mv.openwave.29.polarization.v1", "law": law.NAME, "path": PATH, "shots": SHOTS,
            "swap_triple_order": TRIPLES, "spin_outcomes": ["minus", "zero", "plus", "other_sector"],
            "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
