"""Transport an enrolled endpoint or vacancy, then fuse the actual arrival with local stocks."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ..endpoint_colour.measure import STOCK, embedded, stock_source
from ..flux_work import contacts
from ..flux_work.geometry import cross_plan, geometry

HERE = Path(__file__).resolve().parent
SHOTS = 2**28
I27 = np.eye(27)
SWAP = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
SIGNS = (1, -1)
SEEDS = (227213, 227233)
# Two distinct gateway extractions from the same earlier separation-five enrollment.
EXITS = ((0, 4), (13, 12))


def swaps(i, j):
    return I27.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)


AB, AC, BC = (swaps(*ij) for ij in ((0, 1), (0, 2), (1, 2)))


def receiver_rows(arrival, ref, assay):
    joint = np.kron(arrival, np.kron(ref, ref))
    first = {"AB": AB, "AC": AC, "BC": BC, "AB_then_BC": AB}[assay]
    rows = []
    for sign in SIGNS:
        branch = (I27 + sign*first) @ joint @ (I27 + sign*first) / 4
        wt = np.trace(branch).real
        if assay == "AB_then_BC":
            mean = np.trace(BC @ branch).real
            rows.extend([(wt+mean)/2, (wt-mean)/2])
        else:
            rows.append(wt)
    return np.array(rows)


def write_and_read(source, station_post, role, bank, reverse):
    # The flux code uses the measured posted value at the encountered stock,
    # never the subsequently blinded receiver setting. The other visitor is blank.
    pilot = bank["tracial_runs"][0]["minus"]
    post = station_post if role in ("pin", "vacancy_pin_post") else math.sqrt(2 * (2*pilot[2] - pilot[0] - pilot[1]) / contacts.PILOTS)
    r0, r1 = contacts.rotate(post)
    frame, _ = contacts.eigensystem(contacts.rotate(station_post)[0])
    x, y = frame[:, :2].T
    sign_vectors = [(np.kron(x, y)+s*np.kron(y, x))/np.sqrt(2) for s in SIGNS]
    init = sign_vectors[0]
    step = np.linalg.matrix_power(r0, 6)
    w = np.kron(contacts.I3, step) @ init if reverse else np.kron(step, contacts.I3) @ init
    sharp_odd = float((w.conj() @ contacts.ODD @ w).real)
    coded_even, coded_odd = [abs(v.conj() @ w)**2 for v in sign_vectors]
    populations = np.array([coded_even, coded_odd, 1-sharp_odd-coded_even, sharp_odd-coded_odd])
    assert populations.min() >= -2e-12
    r = np.linalg.matrix_power(r1, 6)
    returned = r @ source @ r.conj().T
    np.testing.assert_allclose(returned, source, atol=2e-13, rtol=0)
    return returned, np.maximum(0, populations)


def delivery(source, blank, actual_labels):
    """Direct Kraus contraction on both six-level ports of the actual gateway."""
    ports = law.generators(*law.port_vectors())
    terms = law.seam_terms(ports[actual_labels[0]], ports[actual_labels[1]])
    turn = law.seam_unitary(terms, 0.)
    joint = np.kron(embedded(source, 1), embedded(blank, 0))
    result = []
    for sign in SIGNS:
        projected = (np.eye(36) + sign*SWAP) @ joint @ (np.eye(36) + sign*SWAP) / 4
        for destsector in (0, 1):
            k = np.kron(turn @ law.SECTORS[1-destsector], turn @ law.SECTORS[destsector])
            out = k @ projected @ k.conj().T
            w = np.trace(out).real
            dst = out.reshape(6, 6, 6, 6).trace(axis1=0, axis2=2)
            read = dst[3:, 3:]/w if destsector else None
            if destsector:
                np.testing.assert_allclose(read, source, atol=3e-13, rtol=0)
            result.append((w, read))
    return result


def acquire():
    archived = json.loads(STOCK.read_bytes())
    g = geometry(0)
    source_path = g["paths"][5]
    route_mask = g["mask"](source_path)
    station_rows = {}
    for seed, labid in zip(SEEDS, contacts.LABS):
        rng = np.random.default_rng(seed)
        common_post_rng = np.random.default_rng(seed + 100)
        lab = archived["stations"][str(labid)]
        bank = lab["writer"]
        posted, pin, blank, _ = stock_source(bank)
        # All terminal comparisons use the same commissioned null turn, for which
        # the native marked-sector Kraus block is the identity on every input.
        assert bank["null_runs"][-1]["s"] == 0
        null_turn = law.seam_kraus(contacts.EDGE, 0)[1]
        np.testing.assert_array_equal(null_turn[3:, 3:], contacts.I3)
        vac = contacts.I3/3
        assert lab["boards"]["20"]["held_work"]["distances"]["5"]["shortest_route"] == source_path
        cases = {}
        for a, b in EXITS:
            assert a in (source_path[0], source_path[-1])
            assert not route_mask & g["mask"]([a, b])
            local = (g["gateway"][a][b], g["gateway"][b][a])
            cross_plan(tuple(sorted(g["gateway"][a].values())), tuple(sorted(g["gateway"][b].values())), *local)
            for role, specimen in (("pin", pin), ("vacancy", vac), ("vacancy_pin_post", vac)):
                after, code_weights = write_and_read(specimen, posted, role, bank, a>b)
                carried = delivery(after, blank, local)
                for standard, ref in (("pin", pin), ("vacancy", vac)):
                    for assay in ("AB", "AC", "BC", "AB_then_BC"):
                        # Original starts at a completed local staging: AA/BB use the
                        # same independent tracial self standards for both interventions.
                        # On either missing negative sign the transfer is declined.
                        weights = []
                        for work in code_weights:
                            probs = [4/9, 2/9, 2/9]
                            for w, received in carried:
                                if received is None:
                                    probs.append(w/9)
                                else:
                                    probs.extend(w*receiver_rows(received, ref, assay)/9)
                            weights.extend(work*np.array(probs))
                        cases[f"{a}-{b}/{role}/{standard}/{assay}"] = contacts.outcomes(
                            common_post_rng if role == "vacancy_pin_post" else rng, SHOTS, weights)
        station_rows[labid] = {"seed": seed, "common_post_seed": seed + 100, "counts": cases}
    return {"shots": SHOTS, "source_sha256": hashlib.sha256(STOCK.read_bytes()).hexdigest(),
            "original_pair_route": source_path, "gateway_labels": {f"{a}-{b}": [g["gateway"][a][b], g["gateway"][b][a]]
            for a, b in EXITS}, "stations": station_rows}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    data = json.dumps(acquire(), indent=1) + "\n"
    path = HERE / "counts.json"
    if opt.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Fusion bank differs")


if __name__ == "__main__":
    main()
