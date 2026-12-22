"""Two-face circulation, ordinary retained turns and jointly read source returns."""
import argparse
import gzip
import hashlib
import json
import math
from itertools import permutations, product
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.observer_metrology.electron_spin import __main__ as charged
from model.executable_model import cell


HERE = Path(__file__).resolve().parent
HANDS = (0, 1, -1)
OMEGA = np.exp(2j * np.pi / 3)
SHOTS = 2**24
SEEDS = (750541, 750583)
LOOKS = 4096


def oriented(face):
    xyz = law.port_vectors()[0][list(face)]
    if np.dot(xyz[0], np.cross(xyz[1], xyz[2])) > 0:
        return tuple(face)
    return face[0], face[2], face[1]


def geometry():
    board = cell()
    faces = sorted(board.faces())
    source = faces[0]
    competitors = []
    for remote in faces:
        if set(source).isdisjoint(remote):
            for perm in permutations(remote):
                links = tuple((a, b) for a, b in zip(source, perm, strict=True) if b in board.neighbours[a])
                competitors.append((-len(links), remote, links))
    n, remote, links = min(competitors)
    if n != -2:
        raise ValueError("unexpected disjoint-face matching")
    return oriented(source), oriented(remote), links


def circulation_projectors():
    # The three-cycle sends the contents of 0 to 1, 1 to 2 and 2 to 0.
    cycle = np.eye(27).reshape(3, 3, 3, 27).transpose(2, 0, 1, 3).reshape(27, 27)
    return np.array([(np.eye(27) + OMEGA**(-m) * cycle + OMEGA**(-2*m) * (cycle @ cycle)) / 3
                     for m in HANDS])


def tensor(vectors):
    first = vectors[0]
    for vector in vectors[1:]:
        first = np.kron(first, vector)
    return first


def apply_turn(stock, turn, site):
    return np.moveaxis(np.tensordot(turn, stock, axes=(1, site)), 0, site)


def service(stock, a, b, turn, sign, strength):
    swapped = np.swapaxes(stock, a, b)
    same = (stock + sign * swapped) / 2
    other = (stock - sign * swapped) / 2
    out = math.sqrt((1 + strength) / 2) * same + math.sqrt((1 - strength) / 2) * other
    return apply_turn(apply_turn(out, turn, a), turn, b)


def chart(starts, wanted, source, remote, sequence, strength, projectors):
    sites = source + remote
    stocks = starts
    for edge in sequence:
        a, b = [sites.index(p) for p in edge]
        steps = [law.seam_kraus(edge, s)[0][:3, :3] for s in (0., np.sqrt(2))]
        stocks = [service(stock, a, b, turn, sign, strength) for stock in stocks
                  for sign, turn in zip((1, -1), steps, strict=True)]
    words = len(stocks) // len(starts)
    sector = np.zeros((words, 3, 3))
    repeat = np.zeros((words, 2, 3))
    for index, stock in enumerate(stocks):
        w = index % words
        frame = stock.reshape(27, 27)
        for j, remote_effect in enumerate(projectors):
            exposed = frame @ remote_effect.T
            for i, source_effect in enumerate(projectors):
                sector[w, i, j] += np.linalg.norm(source_effect @ exposed)**2 / len(starts)
            repeat[w, 0, j] += np.linalg.norm(wanted.conj() @ exposed)**2 / len(starts)
    repeat[:, 1, :] = sector.sum(axis=1) - repeat[:, 0, :]
    for table in (sector, repeat):
        if table.min() < -2e-12 or abs(table.sum() - 1) > 2e-12:
            raise ArithmeticError("failed completeness")
    return np.maximum(sector, 0), np.maximum(repeat, 0)


def readings(sector, repeat):
    # Both arrays sum over the retained cross signs before forming the conditional readings.
    sector, repeat = sector.sum(axis=0), repeat.sum(axis=0)
    n = repeat[0].sum()
    spin = np.array(HANDS)
    return {"source_current": float(spin @ sector.sum(axis=1)),
            "receiver_current": float(sector.sum(axis=0) @ spin),
            "strict_source_return": float(n),
            "receiver_current_on_return": float(repeat[0] @ spin / n) if n > 1e-10 else None}


def run():
    tag, accepted, circular, clocks = charged.source()
    host = np.real(1j * np.cross(circular, circular.conj()))
    host /= np.linalg.norm(host)
    np.testing.assert_allclose(np.vdot(host, circular), 0, atol=1e-12)
    source, remote, links = geometry()
    face_edges = list(zip(source, source[1:] + source[:1], strict=True))
    schedules = {"launch": [], "source_1": face_edges[:1], "source_3": face_edges,
                 "source_6": 2 * face_edges, "boundary_1": links[:1], "boundary_2": links,
                 "boundary_then_source": [*links, face_edges[0]],
                 "boundary_then_receiver": [*links, (remote[0], remote[1])]}
    proj = circulation_projectors()
    sites = [tensor([circular if k == j else host for k in range(3)]) for j in range(3)]
    starts = [sum(OMEGA**(-m*j) * v for j, v in enumerate(sites)) / np.sqrt(3) for m in HANDS]
    for k in range(3):
        np.testing.assert_allclose(proj[k] @ starts[k], starts[k], atol=1e-12)
    blank = tensor([host] * 3)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    raw, runs = {}, {}
    for arm, strength in (("native", 1.), ("weak", .5), ("phase_erased", 1.)):
        for schedule, edges in schedules.items():
            label = f"{arm}/{schedule}"
            panels = []
            for wanted in starts:
                material = sites if arm == "phase_erased" else [wanted]
                launch = [np.kron(v, blank).reshape((3,)*6) for v in material]
                panels.append(chart(launch, wanted, source, remote, edges, strength, proj))
            summary = [readings(*panel) for panel in panels]
            runs[label] = {"calculated": summary, "stations": []}
            words = 2**len(edges)
            tables = [np.stack(items) for items in zip(*panels, strict=True)]
            for station, rng in enumerate(rngs):
                banks = []
                for k, table in enumerate(tables):
                    weights = np.r_[1 - accepted, (accepted / 3 * table).ravel()].round(13)
                    counts = rng.multinomial(SHOTS, weights / weights.sum())
                    raw[f"{label}/{station}/{k}"] = counts.tolist()
                    banks.append(counts[1:].reshape(table.shape))
                observations = []
                for i, hand in enumerate(HANDS):
                    s, t = (bank[i] for bank in banks)
                    readings_by_hand = readings(s/s.sum(), t/t.sum())
                    counts = {"source_current": s.sum(), "receiver_current": s.sum(),
                              "strict_source_return": t.sum(), "receiver_current_on_return": t[:, 0].sum()}
                    bounds = {k: (math.sqrt(2 * math.log(2 * LOOKS / .01) / n) if n else None)
                              for k, n in counts.items()}
                    observations.append({"hand": hand, "read": readings_by_hand, "radii": bounds})
                runs[label]["stations"].append(observations)
            if arm == "native" and schedule.startswith("source_"):
                for table, _ in panels:
                    residual = np.max(np.abs(table[:, 1, :].sum(axis=1) - table[:, 2, :].sum(axis=1)))
                    if residual > 2e-12:
                        raise ArithmeticError(f"sharp parity failed the face identity on {words} recorded words")
    packed = (json.dumps(raw, sort_keys=True, separators=(",", ":")) + "\n").encode()
    def rounded(value):
        if isinstance(value, float):
            return round(value, 9)
        if isinstance(value, dict):
            return {k: rounded(v) for k, v in value.items()}
        if isinstance(value, list):
            return [rounded(v) for v in value]
        return value
    result = {"schema": "mv.ow05.face_current.v1", "seeded_draws_from_born_laws": True, "shots": SHOTS,
              "station_seeds": SEEDS, "alpha": .01, "family_bound": LOOKS, "source_tag": tag,
              "tag_acceptance": accepted, "clock_offers": clocks, "source_face": source,
              "receiver_face": remote, "schedules": schedules, "launch_and_cyclic_outcomes": HANDS,
              "raw_encoding": "key arm/schedule/station/meter. One source refusal then row-major [launch hand, sign word (+ before -), source outcome, far hand]. Meter 0 cycle, meter 1 strict launch return / miss.",
              "uncompressed_counts_sha256": hashlib.sha256(packed).hexdigest(), "runs": rounded(runs)}
    return result, packed


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result, packed = run()
    text = json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    dest, archive = HERE/"results.json", HERE/"counts.json.gz"
    if args.write:
        dest.write_text(text)
        archive.write_bytes(gzip.compress(packed, mtime=0))
    elif dest.read_text() != text or gzip.decompress(archive.read_bytes()) != packed:
        raise SystemExit("The face-current receipt or history banks differ")
    print("Reproduced both stations, three source outcomes and every recorded service/terminal outcome.")
