"""Transfer a neutral load through the individual physical mouths of the Level 202 chart."""

import argparse
from dataclasses import dataclass
from fractions import Fraction
from hashlib import sha256
import json
from math import ceil, log, sqrt
from pathlib import Path
from struct import unpack_from
from urllib.request import Request, urlopen

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from model.experiments.joined_seam.replay import KAPPA, LOADS, VACANT, WEAK_UP
from ...electric import CHARGE_THIRDS, swap_term
from ..receipts import matches
from ..row_12.submission_preparation import headline


OUT = Path(__file__).with_name("port-transfer.json")
RUN = "level202-r7904"
RELEASE = "20261203-electric-seams-v1"
MANIFEST_SHA = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
ROOT = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/{RUN}/"
FIRST_ROW, LAST_ROW = 6176699, 6176723
# Upper-triangular owner offsets, both physical ports and the reciprocal service rank.
CAMERA = (
    (1431127781, 2, 1431127789, 1, 13), (1431127784, 8, 1431127787, 10, 33),
    (1431127785, 0, 1431127787, 3, 18), (1431127786, 2, 1431127787, 1, 3),
    (1431127786, 8, 1431127789, 10, 2), (1431127786, 0, 1431127797, 3, 1),
    (1431127789, 3, 1431127791, 0, 30), (1431127797, 10, 1431127799, 8, None),
    (1431127797, 1, 1431127805, 2, 4),
)
WAITS = (0, 0.25, 1, 4)
SHOTS = 1 << 17


@dataclass(frozen=True)
class PortBoard:
    offsets: tuple
    internal_edges: tuple
    gateways: tuple
    physical_gateways: tuple


def port_board():
    data = headline.HERE / "data"
    setup = headline.read_receipt(data, "calibration-and-chart.json")
    receipt = headline.read_receipt(data, "electric-endpoint.json")
    headline.chart(receipt, setup)
    geometry = setup["chart"]
    offsets = tuple(c["offset"] for c in geometry["cells"])
    physical = tuple(map(tuple, geometry["gateways"]))
    camera = {((a, p), (b, q)): rank for a, p, b, q, rank in CAMERA}
    admitted = []
    for i, p, j, q in physical:
        key = tuple(sorted(((offsets[i], p), (offsets[j], q))))
        if camera.pop(key) is not None:
            admitted.append((i, p, j, q))
    if camera or offsets[0] != 1431127786 or len(admitted) != 8:
        raise ValueError("The radius-two chart disagrees with the electric release")
    return PortBoard(offsets, tuple(map(tuple, geometry["internal_edges"])), tuple(admitted), physical)


def verify_archive(board):
    """Reacquire the stored-row window, verify the reciprocal fields and decode the enrolled mouths."""
    with urlopen(ROOT + "manifest.json", timeout=45) as src:
        manifest_bytes = src.read()
    if sha256(manifest_bytes).hexdigest() != MANIFEST_SHA:
        raise ValueError("Different public electric manifest")
    manifest = json.loads(manifest_bytes)
    widths = {"keys.u64": 8, "core-mask.u8": 1, "ports.u8": 3, "neighbors.u32": 12,
              "reverse.u8": 3, "rows.u8": 48}
    parts = {}
    for name, width in widths.items():
        start, stop = FIRST_ROW * width, (LAST_ROW + 1) * width - 1
        path = "material/" + name
        total = manifest["files"][RUN + "/" + path]["bytes"]
        request = Request(ROOT + path, headers={"Range": f"bytes={start}-{stop}"})
        with urlopen(request, timeout=45) as src:
            data = src.read(stop - start + 2)
            if (src.status != 206 or src.headers["Content-Range"] != f"bytes {start}-{stop}/{total}"
                    or len(data) != stop - start + 1):
                raise ValueError("Wrong material byte range for " + name)
        parts[name] = data
    owners = {i: unpack_from("<Q", parts["keys.u64"], i * 8)[0] for i in range(LAST_ROW - FIRST_ROW + 1)}
    owners = {i: offset for i, offset in owners.items() if offset in board.offsets}
    if set(owners.values()) != set(board.offsets) or not all(parts["core-mask.u8"][i] == 1 for i in owners):
        raise ValueError("A reporting owner is missing from the electric run")
    observed = []
    for i, a in owners.items():
        for s in range(3):
            slot = 3 * i + s
            j = unpack_from("<I", parts["neighbors.u32"], 4 * slot)[0] - FIRST_ROW
            if j not in owners or a >= owners[j]:
                continue
            t = parts["reverse.u8"][slot]
            back = 3 * j + t
            if (t >= 3 or parts["reverse.u8"][back] != s
                    or unpack_from("<I", parts["neighbors.u32"], 4 * back)[0] != i + FIRST_ROW):
                raise ValueError("The remote mouth does not return the observer's address")
            ends = ((i, s), (j, t))
            ranks = [unpack_from("<H", parts["rows.u8"], 48 * k + 8 + 2 * port)[0] for k, port in ends]
            words = [parts["rows.u8"][48 * k + 4 + port] >> 4 for k, port in ends]
            if ranks[0] != ranks[1] or words[0] != words[1] or (ranks[0] == 0) != (words[0] == 3):
                raise ValueError("The two service records disagree")
            observed.append((a, parts["ports.u8"][slot], owners[j], parts["ports.u8"][back], ranks[0] or None))
    if set(observed) != set(CAMERA):
        raise ValueError("The reacquired physical gateway or its primary enrollment changed")


def active_edges(board):
    internal = [(12*i + p, 12*i + q) for i in range(len(board.offsets)) for p, q in board.internal_edges]
    return internal + [(12*i + p, 12*j + q) for i, p, j, q in board.gateways]


def generator(sites, edges):
    """One neutral stock and vacancies with all the listed bond exposures open."""
    term = swap_term(WEAK_UP, VACANT)
    if (term.left, term.right, term.flux, term.amplitude, CHARGE_THIRDS[term.right]) != (VACANT, WEAK_UP, 0, 1, 0):
        raise ValueError("The physical swap writes an extra record")
    left, right = np.asarray(edges).T
    deg = np.bincount(np.concatenate((left, right)), minlength=sites)
    diagonal = np.arange(sites)
    cost = KAPPA * (LOADS[WEAK_UP] - LOADS[VACANT])**2 + 0.5
    return coo_matrix((np.r_[cost * deg, np.full(2 * len(edges), -0.5)],
                       (np.r_[diagonal, left, right], np.r_[diagonal, right, left])),
                      shape=(sites, sites)).tocsr()


def report():
    board = port_board()
    count = len(board.offsets)
    h = generator(12 * count, active_edges(board))
    gateways = [(i, j) for i, _, j, _ in board.gateways]
    contracted = generator(count, gateways)
    # The uniform isolated-cell ground orbital has the same load on each port.
    # Columns are unnormalised integer indicators, for an exact rational projection.
    cells = np.repeat(np.eye(count, dtype=np.int64), 12, axis=0)
    twice_h = (2 * h).astype(np.int64)
    block_sums = cells.T @ (twice_h @ cells)
    residual = 12 * (twice_h @ cells[:, 0]) - cells @ block_sums[:, 0]
    leakage = Fraction(int(residual @ residual), 4 * 12**3)
    expected_sums = 24 * 5 * KAPPA * np.eye(count) + 2 * contracted.toarray()
    if leakage != Fraction(653, 48) or not np.array_equal(block_sums, expected_sums):
        raise ValueError("The equal-port orbital no longer has the measured leakage and contact strength")
    ports = sorted(p for i, p, _, _ in board.gateways if i == 0)
    if ports != [0, 2, 8]:
        raise ValueError("Distinct enrolled source mouths are required")
    preparations = [*ports, next(p for p in range(12) if p not in ports)]
    initial = np.zeros((12 * count, len(preparations) + 1))
    initial[preparations, np.arange(len(preparations))] = 1
    initial[:12, -1] = 1 / sqrt(12)
    rng = np.random.default_rng(301201)
    # Each categorical probability differs from its rounded-CDF version by at most 2^-32.
    banks = len(WAITS) * initial.shape[1] * count
    radius = sqrt(log(2 * banks / 0.01) / (2 * SHOTS)) + 2**-32
    records = []
    for t in WAITS:
        states = expm_multiply(-1j * t * h, initial)
        ideal = abs(expm_multiply(-1j * t * contracted, np.eye(count)[:, 0]))**2
        owners = (abs(states.reshape(count, 12, -1))**2).sum(axis=1)
        if not np.allclose(owners.sum(axis=0), 1, rtol=0, atol=1e-12):
            raise ValueError("A receiver lost part of the one-stock preparation")
        for i, probabilities in enumerate(owners.T):
            boundaries = np.rint(probabilities.cumsum() * 2**32).astype(np.int64)
            draws = rng.integers(2**32, size=SHOTS, dtype=np.int64)
            clicks = np.bincount(np.searchsorted(boundaries[:-1], draws, side="right"), minlength=count)
            if max(abs(clicks / SHOTS - probabilities)) > radius:
                raise ValueError("Held whole-cell counts miss the physical port calculation")
            records.append({"exposure": t, "source_port": preparations[i] if i < len(preparations) else "uniform",
                            "owner_counts": clicks.tolist(), "owner_probabilities": probabilities.round(9).tolist(),
                            "contracted_owner_probabilities": ideal.round(9).tolist()})
    return {"release": RELEASE, "run": RUN, "manifest_sha256": MANIFEST_SHA,
            "compact_chart_input_sha256": headline.DIGESTS["calibration-and-chart.json"],
            "native_archive_row_window": [FIRST_ROW, LAST_ROW], "owner_offsets": list(board.offsets),
            "physical_gateways_and_primary_ranks": [list(row) for row in CAMERA],
            "physical_port_count": 12 * count, "active_internal_bonds": 30 * count,
            "active_gateway_bonds": len(gateways), "uniform_source_squared_leakage_coefficient": str(leakage),
            "shots_per_bank": SHOTS, "simultaneous_99_probability_radius": ceil(radius * 1e9) / 1e9,
            "terminal_banks": records}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--verify-archive", action="store_true")
    args = cli.parse_args()
    if args.verify_archive:
        verify_archive(port_board())
        print("Verified the ten reporting owners and nine reciprocal gateways against the public electric run.")
    elif args.verify:
        if not matches(OUT, report()):
            raise SystemExit("Different port transfer readings")
        print("Verified free load transfer at the three distinct mouths and the orbital leakage.")
    else:
        print(json.dumps(report(), indent=2))
