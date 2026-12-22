"""Reproduce each historical clock and both meters, then continue the same service law."""

import argparse
from functools import lru_cache
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "spectral_duration"))
from predict import INCIDENT, SEAMS, USB, digest  # noqa: E402
from predict import hand as hand  # noqa: E402
from model.executable_model import carrier  # noqa: E402
from model.experiments.mamenas_visser_formation import deep, reference  # noqa: E402
from model.candidate_laws.mamenas_visser import candidate as mv  # noqa: E402

T = 160
BANK = 2**28
CLOCK_BANK = 2**30
FAMILIES = ((0, "deep"), (0, "haar"), (2, "deep"), (2, "haar"))
POPCOUNT = np.array([i.bit_count() for i in range(256)], np.uint8)


def json_result(name, value, write):
    value = json.loads(
        json.dumps(value, allow_nan=False),
        parse_float=lambda s: float(f"{float(s):.9g}"),
    )
    path = HERE / name
    if write:
        path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    elif json.loads(path.read_text()) != value:
        raise ValueError(f"Mismatch in {name}")
    return value


def arrays_result(path, data, write):
    if write:
        np.savez_compressed(path, **data)
        return
    with np.load(path) as old:
        assert set(data) == set(old.files)
        for k, v in data.items():
            np.testing.assert_array_equal(v, old[k], err_msg=f"{path.name}: {k}")


def input_file(name):
    path = USB / name
    manifest = json.loads((USB / "manifest.json").read_text())["files"]
    assert (
        path.stat().st_size == manifest[name]["bytes"]
        and digest(path) == manifest[name]["sha256"]
    )
    return path


@lru_cache(maxsize=None)
def rotations(p, q):
    return np.array(
        [
            [
                reference.operators(p, q, k, 8)[s][
                    3 * s : 3 * s + 3, 3 * s : 3 * s + 3
                ].real
                for s in (0, 1)
            ]
            for k in range(9)
        ]
    )


def apply_turn(psi, sector, p, q, a, b, marks):
    table = rotations(p, q)
    for ends in (a, b):
        psi[ends] = np.einsum("nij,nj->ni", table[marks, sector[ends]], psi[ends])


def one_shot(psi, sector, a, b):
    cross = sector[a] != sector[b]
    inner = np.einsum("ij,ij->i", psi[a].conj(), psi[b])
    prob = np.where(cross, 0.5, np.clip((1 - abs(inner) ** 2) / 2, 0, 0.5))
    return np.where(prob < 2e-13, 0.0, prob)


def stations(sector, edges):
    labels = sector.reshape(-1, 12)
    cells = len(labels)
    gates = [set() for _ in range(cells)]
    for left, right in edges:
        for port in (left, right):
            gates[port // 12].add(port % 12)
    isolated = np.zeros_like(labels, bool)
    local = np.full((cells, 3), -1, int)
    source = np.full(cells, -1, int)
    for c, row in enumerate(labels):
        for p in range(12):
            isolated[c, p] = all(
                row[u if v == p else v] != row[p] for u, v in INCIDENT[p]
            )
        candidates = np.flatnonzero(isolated[c])
        exclude = gates[c].copy()
        if candidates.size:
            port = source[c] = candidates[0]
            local[c, 1:] = [SEAMS.index(e) for e in INCIDENT[port][:2]]
            exclude.update([v for e in INCIDENT[port][:2] for v in e])
        for i, (p, q) in enumerate(SEAMS):
            if p not in exclude and q not in exclude and row[p] != row[q]:
                local[c, 0] = i
                break
    return source, local, isolated


def preparation(level, family):
    file = input_file(f"L{level}.{family}.native.npz")
    board = carrier.federation(level)
    with np.load(file) as z:
        archive = {k: z[k] for k in z.files}
    words = archive["words"]
    c = board.cells
    sector = ((words[:, None] >> np.arange(12)) & 1).ravel()
    psi = np.zeros((12 * c, 3), complex)
    psi[:, 0] = 1
    if family == "haar":
        amplified = archive["source_amplitudes"].reshape(-1, 2, 3)
        psi = amplified[np.arange(12 * c), sector].copy()
        psi /= np.linalg.norm(psi, axis=1)[:, None]
    reference_stock = psi.copy()
    if family == "haar":
        for p in range(0, 12, 2):
            a = 12 * np.arange(c) + p
            apply_turn(
                psi,
                sector,
                p,
                p + 1,
                a,
                a + 1,
                POPCOUNT[archive["first_matching_AB_minus_masks"][:, p // 2]],
            )
    return file, board, archive, sector, psi, reference_stock


def run(level, family, write):
    file, board, archive, sector, psi, reference_stock = preparation(level, family)
    words = archive["words"]
    c = board.cells
    seq, contacts = deep.schedule(board)
    edges = np.asarray(board.external, int)
    ea, eb = edges.T
    rng = np.random.default_rng(reference.BASE + 100 + level)
    rootseed = 202611293800 + 10 * level + (family == "haar")
    radar, wave, snapshot, clocks = [
        np.random.default_rng(s) for s in np.random.SeedSequence(rootseed).spawn(4)
    ]
    src, local, isolated = stations(sector, edges)
    size = len(edges)
    counts = np.zeros((T, c, 3), np.uint8)
    ext_marks = np.zeros((T, size), np.uint8)
    live_radar = np.zeros((T, size), np.int32)
    live_wave = live_radar.copy()
    snapshots = np.zeros((T + 1, size), np.int32)
    measured_clock = clocks.binomial(8 * CLOCK_BANK, 0.5, size=(T, c)).astype(np.int64)
    measured_clock[:, local[:, 0] < 0] = 0
    historical_clicks = []
    historical_masks = 0
    for n in range(T + 1):
        h = 1 - (1 - one_shot(psi, sector, ea, eb)) ** 8
        snapshots[n] = snapshot.binomial(BANK, h)
        if n == T:
            break
        order = seq if n % 2 == 0 else [*reversed(seq[:-1]), seq[-1]]
        raw = np.zeros(contacts, np.uint8)
        for grouping in order:
            for p, q, a, b, ids in grouping:
                prob = one_shot(psi, sector, a, b)
                signs = rng.random((len(a), 8)) < prob[:, None]
                raw[ids] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
                if ids[0] >= 30 * c:
                    h = 1 - (1 - prob) ** 8
                    live_radar[n, ids - 30 * c] = radar.binomial(BANK, h)
                    live_wave[n, ids - 30 * c] = wave.binomial(BANK, h)
                apply_turn(psi, sector, p, q, a, b, signs.sum(axis=1))
        prob = 1 - abs(np.einsum("ij,ij->i", reference_stock.conj(), psi)) ** 2
        draws = rng.random((2, c, 12)) < np.clip(prob.reshape(c, 12), 0, 1)
        meter = (draws @ (1 << np.arange(12))).astype("<u2")
        if n < 16:
            np.testing.assert_array_equal(raw, archive["AB_minus_masks"][n])
            np.testing.assert_array_equal(meter, archive["polarization_click_words"][n])
            historical_clicks.append(int(draws.sum()))
            historical_masks += raw.size
        for j in range(3):
            sel = local[:, j] >= 0
            counts[n, sel, j] = POPCOUNT[raw[local[sel, j] * c + np.flatnonzero(sel)]]
        ext_marks[n] = raw[30 * c :]
    assert np.max(abs(np.linalg.norm(psi, axis=1) - 1)) < 2e-12
    data = dict(
        edges=edges,
        words=words,
        source=src,
        source_mask=isolated,
        local_seams=local,
        posted_marks=counts,
        archival_and_continued_gateway_masks=ext_marks,
        calibrated_clock_counts=measured_clock,
        range_bank=live_radar,
        payload_bank=live_wave,
        fixed_cut_range_bank=snapshots,
    )
    target = HERE / f"L{level}-{family}.npz"
    arrays_result(target, data, write)
    eligible = local[:, 0] >= 0
    return dict(
        level=level,
        preparation=family,
        archive_file=file.name,
        sha256=digest(file),
        cells=c,
        reproduced_historical_contact_bytes=historical_masks,
        reproduced_historical_terminal_bits=16 * 2 * 12 * c,
        clicks=historical_clicks,
        total_epochs=T,
        continued_epochs=T - 16,
        isolated_ports=int(isolated.sum()),
        source_cells=int((src >= 0).sum()),
        cells_with_clock=int(eligible.sum()),
        sources_with_clock=int(((src >= 0) & eligible).sum()),
        independent_clock_per_sweep=float(
            measured_clock[:, eligible].mean() / CLOCK_BANK
        ),
        original_native_clock_per_sweep=float(counts[:16, eligible, 0].mean()),
        ongoing_native_clock_per_sweep=float(counts[:, eligible, 0].mean()),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    protocol = json.loads(input_file("protocol.json").read_text())
    assert digest(Path(mv.__file__)) == protocol["candidate_sha256"]
    out = dict(
        design_sha256=digest(HERE / "DESIGN.md"),
        law_sha256=protocol["candidate_sha256"],
        sources={
            m.__name__: digest(Path(m.__file__)) for m in (deep, reference, carrier)
        },
        range_bank=BANK,
        clock_bank=CLOCK_BANK,
        experiments=[run(level, family, write) for level, family in FAMILIES],
    )
    json_result("formation.json", out, write)
    print(
        "Verified four archived histories, sixteen complete sweeps each, and their native continuations."
    )
