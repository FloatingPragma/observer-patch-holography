"""Localize a hidden electric contrast with a neutral material marker."""

import argparse
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations
import json
from math import asin, pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from model.experiments.joined_seam.replay import KAPPA
from .. import read as ports

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
CAT = LAW / "particles/observer_census/free_modes/photon/readings.json"
FIELD = LAW / "openwave/row_02/field_mass"
SOURCE = HERE / "stations.json"
BINS = [0, 1, 4, 5, 8]
CHECK = sorted(set(range(12)) - set(BINS))
PAIRS = list(permutations(range(12), 2))
EXPOSURE = 7 * pi / 6


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def numbers(x):
    return [round(float(i), 14) + 0.0 for i in x]


def acquire(root):
    cat = json.loads(CAT.read_bytes())
    path = root / cat["run"]
    assert digest(path / "manifest.json") == cat["manifest_sha256"]
    header = json.loads((path / "manifest.json").read_bytes())
    assert header["release"] == cat["release"]
    assert digest(path / "face-field/manifest.json") == cat["chart_sha256"]
    trace = path / "face-field/ticks.ndjson"
    assert digest(trace) == cat["trace_sha256"]
    assert trace.read_bytes().startswith((FIELD / "ticks.ndjson").read_bytes())

    def raw(name, dtype, width):
        entry = path / "material" / name
        assert (
            entry.stat().st_size
            == header["files"][f"{cat['run']}/material/{name}"]["bytes"]
        )
        return np.memmap(entry, dtype=dtype, mode="r").reshape(-1, width)

    keys = raw("keys.u64", "<u8", 1).ravel()
    g = raw("neighbors.u32", "<u4", 3)
    rev = raw("reverse.u8", "u1", 3)
    mouth = raw("ports.u8", "u1", 3)
    records = raw("rows.u8", "u1", 48)
    out = []
    for receiver in cat["listeners"]:
        a = receiver["owners"][0]
        i = int(np.searchsorted(keys, a))
        assert keys[i] == a
        links = []
        for slot, other in enumerate(g[i]):
            back = rev[i, slot]
            rank = records[i, 8:14].view("<u2")[slot]
            assert rank and rank == records[other, 8:14].view("<u2")[back]
            assert g[other, back] == i and rev[other, back] == slot
            links.append(
                dict(peer=int(keys[other]), mouth=int(mouth[i, slot]), rank=int(rank))
            )
        out.append(dict(receiver=a, links=links))
    return dict(run=cat["run"], manifest=cat["manifest_sha256"], rows=out)


def history(chart, source, remove):
    rows = chart["chart_edges_and_initial_outward_thirds"]
    edges = [(int(a), int(b)) for a, b, _ in rows]
    x = np.array([int(y) for _, _, y in rows])
    assert (
        list(edges[source["edge"]]) == source["owners"]
        and x[source["edge"]] == source["opening"]
    )
    if remove:
        x[source["edge"]] = 0
    faces = chart["declared_faces_by_offset"]
    incidence = np.zeros((len(edges), len(faces)), dtype=np.int64)
    for i, face in enumerate(faces):
        loop = list(map(int, face))
        assert len(loop) == 6
        for a, b in zip(loop, loop[1:] + loop[:1], strict=True):
            incidence[edges.index(tuple(sorted((a, b)))), i] = 1 if a < b else -1
    assert chart["initial_face_field"] == 0 and chart["field_step"] == "1/3"
    magnetic = np.zeros(len(faces), dtype=np.int64)
    trials = [x]
    for _ in range(3):
        magnetic = 9 * magnetic - x @ incidence
        x = 9 * x + incidence @ magnetic
        trials.append(x)
    return edges, trials


def contacts(edges, row):
    # A local stock of charge +1, two more +1 and one -3 on a spare path.
    a = row["receiver"]
    paths = []
    network = nx.Graph(edges)
    for contact in row["links"]:
        b = contact["peer"]
        assert (a, b) in network.edges
        spare = network.subgraph(set(network) - {b})
        route = min(
            tuple(path)
            for path in nx.single_source_shortest_path(spare, a, cutoff=3).values()
            if len(path) == 4
        )
        paths.append(list(route))
    return paths


@cache
def setting():
    # The antipodal sum is charge preserving. The colour parallel to port
    # 1 stays fixed. The neutral weak stock gets one of four phases.
    js = ports.cell
    p, opp = js.turns()
    i, j = 1, opp[1]
    m = js.direct_sum(p[i][0] + p[j][0], -p[i][1] - p[j][1])
    assert m == js.zero_flux(m)
    col = js.matrix([[1], [js.PHI], [0], [0], [0]])
    weak = js.matrix([[0], [0], [0], [1], [0]])
    for k in range(4):
        u = js.pulse(p[i], -15 * k) * js.pulse(p[j], -15 * k)
        assert u * col == col and u * weak == weak.scalarmul(js.I**k)
    return np.array([1, 1j, -1, -1j])


def trigger(f, live=True, copy=False):
    shift = ports.ball.swap_term(1, 4, 0)
    assert (shift.left, shift.right, shift.flux) == (4, 1, -1)
    assert ports.ball.swap_term(4, 1, shift.flux).flux == 0
    beam = (np.eye(2) + 1j * ports.ball.X) / sqrt(2)
    fields = np.array([float(f), float(f) + shift.flux])
    arm = np.exp(-1j * fields**2 * int(live) / 108) * beam[:, 0]
    results = []
    for phase in setting():
        x = arm * [1, phase]
        rho = np.outer(x, x.conj())
        if copy:
            rho = np.diag(rho.diagonal())
        p = beam.conj().T @ rho @ beam
        results.append(float(p[1, 1].real))
    return np.array(results)


def material(t=EXPOSURE):
    # One transferred neutral and eleven vacancies, external links parked.
    h = np.zeros((12, 12))
    for a, b in ports.CELL_SEAMS:
        for i, j in ((a, b), (b, a)):
            term = ports.ball.swap_term(4, 0, 0)
            assert (term.left, term.right, term.flux) == (0, 4, 0)
            h[i, j] -= term.amplitude / 2
            h[i, i] += KAPPA + 0.5
    return abs(expm(-1j * t * h)) ** 2


def measure(transfer, labels, fields, **options):
    by_slot = np.stack([trigger(f, **options) for f in fields])
    # Read neutral arrivals only. The no-arrival arm remains in the denominator.
    return by_slot.T @ transfer[:, labels].T / len(labels)


def contrast(events):
    phasor = (events[2] - events[0]) + 1j * (events[1] - events[3])
    return (phasor * np.exp(1j / 108)).imag


def angular(data, weak=False):
    if weak:
        dots = np.eye(12)
        for i, j, p, *_ in data["weak_pair_zero_plus_minus_up_down"]:
            dots[i, j] = dots[j, i] = 2 * sqrt(p) - 1
    else:
        v = np.array([row["signs_per_attempt"][1] for row in data["colour"]])
        w = np.array([row["weights"][1] for row in data["colour"]])
        n = v / w[:, None]
        dots = n @ n.T
    choices = np.array([-1, -1 / sqrt(5), 1 / sqrt(5), 1])
    gram = choices[np.argmin(abs(dots[..., None] - choices), axis=2)]
    np.testing.assert_allclose(dots, gram, rtol=0, atol=1e-8)
    return gram


def forecast(gram, t=EXPOSURE):
    antipode = (gram == -1).astype(float)
    zero = np.ones((12, 12)) / 12
    slow = gram / 4
    even = (np.eye(12) + antipode) / 2 - zero
    fast = (np.eye(12) - antipode) / 2 - slow
    return (
        abs(
            zero
            + np.exp(-1j * t * (5 - sqrt(5)) / 2) * slow
            + np.exp(-3j * t) * even
            + np.exp(-1j * t * (5 + sqrt(5)) / 2) * fast
        )
        ** 2
    )


def code(transfer):
    pulses = np.array([transfer[:, a] - transfer[:, b] for a, b in PAIRS])
    selected = pulses[:, BINS]
    size = np.max(abs(selected), axis=1)
    assert min(size) > 1e-6
    return pulses, selected / size[:, None], size


def decode(samples, transfer):
    signals, shapes, scale = code(transfer)
    height = max(abs(samples))
    if height < 1e-12:
        raise ValueError("No resolved signed signal")
    residual = np.max(abs(shapes - samples / height), axis=1)
    index = int(np.argmin(residual))
    gain = height / scale[index]
    return (
        PAIRS[index],
        float(residual[index]),
        gain * signals[index],
        54 * asin(3 * gain),
    )


def record(root=None):
    stations = json.loads(SOURCE.read_bytes())
    if root:
        assert stations == acquire(root)
    cat = json.loads(CAT.read_bytes())
    parent = ports.HERE / "record.json"
    book = json.loads(parent.read_bytes())
    geometry = LAW / "openwave/row_28/light_area/ports.json"
    assert digest(geometry) == book["ports"]
    enrolled = dict(json.loads(geometry.read_bytes()))
    assert book["release"] == cat["release"]
    assert (
        book["manifests"][stations["run"]]
        == cat["manifest_sha256"]
        == stations["manifest"]
    )
    manifest = FIELD / "manifest.json"
    assert digest(manifest) == cat["chart_sha256"]
    chart = json.loads(manifest.read_bytes())
    trace = FIELD / "ticks.ndjson"
    observed = [json.loads(line) for line in trace.read_text().splitlines()]
    edges, shots = history(chart, cat["source"], False)
    _, matched = history(chart, cat["source"], True)
    transport = material()
    theory = forecast(angular(book))
    _, bank, scale = code(theory)
    sep = np.max(abs(bank[:, None, :] - bank[None, :, :]), axis=2) + 10 * np.eye(
        len(bank)
    )
    panels = {}
    for no, (row, item) in enumerate(
        zip(stations["rows"], cat["listeners"], strict=True)
    ):
        a = row["receiver"]
        links = row["links"]
        assert [link["peer"] for link in links] == [
            link[0] for link in enrolled[a] if link[2] != 3
        ]
        assert len(links) == 3
        labels = [link["mouth"] for link in links]
        step = item["first_sample"]
        assert a == item["owners"][0] and item["edge"] == edges.index(
            tuple(item["owners"])
        )
        for n in range(step + 1):
            x = int(observed[n]["outward_numerators_hex"][no], 16)
            assert (
                x
                == -int(observed[n]["peer_numerators_hex"][no], 16)
                == shots[n][item["edge"]]
            )

        def readings(panel):
            out = []
            for link in links:
                b = link["peer"]
                k = edges.index(tuple(sorted([a, b])))
                out.append(Q((1 if a < b else -1) * int(panel[step][k]), 9**step))
            return out

        assert all(
            shots[n][edges.index(tuple(sorted((a, link["peer"]))))] == 0
            for n in range(step)
            for link in links
        )
        fields = readings(shots)
        blank = readings(matched)
        events = measure(transport, labels, fields)
        baseline = measure(transport, labels, [0] * 3)
        signed = contrast(events - baseline)
        pair, residual, guess, amount = decode(signed[BINS], theory)
        assert residual < 1e-9
        np.testing.assert_allclose(signed[CHECK], guess[CHECK], rtol=0, atol=1e-13)
        assert pair == (
            labels[fields.index(max(fields))],
            labels[fields.index(min(fields))],
        )
        assert sorted(fields) == [
            -abs(Q(item["increment"])),
            0,
            abs(Q(item["increment"])),
        ]
        assert abs(amount - abs(float(Q(item["increment"])))) < 1e-12
        controls = {}
        for key, values, options in [
            ("source_off", blank, {}),
            ("phase_off", fields, dict(live=False)),
            ("path_copied", fields, dict(copy=True)),
        ]:
            controls[key] = numbers(
                contrast(
                    measure(transport, labels, values, **options)
                    - measure(transport, labels, [0] * 3, **options)
                )
            )
        panels[item["label"]] = dict(
            receiver=a,
            first=step,
            archive_first=item["increment"],
            probe_balance=contacts(edges, row),
            blank_by_phase=[numbers(v) for v in baseline],
            neutral_by_phase=[numbers(v) for v in events],
            signed=numbers(signed),
            plus_minus=list(pair),
            weak_residual=round(
                decode(signed[BINS], forecast(angular(book, weak=True)))[1], 12
            ),
            amplitude=round(float(amount), 12),
            predict_unused=numbers(guess[CHECK]),
            controls=controls,
        )
    return dict(
        release=cat["release"],
        run=cat["run"],
        manifest_sha256=cat["manifest_sha256"],
        stations_sha256=digest(SOURCE),
        catalogue_sha256=digest(CAT),
        parent_sha256=digest(parent),
        chart_sha256=digest(manifest),
        trace_prefix_sha256=digest(trace),
        trace_sha256=cat["trace_sha256"],
        source=cat["source"],
        detectors=BINS,
        unused=CHECK,
        separation=round(float(sep.min()), 12),
        smallest_peak=round(float(scale.min()), 12),
        stations=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2, allow_nan=False))
