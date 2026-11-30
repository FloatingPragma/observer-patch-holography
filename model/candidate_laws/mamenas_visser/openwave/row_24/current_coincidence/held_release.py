"""Join the actual emitter and signed arrival on archived charged material."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology

from .coherent_arrival import PAIRS, PORTS, WORDS, flag, locate, paths, read, turn
from .formed_target import FORMATION, recovered, sphere
from .measure import HERE, N, SIGNS, actual_source, bank, law, limits, references

TOL = 3e-12
SEEDS = (241251, 241259)
STOPS = (48, 1000)
ARMS = ("retained", "route_recorded", "posted_service")
RECEIPT = HERE / "held_release.json.gz"
RUN = HERE.parents[1] / "row_11/large_slice/aws_1000_sweep_run.json"


def assert_close(a, b):
    np.testing.assert_allclose(a, b, atol=TOL, rtol=0)


def level13():
    archive = (sphere.HERE / "formation.json.gz").read_bytes()
    assert sha256(archive).hexdigest() == FORMATION
    cohort = json.loads(gzip.decompress(archive))["levels"]["13"]["cells"]
    for cell in cohort:
        if sum(sphere.clock.rest.sphere.first_word(cell)) == 1:
            port, _, stocks = recovered(cell)
            yield {"level": 13, "owner": str(cell["cell"]), "port": port}, stocks[0]


def level202(center, topology):
    """Read the published 1,000-sweep center excerpt and verify its instruments."""
    record = json.loads(center.read_bytes())
    run = json.loads(RUN.read_bytes())
    measured = run["archive"]["independent_client_verification"]
    (owner,) = record["owners"]
    assert record["run"]["records_sha256"] == run["summary"]["records_sha256"]
    assert owner["owner"] == measured["center"] and owner["sector_word"] == 1 << 10
    history = owner["history"]
    assert [row["sweep"] for row in history] == list(range(1, 1001))
    banks = np.array([row["sign_banks"] for row in history], dtype=np.uint8)
    clicks = np.array(
        [[row["click_word_A"], row["click_word_B"]] for row in history], dtype="<u2"
    )
    assert sha256(banks).hexdigest() == measured["center_bank_sha256"]
    assert sha256(clicks).hexdigest() == measured["center_click_sha256"]

    address = int(owner["owner"])
    top = Topology.load(topology)
    home = top.owners.index(address)
    gateways = []
    for slot, p in enumerate(top.ports[home]):
        other = int(top.neighbors[home, slot])
        q = int(top.ports[other, top.reverse_slots[home, slot]])
        gateways.append((int(p), (int(p), q) if home < other else (q, int(p))))
    assert gateways == [(10, (8, 10)), (3, (3, 0)), (1, (2, 1))]

    ports = np.arange(12)
    sectors = (owner["sector_word"] >> ports) & 1
    stocks = np.where(sectors[:, None], sim.Y, sim.X).astype(complex)
    draw = sim.wide_draws(202)
    for tick, word in enumerate(banks):
        order = range(30) if tick % 2 == 0 else range(29, -1, -1)
        for slot in order:
            p, q = law.LABELLING[slot]
            stocks[[p, q]] = (
                stocks[[p, q]] @ sim.rotation(p, q, int(word[slot]).bit_count()).T
            )
        for (port, pair), mask in zip(gateways, word[30:], strict=True):
            stocks[port] = sim.rotation(*pair, int(mask).bit_count()) @ stocks[port]
        probability = np.clip(1 - abs(stocks[ports, 3 * sectors]) ** 2, 0, 1)
        uniforms = draw(tick, sim.READER, 0, (address,), 24).reshape(2, 12)
        np.testing.assert_array_equal(
            (uniforms < probability) @ (1 << ports), clicks[tick]
        )
        if tick + 1 in STOPS:
            yield (
                {"level": 202, "owner": owner["owner"], "port": 10, "sweep": tick + 1},
                stocks[10].copy(),
            )


def analyzer(waves, charged, neutral):
    """The charge location and all three orbital outcomes at the final stop."""
    probabilities = np.zeros((3, 3, 3, 3))
    for ray in waves:
        for port in range(3):
            block = np.moveaxis(locate(ray, port), port, 0)
            amplitude = np.einsum(
                "ai,bj,ck,ijk->abc",
                charged.conj().T,
                neutral.conj().T,
                neutral.conj().T,
                block,
                optimize=True,
            )
            probabilities[port] += abs(amplitude) ** 2
    return probabilities


def terminal_laws(stocks, charged, neutral):
    turns = {
        (tick, sign): sum(
            law.seam_kraus(
                tuple(PORTS[p] for p in pair), 0 if sign == 1 else np.sqrt(2)
            )
        )
        for tick, pair in enumerate(PAIRS)
        for sign in SIGNS
    }
    start = np.einsum("a,b,c->abc", *stocks)
    # Sign-word, pre-final flag (or unread), final charge location, and three lines.
    out = {arm: np.zeros((8, 4, 3, 3, 3, 3)) for arm in ARMS}
    for row, word in enumerate(WORDS):
        wave = start
        posted = list(stocks)
        weight = 1.0
        for tick, (pair, sign) in enumerate(zip(PAIRS, word, strict=True)):
            matrix = turns[tick, sign]
            if tick == 2:
                for position, branch in enumerate(flag([wave])):
                    final = turn(
                        (branch + sign * branch.swapaxes(*pair)) / 2, pair, matrix
                    )
                    out["route_recorded"][row, position] = analyzer(
                        [final], charged, neutral
                    )
            wave = turn((wave + sign * wave.swapaxes(*pair)) / 2, pair, matrix)
            a, b = pair
            weight *= np.clip(
                (1 + sign * abs(np.vdot(posted[a], posted[b])) ** 2) / 2, 0, 1
            )
            posted[a], posted[b] = matrix @ posted[a], matrix @ posted[b]
        out["retained"][row, 3] = analyzer([wave], charged, neutral)
        delivered = np.einsum("a,b,c->abc", *posted)
        out["posted_service"][row, 3] = weight * analyzer([delivered], charged, neutral)
        for arm in ARMS[:2]:
            independent = list(
                paths(
                    stocks,
                    word,
                    turns,
                    "coherent" if arm == "retained" else "flag_before_final",
                )
            )
            assert_close(
                out[arm][row].sum(axis=0), analyzer(independent, charged, neutral)
            )
            assert_close(out[arm][row].sum(axis=(0, 3, 4)), read(independent, charged))
    for probabilities in out.values():
        assert_close(probabilities.sum(), 1)
    assert not out["posted_service"][:, :, 1:].any()
    return out


def source_laws():
    (neutral, _), (charged, _) = references()[0]
    sources = {}
    for arm, tag in (("emitted", 2), ("host", 1)):
        _, _, actual, source = actual_source(arm)
        incident = neutral[:, tag]
        assert_close(actual, np.outer(incident, incident.conj()))
        admission = source[:, 1, tag] * (1 if arm == "emitted" else 0.5)
        assert_close(admission.sum(), 0.5)
        sources[arm] = (tag, incident, source, admission)
    return neutral, charged, sources


def event_counts(counts):
    arrival = counts[:, :, 2]
    plus = arrival[0]
    signed = arrival[WORDS.index((1, -1, -1))]
    return {
        "charge_arrival_all_words": arrival.sum(),
        "charge_arrival_plus_word": plus.sum(),
        "plus_arrival_with_upper_clear_line": plus[..., 2, :].sum()
        + plus[..., :, 2].sum()
        - plus[..., 2, 2].sum(),
        "axial_arrival_on_plus_minus_minus": signed[:, 1].sum(),
        "arrival_on_plus_minus_minus": signed.sum(),
    }


def acquire(rng, tag, source, emitted, terminal):
    source_counts = bank(rng, source, N)
    admissions = source_counts[:, 1, tag].copy()
    if not emitted:
        admissions = rng.binomial(admissions, 0.5)
    counts = np.array([bank(rng, terminal, int(n)) for n in admissions])
    np.testing.assert_array_equal(counts.reshape(2, -1).sum(axis=1), admissions)
    # Sparse rows retain every observed source-sign and terminal category.
    records = [
        [*map(int, idx), int(counts[idx])]
        for idx in zip(*counts.nonzero(), strict=True)
    ]
    return {
        "source_sign_parent_and_collector_line_counts": source_counts.tolist(),
        "admitted_by_source_sign": admissions.tolist(),
        "joint_counts": records,
        "events": {
            key: int(value) for key, value in event_counts(counts.sum(axis=0)).items()
        },
    }


def measure(origin, mark, neutral, charged, sources):
    assert_close(np.linalg.norm(mark), 1)
    assert_close(mark[:3], 0)
    basis = neutral[:3], charged[3:]
    matched_line = abs(charged.conj().T @ mark) ** 2
    overlap = [
        np.trace(np.outer(mark, mark.conj()) @ sector).real / 3
        for sector in law.SECTORS
    ]
    minus = np.array([(1 - f) / 2 for f in overlap])
    assert_close(minus, [1 / 2, 1 / 3])
    tables, forecasts = {}, {}
    for source, (tag, incident, _, admission) in sources.items():
        tables[source] = terminal_laws(
            (mark, incident, neutral[:, 1]), basis[1], basis[0]
        )
        forecasts[source] = {}
        for arm, table in tables[source].items():
            events = event_counts(table)
            expected = {
                "retained": (5 if tag == 2 else 9) / 64,
                "route_recorded": (3 if tag == 2 else 5) / 64,
                "posted_service": 0,
            }[arm]
            assert_close(events["charge_arrival_plus_word"], expected)
            assert_close(
                events["charge_arrival_all_words"],
                0 if arm == "posted_service" else 3 / 8,
            )
            assert_close(
                events["plus_arrival_with_upper_clear_line"],
                expected if tag == 2 else 0,
            )
            forecasts[source][arm] = {
                key: round(float(value * admission.sum()), 12)
                for key, value in events.items()
            }

    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(
            [
                seed,
                origin["level"],
                origin["sweep"] if "sweep" in origin else int(origin["owner"]),
            ]
        )
        parent = bank(rng, matched_line, N)
        tags = rng.binomial(N, minus)
        assert all(
            limits(k, N)[0] <= p <= limits(k, N)[1]
            for k, p in zip((*parent, *tags), (*matched_line, *minus), strict=True)
        )
        controls = {}
        for source, (tag, _, law_source, _) in sources.items():
            controls[source] = {}
            for arm, terminal in tables[source].items():
                sample = acquire(rng, tag, law_source, source == "emitted", terminal)
                for key, value in sample["events"].items():
                    interval = limits(value, N)
                    assert interval[0] <= forecasts[source][arm][key] <= interval[1]
                controls[source][arm] = sample
        stations.append(
            {
                "seed": seed,
                "parent_charged_line_counts": parent.tolist(),
                "parent_negative_counts_clear_then_marked": tags.tolist(),
                "controls": controls,
            }
        )
    return {
        "origin": origin,
        "per_original_start_forecasts": forecasts,
        "stations": stations,
    }


def run(center, topology):
    neutral, charged, sources = source_laws()
    donors13, donors202 = list(level13()), list(level202(center, topology))
    assert len(donors13) == 9 and len(donors202) == len(STOPS)
    return {
        "level13_formation_sha256": FORMATION,
        "pilot_topology_sha256": Topology.load(topology).digest(),
        "level202_run_receipt_sha256": sha256(RUN.read_bytes()).hexdigest(),
        "level202_center_excerpt_sha256": sha256(center.read_bytes()).hexdigest(),
        "starts_per_station_arm_donor": N,
        "clock": "one tick per completed face contact",
        "port_order": PORTS,
        "sign_words": WORDS,
        "line_order": ("lower", "axial", "upper"),
        "joint_count_axes": (
            "source_sign",
            "sign_word",
            "pre_final_flag_or_unread_3",
            "charge_location",
            "charged_line",
            "clear_line_at_first_unmarked_port",
            "clear_line_at_second_unmarked_port",
            "count",
        ),
        "donors": [
            measure(origin, mark, neutral, charged, sources)
            for origin, mark in donors13 + donors202
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = (
        json.dumps(
            run(args.center, args.topology), separators=(",", ":"), allow_nan=False
        )
        + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(result, mtime=0))
    elif result != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Held original-start arrival records differ")
    print(
        "Verified the archived formation, actual-source controls and terminal joint counts."
    )
