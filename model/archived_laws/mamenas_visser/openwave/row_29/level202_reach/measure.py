"""Certify the material-reach boundary and read an emitted notice at level 202."""

import argparse
from collections import deque
from functools import cache
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate
from model.experiments.mamenas_visser_formation.dynamic_slice import read_protocol
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways
from ...gravity_geometry.row28_level.level202_gateway import check
from ...row_30.polarized_front import front

HERE = Path(__file__).resolve().parent
LEVEL = 202
OWNER_LIMIT = 4096
SEEDS = (2026125401, 2026125417)
SHOTS = 2**29


def audit_turns():
    real, other = candidate.port_vectors()
    anti = tuple(
        next(q for q in range(12) if np.array_equal(real[p], -real[q]))
        for p in range(12)
    )
    assert all(np.array_equal(other[p], -other[q]) for p, q in enumerate(anti))
    measured = []
    for p in range(12):
        for q in range(p, 12):
            a, b = front.active(p, q), front.active(q, p)
            if q == anti[p]:
                np.testing.assert_allclose(a, np.eye(6), atol=2e-14, rtol=0)
                np.testing.assert_allclose(b, np.eye(6), atol=2e-14, rtol=0)
            else:
                measured.append(
                    front.loss(a @ front.BLANK) + front.loss(b @ front.BLANK)
                )
    assert min(measured) > 0
    return anti, min(measured)


def network(cfg, gates, anti):
    @cache
    def links(owner):
        result = []
        for slot, p in enumerate(gates(owner)):
            other, back = peer(cfg, LEVEL, owner, slot)
            assert peer(cfg, LEVEL, other, back) == (owner, slot)
            q = gates(other)[back]
            result.append((p, other, q, q != anti[p]))
        assert len({p for p, _, _, _ in result}) == 3
        return tuple(result)

    return links


def component(start, links):
    pending = deque([start])
    reached = {start}
    while pending:
        owner = pending.popleft()
        for _, other, _, active in links(owner):
            if active and other not in reached:
                reached.add(other)
                pending.append(other)
        if len(reached) > OWNER_LIMIT:
            return {
                "complete": False,
                "owners_reached": len(reached),
                "reason": "owner limit",
            }

    padding = set()
    contact_rows = []
    cut = []
    active_count = 0
    for owner in sorted(reached):
        edges = links(owner)
        contact_rows.append(
            {
                "owner": str(owner),
                "gateways": [[p, str(remote), q, live] for p, remote, q, live in edges],
            }
        )
        for p, remote, q, live in edges:
            if remote not in reached:
                assert not live
                padding.add(remote)
                cut.append((12 * owner + p, 12 * remote + q))
            elif remote > owner:
                assert (q, owner, p, live) in links(remote)
                active_count += int(live)
    return {
        "complete": True,
        "owners_reached": len(reached),
        "ports_reached": 12 * len(reached),
        "boundary_ports": len(cut),
        "boundary_owners": len(padding),
        "active_gateways": active_count,
        "contacts": contact_rows,
    }


def paths(owner, links):
    internal = candidate.LABELLING
    start = 12 * owner + front.START
    exploration = deque([start])
    track = {start: (start,)}
    crossed = None
    sealed = None
    while exploration and (crossed is None or sealed is None):
        here = exploration.popleft()
        current, port = divmod(here, 12)
        if crossed is None and current != owner:
            crossed = track[here]
        for p, remote, q, live in links(current):
            if p == port and not live and sealed is None:
                # Used probes have a boundary directly on the source owner.
                if current == owner:
                    sealed = (*track[here], 12 * remote + q)
        neighbors = [
            12 * current + (b if port == a else a)
            for a, b in internal
            if port in (a, b)
        ]
        neighbors += [
            12 * remote + q
            for p, remote, q, live in links(current)
            if p == port and live
        ]
        for there in sorted(neighbors):
            if there not in track:
                track[there] = (*track[here], there)
                exploration.append(there)
    if crossed is None or sealed is None:
        raise ValueError("A nominated probe needs both an open and sealed gateway")
    return crossed, sealed


def acquisition(path, ray, emission, exchange=False):
    """Enumerate all booking words and both records for each original start."""
    readings = np.zeros((3, 2 ** (len(path) - 1), 2))
    for event, weight in enumerate((*emission, 1 - sum(emission))):
        branches = [(0, weight, front.BLANK if event == 2 else ray)]
        for hop, (a, b) in enumerate(zip(path[:-1], path[1:], strict=True), 1):
            final = hop == len(path) - 1
            turn = front.active(a % 12, b % 12)
            following = []
            for word, chance, stock in branches:
                minus = front.negative(stock, front.BLANK)
                for bit, probability in enumerate((1 - minus, minus)):
                    incoming = stock if exchange and final else front.BLANK
                    output = turn @ incoming if bit else incoming
                    w, p = 2 * word + bit, chance * probability
                    if final:
                        click = front.loss(output)
                        readings[event, w] = p * np.array([1 - click, click])
                    elif p:
                        following.append((w, p, output))
            branches = following
    np.testing.assert_allclose(readings.sum(), 1, atol=2e-14, rtol=0)
    return readings


def address(site):
    owner, port = divmod(site, 12)
    return [str(owner), port]


def probe(start, links):
    route, cut = paths(start, links)
    ray, emission, gap = front.launch()
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    cases = {}
    for name, path, swap in (
        ("native_live", route, False),
        ("native_inert", cut, False),
        ("supplied_exchange_inert", cut, True),
    ):
        law = acquisition(path, ray, emission, swap)
        tables = [
            lab.multinomial(SHOTS, law.ravel() / law.sum()).reshape(law.shape)
            for lab in labs
        ]
        cases[name] = {
            "path": list(map(address, path)),
            "raw_counts": [t.tolist() for t in tables],
            "receiver_click_probability": float(law[..., 1].sum()),
            "last_booking_negative_probability": float(law[:, 1::2].sum()),
            "receiver_clicks": [int(t[..., 1].sum()) for t in tables],
            "last_booking_negative_counts": [int(t[:, 1::2].sum()) for t in tables],
        }
        # Independently predict the shortest-word receiver and last-sign
        # probabilities from the product of the registered single-port losses.
        weights = [
            front.loss(front.active(a % 12, b % 12) @ front.BLANK) / 2
            for a, b in zip(path[:-1], path[1:], strict=True)
        ]
        launch = sum(emission) * front.loss(ray)
        last_minus = launch * float(np.prod(weights[:-1])) / 2
        if swap:
            receiver_click = 2 * last_minus
        else:
            receiver_click = launch * float(np.prod(weights))
        np.testing.assert_allclose(
            [
                cases[name]["last_booking_negative_probability"],
                cases[name]["receiver_click_probability"],
            ],
            [last_minus, receiver_click],
            atol=2e-14,
            rtol=0,
        )
    assert all(k > 0 for k in cases["native_live"]["receiver_clicks"])
    assert cases["native_inert"]["receiver_click_probability"] < 2e-14
    assert cases["native_inert"]["receiver_clicks"] == [0, 0]
    assert all(k > 0 for k in cases["native_inert"]["last_booking_negative_counts"])
    assert all(k > 0 for k in cases["supplied_exchange_inert"]["receiver_clicks"])
    return {
        "emitter_gap_native_radians_per_tick": gap,
        "emitter_sign_probabilities": emission,
        "shots_per_bank": SHOTS,
        "seeds": SEEDS,
        "receipts": cases,
    }


def run(protocol):
    cfg = read_protocol(protocol)
    gateways = certified_gateways(cfg, LEVEL)
    anti, min_live = audit_turns()
    geometry = json.loads((check.HERE / "inputs.json").read_bytes())
    assert list(anti) == geometry["native_generator_antipodes"]
    links = network(cfg, gateways, anti)
    first = [t for t in check.selected() if t[0].startswith("held-")]
    rows = []
    chosen = None
    for name, owner, slot in first:
        try:
            result = component(owner, links)
        except ArithmeticError as exc:
            result = {"complete": False, "reason": str(exc)}
        if result["complete"] and chosen is None:
            local = [live for _, _, _, live in links(owner)]
            if any(local) and not all(local):
                # Confirm the remote endpoint of the first local inert gateway
                # lies outside the completed component.
                reached = {int(row["owner"]) for row in result["contacts"]}
                if all(
                    remote not in reached
                    for _, remote, _, live in links(owner)
                    if not live
                ):
                    chosen = owner
        rows.append(
            {"sample": name, "owner": str(owner), "enrolled_slot": slot, **result}
        )
    assert chosen is not None
    closed = [row for row in rows if row["complete"]]
    totals = {
        "enrolled": len(rows),
        "closed_components_observed": len(closed),
        "largest_closed_owners": max(row["owners_reached"] for row in closed),
        "single_owner_components": sum(r["owners_reached"] == 1 for r in closed),
    }
    return {
        "level": LEVEL,
        "owner_limit": OWNER_LIMIT,
        "registry_sha256": sha256(
            (check.HERE / "addresses.json").read_bytes()
        ).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
        "nonantipodal_minimum_sum_click_probability": min_live,
        "components": rows,
        "summary": totals,
        "probe_owner": str(chosen),
        "probe": probe(chosen, links),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    out = HERE / "records.json.gz"
    payload = (
        json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        with out.open("xb") as stream:
            stream.write(gzip.compress(payload, mtime=0))
    elif gzip.decompress(out.read_bytes()) != payload:
        raise ValueError("Level-202 reach receipt differs")
    print(json.dumps(result["summary"], indent=2))
    print(
        {
            arm: info["receiver_clicks"]
            for arm, info in result["probe"]["receipts"].items()
        }
    )


if __name__ == "__main__":
    main()
