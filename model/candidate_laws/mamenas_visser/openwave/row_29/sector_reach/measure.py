"""Check which level-202 bookings can carry a change of local polarization."""

import argparse
from collections import Counter, deque
from functools import cache
from hashlib import sha256
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.reader import peer
from model.experiments.mamenas_visser_formation.reference import X, Y

HERE = Path(__file__).resolve().parent
TAPE = HERE.parents[1] / "row_11" / "long_slice" / "wide_trajectory.npz"
LEVEL = 202
SHOTS = 2**22
SEEDS = (2026131797, 2026131837)
FAMILY = 1024
EPS = sqrt(log(2 * FAMILY / 0.01) / (2 * SHOTS))
TOL = 2e-12


def address(port):
    owner, slot = port
    return [str(owner), slot]


def run(protocol):
    cfg = sim.read_protocol(protocol)
    with np.load(TAPE, allow_pickle=False) as tape:
        meta = json.loads(str(tape["metadata"]))
        owners = tuple(map(int, tape["owners"]))
        words = tuple(map(int, tape["words"]))
        banks = tape["sign_banks"]
        clicks = tape["click_words"]
    assert (meta["level"], meta["radius"], meta["sweeps"], meta["arm"]) == (
        LEVEL,
        16,
        48,
        "native",
    )
    assert len(owners) == len(set(owners)) == 409
    center = int(meta["center"])
    assert set(owners) == set(sim.neighborhood(cfg, LEVEL, center, 16))
    index = {owner: i for i, owner in enumerate(owners)}
    geometry = sim.certified_gateways(cfg, LEVEL)
    local = [[] for _ in range(12)]
    for a, b in law.LABELLING:
        local[a].append(b)
        local[b].append(a)

    @cache
    def word(owner):
        out = int(sim.source_words(LEVEL, (owner,), "native")[0])
        if owner in index:
            assert out == words[index[owner]]
        return out

    def sector(port):
        a, p = port
        return (word(a) >> p) & 1

    @cache
    def gateway(a, slot):
        b, back = peer(cfg, LEVEL, a, slot)
        assert peer(cfg, LEVEL, b, back) == (a, slot)
        assert b != a
        return (a, geometry(a)[slot]), (b, geometry(b)[back]), back

    vectors, _ = law.port_vectors()
    opposite = {
        p: next(q for q, w in enumerate(vectors) if np.array_equal(v, -w))
        for p, v in enumerate(vectors)
    }
    gens = law.generators(*law.port_vectors())
    for p, q in opposite.items():
        assert all(np.count_nonzero(g) == 0 for g in law.seam_terms(gens[p], gens[q]))

    def kind(left, right):
        if opposite[left[1]] == right[1]:
            return "antipodal"
        if sector(left) != sector(right):
            return "opposite_sector"
        return "same_sector_active_geometry"

    def adjacent(port):
        owner, p = port
        neighbors = [(owner, q) for q in local[p]]
        ports = geometry(owner)
        if p in ports:
            _, remote, _ = gateway(owner, ports.index(p))
            neighbors.append(remote)
        return neighbors

    def component(seed, geometry_only):
        sites = {seed}
        queue = deque([seed])
        barriers = set()
        while queue:
            a = queue.popleft()
            for b in adjacent(a):
                cls = kind(a, b)
                if cls == "antipodal" or (
                    cls == "opposite_sector" and not geometry_only
                ):
                    barriers.add((a, b, cls))
                elif b not in sites:
                    sites.add(b)
                    queue.append(b)
            if len(sites) > 18_000:
                raise ValueError("Source component exceeds the designated audit limit")
        closed = sorted((a, b, typ) for a, b, typ in barriers if b not in sites)
        assert all(a in adjacent(b) for a, b, _ in closed)
        return sites, {
            "ports": [address(p) for p in sorted(sites)],
            "owner_count": len({a for a, _ in sites}),
            "boundary": [[address(a), address(b), typ] for a, b, typ in closed],
        }

    counts = Counter()
    exemplars = {}
    for a in owners:
        for slot in range(3):
            left, right, back = gateway(a, slot)
            assert left[0] == a
            b = right[0]
            if a >= b or b not in index:
                continue
            np.testing.assert_array_equal(
                banks[:, index[a], 30 + slot], banks[:, index[b], 30 + back]
            )
            counts[kind(left, right)] += 1
            # Prefer the held source owner's cut, then fixed native address order.
            if opposite[left[1]] == right[1] and sector(left) == sector(right):
                name = "antipodal"
            elif kind(left, right) != "antipodal":
                name = kind(left, right)
            else:
                continue
            if name not in exemplars or (
                center in (a, b) and all(center != end[0] for end in exemplars[name])
            ):
                exemplars[name] = (right, left) if b == center else (left, right)

    components = []
    seen = set()
    for i in range(12):
        if (center, i) in seen:
            continue
        sites, receipt = component((center, i), False)
        seen.update(sites)
        components.append({"launch": address((center, i)), **receipt})
    _, geometry_component = component((center, 0), True)

    @cache
    def replayed_stock(port):
        owner, p = port
        i = index[owner]
        ray = (Y if sector(port) else X).astype(complex)
        ports = geometry(owner)
        for t, row in enumerate(banks[:, i]):
            order = range(30) if t % 2 == 0 else reversed(range(30))
            for n in order:
                a, b = law.LABELLING[n]
                if p in (a, b):
                    ray = sim.rotation(a, b, int(row[n]).bit_count()) @ ray
            if p in ports:
                slot = ports.index(p)
                pair = sorted(gateway(owner, slot)[:2])
                ray = (
                    sim.rotation(
                        pair[0][1], pair[1][1], int(row[30 + slot]).bit_count()
                    )
                    @ ray
                )
        np.testing.assert_allclose(np.vdot(ray, ray), 1, atol=TOL, rtol=0)
        prob = np.clip(1 - abs(ray[0]) ** 2 - abs(ray[3]) ** 2, 0, 1)
        u = sim.wide_draws(LEVEL)(47, sim.READER, 0, (owner,), 24).reshape(2, 12)[:, p]
        np.testing.assert_array_equal(u < prob, (clicks[-1, i] >> p) & 1)
        return ray / np.linalg.norm(ray)

    labs = [np.random.default_rng(seed) for seed in SEEDS]
    controls = {}
    for name, (source, receiver) in sorted(exemplars.items()):
        same = sector(source) == sector(receiver)
        host = replayed_stock(receiver)
        ref = host if same else replayed_stock(source)
        offset = 3 * sector(source)
        basis = np.eye(6)[offset + int(np.argmin(abs(ref[offset : offset + 3])))]
        orthogonal = basis - np.vdot(ref, basis) * ref
        orthogonal /= np.linalg.norm(orthogonal)
        pair = sorted((source, receiver))
        ability = []
        for n in range(9):
            turned = sim.rotation(pair[0][1], pair[1][1], n) @ host
            p = 1 - abs(np.vdot(host, turned)) ** 2
            ability.append(float(np.clip(p, 0, 1)))
        if name == "antipodal":
            np.testing.assert_allclose(ability, 0, atol=TOL, rtol=0)
            ability = [0.0] * 9
        else:
            assert ability[0] < TOL
            ability[0] = 0.0
        laws = []
        for launch, x in enumerate((ref, orthogonal)):
            negative = (1 - abs(np.vdot(x, host)) ** 2) / 2
            expected = (launch if same else 1) / 2
            np.testing.assert_allclose(negative, expected, atol=TOL, rtol=0)
            law_ = np.array(
                [
                    [
                        comb(8, n) * expected**n * (1 - expected) ** (8 - n) * p
                        for p in (1 - probability, probability)
                    ]
                    for n, probability in enumerate(ability)
                ]
            )
            np.testing.assert_allclose(law_.sum(), 1, atol=TOL, rtol=0)
            laws.append(law_)
        observed = [
            [rng.multinomial(SHOTS, x.ravel()).reshape(9, 2) for x in laws]
            for rng in labs
        ]
        residual = [
            float(x[1].sum(axis=0)[1] - x[0].sum(axis=0)[1]) / SHOTS for x in observed
        ]
        exact = float(laws[1][:, 1].sum() - laws[0][:, 1].sum())
        np.testing.assert_allclose(residual, exact, atol=2 * EPS, rtol=0)
        if name == "same_sector_active_geometry":
            assert min(residual) > 2 * EPS
        else:
            assert abs(exact) < TOL
        controls[name] = {
            "source": address(source),
            "receiver": address(receiver),
            "source_sector": sector(source),
            "receiver_sector": sector(receiver),
            "probability_booking_count_by_terminal_click": [x.tolist() for x in laws],
            "station_counts": [[x.tolist() for x in station] for station in observed],
            "observer_click_difference": residual,
            "exact_click_difference": exact,
        }

    assert len(controls) * len(SEEDS) * 2 * 18 <= FAMILY
    return {
        "level": LEVEL,
        "held_center": str(center),
        "owner_count": len(owners),
        "geometry_and_booking_census": dict(sorted(counts.items())),
        "held_source_components": components,
        "geometry_only_source_component": geometry_component,
        "two_observer_blind_polarimeter_controls": controls,
        "starts_per_bank": SHOTS,
        "seeds": SEEDS,
        "single_rate_radius_99": EPS,
        "tape_sha256": sha256(TAPE.read_bytes()).hexdigest(),
        "protocol_sha256": sha256(protocol.read_bytes()).hexdigest(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("protocol", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.protocol)
    data = (json.dumps(result, indent=2, allow_nan=False) + "\n").encode()
    file = HERE / "results.json"
    if args.write:
        with file.open("xb") as out:
            out.write(data)
    elif file.read_bytes() != data:
        raise ValueError("Level-202 sector reach differs from its saved receipt")
    print(
        json.dumps(
            {
                "gateways": result["geometry_and_booking_census"],
                "core_components": [
                    [len(c["ports"]), c["owner_count"]]
                    for c in result["held_source_components"]
                ],
                "geometry_only_owners": result["geometry_only_source_component"][
                    "owner_count"
                ],
                "terminal_click_differences": {
                    k: v["observer_click_difference"]
                    for k, v in result[
                        "two_observer_blind_polarimeter_controls"
                    ].items()
                },
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
