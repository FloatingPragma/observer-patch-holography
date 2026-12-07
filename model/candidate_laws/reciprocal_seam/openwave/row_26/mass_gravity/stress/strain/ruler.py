"""Compare two material transport books on the same stationary source endpoints."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from ......electric import CHARGE_THIRDS, swap_term
from ....guard_reconstruction import sphere_transfer as st

HERE = Path(__file__).resolve().parent
PARK = HERE.parent / "park.json"
TRANSFER = st.HERE / "sphere-transfer.json"


def detour(at, start, finish):
    """Shortest enrolled path with the direct bond removed, in BFS order."""
    paths = deque([(start,)])
    visited = {start}
    while paths:
        path = paths.popleft()
        if path[-1] == finish:
            return path
        if len(path) > 6:
            continue
        for peer in sorted(at(path[-1])):
            if peer not in visited and {path[-1], peer} != {start, finish}:
                visited.add(peer)
                paths.append((*path, peer))
    raise ValueError("Missing short independently enrolled path")


def transport(word, route):
    stocks = list(word)
    flux = Counter()
    for a, b in route:
        bond = tuple(sorted((a, b)))
        sign = 1 if a < b else -1
        current = sign * flux[bond]
        term = swap_term(stocks[a], stocks[b], current)
        assert term.amplitude == 1 and term.collar is None
        stocks[a], stocks[b] = term.left, term.right
        flux[bond] = sign * term.flux
    return tuple(stocks), {k: v for k, v in flux.items() if v}


def native_words():
    direct = [(0, 5)]
    forward = [(i, i + 1) for i in range(5)]
    routed = forward + [(b, a) for a, b in reversed(forward[:-1])]
    checks = 0
    for interior in product(range(7), repeat=4):
        for a, b in ((0, 4), (4, 0), (4, 4), (0, 5)):
            word = (a, *interior, b)
            expected = (b, *interior, a)
            charge = CHARGE_THIRDS[b] - CHARGE_THIRDS[a]
            dst_short, short_flux = transport(word, direct)
            dst_long, long_flux = transport(word, routed)
            assert dst_short == dst_long == expected
            assert short_flux == ({(0, 5): charge} if charge else {})
            assert long_flux == ({link: charge for link in forward} if charge else {})
            checks += 1
    return dict(
        checked_sharp_preparations=checks,
        direct_book=direct,
        routed_book=routed,
        neutral_endpoint_final_pointer_changes=[{}, {}],
        charged_control_endpoint_labels=[0, 5],
        charged_control_direct_outward=-3,
        charged_control_long_outward=[-3] * 5,
    )


def hand_site(start, at, excluded):
    # Equal-degree neutral upper-single surroundings give the same complete
    # diagonal load cost for either ordering of one neutral vacancy.
    queue = deque([start])
    seen = {start}
    while queue:
        u = queue.popleft()
        assert len(seen) < 1000
        for v in sorted(at(u)):
            if (
                len(at(u)) == len(at(v))
                and not ({u, v} | set(at(u)) | set(at(v))) & excluded
            ):
                return u, v
            if v not in seen:
                seen.add(v)
                queue.append(v)
    raise ValueError("No independent exchange-clock pair")


def hand_reads():
    # With one calibrated native pulse, exp(i theta S/2) is proportional
    # to 12 I + i S. The global phase cancels in the recorded probabilities.
    real, imag = 1, 0
    records = []
    for j in range(10):
        prob = Q(imag**2, 145**j)
        assert real**2 + imag**2 == 145**j
        records.append(prob)
        real, imag = 12 * real - imag, real + 12 * imag
    assert all(a < b for a, b in zip(records, records[1:]))
    return dict(
        short=str(records[1]),
        detour=str(records[9]),
        short_plus_eight_idle=str(records[9]),
        held_short_plus_one_idle=str(records[2]),
        probabilities=list(map(str, records)),
    )


def strain_controls():
    # All three positive response curves agree even if three actual strains
    # and three gap measurements were supplied independently.
    h = Q(1, 8)
    rows = []
    for slope in (0, 1, 2):

        def gain(s):
            f = s * (1 - s * s / h**2)
            return (1 + slope * f / 2) ** 2 + f**2

        sample = [gain(s) for s in (-h, 0, h)]
        assert sample == [1, 1, 1]
        rows.append(
            dict(
                derivative=slope,
                common_sampled_gains=list(map(str, sample)),
                gain_at_held_eighths_midpoint=str(gain(h / 2)),
                material_active_difference=str(Q(slope - 1, 2)),
            )
        )
    assert len({r["gain_at_held_eighths_midpoint"] for r in rows}) == 3
    return dict(
        sampled_log_length_strains=list(map(str, (-h, 0, h))),
        extra_strain=str(h / 2),
        positive_curves=rows,
        material_traversal_lengths_in_inverse_energy={
            str(j): str(2 / Q(j)) for j in (Q(1, 2), 1, 2)
        },
    )


def experiment(archive):
    source = json.loads(PARK.read_bytes())
    transfer = json.loads(TRANSFER.read_bytes())
    panels = {}
    for name, expected in source["manifests"].items():
        directory = archive / name
        assert (
            sha256((directory / "manifest.json").read_bytes()).hexdigest() == expected
        )
        panel = source["panels"][name]
        if "controls" not in panel:
            panel = source["panels"]["level202-r3000"]
        u, v = panel["controls"]["dimer"]
        if name == "level2":
            _, rows = st.small_rows(archive, name)
        else:
            rows = st.mounted_rows(archive, int(name.split("-r")[1]))
        at = st.services(rows)
        path = detour(at, u, v)
        assert len(path) == 6 and v in at(u) and u in at(v)
        cycle = list(path)
        turns = []
        for a, b, c in zip(
            cycle, cycle[1:] + cycle[:1], cycle[2:] + cycle[:2], strict=True
        ):
            assert b in at(a) and a in at(b)
            slots = rows(b)[0]
            turns.append((list(slots).index(c) - list(slots).index(a)) % 3)
        assert len(set(turns)) == 1 and turns[0] != 0
        parked = {tuple(sorted(b)) for b in panel["controls"]["parked_bonds"]}
        route_holds = [
            sorted((a, b))
            for a, b in zip(path, path[1:])
            if tuple(sorted((a, b))) in parked
        ]
        assert route_holds
        original = (
            next(
                s
                for s in transfer["small_spheres"]["level2"]["sources"]
                if s["roles"][2] == 304
            )
            if name == "level2"
            else transfer["level202"]
        )
        # Parked source stocks outside these roles and charge donors are
        # upper singles; the tour restores all intermediate owners.
        excluded = (
            set(path)
            | set(original["roles"])
            | set(original["charge_matched_reference"]["positive_charge_owners"])
        )
        a, b = hand_site(u, at, excluded)
        panels[name] = dict(
            guard=panel["guard"],
            dimer=[u, v],
            shortest_detour=path,
            independent_material_clock=[a, b],
            clock_degree=len(at(a)),
            clock_exterior_exchange_holds=sorted(
                [
                    sorted((x, y))
                    for x, y in ((x, y) for x in (a, b) for y in at(x))
                    if {x, y} != {a, b}
                ]
            ),
            face_turns=turns,
            held_contacts_on_detour=route_holds,
        )
    assert panels["level202-r7904"] == panels["level202-r3000"]
    return dict(
        release=source["release"],
        manifest_sha256=source["manifests"],
        parked_source_sha256=sha256(PARK.read_bytes()).hexdigest(),
        original_source_sha256=sha256(TRANSFER.read_bytes()).hexdigest(),
        geometry=panels,
        native_transport=native_words(),
        independent_hand=hand_reads(),
        strain_controls=strain_controls(),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable checks in the geometry and native comparisons")
    output = json.dumps(experiment(args.archive), indent=2) + "\n"
    out = HERE / "ruler.json"
    if args.write:
        out.write_text(output)
    elif out.read_text() != output:
        raise SystemExit("Different material route or strain control")
    print(
        "Verified direct and five-edge material routes, stationary endpoint records and three indistinguishable secants."
    )
