"""Joint source, corridor and receiver level readings on one fixed-route release."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json

import numpy as np

from . import measure


CONTROLS = ("retained", "collision_bypass", "turn_disabled", "path_bypass")
GROUND_HOSTS = (((0, 0), (1, 0)), ((1, 0), (0, 0)))


def inventory(word):
    """Coefficients of the unknown sector-center difference and both measured gaps."""
    marked = clear_rungs = marked_rungs = 0
    for sector, rung in word:
        if (sector, rung) not in measure.LEVELS:
            raise ValueError("Invalid clock sector or rung")
        marked += sector
        if sector:
            marked_rungs += rung
        else:
            clear_rungs += rung
    return marked, clear_rungs, marked_rungs


def subtract(left, right):
    return tuple(a - b for a, b in zip(left, right, strict=True))


def source_instruments():
    levels, retained = measure.spectrum_and_census()
    basis = np.column_stack(measure.references()[0])
    meter = np.kron(basis, basis)
    for band in levels:
        measure.close(band, np.arange(3) * band[1])
    # Check every sign and ordered input/output pair of the turn-disabled
    # service against the same census. This is a level read after the contact.
    for sign, operators in enumerate(measure.branches((0, 1), turn_enabled=False)):
        bank = sum(abs(meter.conj().T @ op @ meter)**2 for op in operators)
        expected = np.zeros_like(bank)
        for src, posted, out, weight in retained:
            if posted == sign:
                expected[measure.PAIR.index(out), measure.PAIR.index(src)] = weight / 4
        measure.close(bank, expected)
    bypass = [(src, None, src, 4) for src in measure.PAIR]
    return levels, dict(retained=retained, collision_bypass=bypass,
                        turn_disabled=retained, path_bypass=retained)


def receiver_clock(path, board):
    """Two copies of the clock seam, with equal native operators in the port frames."""
    board_owner, port = divmod(path[-1], 12)
    if not 0 < board_owner < board.cells or port != path[0] or port not in (0, 1):
        raise ValueError("Receiver does not have a matched source clock")
    for base in (0, 12 * board_owner):
        if base + 1 not in board.neighbours[base]:
            raise ValueError("Missing local clock seam")
    gamma, delta = measure.law.cell_seam_terms((0, 1))
    measure.close(-measure.law.THETA * (1j * np.sqrt(2) * gamma + 2 * delta),
                  measure.registered_generator())


def read_route(out, arm, path, blank, positions):
    """Read both sources and the route. Record a position only for a distinct level word."""
    payload = out[arm]
    if payload == blank:
        yield out, None, blank, sum(positions.values())
        return
    for port, count in positions.items():
        if count == 0:
            continue
        source = list(out)
        if port != path[0]:
            source[arm] = blank
        receiver = payload if port == path[-1] else blank
        yield tuple(source), port, receiver, count


def host_population(host, src):
    if host not in GROUND_HOSTS or src[0][0] == src[1][0]:
        return "other"
    return "uncharged" if host[0][0] == src[0][0] else "opposite"


def route_law(census, arm, path, positions, ground, host_query=None, source_query=None):
    """Check all tracial enrollments; expand a requested pair of original enrollment words."""
    if arm not in (0, 1) or ground not in (0, 1) or len(path) < 2 or path[0] != arm:
        raise ValueError("Invalid source arm, path or ground")
    if (len(set(path)) != len(path) or not positions or not set(positions).issubset(path)
            or any(type(n) is not int or n <= 0 for n in positions.values())):
        raise ValueError("Invalid path multiplicities")
    if (host_query is None) != (source_query is None) or (
            host_query is not None and (host_query not in measure.PAIR or source_query not in measure.PAIR)):
        raise ValueError("Supply both original enrollment words")
    blank = (ground, 0)
    denominator = 36 * 144 * sum(positions.values())
    counts = Counter()
    queried = []
    enrollments = Counter()
    seen = set()
    sign_modes = set()
    for src, sign, out, source_units in census:
        if (src not in measure.PAIR or out not in measure.PAIR
                or any(type(x) is not int for level in (*src, *out) for x in level)):
            raise ValueError("Invalid source or output word")
        if sign is not None and (type(sign) is not int or sign not in (0, 1)):
            raise ValueError("Invalid source sign")
        if type(source_units) is not int or source_units <= 0:
            raise ValueError("Invalid source count")
        key = src, sign, out
        if key in seen:
            raise ValueError("Duplicate enrolled source outcome")
        seen.add(key)
        enrollments[src] += source_units
        sign_modes.add(sign is None)
        post = inventory(out)
        before = inventory(src)
        if post != before:
            raise ArithmeticError("The collision changed an incoming energy coefficient")
        # A bypass copies the ordered source. A signed sharp comparison has
        # amplitudes for the two orders, which coincide for identical stocks.
        if sign is None:
            expected_units = 4 * int(out == src)
        else:
            expected_units = (int(out == src) + (1 - 2 * sign) * int(out == src[::-1])) ** 2
        if source_units != expected_units:
            raise ValueError("Source weight disagrees with the booked instrument")
        for final, port, receiver, route_units in read_route(out, arm, path, blank, positions):
            units = source_units * route_units
            gain = subtract(inventory([receiver]), inventory([blank]))
            middle = out[arm] if port in path[1:-1] else blank
            corridor = subtract(inventory([middle]), inventory([blank]))
            debit = subtract(before, inventory(final))
            if subtract(subtract(debit, gain), corridor) != (0, 0, 0):
                raise ArithmeticError("Source loss fails to account for the corridor and receiver")
            counts["all_starts"] += 36 * units
            for host in GROUND_HOSTS:
                population = host_population(host, src)
                if population == "other":
                    continue
                counts[population + "_starts"] += units
                if receiver[1] > 0:
                    counts[population + "_hot_receiver"] += units
                    if gain[0] == 0:
                        if debit != gain or corridor != (0, 0, 0):
                            raise ArithmeticError("A neutral arrival was not debited on this release")
                        counts[population + "_neutral_hot_receiver"] += units
                # This restriction restores the original cold receiving bench.
                if ground != host[arm][0]:
                    continue
                if src[arm][1] == 0 and src[1-arm][1] > 0 and receiver[1] > 0:
                    counts[population + "_cold_arm_hot_partner_arrival"] += units
                if (population == "opposite" and all(rung == 0 for _, rung in src)
                        and final == host and receiver == blank and port is None):
                    if debit != (0, 0, 0):
                        raise ArithmeticError("Cold neutralization has a source debit")
                    counts["cold_pair_removed_all_rungs_unchanged"] += units
            if host_query is not None and src == source_query:
                queried.append({"post": out, "sign": sign, "source_final": final,
                                "distinct_payload_port": port, "receiver": receiver,
                                "source_debit": debit, "corridor_gain": corridor,
                                "receiver_gain": gain, "original_start_units": units})
    if (len(sign_modes) != 1 or any(enrollments[src] != 4 for src in measure.PAIR)
            or counts["all_starts"] != denominator):
        raise ArithmeticError("Incomplete original enrollment bank")
    for observable in ("starts", "hot_receiver", "neutral_hot_receiver"):
        if counts["uncharged_" + observable] != counts["opposite_" + observable]:
            raise ArithmeticError("A change of the independent host changed material readings")
    if host_query is not None:
        if sum(r["original_start_units"] for r in queried) * 1296 != denominator:
            raise ArithmeticError("Incomplete queried enrollment bank")
        return {"host": host_query, "source": source_query,
                "population": host_population(host_query, source_query),
                "original_start_denominator": denominator, "outcomes": queried}
    return {key: str(Fraction(counts[key], denominator)) for key in (
        "all_starts", "opposite_starts", "uncharged_starts",
        "opposite_hot_receiver", "uncharged_hot_receiver",
        "opposite_neutral_hot_receiver", "uncharged_neutral_hot_receiver",
        "opposite_cold_arm_hot_partner_arrival", "uncharged_cold_arm_hot_partner_arrival",
        "cold_pair_removed_all_rungs_unchanged")}


def route_setup(level, arm):
    path = measure.fixed_path(level, arm)
    board = measure.federation(level)
    receiver_clock(path, board)
    flight = measure.passage(path, board)
    size = 2 ** (len(path) - 1)
    units = {p: int(q * size) for p, q in flight.items()}
    if any(Fraction(units[p], size) != q for p, q in flight.items()) or sum(units.values()) != size:
        raise ArithmeticError("Invalid booked path multiplicities")
    return path, units


def run():
    levels, sources = source_instruments()
    routes = []
    for level, arm in product(range(3), range(2)):
        path, positions = route_setup(level, arm)
        settings = {}
        for ground, control in product(range(2), CONTROLS):
            delivery = {path[0]: 1} if control == "path_bypass" else positions
            settings[f"{ground}/{control}"] = route_law(sources[control], arm, path, delivery, ground)
        routes.append({"level": level, "arm": arm, "path": path, "settings": settings})
    return {"rung_gaps": [float(x[1]) for x in levels],
            "coefficient_order": ["marked-sector center minus clear center", "clear rung", "marked rung"],
            "hosts_and_sources": len(measure.PAIR)**2, "routes": routes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--records", metavar=("LEVEL", "ARM", "GROUND", "HOST", "SOURCE"),
                        nargs=5, type=int, help="expand a host and source word (0..35) from one experiment")
    parser.add_argument("--control", choices=CONTROLS, default="retained", help="control for --records")
    args = parser.parse_args()
    if args.records is None:
        result = run()
    else:
        level, arm, ground, host, src = args.records
        if level not in range(3) or arm not in (0, 1) or ground not in (0, 1) or not (
                0 <= host < 36 and 0 <= src < 36):
            parser.error("Expected level 0..2, arm and ground 0..1, host and source 0..35")
        path, flight = route_setup(level, arm)
        positions = {path[0]: 1} if args.control == "path_bypass" else flight
        result = route_law(source_instruments()[1][args.control], arm, path, positions, ground,
                           measure.PAIR[host], measure.PAIR[src])
    print(json.dumps(result, indent=2, allow_nan=False))
