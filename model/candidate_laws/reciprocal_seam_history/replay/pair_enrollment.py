"""Book both partners from formation records before opening the terminal analyzers."""

from collections import Counter
from dataclasses import dataclass
from hashlib import sha256
import json

from . import HERE, generate, observer_record


@dataclass(frozen=True)
class Pair:
    cut: int
    routes: tuple[tuple[int, ...], tuple[int, ...]]
    loads: tuple[int, int]

    @property
    def destinations(self):
        return tuple(path[-1] for path in self.routes)


def indexed(record, event, key):
    entries = [item for item in record["timeline"] if item["event"] == event]
    result = {item[key]: item for item in entries}
    if len(result) != len(entries):
        raise ValueError(f"Duplicate {event}")
    return result


def read_cut(read, owner, cut):
    record = read(owner, cut)
    if (record["owner"] != str(owner) or record["round_cut"] != cut
            or any(item["cut"] > cut or (item["event"] == "terminal sector read" and item["cut"] != 14)
                   for item in record["timeline"])):
        raise ValueError("Wrong observer or unavailable record at the booked cut")
    return record


def enroll(read, owners):
    """Return all undirected repeat dispositions and both routes of every strict pair."""
    if type(owners) is not int or owners < 4:
        raise ValueError("A complete three-gateway sphere is required")
    gateways, previous, repeat = [], [], []
    for owner in range(owners):
        history = read_cut(read, owner, 10)
        chart = {g["matching_colour"]: g for g in history["gateways"]}
        prior = indexed(history, "primary completion", "slot")
        observed = indexed(history, "repeat completion", "slot")
        if (len(history["gateways"]) != 3 or set(chart) != {0, 1, 2}
                or set(prior) != {0, 1, 2} or set(observed) != {0, 1, 2}
                or {g["slot"] for g in chart.values()} != {0, 1, 2}
                or len({g["local_port"] for g in chart.values()}) != 3
                or any(type(g[k]) is not int or g[k] not in range(12)
                       for g in chart.values() for k in ("local_port", "peer_port"))
                or len({g["owner"] for g in chart.values()}) != 3):
            raise ValueError("Incomplete gateway or completion records")
        gateways.append(chart)
        previous.append(prior)
        repeat.append(observed)

    def path(start):
        route = [start]
        for colour in range(3):
            route.append(int(gateways[route[-1]][colour]["owner"]))
        return tuple(route)

    counts = dict.fromkeys(("quiet", "strict", "entry refused"), 0)
    formed = []
    for left, chart in enumerate(gateways):
        for colour, gateway in sorted(chart.items()):
            right = int(gateway["owner"])
            if not 0 <= right < owners or right == left:
                raise ValueError("Gateway leads outside the complete sphere")
            back = gateways[right][colour]
            if (back["owner"] != str(left) or gateway["local_port"] != back["peer_port"]
                    or gateway["peer_port"] != back["local_port"]):
                raise ValueError("Nonreciprocal gateway chart")
            if left > right:
                continue
            cut = 8 + colour
            endpoints = [(left, gateway["slot"]), (right, back["slot"])]
            primaries = [previous[owner][slot] for owner, slot in endpoints]
            appointments = [repeat[owner][slot] for owner, slot in endpoints]
            primary_loads = [e["local_material_load_before_service"] for e in primaries]
            if any(type(x) is not int or x not in (0, 1, 2) for x in primary_loads):
                raise ValueError("Invalid primary input load")
            mark = "strict" if sorted(primary_loads) == [0, 2] else "quiet"
            for side, event in enumerate(primaries):
                if (event["outcome"] != mark or event["cut"] not in range(1, 5)
                        or event["cut"] != primaries[0]["cut"]
                        or event["receipt_acknowledged"] is not True
                        or event["own_receipt_load_after_echo"] != 2 * ((side == 0) == (mark == "strict"))):
                    raise ValueError("Disagreeing primary receipts for this seam")
            loads = [e["local_material_load_before_service"] for e in appointments]
            if any(type(x) is not int or x not in (0, 1, 2) for x in loads):
                raise ValueError("Invalid input load")
            if mark == "strict":
                status = "entry refused"
            else:
                status = "strict" if sorted(loads) == [0, 2] else "quiet"
            for side, event in enumerate(appointments):
                high = (side == 0) == (status != "quiet")
                if (event["cut"] != cut or event["outcome"] != status
                        or event["receipt_acknowledged"] is not True
                        or event["own_receipt_load_after_echo"] != 2 * high):
                    raise ValueError("Repeat receipts, preloads or booking disagree")
            counts[status] += 1
            if status == "strict":
                formed.append((cut, left, right, tuple(loads)))
    pairs = tuple(Pair(cut, (path(left), path(right)), loads) for cut, left, right, loads in formed)
    ends = [end for pair in pairs for end in pair.destinations]
    if len(ends) != len(set(ends)) or sum(counts.values()) * 2 != 3 * owners:
        raise ValueError("Repeated terminal stock or incomplete appointment denominator")
    return counts, pairs


def measurements(read, pairs):
    """Keep the original pair denominator, including failed flight and quiet analyzers."""
    outcomes = Counter()
    opposite = Counter()
    events = []
    destinations = [end for pair in pairs for end in pair.destinations]
    if len(set(destinations)) != len(destinations):
        raise ValueError("A terminal stock cannot supply two enrolled trials")
    for pair in pairs:
        if (pair.cut not in (8, 9, 10) or sorted(pair.loads) != [0, 2]
                or len(pair.routes) != 2 or any(len(r) != 4 for r in pair.routes)
                or pair.routes[0][0] >= pair.routes[1][0] or len(set(pair.destinations)) != 2):
            raise ValueError("Invalid pair booking or route length")
        flight_ok = True
        words, sectors, flights = [], [], []
        for route in pair.routes:
            loads = []
            for cut, (sender, receiver) in enumerate(zip(route, route[1:]), 11):
                seen = read_cut(read, receiver, cut)
                step = indexed(seen, "whole-stock gateway transfer", "cut").get(cut)
                arrivals = [g for g in seen["gateways"] if g["matching_colour"] == cut - 11]
                if (len(arrivals) != 1 or arrivals[0]["owner"] != str(sender)
                        or step is None or step["slot"] != arrivals[0]["slot"]):
                    raise ValueError("Missing or misaddressed transfer receipt")
                load = step["local_material_load_after_arrival"]
                if type(load) is not int or load not in (0, 1, 2):
                    raise ValueError("Invalid arrival load")
                loads.append(load)
                flight_ok &= load == 1
            flights.append(loads)
            seen = read_cut(read, route[-1], 14)
            terminal = indexed(seen, "terminal sector read", "cut").get(14)
            if terminal is None:
                raise ValueError("Missing terminal sector read")
            sector = terminal["sector"]
            if sector not in ("weak", "colour", "vacancy", "charged double"):
                raise ValueError("Invalid terminal sector")
            sectors.append(sector)
            if sector != "weak":
                words.append(None)
                continue
            axes = terminal["terminal_calibrated_axis_results_on_separate_copies"]
            if set(axes) != {"X", "Y", "Z"} or any(type(v) is not int or v not in (-1, 1) for v in axes.values()):
                raise ValueError("Incomplete weak analyzer")
            words.append(tuple(axes[a] for a in "XYZ"))
        events.append({"formation_cut": pair.cut, "incident_loads": pair.loads,
                       "routes": pair.routes, "flight_loads": flights,
                       "terminal_sectors": sectors, "separate_X_Y_Z_results": words})
        status = "weak pair"
        if not flight_ok:
            status = "failed flight"
        elif None in words:
            status = "other terminal sector"
        outcomes[status] += 1
        if status == "weak pair":
            opposite.update(a for a, x, y in zip("XYZ", *words, strict=True) if x == -y)
    return {"enrolled_pairs": len(pairs), "outcomes": dict(outcomes),
            "opposite": {axis: opposite[axis] for axis in "XYZ"}, "events": events}


def enroll_rows(rows, arrays):
    return enroll(lambda owner, cut: observer_record(owner, cut, rows, arrays), len(rows))


def pilot_roster():
    """Book the frozen pilot before any terminal-outcome verification."""
    fixture = json.loads((HERE / "pilot.json").read_text())
    rows, arrays, _ = generate(fixture["level"], fixture["seed"], fixture)
    return enroll_rows(rows, arrays)


def pilot():
    fixture = json.loads((HERE / "pilot.json").read_text())
    rows, arrays, summary = generate(fixture["level"], fixture["seed"], fixture)

    def read(owner, cut):
        return observer_record(owner, cut, rows, arrays)

    counts, pairs = enroll_rows(rows, arrays)
    measured = measurements(read, pairs)
    measured["deposited_run_reproduced"] = (sha256(rows.tobytes()).hexdigest() == fixture["observed_rows_sha256"]
                                            and summary == fixture["summary"])
    return counts, pairs, measured


if __name__ == "__main__":
    counts, pairs, measured = pilot()
    print(json.dumps({"repeat_bookings": counts, "terminal": measured}, indent=2))
    if not measured["deposited_run_reproduced"]:
        raise SystemExit("These results differ from the deposited pilot")
