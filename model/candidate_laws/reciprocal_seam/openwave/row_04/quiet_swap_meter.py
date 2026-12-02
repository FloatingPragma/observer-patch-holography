"""Read the release at observer 0 with quiet restoration or complete 1,1 swaps."""

import argparse
from hashlib import sha256
import json

import numpy as np

from ...v3.engine import native_inputs, observer_journal
from . import free_meter as meter
from .blind_localization import locate
from .named_observer import arrivals


def swap_order(rows, neighbors):
    """Return the stock of origin at each site; strict sites are untouched before birth."""
    depths = rows[:, 8:14].copy().view("<u2")
    services = sorted((int(depths[a, slot]), a, int(b), int(rows[a, 4 + slot]))
                      for a, ports in enumerate(neighbors) for slot, b in enumerate(ports)
                      if a < b and depths[a, slot])
    stocks = list(range(len(rows)))
    loads = rows[:, 0].tolist()
    swaps = 0
    for _, a, b, receipt in services:
        meter.check((loads[a], loads[b]) == (receipt & 3, (receipt >> 2) & 3),
                    "Changing quiet service altered a sharp reading")
        if receipt >> 4 == 1:
            meter.check({loads[a], loads[b]} == {0, 2} and (stocks[a], stocks[b]) == (a, b),
                        "Strict write at an unexpected stock")
            loads[a] = loads[b] = 1
        elif loads[a] == loads[b] == 1:
            stocks[a], stocks[b] = stocks[b], stocks[a]
            swaps += 1
    meter.check(loads == rows[:, 1].tolist(), "Final sharp cut changed")
    return np.array(stocks), swaps


def received_panel(ports, sites, signs, count):
    readings = []
    for copy in range(count):
        facts = arrivals(observer_journal(ports, (signs[:, copy] + 1).tolist(), 0))
        meter.check(sorted(facts) == sites, "Receiver component changed")
        readings.append([facts[site] - 1 for site in sites])
    return np.array(readings, dtype=np.int8).T


def signed_records(sites, neighbors, rows, arms):
    columns = ["address", "contact_0", "contact_1", "contact_2"]
    lines = ["\t".join(columns + [f"{name}_{axis}" for name in arms for axis in "XYZ"])]
    depths = rows[:, 8:14].copy().view("<u2")
    for i, site in enumerate(sites):
        contacts = [f"{peer}/{rows[site, 4 + slot]:02x}/{depths[site, slot]}"
                    for slot, peer in enumerate(neighbors[site])]
        words = ["".join("-.+"[sign + 1] for sign in panel[i])
                 for panels in arms.values() for panel in panels]
        lines.append("\t".join([str(site), *contacts, *words]))
    return "\n".join(lines) + "\n"


def unblind(panels, sites, births, at_release, neighbors):
    _, hits = locate(panels)
    found = {(sites[a], sites[b]) for a, b in hits}
    locations = np.argsort(at_release)
    actual = {(int(a), int(b)): tuple(sorted((int(locations[a]), int(locations[b]))))
              for a, b, _, _ in births}
    meter.check(set(actual.values()) == found, "Observed and transported correlations differ")

    def count(selection):
        return {
            "formations": len(selection),
            "original_edges_passing_blind_readout": len(selection & found),
            "original_pairs_identified_anywhere": sum(actual[edge] in found for edge in selection),
            "original_pairs_at_their_birth_edge": sum(actual[edge] == edge for edge in selection),
            "original_pairs_still_adjacent": sum(actual[edge][1] in neighbors[actual[edge][0]]
                                                for edge in selection),
        }

    return {
        "detected_address_pairs": [list(pair) for pair in sorted(found)],
        "all": count(set(actual)),
        "later_at_both_ends": count({(int(a), int(b)) for a, b, x, y in births if min(x, y) > 0}),
        "two_later_at_each_end": count({(int(a), int(b)) for a, b, x, y in births if x == y == 2}),
    }


def run():
    manifest = json.loads((meter.RUNS / "manifest.json").read_text())
    spec = next(r for r in manifest["runs"] if r["level"] == 2)
    archive = meter.RUNS / spec["archive"]
    meter.check(sha256(archive.read_bytes()).hexdigest() == spec["archive_sha256"], "Wrong archive")
    with np.load(archive, allow_pickle=False) as z:
        rows, neighbors, reverse = (z[key] for key in ("primary_rows", "neighbors", "reverse"))
    ports, native_loads = native_inputs(neighbors, reverse, rows)
    sites = sorted(arrivals(observer_journal(ports, native_loads, 0)))
    at_release, swaps = swap_order(rows, neighbors)
    loads, births, _ = meter.release(meter.RUNS, spec)
    meter.check(all(a in sites and b in sites for a, b, _, _ in births), "A birth is outside this receiver")
    registered = json.loads((meter.HERE / "free-meter.json").read_text())
    reference = next(r for r in registered["runs"] if r["level"] == 2)
    named = json.loads((meter.HERE / "named-observer.json").read_text())["additional_classical_meter_collection"]
    copies = named["copies_per_axis_per_arm"]
    singlet = meter.channels()[0, 2]
    tensor = singlet.reshape((meter.SIZE,) * 4)
    product = np.kron(np.trace(tensor, axis1=1, axis2=3), np.trace(tensor, axis1=0, axis2=2))
    rng = np.random.default_rng(np.random.SeedSequence([meter.SEED, 2]))
    restored, swapped, uncorrelated = [], [], []
    for axis, analyzer in zip("XYZ", meter.effects(), strict=True):
        signs = meter.measure(loads, births, singlet, analyzer, rng)
        blank = meter.measure(loads, births, product, analyzer, rng)
        checks = reference["settings"][axis]
        meter.check(sha256(signs.tobytes()).hexdigest() == checks["all_station_readings_sha256"]
                    and sha256(blank.tobytes()).hexdigest() == checks["uncorrelated_control_sha256"],
                    "Mismatch with published local meter panels")
        # With the same local effect at every site, a complete SWAP permutes the
        # joint Born law. Coupling draws by stock gives a matched sample of that law.
        restored.append(received_panel(ports, sites, signs, copies))
        swapped.append(received_panel(ports, sites, signs[at_release], copies))
        uncorrelated.append(received_panel(ports, sites, blank, copies))

    untouched = unblind(restored, sites, births, np.arange(len(rows)), neighbors)
    meter.check(untouched["detected_address_pairs"] == named["identified_from_forwarded_meter_records"],
                "Nominal receiver search differs from its original result")
    result = {
        "release": manifest["release"], "level": 2, "archive_sha256": spec["archive_sha256"],
        "seed": spec["seed"], "observer": 0, "sites": len(sites),
        "address_pairs_searched": len(sites) * (len(sites) - 1) // 2, "copies_per_axis": copies,
        "axes": "XYZ", "readout_seed": meter.SEED, "quiet_1_1_services": swaps,
        "quiet_restoration": untouched,
        "whole_stock_quiet_swap": unblind(swapped, sites, births, at_release, neighbors),
        "product_control_detected_pairs": len(locate(uncorrelated)[1]),
    }
    arms = {"restore": restored, "swap": swapped, "product": uncorrelated}
    records = signed_records(sites, neighbors, rows, arms)
    return result, records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--readings", action="store_true", help="Print the receiver's sign records as TSV")
    args = parser.parse_args()
    result, records = run()
    if args.verify:
        meter.check(result == json.loads((meter.HERE / "quiet-swap-meter.json").read_text()),
                    "Changed quiet-swap receipt")
        meter.check(records == (meter.HERE / "quiet-swap-readings.tsv").read_text(),
                    "Changed receiver sign records")
    elif args.readings:
        print(records, end="")
    else:
        print(json.dumps(result, indent=2))
