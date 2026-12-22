"""Read where the same optical phase challenge is recorded by a native contact."""

import argparse
from collections import defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..charged_gateway_phase import measure as gateway
from ..charged_phase_transfer import measure as phase
from ..gateway_exit_continuation import measure as continuation
from ..gateway_exit_fringe import measure as exit_fringe
from ..gateway_optical import source

HERE = Path(__file__).resolve().parent
SEEDS = (226307, 226313)
SHOTS = 2**28
FAMILY = 2**21
SIGNS = (1, -1)
READS = {"Z": np.eye(3)}
for i, j, k in ((0, 1, 2), (0, 2, 1), (1, 2, 0)):
    a, b, c = np.eye(3)[[i, j, k]]
    for label, coefficient in (("X", 1), ("Y", -1j)):
        READS[f"{label}{i}{j}"] = np.array([(a + coefficient*b)/np.sqrt(2),
                                            (a - coefficient*b)/np.sqrt(2), c])
WIDTHS = {"local": 5, "copied": 9, "forward": 11, "onward": 7}
LOCAL_WEIGHTS = np.array([0, 1, 1, -1, -1])
ARRIVAL_WEIGHTS = np.array([0, 0, 0, 0, 1, 0, 1, 0, -1, 0, -1])
TOL = 2e-12


def setup(route, early_exit, optical, length):
    gate = route["gates"][route["selected_slot"]]
    peer = route["peer_excerpt"]
    a, b = gate["peer_port"], early_exit["exit_port"]
    c = continuation.choose_next(peer, b, a)
    assert c is not None
    kicks = {}
    for scale, band in (("near", "upper"), ("far", "lower")):
        windings = [launch["moving"][1]["lines"][band]["material_wavelength"]["winding"]
                    for station in optical["stations"] for launch in station]
        kicks[scale] = min(windings) * (2 * np.pi / length)
    return kicks, tuple(sorted((b, c))), gateway.material(peer, b, 0), gateway.material(peer, c, 0)


def phase_settings(kicks):
    return {"zero": 0., **{f"{name}_{sign}": value * direction for name, value in kicks.items()
                           for sign, direction in (("positive", 1), ("negative", -1))}}


def record_profiles(waves, width, missed):
    """Resolve the orbital in each already fixed local comparison frame."""
    tables = {name: np.zeros((width, 3)) for name in READS}
    for name, reader in READS.items():
        tables[name][0, 0] = missed
        for event, entries in waves.items():
            for mark, frame in entries:
                tables[name][event] += abs(reader @ (frame.conj().T @ mark))**2
    return tables


def same_contact(a, b, host, seam, sign):
    """Project the full exit pair and retain both recorded output locations."""
    pair = np.zeros((6, 6), complex)
    pair[source.MARK] = np.outer(a, host)
    pair[source.CLEAR] = np.outer(host, b)
    projected = (pair + sign*pair.T) / 2
    clear_turn, mark_turn = gateway.endpoint_turns(seam, "+" if sign == 1 else "-")
    host_turned = clear_turn @ host
    left = mark_turn @ projected[source.MARK] @ clear_turn.T
    right = clear_turn @ projected[source.CLEAR] @ mark_turn.T
    mark_left, mark_right = left @ host_turned.conj(), host_turned.conj() @ right
    np.testing.assert_allclose(mark_left, mark_turn @ (a + sign*b)/2, atol=TOL, rtol=0)
    np.testing.assert_allclose(mark_right, sign*mark_left, atol=TOL, rtol=0)
    return mark_turn, mark_left, mark_right


def onward_contact(mark, host, seam, sign):
    """Check the stay against the registered pair operator as well as the receiving ray."""
    word = "+" if sign == 1 else "-"
    arrived, stayed = gateway.move(mark, host, seam, word, retained=True)
    turn = gateway.endpoint_turns(seam, word)[1]
    left = turn @ mark / 2
    np.testing.assert_allclose(stayed, np.vdot(left, left).real, atol=TOL, rtol=0)
    return turn, left, arrived


def native_records(a, b, host, next_host, seam, second, modes):
    records = {name: defaultdict(list) for name in WIDTHS}
    blank = np.zeros_like(a)
    blank_overlap = abs(np.vdot(host, next_host))**2
    for i, sign in enumerate(SIGNS):
        turn, left, right = same_contact(a, b, host, seam, sign)
        for site, mark in enumerate((left, right)):
            records["local"][1+2*i+site].append((mark, turn @ modes))
        for copied, split in enumerate(((a, blank), (blank, b))):
            turned, first, last = same_contact(*split, host, seam, sign)
            for site, mark in enumerate((first, last)):
                records["copied"][1+4*copied+2*i+site].append((mark, turned @ modes))
        records["forward"][1+i].append((left, turn @ modes))
        for j, second_sign in enumerate(SIGNS):
            there, stayed, arrived = onward_contact(right, next_host, second, second_sign)
            for site, mark in enumerate((stayed, arrived)):
                records["forward"][3+4*i+2*j+site].append((mark, there @ turn @ modes))
        probability = (1 + sign*blank_overlap) / 2
        records["onward"][1+3*i].append((np.sqrt(probability)*a, modes))
        onward_turn, stayed, arrived = onward_contact(b, next_host, second, sign)
        records["onward"][2+3*i].append((stayed, onward_turn @ modes))
        records["onward"][3+3*i].append((arrived, onward_turn @ modes))
    return records


def append_tables(book, tables):
    for name, values in tables.items():
        book[name].append(values)


def check_laws(incoming, settings, phases):
    for scale in ("near", "far"):
        positive, negative = f"{scale}_positive", f"{scale}_negative"
        sine = np.sin(phases[positive])
        for name in READS:
            plain = np.array(incoming["plain"][name])[:, 1]
            turned = np.array(incoming["rotated"][name])[:, 1]
            for arm, weights, factor in (("local", LOCAL_WEIGHTS, 1.),
                                         ("forward", ARRIVAL_WEIGHTS, .25)):
                high = np.array(settings[positive][arm][name])
                low = np.array(settings[negative][arm][name])
                np.testing.assert_allclose(weights @ (high-low), factor*sine*(plain-turned), atol=TOL, rtol=0)
            for arm in ("copied", "onward"):
                reference = settings["zero"][arm][name]
                for label in (positive, negative):
                    np.testing.assert_allclose(settings[label][arm][name], reference, atol=TOL, rtol=0)


def source_laws(rails, misses, seam, second, host, next_host, phases):
    modes, _ = exit_fringe.clock_frame(seam)
    rotation = gateway.endpoint_turns(seam, "-")[1]
    incoming = {name: defaultdict(list) for name in ("plain", "rotated")}
    settings = {name: {arm: defaultdict(list) for arm in WIDTHS} for name in phases}
    for branches, missed in zip(rails, misses, strict=True):
        blocks = np.moveaxis(modes @ np.moveaxis(branches, 1, 0), 0, 1)
        a, b = (blocks[:, path, :] @ host.conj() for path in (0, 1))
        for ix, branch in enumerate((a, b)):
            np.testing.assert_allclose(blocks[:, ix, :], np.outer(branch, host), atol=TOL, rtol=0)
        mark = a + 1j*b
        np.testing.assert_allclose(a, (mark - 1j*rotation@mark)/2, atol=TOL, rtol=0)
        np.testing.assert_allclose(b, (rotation@mark - 1j*mark)/2, atol=TOL, rtol=0)
        for label, original in (("plain", mark), ("rotated", rotation@mark)):
            append_tables(incoming[label], record_profiles({1: [(original, modes)]}, 2, missed))
        for label, kick in phases.items():
            arms = native_records(a, b*np.exp(1j*kick), host, next_host, seam, second, modes)
            for arm, waves in arms.items():
                append_tables(settings[label][arm], record_profiles(waves, WIDTHS[arm], missed))
    check_laws(incoming, settings, phases)
    return incoming, settings


def sample(rng, reads):
    result = {}
    for name, value in reads.items():
        np.testing.assert_allclose(np.sum(value), 1, atol=TOL, rtol=0)
        result[name] = phase.bank(rng, value, SHOTS).tolist()
    return result


def plate_read(rng, angle):
    means = np.array([np.cos(angle), np.sin(angle)])
    plus = rng.binomial(SHOTS, (1 + means)/2)
    return np.column_stack((plus, SHOTS - plus)).tolist()


def run():
    sources = source.open_sources()
    donors = sources.pop("donors")
    optical_path = HERE.parent / "gateway_optical" / "records.json.gz"
    optical = gzip.decompress(optical_path.read_bytes())
    optics = json.loads(optical)
    routes_path = gateway.HERE / "gateway_sources.json.gz"
    routes = {tuple(row["source"]): row for row in json.loads(gzip.decompress(routes_path.read_bytes()))["routes"]}
    prior_path = exit_fringe.HERE / "records.json.gz"
    exits = {tuple(row["source"]): row for row in json.loads(gzip.decompress(prior_path.read_bytes()))["donors"]}
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for donor, optical_donor in zip(donors, optics["donors"], strict=True):
        key = donor["source"]
        assert tuple(optical_donor["source"]) == key
        assert optical_donor["history"] == [list(history) for history in donor["history"]]
        kicks, second, host, next_host = setup(routes[key], exits[key], optical_donor, optics["length"])
        phases = phase_settings(kicks)
        models = [source_laws(rails, misses, donor["seam"], second, host, next_host, phases)
                  for rails, misses in zip(donor["launches"], donor["misses"], strict=True)]
        stations = []
        for rng in rngs:
            plates = {name: plate_read(rng, angle) for name, angle in phases.items()}
            launches = [
                {"incoming": {name: sample(rng, reads) for name, reads in incoming.items()},
                 "settings": {label: {arm: sample(rng, reads) for arm, reads in arms.items()}
                              for label, arms in settings.items()}}
                for incoming, settings in models
            ]
            stations.append({"plates": plates, "launches": launches})
        rows.append({"source": key, "seam": donor["seam"], "onward_seam": second,
                     "history": donor["history"], "kicks": kicks, "stations": stations})
    return {**sources, "optical_sha256": sha256(optical).hexdigest(),
            "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
            "shots": SHOTS, "family": FAMILY, "seeds": SEEDS, "donors": rows}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the native readout receipt")
    args = parser.parse_args()
    data = run()
    receipt = (json.dumps(data, separators=(",", ":"), sort_keys=True) + "\n").encode()
    path = HERE / "records.json.gz"
    if args.write:
        path.write_bytes(gzip.compress(receipt, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == receipt, "native counts differ from replay"
    print(f"{len(data['donors'])} matched native sources, detector receipt {sha256(receipt).hexdigest()}")


if __name__ == "__main__":
    main()
