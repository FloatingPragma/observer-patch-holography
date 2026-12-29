"""Price a fixed two-witness task immediately before and after actual disposal."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
EXCHANGE = HERE.parents[2] / "experiments/particle_identification/photon/exchange"
NUMBER = runpy.run_path(str(EXCHANGE / "number/acquire.py"))
LAB, PAY = NUMBER["LAB"], NUMBER["MOUNT"]
MOUNT = runpy.run_path(str(HERE.parents[1] / "charge_profile/nested/acquire.py"))[
    "mounted"
]
reserve, admit = LAB["reserve"], LAB["advance_reserved"]
GATES = (1301, 1311)
MARKERS = {1394: 1399, 1302: 1297, 1308: 1285, 1304: 1283}
SOURCES, MIXER, DRAIN = (1679, 1689), 1676, 653
REFERENCE = runpy.run_path(str(EXCHANGE / "number/read.py"))["load"]


def snapshot(bank, loc, sites):
    return {u: len(bank.words(loc[u])) for u in sites}


def new_words(bank, loc, start):
    out = {}
    for u, k in start.items():
        suffix = bank.words(loc[u])[k:].tobytes()
        if suffix:
            out[str(u)] = suffix.hex()
    return out


def fund(parent, i, k):
    bank = reserve(parent, {i: k})
    admit(bank, {i: k}, limit=0)
    return bank


def cut_task(parent, loc, near, gate, *, adjust):
    i = loc[gate]
    witnesses = [v for v in near[gate] if v // 2 != DRAIN]
    sites = [gate, *witnesses]
    # All three branches commence at the same paid door. The challenged task
    # asks for two receipts at each working neighbour. The other side absorbs.
    branch = fund(parent, i, adjust) if adjust else reserve(parent, {})
    before = snapshot(branch, loc, sites)
    if adjust:
        PAY(branch, [i] * 3)
    positioning = new_words(branch, loc, before)
    start = snapshot(branch, loc, sites)
    tests = []
    for k in range(7):
        bank = fund(branch, i, k)
        for _ in range(6):
            status = MOUNT(bank, i)
            if status == 8:
                break
            if status:
                raise RuntimeError(f"Meter at {gate} returned {status}")
        task = new_words(bank, loc, start)
        markers = [MARKERS[v] for v in witnesses]
        funds = {loc[m]: 3 for m in markers}
        closed = reserve(bank, funds)
        admit(closed, funds, limit=0)
        ports = {gate, *witnesses, *markers, *(v for m in markers for v in near[m])}
        assert ports <= loc.keys()
        mark = snapshot(closed, loc, ports)
        for m in markers:
            PAY(closed, [loc[m]] * 3)
        tests.append({"task": task, "close": new_words(closed, loc, mark)})
    return {"positioning": positioning, "grants": tests}


def query(parent, loc, near, gate, index):
    i = loc[gate]
    assert near[gate][parent.hand[i]] // 2 == DRAIN
    # A pre-debit and a genuine irreversible debit on independent forks.
    # The after fork pays the first unit to the collector and receives two
    # grants for the two working-side payments that restore its ready door.
    actual = reserve(parent, {})
    PAY(actual, [i])
    pre = parent.words(i).tobytes()
    assert actual.words(i).tobytes()[:-1] == pre
    start = snapshot(actual, loc, [gate, *(v for v in near[gate] if v // 2 != DRAIN)])
    aligned = fund(actual, i, 2)
    PAY(aligned, [i, i])
    return {
        "gate": gate,
        "entry": index,
        "prefix": pre.hex(),
        "sinkWord": int(actual.words(i)[-1]),
        "alignment": new_words(aligned, loc, start),
        "before": cut_task(parent, loc, near, gate, adjust=0)["grants"],
        "after": cut_task(aligned, loc, near, gate, adjust=0)["grants"],
        "sham": cut_task(parent, loc, near, gate, adjust=3),
    }


def free(bank, loc, near, observations):
    while not bank.settled:
        for gate in GATES:
            i = loc[gate]
            if bank.progress[0] % 2 != i % 2:
                continue
            for earlier in range(min(3, max(0, int(bank.stock[i]) - 1))):
                side = (int(bank.hand[i]) + earlier) % 3
                if near[gate][side] // 2 != DRAIN:
                    continue
                prefix = reserve(bank, {})
                PAY(prefix, [i] * earlier)
                observations.append(
                    query(prefix, loc, near, gate, len(prefix.words(i)) + 1)
                )
        bank.advance(1)


def starting(radius, device, word, rail, dose):
    mesh, loc, near = LAB["instrument"](radius, device, word, rail, "00")
    source = SOURCES["AB".index(rail)]
    side = near[source].index(MIXER)
    other = [v for v in near[source] if v != MIXER]
    hand, stock = mesh.hand.copy(), mesh.stock.copy()
    hand[loc[source]] = (side + (dose != 2)) % 3
    if dose:
        stock[[loc[v] for v in other]] = 0
    bank = LAB["Settlement"](replace(mesh, hand=hand, stock=stock, mask=mesh.mask * 0))
    loaded = fund(bank, loc[source], dose + 2 if dose else 0)
    PAY(loaded, [loc[source]] * (dose + 2 if dose else 0))
    return loaded, loc, near


def local(radius, gate, direct, calibration):
    mesh, loc, near = LAB["instrument"](
        radius, "primary", 42 if gate == 1301 else 2, "A", "00"
    )
    i = loc[gate]
    witnesses = [v for v in near[gate] if v // 2 != DRAIN]
    side = next(k for k, v in enumerate(near[gate]) if v // 2 == DRAIN)
    assert mesh.hand[i] == side
    cold = LAB["Settlement"](replace(mesh, mask=mesh.mask * 0)).advance()
    if calibration:
        return [
            cut_task(fund(cold, i, k), loc, near, gate, adjust=0)["grants"]
            for k in range(5)
        ]
    # Calibrate with the first two science input payers, then repeat them.
    # The source and mixer are unfunded. All four paid inputs have one unit.
    donors = [1302, 1394] if gate == 1301 else [1308, 1304]
    assert set(donors) == set(witnesses)
    funds = {loc[u]: 6 for u in donors}
    bank = reserve(cold, funds)
    admit(bank, funds, limit=0)
    sites = sorted({gate, *donors, *(v for u in donors for v in near[u] if v in loc)})
    before = snapshot(bank, loc, sites)
    observations = []

    def issue():
        if near[gate][bank.hand[i]] // 2 == DRAIN:
            observations.append(query(bank, loc, near, gate, len(bank.words(i)) + 1))
        PAY(bank, [i])

    for donor in donors * 2:
        PAY(bank, [loc[donor]] * 3)
        if direct == "each":
            issue()
    if direct == "batch":
        for _ in range(4):
            issue()
    science = new_words(bank, loc, before)
    closer = 1394 if gate == 1301 else 1308
    trial = fund(bank, loc[closer], 3)
    start = snapshot(trial, loc, sites)
    PAY(trial, [loc[closer]] * 3)
    return {
        "books": science,
        "close": new_words(trial, loc, start),
        "cuts": observations,
    }


def acquire(radius):
    cases, topology = {}, {}
    standard = REFERENCE(EXCHANGE / "number/books.json.gz")
    split = REFERENCE(EXCHANGE / "books.json.gz")
    for key, old in standard["cases"].items():
        device, opening, rail, n = key.split("/")
        bank, loc, near = starting(radius, device, int(opening), rail, int(n))
        assert LAB["words"](bank, loc, near) == old["before"]
        cuts = []
        free(bank, loc, near, cuts)
        assert LAB["words"](bank, loc, near) == old["science"]
        assert len(cuts) == int(n)
        cases["number/" + key] = cuts
    for opening in LAB["WORDS"]:
        for mode in ["same", "clear"]:
            mesh, loc, near = LAB["instrument"](radius, "primary", opening, "A", "00")
            bank = reserve(LAB["Settlement"](mesh), [loc[u] for u in SOURCES])
            cuts = []
            if mode == "same":
                admit(bank, [loc[u] for u in SOURCES], limit=0)
                free(bank, loc, near, cuts)
            else:
                for u in SOURCES[::-1]:
                    admit(bank, [loc[u]], limit=0)
                    free(bank, loc, near, cuts)
            key = f"{opening}/{mode}/blank"
            assert LAB["words"](bank, loc, near) == split["shots"][key]["books"]
            assert len(cuts) == 2
            cases["exchange/" + key] = cuts
    controls, calibration = {}, {}
    for g in GATES:
        calibration[str(g)] = local(radius, g, None, True)
        for mode in ["each", "batch"]:
            controls[f"{g}/{mode}"] = local(radius, g, mode, False)
            for s in controls[f"{g}/{mode}"]["books"]:
                topology[s] = near[int(s)]
    for w, m in MARKERS.items():
        assert w in near[m]
        for u in [m, *near[m]]:
            topology[str(u)] = near[u]
    return {
        "cases": cases,
        "controls": controls,
        "calibration": calibration,
        "doors": topology,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions for the native verification.")
    result = acquire(12)
    assert result == acquire(13)
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(data, compresslevel=9, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("Reproduced all disposal prices and local controls at both collar sizes.")
