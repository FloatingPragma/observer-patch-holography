"""Replay the source words on the registered Python law and check the closed-transport identity.

This module shares no code with the Collider acquisition. It reads the archived spheres of the repository,
draws the sharp cohort with the registered readers, exchanges stocks with `electric.swap_term` and compares
every step, mount, face step and census return with the Collider's record. It then runs each word on all
7^6 sharp stock words of the six owners of the clock face.
"""

import argparse
from contextlib import contextmanager
import hashlib
import itertools
import json
from fractions import Fraction
from pathlib import Path
from struct import pack

import numpy as np

from model.candidate_laws.reciprocal_seam import electric
from model.candidate_laws.reciprocal_seam.engine import native_inputs
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import loads

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[2] / "runs"
ARCHIVE = RUNS / "level2-seed2026120113.npz"
MANIFEST = HERE.parent / "clock_reconstruction" / "level2-manifest.json"
CLOCK = (1, 66)                      # strict birth 0: owner 1 held the double, owner 66 the vacancy
GATEWAY = (64, 67)                   # booked in the release: owner 67 is the source, owner 64 the receiver
CLOCK_FACE = (64, 0, 3, 1, 66, 67)   # enrolled route from 64 to 67 through the clock seam
OTHER_FACE = (64, 48, 51, 50, 65, 67)
UP, DOWN = 4, 5
# Changed charge tables of the calibration control: the colour charge set to zero and doubled. The alphabet,
# the routing, the exchange rule and the weak charges of the clock pair stay as registered.
CHANGED_TABLES = ((0, 0, 0, 0, 0, -3, -3), (0, 2, 2, 2, 0, -3, -3))
ACQUIRED, LOST = 1, 7                # terminal status byte 22 of a material row: booking acquired, grant lost
STEP = Fraction(1, 3)


def charge(stock):
    return electric.CHARGE_THIRDS[stock]


@contextmanager
def calibration(charges):
    """Run the registered electric code with another charge table."""
    saved = electric.CHARGE_THIRDS
    electric.CHARGE_THIRDS = tuple(charges)
    try:
        yield
    finally:
        electric.CHARGE_THIRDS = saved


def tour(route):
    return list(zip(route, route[1:]))


def back(steps):
    return [(b, a) for a, b in reversed(steps)]


def transposition(route):
    """Exchange the two ends of a route: carry the first stock to the far end, then the far stock home."""
    return tour(route) + back(tour(route)[:-1])


WORDS = {
    "untouched": [],
    "gateway_return": [GATEWAY, GATEWAY[::-1]],
    "clock_face_plus": [GATEWAY] + transposition(CLOCK_FACE),
    "clock_face_minus": transposition(CLOCK_FACE) + [GATEWAY],
    "other_face_plus": [GATEWAY] + transposition(OTHER_FACE),
    "backtrack": tour(CLOCK_FACE) + back(tour(CLOCK_FACE)),
    "pair_circuit": [CLOCK] + transposition((1, 3, 0, 64, 67, 66)),
}


def single_label(seed, shot, owner):
    """The five-level reading of a single, as `single_charge` of coupled/electric_run.cpp draws it."""
    trial = 0
    while True:
        byte = hashlib.sha256(b"reciprocal-seam-electric-stock\0" + pack("<4Q", seed, shot, owner, trial)).digest()[0]
        if byte < 255:
            return 1 + byte % 5
        trial += 1


class Sphere:
    def __init__(self):
        manifest = json.loads(MANIFEST.read_bytes())
        blob = ARCHIVE.read_bytes()
        if hashlib.sha256(blob).hexdigest() != manifest["files"]["level2/level2-seed2026120113.npz"]["sha256"]:
            raise ValueError("The archived Level 2 sphere differs from the run manifest")
        with np.load(ARCHIVE, allow_pickle=False) as data:
            self.graph, self.reverse, self.rows, self.archived = (
                data[name] for name in ("neighbors", "reverse", "primary_rows", "electric"))
            self.seed = int(data["seed"])
        if self.seed != manifest["seed"] or len(self.rows) != manifest["owners"]:
            raise ValueError("Unexpected archived sphere")
        self.ports, self.loads = native_inputs(self.graph, self.reverse, self.rows)
        self._primary = {}
        self.seams = sorted({tuple(sorted((owner, peer))) for owner, row in enumerate(self.ports) for _, peer in row})
        decisions = self.rows[:, 4:7] >> 4
        self.strict = sorted({tuple(sorted((int(a), int(self.graph[a, s])))) for a, s in zip(*np.nonzero(decisions == 1))})
        if CLOCK not in self.strict or (self.loads[1], self.loads[66]) != (2, 0):
            raise ValueError("Owners 1 and 66 are not the registered strict birth")

    def primary(self, owner, shot):
        """The registered sharp reading of one owner's primary flux changes, by slot."""
        if (owner, shot) not in self._primary:
            record, _, _ = electric.primary_comparisons(self.graph, self.reverse, self.rows, observer=owner)
            self._primary[owner, shot] = {seam["slot"]: seam["outward_flux_change"]
                                          for seam in electric.sharp_readings(record, self.seed, shot)["seams"]}
        return self._primary[owner, shot]

    def slot(self, owner, peer):
        return next(s for s, other in self.ports[owner] if other == peer)

    def cohort(self, shot, clock_word):
        """Sharp stocks and primary flux of one shot, with the clock pair in the named word."""
        stocks = [single_label(self.seed, shot, owner) if load == 1 else electric.SHARP_STOCKS[load]
                  for owner, load in enumerate(self.loads)]
        flux = {}
        for a, b in self.strict:
            double, vacancy = (a, b) if self.loads[a] == 2 else (b, a)
            moved = clock_word if (a, b) == CLOCK else self.primary(double, shot)[self.slot(double, vacancy)] == 3
            stocks[double], stocks[vacancy] = (UP, DOWN) if moved else (DOWN, UP)
            if moved:
                flux[double, vacancy] = 3
        return stocks, electric.ElectricField(self.seams, flux)

    def check_archive(self):
        """Shot 0 of the registered readers has to equal the archived electric rows of every owner."""
        stocks, field = self.cohort(0, self.primary(1, 0)[self.slot(1, 66)] == 3)
        for owner, load in enumerate(self.loads):
            row = [int(x) for x in self.archived[owner]]
            home = charge(single_label(self.seed, 0, owner)) if load == 1 else charge(electric.SHARP_STOCKS[load])
            if row[5:7] != [home, charge(stocks[owner])]:
                raise ValueError(f"Archived charges of owner {owner} differ")
            enrolled, reading = dict(self.ports[owner]), self.primary(owner, 0)
            for slot in range(3):
                expected = field.read(owner, enrolled[slot]) if slot in enrolled else -128
                if row[slot] != expected or (slot in enrolled and reading[slot] != expected):
                    raise ValueError(f"Archived primary flux of owner {owner} differs")
        # Every acquired booking: the electric row of both ends holds the slot, the outward reading after the
        # idle exchange and the restored reading after its inverse.
        sources = [owner for owner in range(len(self.loads)) if self.rows[owner][22] == ACQUIRED]
        for source in sources:
            slot = int(self.rows[source][23])
            receiver, back = int(self.graph[source, slot]), int(self.reverse[source, slot])
            for owner, peer, own in ((source, receiver, slot), (receiver, source, back)):
                rest = field.read(owner, peer)
                moved = rest + charge(stocks[peer]) - charge(stocks[owner])
                if [int(x) for x in self.archived[owner][[3, 4, 7]]] != [moved, rest, own]:
                    raise ValueError(f"Archived booking of owner {owner} differs")
        booked = [owner for owner, row in enumerate(self.archived) if int(row[7]) != -128]
        if len(booked) != 2 * len(sources) or any([int(x) for x in row[[3, 4]]] != [-128, -128]
                                                   for owner, row in enumerate(self.archived) if owner not in booked):
            raise ValueError("An electric row holds a booking that the material rows do not")
        # On the clock face the one acquired booking runs from owner 67 to owner 64, whose own proposal lost.
        face = {owner: int(self.rows[owner][22]) for owner in CLOCK_FACE}
        if ([o for o, status in face.items() if status == ACQUIRED] != [67] or face[64] != LOST
                or int(self.graph[67, self.rows[67][23]]) != 64 or [int(x) for x in self.archived[64][3:5]] != [-1, 0]):
            raise ValueError("The registered booking on the clock face differs")
        return {"owners": len(self.loads), "acquired_bookings": len(sources)}

    def energy(self, field):
        """The declared link energy of the clock circuit at coupling one: the sum of E^2/18 over the seams."""
        return sum((Fraction(field.read(*seam) ** 2, 18) for seam in self.seams), Fraction(0))


def exchange(stocks, field, a, b):
    """One booked full exchange of the registered law, with its receipt."""
    before = stocks[a], stocks[b]
    prior = field.read(a, b)
    term = electric.swap_term(*before, prior)
    field.apply_term(a, b, term)
    stocks[a], stocks[b] = term.left, term.right
    return {"seam": [a, b], "stocks_before": list(before), "stocks_after": [term.left, term.right],
            "charge_entering_first_thirds": charge(term.left) - charge(before[0]), "outward_before": str(prior),
            "outward_after": str(term.flux), "peer_reads": str(field.read(b, a))}


def carried(word, stocks):
    """Net charge that a word carries into the first owner of each seam it uses, from the routes of the stocks.

    Each stock is followed by the owner it started at. A stock that moves from b to a adds its charge to the
    outward reading of a toward b. The law's ledger has to equal this sum for every word.
    """
    at = {owner: owner for step in word for owner in step}      # which starting stock an owner holds
    total = {}
    for a, b in word:
        seam, sign = ((a, b), 1) if a < b else ((b, a), -1)
        total[seam] = total.get(seam, 0) + sign * (charge(stocks[at[b]]) - charge(stocks[at[a]]))
        at[a], at[b] = at[b], at[a]
    return {seam: value for seam, value in total.items() if value}, all(owner == start for owner, start in at.items())


def code(owner_holds_double, link):
    """The two words of the registered strict write at an incoming link, kept word first, read from one end."""
    left, right = (electric.DOUBLE, electric.VACANT) if owner_holds_double else (electric.VACANT, electric.DOUBLE)
    words = {(term.left, term.right, term.flux) for term in electric.repair_terms(left, right, link)}
    return sorted(words, key=lambda word: word[2] != link)


def replay(sphere, name, shot):
    """Both clock words of one arm, in the layout of the Collider's source map."""
    words, states, energies = [], [], []
    for clock_word in (0, 1):
        stocks, field = sphere.cohort(shot, clock_word)
        prior, before, sums = list(stocks), {seam: field.read(*seam) for seam in sphere.seams}, field.divergence()
        ledger, trace = [], [sphere.energy(field)]
        for a, b in WORDS[name]:
            ledger.append(exchange(stocks, field, a, b))
            trace.append(sphere.energy(field))
        if stocks == prior and field.divergence() != sums:
            raise ValueError("A stock-restoring word changed the outward flux sum of an owner")
        changes = [[a, b, str(field.read(a, b) - before[a, b])] for a, b in sphere.seams if field.read(a, b) != before[a, b]]
        words.append({"clock_word": clock_word, "owners_with_changed_stock": [i for i, s in enumerate(stocks) if s != prior[i]],
                      "seam_changes_thirds": changes, "electric_work": str(trace[-1] - trace[0]), "ledger": ledger})
        states.append((stocks, field))
        energies.append(trace)
    mounts = []
    for owner, peer, orientation in ((1, 66, "double_to_vacancy"), (66, 1, "vacancy_to_double")):
        transported = [[stocks[owner], stocks[peer], str(field.read(owner, peer))] for stocks, field in states]
        kept = states[0][1].read(owner, peer)
        compiled = [[left, right, str(flux)] for left, right, flux in code(owner == 1, kept)]
        record = {"owner": owner, "peer": peer, "orientation": orientation, "transported": transported}
        if compiled == transported:
            record.update(bay_code=compiled, outward_link_thirds=int(kept))
        else:
            record.update(bay_code_at_kept_link=compiled,
                          refusal="the transported words are no pair code of any incoming link value")
        mounts.append(record)
    labels = [single_label(sphere.seed, shot, owner) for owner in GATEWAY]
    charges = [charge(label) for label in labels]
    # The difference of the link energies of the two words before the word and after each exchange.
    gap = [str(second - first) for first, second in zip(*energies)]
    return {"arm": name, "shot": shot, "source": {"labels": labels, "charges": charges, "difference": charges[0] - charges[1]},
            "swaps": len(WORDS[name]), "word_energy_gap": gap, "words": words, "mounts": mounts}


def exhaustive():
    """Run each word on every sharp stock word of the six face owners, from the exchange table of the law."""
    left, right, shift = (np.zeros((7, 7), dtype=np.int64) for _ in range(3))
    for a in range(7):
        for b in range(7):
            term = electric.swap_term(a, b, 0)
            # One unit term whose flux shift is the charge entering the first owner at every incoming link value.
            if (term.amplitude, term.collar) != (1, None) or any(
                    electric.swap_term(a, b, f).flux - f != term.flux for f in (-7, Fraction(2, 7), 5)):
                raise ValueError("The booked exchange is not one unit term with a link-independent shift")
            left[a, b], right[a, b], shift[a, b] = term.left, term.right, term.flux
    position = {owner: i for i, owner in enumerate(CLOCK_FACE)}
    cycle = tour(CLOCK_FACE) + [(CLOCK_FACE[-1], CLOCK_FACE[0])]
    start = np.array(list(itertools.product(range(7), repeat=6)), dtype=np.int64)
    thirds = np.array(electric.CHARGE_THIRDS, dtype=np.int64)
    # Expected shift of every seam along the route, in units of the charge difference of two named owners.
    expected = {"gateway_return": (0, GATEWAY), "backtrack": (0, GATEWAY), "clock_face_plus": (1, GATEWAY),
                "clock_face_minus": (-1, GATEWAY), "pair_circuit": (-1, CLOCK)}
    for name, (turn, (first, second)) in expected.items():
        stocks, flux = start.copy(), np.zeros((len(start), len(cycle)), dtype=np.int64)
        for a, b in WORDS[name]:
            i, j = position[a], position[b]
            x, y = stocks[:, i].copy(), stocks[:, j].copy()
            if (a, b) in cycle:
                flux[:, cycle.index((a, b))] += shift[x, y]
            else:
                flux[:, cycle.index((b, a))] -= shift[x, y]
            stocks[:, i], stocks[:, j] = left[x, y], right[x, y]
        wanted = turn * (thirds[start[:, position[first]]] - thirds[start[:, position[second]]])
        if not np.array_equal(stocks, start) or not np.array_equal(flux, np.repeat(wanted[:, None], len(cycle), axis=1)):
            raise ValueError(f"{name}: the closed-transport identity fails")
    return {"sharp_stock_words": len(start), "words": sorted(expected), "checked": len(start) * len(expected)}


def native_faces(graph, reverse):
    """Native faces of a wiring: the orbits of the dart map (a, s) -> (peer, (back + 1) mod 3)."""
    face_of, faces = {}, []
    for a in range(len(graph)):
        for s in range(3):
            dart = (a, s)
            if dart in face_of:
                continue
            orbit = []
            while dart not in face_of:
                face_of[dart] = len(faces)
                orbit.append(dart)
                dart = (int(graph[dart]), (int(reverse[dart]) + 1) % 3)
            faces.append(orbit)
    return face_of, faces


def declared_steps(sphere, changes, steps=8):
    """The part of owner 1's reading toward 66 that a word wrote, under the face step of the declared chart.

    The chart of observer 0 keeps the enrolled seams of its component and joins the native faces across every
    other gateway. A face has the area of its corner count over six. One step is b -= (h/A) circulation on
    every face, then E += h (b_left - b_right) on every seam, the map of construction c2.
    """
    component, frontier = {0}, [0]
    while frontier:
        reached = {peer for owner in frontier for _, peer in sphere.ports[owner]} - component
        component |= reached
        frontier = sorted(reached)
    seam_darts = {(a, s) for a in component for s, _ in sphere.ports[a]}
    face_of, faces = native_faces(sphere.graph, sphere.reverse)
    parent = list(range(len(faces)))

    def find(f):
        while parent[f] != f:
            parent[f] = parent[parent[f]]
            f = parent[f]
        return f

    def across(dart):
        return int(sphere.graph[dart]), int(sphere.reverse[dart])

    for dart, face in face_of.items():
        if dart not in seam_darts:
            parent[find(face)] = find(face_of[across(dart)])
    area, walk = {}, {}
    for dart, face in face_of.items():
        area[find(face)] = area.get(find(face), 0) + Fraction(1, 6)
        if dart in seam_darts:
            walk.setdefault(find(face), []).append(dart)
    reading = {(a, across((a, s))[0]): Fraction(0) for a, s in seam_darts}
    for a, b, value in changes:
        reading[a, b], reading[b, a] = Fraction(value), -Fraction(value)
    magnetic, readings = dict.fromkeys(area, Fraction(0)), [str(reading[CLOCK])]
    for _ in range(steps):
        for face, darts in walk.items():
            magnetic[face] -= STEP / area[face] * sum(reading[a, across((a, s))[0]] for a, s in darts)
        drift = {(a, across((a, s))[0]): STEP * (magnetic[find(face_of[a, s])] - magnetic[find(face_of[across((a, s))])])
                 for a, s in seam_darts}
        reading = {seam: value + drift[seam] for seam, value in reading.items()}
        readings.append(str(reading[CLOCK]))
    return readings


def census(level):
    """The face return through every strict birth seam of one registered sphere, shot 0, on the registered law."""
    archive = RUNS / f"level{level}-seed2026120113.npz"
    registered = next(run for run in json.loads((RUNS / "manifest.json").read_bytes())["runs"] if run["level"] == level)
    if hashlib.sha256(archive.read_bytes()).hexdigest() != registered["archive_sha256"]:
        raise ValueError(f"Level {level}: the archived sphere differs from the run manifest")
    with np.load(archive, allow_pickle=False) as data:
        graph, reverse, rows, archived, seed = (data[name] for name in ("neighbors", "reverse", "primary_rows", "electric", "seed"))
    seed = int(seed)
    ports, loads = native_inputs(graph, reverse, rows)
    enrolled = [dict(row) for row in ports]
    strict = sorted({tuple(sorted((int(a), int(graph[a, s])))) for a, s in zip(*np.nonzero(rows[:, 4:7] >> 4 == 1))})
    face_of, faces = native_faces(graph, reverse)
    stocks, drawn = [single_label(seed, 0, o) if load == 1 else electric.SHARP_STOCKS[load] for o, load in enumerate(loads)], {}
    for a, b in strict:
        double, vacancy = (a, b) if loads[a] == 2 else (b, a)
        moved = (hashlib.sha256(b"reciprocal-seam-electric\0" + pack("<4Q", seed, 0, a, b)).digest()[0] & 1) ^ (double != a)
        drawn[a, b] = double, vacancy, moved
        stocks[double], stocks[vacancy] = (UP, DOWN) if moved else (DOWN, UP)
    if any(int(archived[o][6]) != charge(stock) for o, stock in enumerate(stocks)):
        raise ValueError(f"Level {level}: archived settled charges differ from the registered draws")
    tally = {"level": level, "owners": len(loads), "births": len(strict), "births_with_a_face": 0, "birth_faces_by_size": {},
             "returns": 0, "unequal_charges": 0, "mount_checks": 0, "link_changes_thirds": set()}
    lines, distinct = [], set()
    for p, q in strict:
        double, vacancy, _ = drawn[p, q]
        slot = next(s for s, peer in ports[p] if peer == q)
        around = sorted(f for f in {face_of[p, slot], face_of[q, int(reverse[p, slot])]}
                        if all(s in enrolled[a] for a, s in faces[f]))
        tally["births_with_a_face"] += bool(around)
        for f in around:
            cycle = [a for a, _ in faces[f]]
            size = len(cycle)
            tally["birth_faces_by_size"][str(size)] = tally["birth_faces_by_size"].get(str(size), 0) + 1
            distinct.add(f)
            for j in range(size):
                a, b = sorted((cycle[j], cycle[(j + 1) % size]))
                if {a, b} & {p, q}:
                    continue
                at = cycle.index(a)
                step = -1 if cycle[(at + 1) % size] == b else 1
                route = [cycle[(at + step * k) % size] for k in range(size)]     # the long way from a to b
                word, ring = [(a, b)] + transposition(route), tour(route) + [(b, a)]
                states, changes = [], []
                for clock_word in (0, 1):
                    held = list(stocks)
                    held[double], held[vacancy] = (UP, DOWN) if clock_word else (DOWN, UP)
                    flux = {(d, v): 3 for (x, y), (d, v, moved) in drawn.items()
                            if (clock_word if (x, y) == (p, q) else moved) and tuple(sorted((x, y))) in map(tuple, map(sorted, ring))}
                    field, prior = electric.ElectricField(ring, flux), list(held)
                    start = field.read(p, q)
                    for x, y in word:
                        exchange(held, field, x, y)
                    if held != prior:
                        raise ValueError(f"Level {level}: a stock failed to return")
                    states.append((held, field))
                    changes.append(int(field.read(p, q) - start))
                difference = charge(stocks[a]) - charge(stocks[b])
                sense = 1 if route.index(p) < route.index(q) else -1    # the route passes the clock seam from p to q or back
                if changes[0] != changes[1] or changes[0] != sense * difference:
                    raise ValueError(f"Level {level}: the clock words do not shift by the signed charge difference")
                for owner, peer in ((p, q), (q, p)):
                    transported = [(held[owner], held[peer], field.read(owner, peer)) for held, field in states]
                    if code(loads[owner] == 2, transported[0][2]) != transported:
                        raise ValueError(f"Level {level}: transported words differ from the pair code")
                    tally["mount_checks"] += 1
                tally["returns"] += 1
                tally["unequal_charges"] += bool(difference)
                tally["link_changes_thirds"].add(changes[0])
                lines.append((level, p, q, a, b, size, stocks[a], stocks[b], changes[0]))
    tally["distinct_faces"] = len(distinct)
    tally["link_changes_thirds"] = sorted(tally["link_changes_thirds"])
    tally["rows_sha256"] = hashlib.sha256("\n".join(",".join(map(str, line)) for line in sorted(lines)).encode()).hexdigest()
    return tally


def changed_table(sphere, charges):
    """The face return of shot 0 under another charge table: every stock returns and the link follows the table.

    The exchange rule is the registered one. The control changes the calibration it acts on.
    """
    with calibration(charges):
        arm = replay(sphere, "clock_face_plus", 0)
        identity = exhaustive()["checked"]
    if any(word["owners_with_changed_stock"] for word in arm["words"]) or any("refusal" in m for m in arm["mounts"]):
        raise ValueError("The changed charge table lost a stock or the pair code")
    return {"charge_thirds": list(charges), "source_charge_difference_thirds": arm["source"]["difference"],
            "outward_link_of_owner_1_thirds": arm["mounts"][0]["outward_link_thirds"],
            "closed_transports_checked": identity}


def compare(sphere, recorded):
    """Replay every arm, face step and census sphere and compare them with a record of the Collider."""
    arms = [(arm["arm"], arm["shot"]) for arm in recorded["arms"]]
    replayed = [replay(sphere, name, shot) for name, shot in arms]
    if json.dumps(replayed, sort_keys=True) != json.dumps(recorded["arms"], sort_keys=True):
        raise ValueError("The registered law and the Collider disagree on a source word")
    if (len(sphere.seams), len(sphere.strict)) != (recorded["enrolled_seams"], recorded["strict_seams"]):
        raise ValueError("Seam census differs")
    steps = {arm["arm"]: declared_steps(sphere, arm["words"][0]["seam_changes_thirds"]) for arm in replayed
             if (arm["arm"], arm["shot"]) in (("clock_face_plus", 0), ("other_face_plus", 0))}
    if steps != recorded["declared_face_steps"]["change_of_owner_1_reading_toward_66"]:
        raise ValueError("The declared face step differs from the Collider record")
    spheres = [census(level) for level in (1, 2, 3, 4)]
    if json.dumps(spheres, sort_keys=True) != json.dumps(recorded["census"]["spheres"], sort_keys=True):
        raise ValueError("The registered law and the Collider disagree on the census of face returns")
    return replayed, steps, spheres


def run():
    blob = (HERE / "source-map.json").read_bytes()
    sphere = Sphere()
    archive = sphere.check_archive()
    replayed, steps, spheres = compare(sphere, loads(blob))
    return {"schema": "oph.row27.source-written-clock.law-replay.v1",
            "input_sha256": {"source-map.json": hashlib.sha256(blob).hexdigest(),
                             **{f"level{level}-seed2026120113.npz": hashlib.sha256(
                                 (RUNS / f"level{level}-seed2026120113.npz").read_bytes()).hexdigest() for level in (1, 2, 3, 4)}},
            "archived_owners_reproduced": archive["owners"], "archived_bookings_reproduced": archive["acquired_bookings"],
            "booking_on_the_clock_face": {"source": 67, "receiver": 64},
            "arms_equal_to_collider": len(replayed),
            "exchange_steps_equal_to_collider": sum(len(w["ledger"]) for arm in replayed for w in arm["words"]),
            "declared_face_steps_equal_to_collider": sum(len(v) - 1 for v in steps.values()),
            "census_returns_equal_to_collider": sum(s["returns"] for s in spheres),
            "census_mount_checks_equal_to_collider": sum(s["mount_checks"] for s in spheres),
            "closed_transport": exhaustive(),
            "changed_charge_tables": [changed_table(sphere, charges) for charges in CHANGED_TABLES]}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run()
    receipt = HERE / "law-replay.json"
    if args.write:
        receipt.write_bytes((json.dumps(result, indent=1) + "\n").encode())
    elif not matches(receipt, result):
        raise SystemExit("The law replay differs from its stored receipt")
    print(f"{result['arms_equal_to_collider']} arms and {result['exchange_steps_equal_to_collider']} exchange steps equal "
          f"the Collider record; {result['closed_transport']['checked']} closed transports checked")
