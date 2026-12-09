"""Replay the released-stock benches on the registered Python law and derive their exact leading coefficients."""

import argparse
import hashlib
import json
from fractions import Fraction as Q
from itertools import pairwise
from math import comb
from pathlib import Path

import mpmath as mp
import numpy as np

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, DOUBLE, VACANT, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from tools.strict_json import load

HERE = Path(__file__).resolve().parent
CAMERA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
WEAK_UP, WEAK_DOWN = 4, 5
TOLERANCE = 1e-12
EXPECTED_WORDS = {"held": 33, "released": 660, "shutter": 20, "mirror": 33, "half_load": 33, "station_check": 33,
                  "planted_tail": 33}
# Terms that the controller inserts on the held booking, outside the declared form: the first station from which the
# step 35/(2 j^2) of station j to j+1 counts, and whether the term counts only while an upper single sits at the
# contact home. The station check is the same for every source word; the planted tail couples the contact home to the
# stations beyond its contact.
PLANTED = {"station_check": (1, False), "planted_tail": (2, True)}


def fraction(text):
    return Q(str(text))


def dump(value, depth=0):
    """JSON with one line for every list that holds no object."""
    def flat(item):
        return not isinstance(item, dict) and (not isinstance(item, list) or all(flat(x) for x in item))
    pad = " " * (depth + 1)
    if isinstance(value, dict) and value:
        body = ",\n".join(f"{pad}{json.dumps(k)}: {dump(v, depth + 1).rstrip()}" for k, v in value.items())
        text = "{\n" + body + "\n" + " " * depth + "}"
    elif isinstance(value, list) and value and not flat(value):
        text = "[\n" + ",\n".join(pad + dump(v, depth + 1).rstrip() for v in value) + "\n" + " " * depth + "]"
    else:
        text = json.dumps(value, allow_nan=False)
    return text + "\n" if depth == 0 else text


def amplitude(text):
    """A rational, or a rational times i written with a leading i."""
    return complex(0, fraction(text.replace("i", "1", 1))) if text.startswith("i") else complex(fraction(text))


def exact_amplitude(text):
    return (Q(0), fraction(text.replace("i", "1", 1))) if text.startswith("i") else (fraction(text), Q(0))


class Law:
    """The declared material generator on booked contacts, with the registered exchange of `electric.py`."""

    def __init__(self, source):
        self.edges = [tuple(edge) for edge in source["wiring"]["contacts"]]
        self.owners = list(source["wiring"]["owners"])
        if (self.edges != sorted(set(self.edges)) or any(a >= b for a, b in self.edges)
                or sorted({u for edge in self.edges for u in edge}) != self.owners):
            raise ValueError("The wiring of the source map is not a sorted list of enrolled contacts")
        self.slot = {edge: i for i, edge in enumerate(self.edges)}

    @staticmethod
    def key(word):
        stocks, flux = word
        return json.dumps([[list(pair) for pair in stocks], list(flux)], separators=(",", ":"))

    def neighbours(self, owner):
        return sorted(b if a == owner else a for a, b in self.edges if owner in (a, b))

    def incident(self, owners):
        return sorted({edge for edge in self.edges if edge[0] in owners or edge[1] in owners})

    def exchange(self, word, a, b):
        """One booked exchange on the seam of a < b: the labels swap and the seam keeps the entering charge."""
        stocks, flux = dict(word[0]), list(word[1])
        slot = self.slot[a, b]
        term = swap_term(stocks.get(a, VACANT), stocks.get(b, VACANT), flux[slot])
        if term.amplitude != 1 or term.collar is not None:
            raise ArithmeticError("The registered exchange is one unit term")
        for owner, label in ((a, term.left), (b, term.right)):
            stocks.pop(owner, None)
            if label != VACANT:
                stocks[owner] = label
        flux[slot] = term.flux
        return tuple(sorted(stocks.items())), tuple(flux)

    def column(self, word, live, gain=8, term=None):
        """Twice the column of gain * (load contrast)^2 + (I - S)/2 summed over the live contacts.

        With `term`, the load part is replaced by a function of the two stocks on a contact, equal stocks
        included, common to every contact. The closed form of `leading_formula` is sketched for a symmetric
        function, term(x, y) = term(y, x), on a wiring without triangles, and checked computationally.
        """
        stocks = dict(word[0])
        twice, outcomes = 0, []
        for a, b in live:
            x, y = stocks.get(a, VACANT), stocks.get(b, VACANT)
            if term is not None:
                twice += 2 * term(x, y)
            if x == y:
                continue
            if term is None:
                twice += 2 * gain * ((x == VACANT) != (y == VACANT))
            twice += 1
            outcomes.append(self.exchange(word, a, b))
        return twice, outcomes

    def closure(self, starts, live, expected, gain=8, term=None):
        words, index = [], {}
        for word in starts:
            if word not in index:
                index[word] = len(words)
                words.append(word)
        diagonal, exchanges = [], []
        for word in words:                                   # grows while it is iterated
            twice, outcomes = self.column(word, live, gain, term)
            for other in outcomes:
                if other not in index:
                    index[other] = len(words)
                    words.append(other)
            diagonal.append(twice)
            exchanges.append(sorted(index[other] for other in outcomes))
        if len(words) != expected:
            raise ArithmeticError(f"The booked contacts reach {len(words)} words where {expected} were declared")
        for i, row in enumerate(exchanges):
            if len(set(row)) != len(row) or any(i not in exchanges[j] for j in row):
                raise ArithmeticError("An exchange has no inverse")
        keys = [self.key(word) for word in words]
        lines = sorted(f"{keys[i]}|{diagonal[i]}|{';'.join(sorted(keys[j] for j in exchanges[i]))}" for i in range(len(words)))
        return {"words": words, "index": index, "diagonal": diagonal, "exchanges": exchanges,
                "digest": hashlib.sha256("\n".join(lines).encode()).hexdigest()}


def herald(law, source):
    """The vacancy-double birth, the transfer of the lower charge and the four homes of its neutral partner."""
    birth, lower, home = source["birth_home"], source["lower_charge"], source["neutral_home"]
    stocks = {birth: DOUBLE, **{owner: label for label, owner in enumerate(source["donors"], 1)}}
    flux = [0] * len(law.edges)
    chain = [birth, *source["donors"]]
    for i, (left, right) in enumerate(pairwise(chain)):
        flux[law.slot[min(left, right), max(left, right)]] = (i - 3) * (1 if left < right else -1)
    a, b = min(birth, home), max(birth, home)
    labels = (stocks.get(a, VACANT), stocks.get(b, VACANT))
    want = (WEAK_DOWN, WEAK_UP) if a == birth else (WEAK_UP, WEAK_DOWN)
    born = [term for term in repair_terms(*labels, flux[law.slot[a, b]])
            if (term.left, term.right) == want and term.collar[0] == 0]
    if len(born) != 1 or born[0].amplitude != Q(-1, 2) or born[0].flux != 0 or born[0].collar != (0, 2):
        raise ArithmeticError("The registered birth has a different lower-charge branch")
    stocks[a], stocks[b] = born[0].left, born[0].right
    flux[law.slot[a, b]] = born[0].flux
    word = law.exchange((tuple(sorted(stocks.items())), tuple(flux)), min(birth, lower), max(birth, lower))
    words = []
    for destination in source["neutral_basis"]:
        moved = word if destination == home else law.exchange(word, min(home, destination), max(home, destination))
        labels = dict(moved[0])
        if labels.get(lower) != WEAK_DOWN or labels.get(destination) != WEAK_UP or sorted(labels.values()) != [1, 2, 3, 4, 5]:
            raise ArithmeticError("An opening word holds different stocks")
        # Every home encloses the charge of its stock.
        for owner in law.owners:
            enclosed = sum(moved[1][law.slot[edge]] * (1 if edge[0] == owner else -1) for edge in law.edges if owner in edge)
            if enclosed != CHARGE_THIRDS[labels.get(owner, VACANT)]:
                raise ArithmeticError("A home encloses a different charge")
        words.append(moved)
    return words


def place(word, owner):
    """The controller places a second upper single on a vacant guide home. It is neutral: no seam changes."""
    stocks = dict(word[0])
    if owner in stocks:
        raise ValueError("The guide home is occupied")
    stocks[owner] = WEAK_UP
    return tuple(sorted(stocks.items())), word[1]


def bench(law, source, opening, name, term=None):
    spec = source["benches"][name]
    guide = spec["guide"]
    live = [tuple(edge) for edge in spec["live"]]
    if any(edge not in law.slot for edge in live):
        raise ValueError("A booked contact is not enrolled")
    starts = [place(word, owner) for word in opening for owner in guide[:4]]
    made = law.closure(starts, live, EXPECTED_WORDS[name], spec["load_gain"], term)
    planted, gate = [Q(0)] * len(guide), None
    if name in PLANTED:
        first, gated = PLANTED[name]
        step = fraction(source["planted_step"])
        planted = [sum((step / j ** 2 for j in range(first, m + 1)), Q(0)) for m in range(len(guide))]
        gate = source["contact_home"] if gated else None
        record = source["planted"][name]
        if ((record["first_step"], record["gate"]) != (first, gate)
                or any(abs(float(v) - w) > TOLERANCE for v, w in zip(planted, record["potential"], strict=True))):
            raise ArithmeticError(f"{name}: the acquisition plants a different term")
    upper = [[dict(word[0]).get(owner) == WEAK_UP for owner in guide] for word in made["words"]]
    counted = [gate is None or dict(word[0]).get(gate) == WEAK_UP for word in made["words"]]
    twice = [Q(d) + 2 * on * sum(v for v, here in zip(planted, row, strict=True) if here)
             for d, row, on in zip(made["diagonal"], upper, counted, strict=True)]
    start = [[made["index"][place(word, owner)] for owner in guide[:4]] for word in opening]
    return {**made, "name": name, "guide": guide, "twice": twice, "upper": upper, "start": start, "live": live,
            "electric": [sum(v * v for v in word[1]) for word in made["words"]]}


def leading_formula(law, word, live, guide, packet, gain=8, term=None, phase=1):
    """Closed form of the second derivative at release on one sharp source word (a sketch, checked computationally).

    H is a sum over the live contacts of a common symmetric diagonal function of the two stocks plus (I - S)/2, on
    a wiring without triangles. With w_k and w_k+1 the words that hold the released stock at the two stations, E
    their diagonal energies and N the inward reading, -<[H, [H, N]]> on the release of amplitudes
    (1, phase)/sqrt(2) is

        phase * (E(w_k+1) - E(w_k)) + (1/4) sum over j, and over the station contacts c other than the
        release contact, of N(S_c w_j) - N(w_j).

    Only the diagonal terms of the contacts of the two stations differ between w_k and w_k+1, and S_c changes N
    only across a contact of a station. The leading coefficient is therefore a function of the stocks at the homes
    that share a live contact with a station, and of nothing else in the word. The sketch covers the diagonal of
    the operator on the opening words; `check_closed_form` checks it, and the vanishing of the elements between two
    opening words, against the exact operator.
    """
    stations = guide[packet - 1], guide[packet]
    release = (min(stations), max(stations))
    words = [place(word, owner) for owner in stations]

    def inward(state):
        labels = dict(state[0])
        return (labels.get(stations[0]) == WEAK_UP) - (labels.get(stations[1]) == WEAK_UP)
    energy = [Q(law.column(state, live, gain, term)[0], 2) for state in words]
    total = phase * (energy[1] - energy[0])
    for state in words:
        labels = dict(state[0])
        for a, b in live:
            if (a, b) == release or not {a, b} & set(stations) or labels.get(a, VACANT) == labels.get(b, VACANT):
                continue
            total += Q(inward(law.exchange(state, a, b)) - inward(state), 4)
    return total


def apply(made, vector):
    """H applied to a sparse rational vector."""
    out = {}
    for i, value in vector.items():
        out[i] = out.get(i, 0) + made["twice"][i] * value / 2
        for j in made["exchanges"][i]:
            out[j] = out.get(j, 0) - value / 2
    return {i: v for i, v in out.items() if v}


def derivative(made, packet, order, phase=1):
    """The exact `order`-th action derivative at release of the inward reading n(k) - n(k+1), as a 4 x 4 matrix
    on the opening words. The release has amplitudes 1 and `phase` on guide homes k and k+1: +1 is the
    symmetric release of the experiment, -1 the release of opposite amplitudes.

    For even order m it is (-1)^(m/2) sum_j (-1)^(m-j) C(m, j) <H^j w_a| N |H^(m-j) w_b> / 2.
    """
    if order % 2:
        raise ValueError("Odd derivatives vanish on these real packets")
    powers = []
    for row in made["start"]:
        vector = {row[packet - 1]: Q(1), row[packet]: Q(phase)}
        chain = [vector]
        for _ in range(order):
            chain.append(apply(made, chain[-1]))
        powers.append(chain)
    sign = [int(row[packet - 1]) - int(row[packet]) for row in made["upper"]]
    matrix = []
    for left in powers:
        matrix.append([])
        for right in powers:
            total = Q(0)
            for j in range(order + 1):
                dot = sum(value * sign[i] * right[order - j].get(i, 0) for i, value in left[j].items())
                total += (-1) ** (order - j) * comb(order, j) * dot
            matrix[-1].append((-1) ** (order // 2) * total / 2)
    return matrix


def complete_release(law, source, opening, packet):
    """The second derivative at release with every enrolled contact of an occupied home live.

    Under this booking the opening words carry the complete source energy. The reachable words do not close,
    so the derivative is taken from two applications of H to the symmetric release, word by word.
    """
    whole = set(source["wiring"]["homes_with_every_contact"])
    guide = source["guide"]

    def advance(vector):
        out = {}
        for word, value in vector.items():
            homes = {owner for owner, _ in word[0]}
            if not homes <= whole:
                raise ArithmeticError("A stock left the homes whose contacts are complete")
            twice, outcomes = law.column(word, law.incident(homes))
            out[word] = out.get(word, 0) + Q(twice, 2) * value
            for other in outcomes:
                out[other] = out.get(other, 0) - value / 2
        return out
    chains = []
    for word in opening:
        start = {place(word, guide[packet - 1]): Q(1), place(word, guide[packet]): Q(1)}
        once = advance(start)
        chains.append((start, once, advance(once)))

    def sign(word):
        labels = dict(word[0])
        return (labels.get(guide[packet - 1]) == WEAK_UP) - (labels.get(guide[packet]) == WEAK_UP)

    def dot(left, right):
        return sum(value * sign(word) * right.get(word, 0) for word, value in left.items())
    return [[-(dot(a[0], b[2]) - 2 * dot(a[1], b[1]) + dot(a[2], b[0])) / 2 for b in chains] for a in chains]


def source_energy(law, source, opening):
    """Diagonal energy of the four opening words, without the released stock, under each booking."""
    line = source["benches"]["held"]["live"]
    chamber = source["chamber"]["contacts"]
    bookings = {"held": line, "chamber": chamber, "released": [*chamber, *line]}
    table = {name: [law.column(word, [tuple(edge) for edge in live])[0] for word in opening] for name, live in bookings.items()}
    table["complete"] = [law.column(word, law.incident({owner for owner, _ in word[0]}))[0] for word in opening]
    if table != source["source_energy_twice_under_booking"]:
        raise ArithmeticError("The bookings carry different source energies from the Collider")
    return {name: [text(Q(v, 2)) for v in row] for name, row in table.items()}


def dense(made):
    h = np.diag([float(v) / 2 for v in made["twice"]])
    for i, row in enumerate(made["exchanges"]):
        h[row, i] = -0.5
    if not np.array_equal(h, h.T):
        raise ArithmeticError("The generator is not symmetric")
    return h


class Propagator:
    """Spectral propagation of the symmetric packets, independent of the Taylor segments of the acquisition."""

    def __init__(self, made):
        self.made = made
        self.energy, self.modes = np.linalg.eigh(dense(made))
        self.upper = np.array(made["upper"], dtype=float)

    def waves(self, packet, action):
        size = len(self.made["words"])
        start = np.zeros((size, 4))
        for a, row in enumerate(self.made["start"]):
            start[[row[packet - 1], row[packet]], a] = np.sqrt(0.5)
        return self.modes @ (np.exp(-1j * float(action) * self.energy)[:, None] * (self.modes.T @ start))

    def stations(self, packet, action):
        waves = self.waves(packet, action)
        return [[float(np.sum(self.upper[:, m] * np.abs(waves[:, a]) ** 2)) for a in range(4)] for m in range(5)]

    def inward(self, packet, action):
        waves = self.waves(packet, action)
        weight = self.upper[:, packet - 1] - self.upper[:, packet]
        return waves.conj().T @ (weight[:, None] * waves)

    def patterns(self, packet, action):
        """For each pattern of upper singles on the five stations, its 4 x 4 effect on the opening words."""
        waves = self.waves(packet, action)
        masks = (self.upper @ (2 ** np.arange(5))).astype(int)
        return {int(mask): waves[masks == mask].conj().T @ waves[masks == mask] for mask in np.unique(masks)}


def density(mixture):
    rho = np.zeros((4, 4), dtype=complex)
    for part in mixture:
        psi = np.array([amplitude(text) for text in part["amplitudes"]])
        rho += float(fraction(part["weight"])) * np.outer(psi, psi.conj())
    return rho


def exact_quadratic(mixture, matrix):
    """tr(rho M) for a real symmetric rational M and rational mixtures of words with rational or i-rational amplitudes."""
    total, norm = Q(0), Q(0)
    for part in mixture:
        weight = fraction(part["weight"])
        psi = [exact_amplitude(text) for text in part["amplitudes"]]
        norm += weight * sum(re * re + im * im for re, im in psi)
        total += weight * sum(matrix[i][j] * (psi[i][0] * psi[j][0] + psi[i][1] * psi[j][1])
                              for i in range(4) for j in range(4))
    if norm != 1:
        raise ValueError("A cohort is not normalized")
    return total


def check_camera(path, source):
    """Optional: the wiring of the source map against the camera of the release."""
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != CAMERA:
        raise ValueError("The camera differs from the Level 202 face release")
    rows = {row[0]: row for row in json.loads(raw)["nodes"]}
    inner = {*source["chamber_sites"], *source["donors"], *source["guide"], *source["mirror_guide"]}
    whole = set(source["wiring"]["homes_with_every_contact"])
    if not inner <= whole:
        raise ValueError("A home of the source or of a guide lacks a contact")
    inner = whole
    contacts = set()
    for owner in inner:
        row = rows[owner]
        for slot, (peer, back, word) in enumerate(zip(row[4], row[5], row[6], strict=True)):
            if peer is None or word >> 4 == 3:
                continue
            other = rows[peer]
            if (other[4][back], other[5][back]) != (owner, slot) or other[6][back] >> 4 == 3:
                raise ValueError("Camera records disagree on a reciprocal contact")
            contacts.add((min(owner, peer), max(owner, peer)))
    if sorted(contacts) != [tuple(edge) for edge in source["wiring"]["contacts"]]:
        raise ValueError("The source map holds a different wiring")


def text(value):
    return str(Q(value))


def mirror_records(law, source, opening, chamber, energy):
    """The exterior records of the passive weighing cannot tell the contact home from the mirror home.

    The two homes are leaves of the neutral home in the six-contact chamber. Exchanging them fixes the chamber
    generator, the accepted endings of both charge stations and the complete source energy, and it exchanges
    the two side words. The charge records of both stations at every action, and every function of them,
    therefore agree on a preparation and its mirror image. Each clock hand is booked on one contact of the
    lower charge and a side receiver, which no home of the neutral member touches.
    """
    lower, contact, mirror = source["lower_charge"], source["contact_home"], source["mirror_contact_home"]
    swap = {contact: mirror, mirror: contact}
    place_of = {}
    for i, word in enumerate(chamber["words"]):
        labels = {label: owner for owner, label in word[0]}
        place_of[labels[WEAK_DOWN], labels[WEAK_UP]] = i
    if len(place_of) != 42:
        raise ArithmeticError("A pair of positions has two electric dressings")
    image = {i: place_of[swap.get(a, a), swap.get(b, b)] for (a, b), i in place_of.items()}
    for i, j in image.items():
        if (chamber["diagonal"][i] != chamber["diagonal"][j]
                or sorted(image[k] for k in chamber["exchanges"][i]) != chamber["exchanges"][j]):
            raise ArithmeticError("The mirror exchange changes the chamber generator")
    receivers = [owner for owner in law.neighbours(lower) if owner != source["birth_home"]]
    for receiver in receivers:
        accepted = {i for (a, _), i in place_of.items() if a == receiver}
        if len(accepted) != 6 or {image[i] for i in accepted} != accepted:
            raise ArithmeticError("The mirror exchange changes a charge station")
    code = [chamber["index"][word] for word in opening]
    order = [0, 3, 2, 1]
    if [image[i] for i in code] != [code[j] for j in order] or [[energy[i][j] for j in order] for i in order] != energy:
        raise ArithmeticError("The mirror exchange changes the opening words or the source energy")
    hands = []
    for receiver in receivers:
        seam = (min(lower, receiver), max(lower, receiver))
        columns = [law.column(word, [seam]) for word in opening]
        after = {law.column(word, [seam])[1][0][1][law.slot[seam]] for word in opening}
        if {twice for twice, _ in columns} != {17} or len(after) != 1:
            raise ArithmeticError("A clock hand depends on the home of the neutral member")
        hands.append(receiver)
    return {"mirror_homes": [contact, mirror], "charge_stations": receivers, "clock_hands_at": hands,
            "chamber_words": 42, "accepted_endings_per_station": 6}


def check_triangle_free(law):
    """The closed form of the leading coefficient uses that no three homes of the wiring are mutual neighbours."""
    if any(set(law.neighbours(a)) & set(law.neighbours(b)) for a, b in law.edges):
        raise ArithmeticError("The wiring holds a triangle")


def check_closed_form(law, made, gain, opening, second):
    """The closed form of `leading_formula` against the exact second derivative of one bench at every release."""
    for k, matrix in second.items():
        closed = [leading_formula(law, word, made["live"], made["guide"], int(k), gain) for word in opening]
        if closed != [matrix[i][i] for i in range(4)] or any(matrix[i][j] for i in range(4) for j in range(4) if i != j):
            raise ArithmeticError(f"{made['name']}: the closed form of the leading coefficient fails")


def check_planted(report, a_contact, step, packets):
    """The two planted terms against their exact leading coefficients at every release.

    The station check adds step / k^2 to every opening word, so the standard step keeps its registered
    coefficients. The planted tail moves the contact word alone: the standard step reads 35/2, 35/8 and 35/18.
    """
    for k in packets:
        check, registered = report["station_check"]["second_derivative"][str(k)], report["held"]["second_derivative"][str(k)]
        if any(Q(check[i][j]) - Q(registered[i][j]) != (step / k ** 2 if i == j else 0) for i in range(4) for j in range(4)):
            raise ArithmeticError("The station check reads a different on-site step")
        tail = report["planted_tail"]["second_derivative"][str(k)]
        if tail != [[text(step / k ** 2 if i == j == a_contact else 0) for j in range(4)] for i in range(4)]:
            raise ArithmeticError("The planted tail is read differently")


def check_held_blocks(held, contact, a_contact):
    """Held source: a home other than the contact home leaves the guide generator unchanged, entry by entry.

    The three opening words that keep the contact home vacant therefore give one record at every action. Returns
    the indices of those three words.
    """
    def block(a):
        seen, todo = set(), list(held["start"][a])
        while todo:
            i = todo.pop()
            if i not in seen:
                seen.add(i)
                todo.extend(held["exchanges"][i])
        line = [contact, *held["guide"]]
        label = {i: tuple(owner for owner in line if dict(held["words"][i][0]).get(owner) == WEAK_UP) for i in seen}
        return {label[i]: (held["twice"][i], sorted(label[j] for j in held["exchanges"][i])) for i in seen}
    vacant = [a for a in range(4) if a != a_contact]
    if any(block(a) != block(vacant[0]) for a in vacant) or len(block(vacant[0])) != 6 or len(block(a_contact)) != 15:
        raise ArithmeticError("An opening word away from the contact home changes the guide generator")
    return vacant


def check_cohort_records(held, key, stored):
    """Every reader and withheld record, recomputed from its setting on the held bench, within the tolerance."""
    propagate = Propagator(held)
    names = {row["id"]: row for row in key["records"]}
    if sorted(names) != sorted(row["id"] for row in stored):
        raise ValueError("Records and setting key differ")
    cache, gap = {}, 0.0
    for row in stored:
        setting = names[row["id"]]
        where = setting["packet"], setting["action"]
        if where not in cache:
            cache[where] = propagate.patterns(setting["packet"], fraction(setting["action"]))
        rho = density(key["cohorts"][setting["name"]]["mixture"])
        for mask, effect in cache[where].items():
            gap = max(gap, abs(float(np.real(np.trace(rho @ effect))) - row["outcomes"][format(mask, "05b")]))
    if gap > TOLERANCE:
        raise ArithmeticError(f"A cohort record differs from the registered law by {gap}")


def source_alone(law, source, opening, actions):
    """The held guide without the released stock: the inward reading of the first release on the contact word.

    The bridge is live with the source held, so the neutral member at the contact home crosses onto the guide and
    the stations count it. The six words are propagated exactly in the generator at 40 digits.
    """
    word = opening[source["neutral_basis"].index(source["contact_home"])]
    made = law.closure([word], [tuple(edge) for edge in source["benches"]["held"]["live"]], 6)
    guide = source["guide"]
    sign = [(dict(w[0]).get(guide[0]) == WEAK_UP) - (dict(w[0]).get(guide[1]) == WEAK_UP) for w in made["words"]]
    out = {}
    with mp.workdps(40):
        size = len(made["words"])
        h = mp.matrix(size, size)
        for i, twice in enumerate(made["diagonal"]):
            h[i, i] = mp.mpf(twice) / 2
            for j in made["exchanges"][i]:
                h[j, i] = mp.mpf(-1) / 2
        for action in actions:
            value = fraction(action)
            u = mp.expm(h * (-1j * mp.mpf(value.numerator) / value.denominator))
            out[action] = mp.nstr(sum(sign[i] * abs(u[i, 0]) ** 2 for i in range(size)), 10)
    return out


def run(camera=None):
    source, transcripts, key = (load(HERE / name) for name in ("source-map.json", "transcripts.json", "setting-key.json"))
    if camera is not None:
        check_camera(camera, source)
    law = Law(source)
    check_triangle_free(law)
    like = swap_term(WEAK_UP, WEAK_UP, 0)
    if (like.left, like.right, like.flux, like.amplitude) != (WEAK_UP, WEAK_UP, 0, 1):
        raise ArithmeticError("The registered exchange of two like stocks is the identity term")
    opening = herald(law, source)
    collider_words = [(tuple(tuple(pair) for pair in word["stocks"]), tuple(word["flux"])) for word in source["opening_words"]]
    if opening != collider_words or sum(v * v for v in opening[0][1]) != source["electric_thirds_squared"]:
        raise ArithmeticError("The registered law prepares different opening words from the Collider")

    # The complete material generator of the five stocks, on every enrolled contact that touches one of them.
    complete = []
    for word in opening:
        twice, outcomes = law.column(word, law.incident({owner for owner, _ in word[0]}))
        complete.append([Q(twice * (other == word) - outcomes.count(other), 2) for other in opening])
    energy = [[complete[j][i] for j in range(4)] for i in range(4)]
    if [[int(2 * v) for v in row] for row in energy] != source["full_material_twice"]:
        raise ArithmeticError("The complete source energy differs from the Collider")
    chamber = law.closure([opening[0]], [tuple(edge) for edge in source["chamber"]["contacts"]], 42)
    if chamber["digest"] != source["chamber"]["columns_sha256"]:
        raise ArithmeticError("The six-contact chamber differs from the Collider")

    basis, contact, mirror = source["neutral_basis"], source["contact_home"], source["mirror_contact_home"]
    a_contact, a_mirror = basis.index(contact), basis.index(mirror)
    exterior = mirror_records(law, source, opening, chamber, energy)
    benches, report = {}, {}
    worst = 0.0
    for name in source["benches"]:
        made = bench(law, source, opening, name)
        spec = source["benches"][name]
        # A planted term changes the diagonal alone: its exchange graph is that of the held bench.
        if made["digest"] != spec["columns_sha256"] or [min(made["electric"]), max(made["electric"])] != spec["electric_thirds_squared"]:
            raise ArithmeticError(f"{name}: the registered law reaches different words from the Collider")
        benches[name] = made
        second = {str(k): derivative(made, k, 2) for k in source["packets"]}
        if name not in PLANTED:
            check_closed_form(law, made, spec["load_gain"], opening, second)
        report[name] = {"words": len(made["words"]), "columns_sha256": made["digest"],
                        "second_derivative": {k: [[text(v) for v in row] for row in m] for k, m in second.items()}}
        propagate = Propagator(made)
        for packet in source["packets"]:
            for action in source["actions"]:
                stored = transcripts[name][str(packet)][action]
                stations = propagate.stations(packet, fraction(action))
                inward = propagate.inward(packet, fraction(action))
                worst = max(worst, float(np.max(np.abs(np.array(stations) - np.array(stored["stations"])))),
                            float(np.max(np.abs(inward - np.array([[complex(*z) for z in row] for row in stored["inward"]])))))
    if worst > TOLERANCE:
        raise ArithmeticError(f"Spectral and Taylor propagation differ by {worst}")

    held = benches["held"]
    vacant = check_held_blocks(held, contact, a_contact)

    # Leading coefficients. The second derivative at release is 35/2 on the contact home and zero elsewhere,
    # with the source held or released, and zero at the second and third release.
    def projector(index, value):
        return [[text(value if (i, j) == (index, index) else 0) for j in range(4)] for i in range(4)]
    expected = {"held": (a_contact, Q(35, 2)), "released": (a_contact, Q(35, 2)), "mirror": (a_mirror, Q(35, 2)),
                "half_load": (a_contact, Q(19, 2))}
    for name, (index, value) in expected.items():
        if (report[name]["second_derivative"]["1"] != projector(index, value)
                or any(report[name]["second_derivative"][k] != projector(0, 0) for k in ("2", "3"))):
            raise ArithmeticError(f"{name}: the leading coefficient changed")
    step = fraction(source["planted_step"])
    for k in source["packets"]:
        shutter = report["shutter"]["second_derivative"][str(k)]
        want = Q(35, 4) if k == 1 else Q(0)                 # the closed bridge is a wall at the first station
        if shutter != [[text(want if i == j else 0) for j in range(4)] for i in range(4)]:
            raise ArithmeticError("The shuttered guide distinguishes the opening words")
    check_planted(report, a_contact, step, source["packets"])
    fourth = derivative(held, 2, 4)
    whole = {str(k): complete_release(law, source, opening, k) for k in source["packets"]}
    if {k: [[float(v) for v in row] for row in m] for k, m in whole.items()} != source["complete_release_second_derivative"]:
        raise ArithmeticError("The complete release differs from the Collider")
    if whole["1"] != [[Q(35, 2) * (i == j == a_contact) for j in range(4)] for i in range(4)] or any(
            v for k in ("2", "3") for row in whole[k] for v in row):
        raise ArithmeticError("The complete release changes the leading coefficient")
    opposite = derivative(held, 1, 2, phase=-1)
    for k in source["packets"]:
        closed = [leading_formula(law, word, law.incident({owner for owner, _ in place(word, source["guide"][k - 1])[0]}
                                                         | {source["guide"][k]}), source["guide"], k) for word in opening]
        if closed != [whole[str(k)][i][i] for i in range(4)]:
            raise ArithmeticError("The closed form fails on the complete release")
    if [leading_formula(law, word, held["live"], held["guide"], 1, phase=-1) for word in opening] != [opposite[i][i] for i in range(4)]:
        raise ArithmeticError("The closed form fails on the release of opposite amplitudes")
    sixth = derivative(held, 3, 6)

    # Records of the cohorts, recomputed from the setting key, against the acquisition.
    check_cohort_records(held, key, [*load(HERE / "observations.json")["records"], *load(HERE / "withheld.json")["records"]])

    population = [[Q(i == j == a_contact) for j in range(4)] for i in range(4)]
    cohorts = {name: {"weighed_energy": text(exact_quadratic(spec["mixture"], energy)),
                      "contact_population": text(exact_quadratic(spec["mixture"], population))}
               for name, spec in key["cohorts"].items()}
    return {
        "release": source["release"], "run": source["run"], "collider_commit": source["collider_commit"],
        "opening_words_equal_collider": True,
        "neutral_basis": basis, "contact_home": contact,
        "complete_material_energy": [[text(v) for v in row] for row in energy],
        "source_energy_under_booking": source_energy(law, source, opening),
        "complete_release_second_derivative": {k: [[text(v) for v in row] for row in m] for k, m in whole.items()},
        "held_second_derivative_release_of_opposite_amplitudes": [[text(v) for v in row] for row in opposite],
        "chamber_columns_sha256": chamber["digest"],
        "exterior_records_fixed_by_the_mirror_exchange": exterior,
        "benches": report,
        "held_guide_generator": {"equal_for_opening_words": [basis[a] for a in vacant], "words": 6,
                                 "words_with_contact_home_occupied": 15},
        "held_fourth_derivative_second_release": [[text(v) for v in row] for row in fourth],
        "released_fourth_derivative_first_release": [[text(v) for v in row] for row in derivative(benches["released"], 1, 4)],
        "released_fourth_derivative_second_release": [[text(v) for v in row] for row in derivative(benches["released"], 2, 4)],
        "held_sixth_derivative_third_release": [[text(v) for v in row] for row in sixth],
        "placement_work": {owner: [text(Q(v, 2)) for v in row] for owner, row in source["placement_work_twice"].items()},
        "source_alone_inward_first_release": source_alone(law, source, opening, source["actions"]),
        "cohorts": cohorts,
        "spectral_against_taylor_below": TOLERANCE,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--camera", type=Path, help="face.json of the release, to check the wiring of the source map")
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run(args.camera)
    target = HERE / "law-replay.json"
    if args.write:
        target.write_text(dump(result), encoding="utf-8", newline="\n")
    elif args.verify:
        if not matches(target, result):
            raise SystemExit("The law replay differs from its receipt")
    else:
        print(json.dumps(result, indent=1))
