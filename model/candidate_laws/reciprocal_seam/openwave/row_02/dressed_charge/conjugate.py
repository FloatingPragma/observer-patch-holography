"""Compensated weak contacts, reciprocal energy readings and one routed repair."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, LOADS, VACANT, WEAK_DOWN, WEAK_UP
from ....electric import CHARGE_THIRDS, repair_terms, swap_term
from ...row_04.released_phase import WIRING, WIRING_SHA256
from ...row_08.native_channel import HOLES, weak_conjugacy
from ...row_08.radiative_readout import FarMeter
from ...row_30.collective_response import H, PROBE, geometry
from .path_clock import WORDS_SHA256, checked


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "conjugate.json"
ACTIVE = (1557806150, 1557806151, 1557806169, 1557806171)
COLOURS = {1557806192: 1, 1557806904: 1, 1557806856: 2,
           1557806884: 2, 1557806857: 3, 1557806886: 3}
ROUTE = (1557806169, 1557806171, 1557806168, 1557806192, 1557806148, 1557806151)
REFERENCE = (WEAK_UP, WEAK_DOWN, WEAK_DOWN, WEAK_UP)
PAIR = (DOUBLE, WEAK_DOWN, VACANT, WEAK_UP)
SINGLES = (WEAK_DOWN, WEAK_DOWN, WEAK_UP, WEAK_UP)
NEAR = (DOUBLE, VACANT, WEAK_DOWN, WEAK_UP)
REFLECTION = ((1557806148, 1557806168), (1557806150, 1557806169),
              (1557806151, 1557806171), (1557806856, 1557806884),
              (1557806857, 1557806886), (1557806859, 1557806887))


def conjugate(word):
    return tuple(HOLES[x] for x in word)


def stocks(word):
    return COLOURS | dict(zip(ACTIVE, word, strict=True))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def readings(labels, contrast=8):
    """Two sharp stock pairs. The dressed swap of unlike labels is orthogonal."""
    pairs = [tuple(labels[x] for x in side) for side in (ACTIVE[:2], ACTIVE[2:])]
    return [contrast*(LOADS[i]-LOADS[j])**2 + sp.Rational(int(i != j), 2) for i, j in pairs]


def static_solution(edges):
    sites = sorted({s for edge in edges for s in edge})
    divergence = sp.zeros(len(sites), len(edges))
    for k, (a, b) in enumerate(edges):
        divergence[sites.index(a), k], divergence[sites.index(b), k] = 1, -1
    reduced = divergence[:-1, :]
    potentials = (reduced*reduced.T).inv().col_join(sp.zeros(1, len(sites)-1))
    return sites, divergence, potentials


def charges(sites, labels):
    return sp.Matrix([CHARGE_THIRDS[labels.get(x, VACANT)] for x in sites])


def mirror_potential(sites, potentials):
    total = charges(sites, stocks(PAIR)) + charges(sites, stocks(conjugate(PAIR)))
    psi = potentials * total[:-1, :]
    return psi - psi[sites.index(ACTIVE[0])] * sp.ones(len(sites), 1)


class Device:
    def __init__(self):
        self.chart = checked(WIRING, WIRING_SHA256)
        digest = self.chart["manifestSHA256"]
        manifest = checked(HERE.parents[2] / "runs/level202-r7904/manifest.json", digest)
        source = self.chart["source"]
        require(manifest["run"] == self.chart["run"] and
                (source["a"], source["b"], source["rank"], source["outward"]) == (*ACTIVE[:2], 49, -3),
                "Different source contact")
        self.edges, faces, self.sites, self.d, self.c = geometry(self.chart)
        _, d, self.potentials = static_solution(self.edges)
        self.psi = mirror_potential(self.sites, self.potentials)
        self.star = d.T * self.psi
        require(d == self.d and self.c.T*self.star == sp.zeros(3, 1)
                and all(self.psi[self.sites.index(x)] == 0 for x in ACTIVE)
                and all(value.is_integer for value in self.psi),
                "Active sites do not share the compensating potential")
        left = set(faces[0])
        right = set(faces[2])
        self.halves = [[i for i, e in enumerate(self.edges) if side.intersection(e)]
                       for side in (left, right)]
        mirror = {a: b for pair in REFLECTION for a, b in (pair, pair[::-1])}
        reflected = {tuple(sorted(mirror.get(x, x) for x in self.edges[k])) for k in self.halves[0]}
        require(sorted(self.halves[0]+self.halves[1]) == list(range(16))
                and reflected == {self.edges[k] for k in self.halves[1]}
                and all(COLOURS[mirror.get(x, x)] == i for x, i in COLOURS.items()),
                "Different reflection or reference stocks")
        self.meter = FarMeter(self.c, self.edges.index(PROBE))

    def static(self, word):
        charge = charges(self.sites, stocks(word))
        e = self.d.T * self.potentials * charge[:-1, :]
        require(self.d * e == charge, "Uncompensated charge")
        return e

    def meters(self, word):
        e = self.static(word)
        projected = (e, e - self.star/2)
        material = readings(stocks(word))
        return dict(
            stocks=list(word), electric_thirds=list(map(str, e)),
            material_means=list(map(str, material)),
            half_contrast_means=list(map(str, readings(stocks(word), contrast=4))),
            raw_and_centered_halves=[[str(sum(f[k]**2 for k in indices)/36)
                                      for indices in self.halves] for f in projected],
            total=str(sum(material) + e.dot(e)/36),
        )

    def check_conjugation(self):
        # E may include any circulating field. Its dot product with star vanishes
        # on that subspace. The remaining cross term uses all six colour stocks.
        n = 0
        for word in product(HOLES, repeat=4):
            if sum(LOADS[x] for x in word) != 4 or sum(CHARGE_THIRDS[x] for x in word) != -6:
                continue
            f = self.static(word)
            paired = self.static(conjugate(word))
            require(f + paired == self.star and 2*f.dot(self.star) == self.star.dot(self.star)
                    and readings(stocks(word)) == readings(stocks(conjugate(word))),
                    "Conjugate energies differ")
            n += 1
        return n

    def receiver(self, e, b, radiation):
        readings = []
        for _ in range(self.meter.samples):
            readings.append(e[self.edges.index(PROBE)])
            b = b - H*self.c.T*e
            e = e + H*self.c*b
        # This reader takes input in thirds, so divide its quadratic by kappa.
        lower, upper = self.meter.rounded_interval(readings)
        require(self.meter.energy(readings)/18 == radiation and lower <= 18*radiation <= upper,
                "The receiver missed the radiative excess")
        return dict(owners=list(PROBE), first_record=11, outward_thirds=list(map(str, readings)),
                    resolution_interval=[str(lower/18), str(upper/18)])

    def journey(self, branch, *, withhold=False):
        """One record per local comparison. All fields are first moments in thirds."""
        labels = {site: stocks(PAIR).get(site, VACANT) for site in self.sites}
        e = self.static(PAIR)
        b = sp.zeros(3, 1)
        paths = list(zip(ROUTE[:-1], ROUTE[1:], strict=True))
        operations = paths + [ACTIVE[:2]] + [(j, i) for i, j in reversed(paths)]
        histories = []
        work = 0
        for tick, (a, z) in enumerate(operations, 1):
            k = self.edges.index(tuple(sorted((a, z))))
            orientation = 1 if a < z else -1
            f = orientation*e[k]
            i, j = labels[a], labels[z]
            if (a, z) == ACTIVE[:2]:
                require((i, j) == (DOUBLE, VACANT), "Missing strict input")
                if withhold:
                    u, v, change, amplitude, collar = i, j, 0, 1, None
                else:
                    term = repair_terms(i, j, Fraction(f))[branch]
                    u, v = term.left, term.right
                    change = sp.Rational(term.flux)-f
                    amplitude, collar = Fraction(term.amplitude), list(term.collar)
            else:
                term = swap_term(i, j, Fraction(f))
                u, v = term.left, term.right
                change = sp.Rational(term.flux)-f
                amplitude, collar = Fraction(term.amplitude), None
            labels[a], labels[z] = u, v
            require(change == CHARGE_THIRDS[u] - CHARGE_THIRDS[i] ==
                    CHARGE_THIRDS[j] - CHARGE_THIRDS[v], "Nonreciprocal current")
            increment = (change**2 + 2*change*(f-orientation*H*(self.c*b)[k]/2))/36
            e[k] += orientation*change
            work += increment
            b -= H*self.c.T*e
            e += H*self.c*b
            require(self.d*e == charges(self.sites, labels), "Gauss mismatch along route")
            histories.append(dict(record=tick, owners=[a, z], before=[i, j], after=[u, v],
                                  current=int(change), work=str(increment)))
            if (a, z) == ACTIVE[:2]:
                herald = dict(amplitude=str(amplitude), collar=collar,
                              probability=str(amplitude**2))
        require(all(labels[x] == COLOURS.get(x, VACANT) for x in self.sites if x not in ACTIVE),
                "A spectator moved")
        outcome = tuple(labels[x] for x in ACTIVE)
        static = self.static(outcome)
        final = (e.dot(e) + b.dot(b - H*self.c.T*e))/36
        initial = self.static(PAIR)
        require(final - initial.dot(initial)/36 == work, "Unbalanced field work")
        material = sum(readings(labels)) - sum(readings(stocks(PAIR)))
        radiation = final - static.dot(static)/36
        return dict(herald=herald, outcome=list(outcome), matched=outcome == REFERENCE,
                    material_change=str(material), field_work=str(work),
                    radiation=str(radiation), receiver=self.receiver(e, b, radiation),
                    electric_thirds=list(map(str, e)), face_means=list(map(str, b)),
                    history=histories)


def report():
    device = Device()
    words = checked(HERE.parent / "electron_weighing/free_scale/words.json", WORDS_SHA256)
    wide, _, solve = static_solution(words["edges"])
    rival = mirror_potential(wide, solve)
    levels = [rival[wide.index(s)] for s in ACTIVE]
    require(any(levels), "The enlarged apparatus has equal compensating potentials")
    outputs = [device.journey(k) for k in range(4)]
    return dict(
        run=device.chart["run"], manifest_sha256=device.chart["manifestSHA256"],
        wiring_sha256=WIRING_SHA256, archived_source=device.chart["source"],
        acquisition="Computed on commissioned preparations. The camera fixes the source and chart.",
        active=list(ACTIVE), colours=[[k, v] for k, v in COLOURS.items()],
        edges=[list(e) for e in device.edges], halves=device.halves,
        potential=[[k, int(v)] for k, v in zip(device.sites, device.psi, strict=True)],
        star_norm_squared=str(device.star.dot(device.star)),
        weak_sector_size=device.check_conjugation(), contacts=weak_conjugacy(),
        enlarged_chart_active_potentials=list(map(str, levels)),
        reference=device.meters(REFERENCE), pair=device.meters(PAIR), singles=device.meters(SINGLES),
        reflected_reference=device.meters(conjugate(REFERENCE)),
        reflected_pair=device.meters(conjugate(PAIR)), near=device.meters(NEAR),
        repair=outputs, withheld=device.journey(0, withhold=True),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    write = parser.parse_args().write
    text = json.dumps(report(), indent=2, allow_nan=False) + "\n"
    if write:
        RECEIPT.write_text(text, encoding="utf-8", newline="\n")
    elif text != RECEIPT.read_text(encoding="utf-8"):
        raise ValueError("Conjugate work replay differs")
