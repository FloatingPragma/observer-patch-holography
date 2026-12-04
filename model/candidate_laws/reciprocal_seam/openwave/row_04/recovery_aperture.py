"""Find the smallest fixed set of field registers that can recover a released weak pair."""

import argparse
from collections import Counter, defaultdict
from hashlib import sha256
import json

from ..receipts import matches
from . import catalogue_phase
from .local_visibility import HALO_SHA256, camera_records
from .phase_domain import APERTURE_SHA256, HERE, chart, enrolled_hexagons, require


def oriented(a, b):
    return ((a, b), 1) if a < b else ((b, a), -1)


class RegisterChart:
    def __init__(self, camera):
        self.neighbors = {site: set() for site, _ in camera["sites"]}
        for a, b, rank, *_ in camera["gateways"]:
            if rank is not None:
                self.neighbors[a].add(b)
                self.neighbors[b].add(a)
        self.sites = tuple(sorted(self.neighbors))
        self.edges = tuple((a, b) for a in self.sites for b in sorted(self.neighbors[a]) if a < b)
        self.faces = enrolled_hexagons(self.neighbors)
        self.rims = [tuple(oriented(a, b) for a, b in zip(face, face[1:] + face[:1], strict=True))
                     for face in self.faces]
        self.incident = defaultdict(list)
        for face, rim in enumerate(self.rims):
            for edge, sign in rim:
                self.incident[edge].append((face, sign))

    @staticmethod
    def apply(incidence, word):
        result = Counter()
        for key, value in word.items():
            for register, sign in incidence[key]:
                result[register] += sign * value
        return {key: value for key, value in result.items() if value}

    def first_difference(self, path):
        """First distinguishing tick for each electric link and magnetic face, in unit-charge scale."""
        initial = {}
        for a, b in zip(path, path[1:]):
            require(b in self.neighbors[a], "Path leaves the enrolled chart")
            edge, sign = oriented(a, b)
            initial[edge] = initial.get(edge, 0) + sign
        electric = {edge: 0 for edge, value in initial.items() if value}
        magnetic = {}
        word = self.apply(self.incident, initial)
        # With z=C^T e0, the new directions at tick k+1 are (C^T C)^k z
        # and C(C^T C)^k z. Cayley-Hamilton closes the span after F powers.
        for tick in range(1, len(self.faces) + 1):
            if not word:
                break
            for face in word:
                magnetic.setdefault(face, tick)
            boundary = self.apply(self.rims, word)
            for edge in boundary:
                electric.setdefault(edge, tick)
            word = self.apply(self.incident, boundary)
        return electric, magnetic

    def summarize(self, path):
        links, faces = self.first_difference(path)
        distances = dict.fromkeys((path[0], path[-1]), 0)
        frontier = set(distances)
        while frontier:
            adjacent = {b for a in frontier for b in self.neighbors[a] if b not in distances}
            distance = distances[next(iter(frontier))] + 1
            distances.update(dict.fromkeys(adjacent, distance))
            frontier = adjacent
        registers = [[*edge, t] for edge, t in sorted(links.items())]
        registers.extend([*self.faces[f], t] for f, t in sorted(faces.items()))
        encoded = json.dumps(registers, separators=(",", ":")).encode("ascii")
        return {"path": list(path), "links": len(links), "faces": len(faces),
                "last_first_difference": max([*links.values(), *faces.values()]),
                "furthest_owner_hops_from_a_terminal": max(distances[a] for edge in links for a in edge),
                "registers_and_first_ticks_sha256": sha256(encoded).hexdigest()}


def report():
    camera = camera_records()
    births = chart(camera, camera["radius"])["births"]
    chambers = []
    for data in (camera, camera_records(halo=True)):
        circuit = RegisterChart(data)
        chambers.append({"radius": data["radius"], "births": [
            {"rank": entry["rank"], **circuit.summarize(entry["source"])} for entry in births]})

    raw = catalogue_phase.INPUTS.read_bytes()
    require(sha256(raw).hexdigest() == catalogue_phase.INPUT_HASH, "Different catalogue cameras")
    catalogue = []
    for case, native in zip(json.loads(raw), catalogue_phase.result()["cases"], strict=True):
        a, b, receiver = native["source_partner_receiver"]
        circuit = RegisterChart(case)
        booked = None
        if receiver in circuit.neighbors[a]:
            booked = circuit.summarize((receiver, a, b))
        catalogue.append({"run": case["run"], "tag": case["tag"],
                          "ordinary": circuit.summarize((a, b)), "booked": booked})
    return {"aperture_sha256": APERTURE_SHA256, "halo_sha256": HALO_SHA256, "chambers": chambers,
            "catalogue_inputs_sha256": catalogue_phase.INPUT_HASH, "catalogue": catalogue}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = report()
    if args.verify:
        require(matches(HERE / "recovery-aperture.json", data), "Different fixed detector apertures")
        print(f"Verified the all-time recovery registers for {len(data['chambers'][0]['births'])} births "
              f"and {len(data['catalogue'])} catalogue representatives.")
    else:
        print(json.dumps(data, indent=2))
