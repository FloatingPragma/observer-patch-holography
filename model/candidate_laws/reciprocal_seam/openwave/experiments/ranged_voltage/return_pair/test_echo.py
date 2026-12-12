"""Independent return and relabelling controls. Run from the RER root."""
from fractions import Fraction as Q
import json
import unittest

import networkx as nx

from model.candidate_laws.reciprocal_seam.openwave.experiments.ranged_voltage.return_pair import echo as e


class Echo(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        camera, cls.edges, cls.faces, _ = e.wave.load_chart()
        cls.graph, _, _ = e.shells.source_component(camera, 24, e.A)
        cls.saved = json.loads((e.HERE / "receipt.json").read_text())
        cls.prep = e.prepare(cls.graph, cls.edges, cls.faces, cls.saved["positive_thirds"])

    def test_registered_step_for_return(self):
        # For each first rim swap, compare with the parked colour carrier.
        # Background fields, common approach and common home journey cancel.
        for r in self.saved["receivers"]:
            for trial in r["trials"][:3]:
                ring = r["ports"]
                pivot = ring.index(r["host"])
                route = ring[pivot:] + ring[:pivot] + [r["host"]]
                if trial["mode"] == "reverse":
                    route.reverse()
                boundary = list(zip(route, route[1:]))
                field = e.electric.ElectricField(self.edges, faces=self.faces)
                coefficient = e.electric.CHARGE_THIRDS[1]
                for j in range(1, 33):
                    if trial["mode"] == "batch":
                        moves = boundary if j == 1 else []
                    else:
                        moves = boundary[j-1:j]
                    for p, q in moves:
                        term = e.electric.swap_term(1, 4, field.read(p, q))
                        self.assertEqual(term.flux-term.prior_flux, -coefficient)
                        field.apply_term(p, q, term)
                    field.step()
                    # Source register is confined to this independent audit.
                    received = field._magnetic[self.faces[67]]
                    if received:
                        self.assertEqual(j, trial["home"]["sample"]-trial["rim_start"])
                        self.assertEqual(received, Q(trial["home"]["value"]))
                        break
                else:
                    self.fail("Missing signed reply")

    def test_relabel_and_hop_control(self):
        # Reverse the entire integer order. Keep each transducer and the
        # chosen route fixed. Signed readings must stay on physical arrows.
        names = {p: 2_000_000_000-p for edge in self.edges for p in edge}
        remap = lambda path: tuple(names[p] for p in path)
        rekey = ({names[p]: s for p, s in self.prep[0].items()},
                 {(names[b], names[a]): -v for (a, b), v in self.prep[1].items()})
        faces = tuple(remap(f) for f in self.faces)
        dual = nx.Graph()
        for i, f in enumerate(self.faces):
            for j in range(i):
                if len(set(f).intersection(self.faces[j])) == 2:
                    dual.add_edge(i, j)
        for r in self.saved["receivers"]:
            d = nx.shortest_path_length(dual, 67, r["face"])
            alt = e.run(rekey, faces, names[r["host"]], r["face"], remap(r["route"]),
                        sender=names[e.S], charged=names[e.A])
            self.assertEqual(alt, r["trials"][0])
            self.assertEqual(alt["outbound"]["sample"], d)
            self.assertEqual(alt["corrected"], 2*d+1)
            self.assertEqual(r["trials"][2]["corrected"], 2*d)
            self.assertNotEqual(nx.shortest_path_length(self.graph, e.A, r["host"]), d)

    def test_delays_sensitivity_and_order(self):
        r1, r2 = self.saved["receivers"]
        self.assertGreater((Q(r1["selected_voltage"])-Q(r2["selected_voltage"]))/2,
                           Q("0.6870614"))
        for r in (r1, r2):
            first, reverse, batch, mute, wait, lost, quiet, coarse, medium, fine = r["trials"]
            self.assertEqual(wait["home"]["receipt"], first["home"]["receipt"]+3)
            self.assertEqual(reverse["corrected"], first["corrected"])
            self.assertEqual(Q(reverse["home"]["value"]), -Q(first["home"]["value"]))
            self.assertEqual(first["home"], fine["home"])
            for t in (mute, lost, quiet, coarse):
                self.assertIsNone(t["home"])
            for trial in r["trials"]:
                if trial["home"]:
                    self.assertEqual(trial["corrected"], trial["home"]["receipt"]
                                     -2*(len(r["route"])-1)-6-trial["extra_wait"])
        for i in (0, 1, 2, 4, 8, 9):
            self.assertLess(r1["trials"][i]["corrected"], r2["trials"][i]["corrected"])


if __name__ == "__main__":
    unittest.main()
