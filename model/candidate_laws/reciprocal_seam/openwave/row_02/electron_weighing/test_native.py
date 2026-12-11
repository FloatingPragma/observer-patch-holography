"""Independent checks of the rank-49 birth and the charged-to-empty Ramsey connector."""

from fractions import Fraction
import json
from pathlib import Path

import sympy as sp

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.charged_recoil_grating import closed_rims as rims
from model.candidate_laws.reciprocal_seam.openwave.row_04.released_phase import load_chart, prepare
from model.candidate_laws.reciprocal_seam.openwave.row_08.radiative_readout import FarMeter
from model.candidate_laws.reciprocal_seam.openwave.row_30.collective_response import PROBE, geometry


HERE = Path(__file__).resolve().parent


def saved():
    return json.loads((HERE / "native.json").read_bytes())


def test_written_and_withheld_birth_against_the_radiation_meter():
    data = saved()
    birth = data["birth"]
    chart = load_chart()
    assert tuple(birth["owners"]) == chart.source
    f = chart.gradient[chart.edges.index(chart.source)]
    assert Fraction(birth["initial_flux_thirds"]) == f == Fraction(13, 17)
    assert birth["withheld"]["input"] == [0, 6]
    assert [birth["withheld"]["left"], birth["withheld"]["right"]] == [0, 6]
    assert set(birth["withheld_far_thirds"]) == {"13/17"}
    wiring = json.loads((HERE.parents[1] / "row_30/collective-wiring.json").read_bytes())
    edges, _, _, _, boundary = geometry(wiring)
    meter = FarMeter(boundary, edges.index(PROBE))
    for term, row in zip(repair_terms(0, 6, f), birth["branches"], strict=True):
        assert [term.left, term.right, *term.collar, 2*term.amplitude] == [
            row[k] for k in ("left", "right", "coin", "collar", "amplitude_halves")
        ]
        field_work = (term.flux**2 - f**2) / 36
        assert Fraction(row["flux_thirds"]) == term.flux
        assert Fraction(row["field_work_c4"]) == field_work
        # The far meter uses field in units of e. Multiplying its quadratic by
        # 9/kappa converts to the c4 convention with flux in thirds, kappa=18.
        far = [sp.Rational(x)/3 for x in row["far_thirds"]]
        model = ElectricField(chart.edges, dict(zip(chart.edges, chart.gradient, strict=True)), faces=chart.faces)
        model.apply_term(*chart.source, term)
        for reading in row["far_thirds"]:
            assert model.read(*PROBE) == Fraction(reading)
            assert model.read(*reversed(PROBE)) == -Fraction(reading)
            model.step()
        far_work = meter.energy(far)/2
        if term.left == 5:
            assert field_work == Fraction(25, 204) and far_work == sp.Rational(35, 816)
            assert row["far_thirds"][:3] == birth["withheld_far_thirds"][:3]
            assert row["far_thirds"][3] != birth["withheld_far_thirds"][3]
        else:
            assert term.right == 5 and field_work == far_work == 0
            assert row["far_thirds"] == birth["withheld_far_thirds"]


def test_custody_and_connector_using_the_independent_dressed_exchange():
    data = saved()
    chart = load_chart()
    limb = next(t for t in prepare(chart, False) if t.left_at_birth == 5)
    edges = list(map(tuple, data["edges"]))
    assert set(edges) == set(chart.edges) | {tuple(sorted(e)) for e in rims.enrolled_edges()}
    field = ElectricField(edges, {e:limb.field.read(*e) for e in chart.edges}, faces=chart.faces)
    stocks = dict.fromkeys(data["sites"], 0) | limb.stocks
    def move(pair):
        a,b = pair
        old = [stocks[a],stocks[b]]
        t = swap_term(*old, field.read(a,b))
        field.apply_term(a, b, t)
        stocks[a], stocks[b] = t.left, t.right
        assert field.divergence() == {n: CHARGE_THIRDS[s] for n, s in stocks.items()}
        return [old, t.left, t.right, 2*t.amplitude, str(t.flux)]
    def read(row):
        return [row[k] for k in ("input", "left", "right", "amplitude_halves", "flux_thirds")]
    path = []
    for route in rims.LOAD:
        forward = list(zip(route[:-1], route[1:], strict=True))
        path.extend(forward + forward[-2::-1])
    for edge, row in zip(path, data["loader"], strict=True):
        assert list(edge) == row["owners"] and move(edge) == read(row)
    upper_pair = rims.REFERENCE[:2]
    assert move(upper_pair) == read(data["upper_to_reference_1"])
    connector = data["connector"]
    pair = [rims.TARGET[0],rims.REFERENCE[0]]
    assert pair == connector["owners"]
    for mode in ("home", "reserve", "home"):
        if mode == "reserve":
            assert move(pair) == read(connector["outward"])
        elif stocks[pair[1]] == 5:
            assert move(pair[::-1])[0] == [5,0]  # same exchange in the peer orientation
        assert [stocks[a] for a in data["sites"]] == connector[mode]["stocks"]
        assert [str(field.read(*e)) for e in edges] == connector[mode]["field"]
        assert all(field.read(*e) == 0 for e in rims.loop(rims.TARGET))
    assert connector["parked"]["flux_thirds"] == "-3" and connector["outward"]["flux_thirds"] == "0"
    assert connector["outward"]["field_work_c4"] == "-1/4"
    assert connector["inverse"]["field_work_c4"] == "1/4"


def test_identifiable_energy_combination_and_undetermined_constituent_offsets():
    data = saved()
    unit = sp.eye(7)
    equations = [unit.row(0)]  # grant the empty-site reference
    for a, b in [(1,2), (2,3), (4,5)]:
        equations.append(unit.row(a)-unit.row(b))  # grant every within-block splitting
    for operation in ("repair", "exchange", "withhold"):
        branches = changes = 0
        for a in range(7):
            for b in range(7):
                if operation == "repair":
                    terms = repair_terms(a,b)
                elif operation == "exchange":
                    terms = [swap_term(a,b)]
                else:
                    terms = []
                outcomes = [(t.left, t.right) for t in terms] if terms else [(a,b)]
                for c,d in outcomes:
                    equations.append(unit.row(c)+unit.row(d)-unit.row(a)-unit.row(b))
                    branches += 1
                    changes += (int(a==5)+int(b==5)) != (int(c==5)+int(d==5))
        assert data["native_menus"][operation] == {
            "columns": 49, "nonzero_branches": branches, "branches_changing_lower_single_count": changes
        }
    incidence = sp.Matrix.vstack(*equations)
    weak = sp.Matrix([0,0,0,0,1,1,2])
    colour = sp.Matrix([0,1,1,1,0,0,0])
    blind = sp.Matrix.hstack(weak,colour)
    assert incidence*blind == sp.zeros(incidence.rows,2)
    assert incidence.rank() == 5 and blind.rank() == 2
    # Positive discriminator. Shifting only the free lower single changes the
    # energy of the strict conversion relative to the withheld double.
    contrast = unit.row(4)+unit.row(5)-unit.row(0)-unit.row(6)
    assert contrast.dot(unit.row(5)) == 1 and contrast*blind == sp.zeros(1,2)
