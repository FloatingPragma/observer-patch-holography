from copy import deepcopy
from fractions import Fraction
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.electron_weighing.conjugate_reference import finite_meter


def test_finite_filter_compares_with_direct_dense_operator():
    native = json.loads((finite_meter.HERE/"native.json").read_text())
    bank = native["banks"][1]
    word = finite_meter.sharp_words(8, 1)[0]
    accepted, odd, fields, bias = finite_meter.instrument(8, word, bank["chambers"][0])
    words, table, matrix = finite_meter.chamber(8, word.bit_count())
    contraction = np.linalg.matrix_power(np.eye(len(words))-matrix/128., finite_meter.POWER)
    contraction /= max(contraction.sum(axis=1))
    v = contraction[:,words.index(word)]
    assert np.isclose(float(accepted), v@v, rtol=1e-12)
    v /= np.linalg.norm(v)
    for j in range(7):
        swapped = [words.index(row[2][j]) for row in table]
        assert abs(float(odd[j])-(1-v@v[swapped])/2) < 1e-14
        assert sum(fields[j].values()) == Fraction(1)
        for f, prob in fields[j].items():
            mask = [row[1][j]==f for row in table]
            assert abs(float(prob)-sum(v[mask]**2)) < 1e-14
    eigenvalue = np.linalg.eigvalsh(matrix)[0]/16
    assert (v@matrix@v)/16-eigenvalue <= bias*1e-9+1e-14


def test_blinded_decode_and_fault_controls():
    tape = json.loads((finite_meter.HERE/"finite-counts.json").read_text())
    for bank in tape["banks"]:
        del bank["bias_upper_nano"], bank["sharp"]
    del tape["seed"], tape["filter_power"]
    result = finite_meter.decode(tape)
    for r in result:
        if r["length"] == 2:
            assert r["interior"][0] <= 0 <= r["interior"][1]
        else:
            assert 0 < r["interior"][0] < .05530575 < r["interior"][1]
        assert r["middle"][0] <= .25 <= r["middle"][1]

    damaged = deepcopy(tape)
    probes = damaged["banks"][4]["settings"]
    probes.pop()
    with pytest.raises(ValueError, match="Missing"):
        finite_meter.decode(damaged)

    # Move every accepted outcome in one active parity bank to odd. The
    # readout must respond to its counters even with every other input fixed.
    bins = tape["banks"][4]["settings"][0][-1]
    bins[1][1] += bins[0][1]
    bins[0][1] = 0
    assert finite_meter.decode(tape)[2]["interior"][0] > .8


@pytest.mark.parametrize("damage,error", [
    ("repeat_source","Duplicate preparation"), ("repeat_setting","Duplicate terminal"),
    ("repeat_bin","Duplicate or unknown pointer"), ("fractional","Invalid terminal"),
    ("negative","Invalid terminal"), ("wrong_flux","Unknown flux"),
    ("wrong_odd","Unknown parity"), ("wrong_type","Unknown detector"),
])
def test_counter_schema_rejects_malformed_records(damage, error):
    tape = json.loads((finite_meter.HERE/"finite-counts.json").read_text())
    bank = tape["banks"][0]
    odd, flux = bank["settings"][:2]
    if damage == "repeat_source":
        tape["banks"].append(bank)
    elif damage == "repeat_setting":
        bank["settings"].append(odd)
    elif damage == "repeat_bin":
        odd[-1].append([0,0])
    elif damage == "fractional":
        odd[-1][0][1] += .5
    elif damage == "negative":
        odd[-1][0][1] = -1
    elif damage == "wrong_flux":
        flux[-1][0][0] = 0
    elif damage == "wrong_odd":
        odd[-1][0][0] = 3
    else:
        odd[2] = "unknown"
    with pytest.raises(ValueError, match=error):
        finite_meter.decode(tape)


def test_native_launches_at_every_guide_length():
    native = json.loads((finite_meter.HERE/"native.json").read_text())
    for bank in native["banks"]:
        for length in (2,4,6,8):
            regions = [c if length == 8 else c["parked_outer_bonds"][str(length)] for c in bank["chambers"]]
            assert finite_meter.sharp_words(length,bank["transfer"]) == tuple(r["launch_mask"] for r in regions)
