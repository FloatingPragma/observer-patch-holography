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
        assert r["balanced_bridge_thirds_seen"] == [0]
        assert r["transferred_bridge_thirds_seen"] == [3*r["transfer"]]

    reversed_pointers = deepcopy(tape)
    for bank in reversed_pointers["banks"]:
        for side, _, _, _, _, bins in bank["settings"]:
            if side == 2:
                for bin_ in bins:
                    bin_[0] *= -1
    for row, original in zip(finite_meter.decode(reversed_pointers), result, strict=True):
        assert row["transferred_bridge_thirds_seen"] == [-3*original["transfer"]]
        assert row["middle"] == original["middle"]
        assert row["total"] == original["total"]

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


def test_stock_energy_offset_preserves_every_fixed_filter_record():
    native = json.loads((finite_meter.HERE/"native.json").read_text())
    birth = native["birth_branches"]
    selected = native["selected_branch"]
    born = (birth[selected]["amplitudeHalves"]/2)**2
    for term in birth:
        # The incoming (0,6) has one lower inside its double. All four
        # outgoing assignments still have one lower between the middle ends.
        assert sum(x in (5,6) for x in (term["left"],term["right"])) == 1

    def terminal_laws(arms, tables, bridge):
        joint = np.outer(*arms)
        keep = float(np.vdot(joint, joint).real)
        rejects = [(term["amplitudeHalves"]/2)**2 for i,term in enumerate(birth) if i != selected]
        start = rejects + [born*(1-keep)]
        laws = [start + [born*keep if bridge == f else 0. for f in (-3,0,3)]]
        for side, (words, table) in enumerate(tables):
            local_first = joint if side == 0 else joint.T
            for j in range(len(table[0][1])):
                swapped = [words.index(row[2][j]) for row in table]
                odd = local_first - local_first[swapped]
                weight = float(np.vdot(odd, odd).real)/4
                laws.append(start + [born*(keep-weight),born*weight])
                signed_flux = np.array([row[1][j] for row in table])
                laws.append(start + [born*float(np.sum(abs(local_first[signed_flux == f])**2))
                                     for f in np.unique(signed_flux)])
        return laws

    for length in (2,8):
        for bank in native["banks"]:
            words_in = finite_meter.sharp_words(length, bank["transfer"])
            tables, arms, shifted, refitted = [], [], [], []
            lam, dwell = -8, .137
            for sharp in words_in:
                n = sharp.bit_count()
                words, table, matrix = finite_meter.chamber(length,n)
                tables.append((words, table))

                def filtered_column(refit_offset):
                    # An independent dense implementation of the normalized
                    # contraction. A common positive scaling before powering
                    # is safe because it cancels in the row normalization.
                    b = (128 - 16*refit_offset*n)*np.eye(len(words)) - matrix
                    raw = np.linalg.matrix_power(b/b.sum(axis=1).max(), finite_meter.POWER)
                    return raw[:,words.index(sharp)]/raw.sum(axis=1).max()

                v = filtered_column(0)
                arms.append(v)
                shifted.append(np.exp(-1j*lam*n*dwell)*v)
                refitted.append(filtered_column(lam))
            assert sum(x.bit_count() for x in words_in) == length
            # For the two-site control the other six lowers still belong to
            # the preparation. Fold their common phase into either arm.
            shifted[0] *= np.exp(-1j*lam*(8-length)*dwell)
            np.testing.assert_allclose(np.outer(*shifted),
                                       np.exp(-1j*lam*8*dwell)*np.outer(*arms), atol=1e-14)
            ordinary = terminal_laws(arms,tables,bank["bridge_thirds"])
            changed = terminal_laws(shifted,tables,bank["bridge_thirds"])
            for p, q in zip(ordinary, changed):
                assert abs(sum(p)-1) < 1e-14
                np.testing.assert_allclose(p, q, atol=1e-15, rtol=1e-13)
            if length == 8 and bank["transfer"] == 1:
                rebuilt = terminal_laws(refitted,tables,bank["bridge_thirds"])
                # After the three refused birth rows, the filter-refusal
                # probability changes if the hardware is actually refitted.
                assert abs(ordinary[0][3]-rebuilt[0][3]) > 2e-7


def test_refitting_shifted_filter_changes_two_site_refusal_exactly():
    # The sole internal field costs 1/16 at both sites. Exchange contributes
    # zero or one in the even or odd sector. The row-normalized even gain
    # is one for both filters. A sharp input has weight 1/2 in each sector.
    def sharp_pass(lam):
        eigen_even = 128 - 16*(Fraction(1,16)+lam)
        eigen_odd = eigen_even - 16
        return (1 + (eigen_odd/eigen_even)**(2*finite_meter.POWER))/2

    native = json.loads((finite_meter.HERE/"native.json").read_text())
    bank = native["banks"][0]["chambers"][0]["parked_outer_bonds"]["2"]
    admitted, *_ = finite_meter.instrument(2,bank["launch_mask"],bank)
    assert admitted == sharp_pass(Fraction(0))
    assert sharp_pass(Fraction(1,2)) == (1+Fraction(103,119)**768)/2 < admitted
