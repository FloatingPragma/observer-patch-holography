"""Audit local calibration and both sign conventions against whole v4 visits."""

from itertools import product
import json
from pathlib import Path

import numpy as np
import pytest

from ....runner import check
from ..launch_floor import setup
from . import catalogue as m
from .meter import EPS

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
ROOT = m.energy_index.HERE.parent


def panels():
    records = json.loads((ROOT / "slice202/long_13952.json").read_bytes())
    contrasts = json.loads((ROOT / "rest_reference/neutral_order.json").read_bytes())
    for tag, row in records["panels"].items():
        pairs = contrasts["panels"][tag]["link_crossing_and_odd"]
        yield tag, row, (row["charge_A"] == -3, row["birth_first"], pairs)


def test_published_banks_and_all_issuers():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    catalogue = m.energy_index.Catalogue()
    issuers = np.concatenate([rows[:, 0] for rows in catalogue.releases.values()])
    assert len(issuers) == len(np.unique(issuers)) == DATA["issuers"] == 164592
    assert sum(r["issuers"] for r in DATA["panels"].values()) == 2*len(issuers)
    assert DATA["least_margins_energy_charge"][0] > .00051
    assert DATA["least_margins_energy_charge"][1] > .000098
    assert DATA["least_reversed_misses_energy_charge"][0] > .02645
    assert DATA["least_reversed_misses_energy_charge"][1] > .00538
    assert catalogue.issuer(1442341204)["group"] == DATA["panels"]["panel_00"]["group"]


def test_native_three_word_order_and_reversed_electric_setting():
    for tag, row, args in panels():
        for flip in (False, True):
            write = row["write_AH"]
            if flip:
                # Reflect the field for a lower at A, then restore the write for
                # the actual starting position. Both choices are integers.
                offset = 0 if args[0] else 3
                write = -3 - (write-offset) + offset
            sector, _ = setup(dict(row, write_AH=write))
            prediction = m.forecast(*args, reverse_ah=flip)
            a = sector.launch()
            b = np.roll(sector.initial, 1)
            other = np.eye(6)[sector.words.index(tuple(b))]
            bank = (a, (a+1j*other)/np.sqrt(2), (a-1j*other)/np.sqrt(2))
            u = np.column_stack([sector.evolve(2, v) for v in np.eye(6)])
            values, vectors = np.linalg.eig(u)
            phases = np.pi/2-np.angle(1j*values)
            assert np.allclose(vectors.conj().T @ vectors, np.eye(6), atol=1e-12, rtol=0)
            for label, x in zip(m.ARMS, bank, strict=True):
                z = sector.evolve(10, x)
                prob = sum(abs(v)**2 for v, w in zip(z, sector.words, strict=True) if w[0] == 5)
                price = np.dot(phases-min(phases), abs(vectors.conj().T @ x)**2)
                r = prediction["readings"][label]
                assert abs(r["lower_A_10"]-prob) < 1e-13
                assert abs(r["excess"]-price) < 1e-12


def test_adverse_calibration_corners_and_unresolved_sign():
    for tag, _, (at_a, birth, pairs) in panels():
        predicted = DATA["panels"][tag]
        for errors in product((-EPS, EPS), repeat=4):
            shifted = np.array(pairs)+np.reshape(errors, (2, 2))
            result = m.forecast(at_a, birth, shifted)
            for arm in m.ARMS:
                x, y = predicted["readings"][arm], result["readings"][arm]
                assert abs(x["excess"]-y["excess"]) < predicted["excess_error"]
                assert abs(x["lower_A_10"]-y["lower_A_10"]) < predicted["probability_error"]
    with pytest.raises(ValueError, match="sign"):
        m.calibration((.5, .5))
    with pytest.raises(ValueError, match="transfer"):
        m.calibration((0., .4))
