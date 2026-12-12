"""Audit both quiet neighbours independently of the broadcast calculation."""

import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast import (
    stock,
)


def records():
    return json.loads((stock.HERE / "stock.json").read_bytes())["records"]


def test_helper_stocks():
    assert stock.verify() == {
        (38077, 38078): (1360103515, 4),
        (77348, 77458): (1360241573, 0),
    }


def test_wrong_bytes():
    sample = records()
    sample["electric.i8"][2] = sample["electric.i8"][1]
    with pytest.raises(ValueError, match="row digest mismatch"):
        stock.decode(sample)


def test_charged_or_unconnected_neighbour():
    pairs = json.loads((stock.m.CAT / "pairs.json").read_bytes())
    for _, lower, helper in stock.ORDINALS.values():
        data = stock.decode(records())
        original = data["electric.i8"][helper]
        data["electric.i8"][helper] = original[:5] + (1, 1) + original[7:]
        with pytest.raises(ValueError, match="Charged helper"):
            stock.check(data, pairs)
        data = stock.decode(records())
        slots = list(data["neighbors.u32"][helper])
        slots[slots.index(lower)] = helper
        data["neighbors.u32"][helper] = tuple(slots)
        with pytest.raises(ValueError, match="Nonreciprocal"):
            stock.check(data, pairs)
