"""Independent checks of the sample, static projection and false positive."""

from fractions import Fraction as Q
import json

import pytest

from . import native, read


def test_saved():
    record = json.loads((native.HERE / "record.json").read_bytes())
    assert read.measure() == record
    a, b = record["cases"]
    assert a["detour"]["work"] == "1/12"
    assert a["detour"]["pair_X_change"] == 0
    assert a["detour"]["turns"][-1] == [77352, 6]
    assert b["detour"]["work"] == "1/4"
    assert b["detour"]["pair_X_change"] == 7
    assert b["setup_work"] == "1/4" and b["omit_preparation"]["work"] == "1/2"


def test_damaged_enrolment_and_missing_peer():
    raw = json.loads((native.HERE / "sample.json").read_bytes())
    raw["275668"] = raw["275668"][:-2] + "00"
    with pytest.raises(AssertionError):
        native.decode(raw)
    data = native.sample()
    # 1544 is missed by a census that uses only nonzero face incidences.
    peer = data.pop(275668)
    with pytest.raises(AssertionError):
        native.links(data, {1360241592})
    data[275668] = peer
    peer["reverse.u8"] = (2, 2, 1)
    with pytest.raises(AssertionError):
        native.links(data, {1360241592})


def test_charging_and_free_response():
    _, patches, _ = read.source.source_data()
    cases = json.loads((native.HERE / "record.json").read_bytes())["cases"]
    for c, sign in zip(cases, (1, -1), strict=True):
        p, inside = patches[c["row"]], set(c["inside"])
        assert c["resistance"] == "1/3"
        terms = c["charged"]
        assert terms["raw_charge"] == 3 * sign
        assert terms["work"] == terms["contrast_energy"] == "1/12"
        assert len(c["cut"]) == len(terms["writes"]) == 3
        assert c["omit_first"]["raw_charge"] == 2 * sign and c["omit_first"]["turns"]
        alt = c["detour"]
        assert alt["charges"] == terms["charges"] and alt["contrast_energy"] == "1/4"
        assert len(alt["charges"]) == 6
        for branch in (terms, alt):
            electric = {(x, y): z for x, y, z in branch["writes"]}
            electric.update({(y, x): -z for x, y, z in branch["writes"]})

            def value(x, y):
                return electric.get((x, y), 0)

            if branch is terms:
                assert all(value(x, y) == sign for x, _, _, y, _, _ in c["cut"])
            else:
                path = c["detour_path"]
                # Same gradient plus the oriented rim, including shared edges.
                for x, y in zip(path, path[1:] + path[:1], strict=True):
                    assert value(x, y) == sign * (
                        1 + int(x in inside) - int(y in inside)
                    )
            flux = [Q(0)] * len(p["ids"])
            for t, a, b in zip(p["taps"], p["left"], p["right"], strict=True):
                step = Q(value(t[0], t[3]), 3)
                flux[a] -= step
                if b >= 0:
                    flux[b] += step
            assert (not any(flux)) == (branch is terms)
            assert [
                [k, -3 * y] for k, y in zip(p["ids"], flux, strict=True) if y
            ] == branch["turns"]
            # Independent response of the face at which the sums could agree.
            if c["row"] == 6:
                assert flux[p["ids"].index(77352)] == (0 if branch is terms else -2)
