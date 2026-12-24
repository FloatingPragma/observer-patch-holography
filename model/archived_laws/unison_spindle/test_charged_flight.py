"""Audit Spindle charge routing, the moving turn tests and the two travel times."""
from math import pi, sqrt

import numpy as np
import pytest

from ..unison_loom import balance, connection, reader
from ..chime import ports
from . import block_clock as bc, charged_flight as cf, law


def test_exchange_scores():
    result = cf.collect()
    assert [row["pairs"] for row in result["records"].values()] == [329, 378, 407, 359]
    assert [row["vacancy"] for row in result["records"].values()] == [189, 161, 107, 279]
    for v in result["all_windings"].values():
        assert not v["retained"] and v["minimum"] > np.log(100)
    assert result["fixed"]["0"] == 0.
    assert 40 < result["fixed"]["1"] < 41
    assert 26 < result["fixed"]["2"] < 27
    assert 39 < result["fixed"]["-1"] < 40


def test_blocks():
    result = bc.collect()
    rows = result["records"]
    assert sum(r["active"] for r in rows.values()) == 10163
    assert sum(r["seals"] for r in rows.values()) == 1600
    assert all(r["window"] >= 6 and 1 < r["near"] < r["far"] < 1.57 and r["packet"] > 4.5
               for r in rows.values())
    assert result["batch"] == 12586269025
    assert rows["L2-9093"]["return271"] == [
        [1, [275, 274], False], [2, [166, 164], False], [1, [203, 202], False]]
    for square, bound in [(result["square"], result["tv_billionths"]),
                          (result["gap"], result["between_billionths"])]:
        assert pi*sqrt(square)/result["batch"] < bound*1.e-9
        assert bc.variation(square, bc.winding(55)[0]) < bound
    assert result["tv_billionths"] < 170000
    assert result["between_billionths"] < 100
    with pytest.raises(ValueError):
        bc.winding(1)
    with pytest.raises(ValueError):
        bc.variation(1, 0)


@pytest.mark.parametrize("key", list(cf.bookings()))
def test_independent_scalars(key):
    # Accumulate elapsed time on every carried hand through its appointments.
    # Work in units of one batch of turns. Put the fractional 1/12 at opening.
    info, tape, signs = cf.delivery(key)
    rows, counts, seals, k, depart, _ = bc.exposures(info, signs)
    mesh = reader.layout(info)
    flux = balance.observations(info, tape, signs)[2]
    load = np.asarray(info["initial_loads"], int)
    elapsed = np.zeros((mesh.n, 2), int)
    seen, crossings = 0, 0
    previous = np.zeros(mesh.n, int)
    for t, sign in enumerate(signs):
        start = load.copy()
        ids = np.arange(mesh.n)
        last = 2*k
        for g in mesh.visits:
            i, j = mesh.pair[g].T
            gain = flux[t, g]
            travel = (gain != 0) & ((load[i]+load[j]) % 2 == 1)
            for h in (i, j):
                wait = 2*depart[g]-last[h]
                assert min(wait) >= 0
                elapsed[h] += wait[:, None]
                last[h] = 2*depart[g]
            load[i] += gain.astype(int)
            load[j] -= gain.astype(int)
            a, b = i[travel], j[travel]
            crossings += len(a)
            ids[a], ids[b] = ids[b], ids[a]
            elapsed[a], elapsed[b] = elapsed[b]-[1, 2], elapsed[a]-[1, 2]
        elapsed += (2*(k+108)-last)[:, None]
        h = np.flatnonzero(sign)
        stop = seen+len(h)
        data = rows[seen:stop]
        np.testing.assert_array_equal(data["origin"], ids[h])
        np.testing.assert_array_equal(data["opening"], start[ids[h]]-1)
        np.testing.assert_array_equal(data["closing"], load[h]-1)
        np.testing.assert_array_equal(counts[seen:stop], elapsed[h])
        elapsed[h] = 0
        previous[h] = t+1
        seen = stop
    np.testing.assert_array_equal(info["final_loads"], load)
    np.testing.assert_array_equal(elapsed[:, 0], 216*(len(signs)-previous))
    assert np.all(seals >= elapsed[:, 0])
    assert seen == len(rows) and rows["hops"].sum() == 2*crossings


def test_direct_hands():
    # Use small L to resolve the different predictions. Integrate the
    # five-level hand at each appointment rather than shifting a final angle.
    info, tape, signs = cf.delivery("L2-9093")
    rows, counts, _, k, depart, _ = bc.exposures(info, signs)
    d = cf.responses(info, tape, signs, rows)
    mesh = reader.layout(info)
    dynamics = connection.Mesh(info)
    flux = balance.observations(info, tape, signs)[2]
    hand = np.tile(reader.RESET, (2, mesh.n, 1))
    electric = np.zeros((len(mesh.pair), 5, 5), complex)
    load = np.asarray(info["initial_loads"], int)
    length = 2
    tail = 1/(12*length)
    losses = np.array([1, 2])[:, None]
    direct = []

    def advance(h, span):
        assert np.min(span) >= -1.e-12
        z = np.exp(-2j*pi*length*span[..., None]*law.FREQUENCIES)
        hand[:, h] = ((hand[:, h] @ law.BASIS.conj())*z) @ law.BASIS.T

    for t, sign in enumerate(signs):
        last = np.tile(2.*k, (2, 1))
        dz = (tape["lo"][t]-tape["hi"][t])/sqrt(12)
        p = np.expm1(1j*dz)[:, None, None]
        pulse = np.eye(5)+p*ports.P[mesh.port]+p.conj()*ports.Q[mesh.port]
        if t == 0:
            link = pulse.copy()
        for g in mesh.visits:
            i, j = mesh.pair[g].T
            gain = flux[t, g]
            move = (gain != 0) & ((load[i]+load[j]) % 2 == 1)
            for h in (i, j):
                at = 2*depart[g]+tail
                advance(h, at-last[:, h])
                last[:, h] = at+losses*move
            load[i] += gain.astype(int)
            load[j] -= gain.astype(int)
            a = pulse[g] @ hand[:, i, :, None]
            b = connection.adj(pulse[g]) @ hand[:, j, :, None]
            mask = move[:, None, None]
            hand[:, i] = np.where(mask, connection.adj(link[g]) @ b, a)[..., 0]
            hand[:, j] = np.where(mask, link[g] @ a, b)[..., 0]
        advance(np.arange(mesh.n), 2*(k+108)+tail-last)
        h = np.flatnonzero(sign)
        amp = hand[:, h, 0]+np.where(h % 2, -1j, 1.)*hand[:, h, 3]
        direct.append(abs(amp)**2/2)
        hand[:, h] = reader.RESET
        link, electric = dynamics.step(link, electric, flux[t])
    phase = 2*pi*length*cf.RHO*counts.T
    predicted = d["offset"]+(d["cross"]*np.exp(-1j*phase)).real
    np.testing.assert_allclose(np.hstack(direct), predicted, atol=1.e-7, rtol=0.)
    assert np.max(abs(predicted[0]-predicted[1])) > .1


def test_order_at_owner():
    steady, growing = bc.race()
    d = steady["initial"]
    assert steady["light"] == pytest.approx(10*d)
    assert steady["full"] == pytest.approx(4*(1+d*d))
    assert steady["half"] == pytest.approx(8*(.25+d*d))
    for r in (steady, growing):
        x = r["initial"]
        assert 1.08 < x < 1.57
        assert r["full"] < 8.88*x < r["light"] <= 10.01*x < 10.48*x < r["half"]
    # Check the two analytic envelopes at the worst endpoints.
    assert (1+(1.001*1.57)**2)/(2*1.57) < 1.11
    assert (1.08**2+.25)/1.08 > 1.31
    assert np.exp(.001*24/108) < 1.001
