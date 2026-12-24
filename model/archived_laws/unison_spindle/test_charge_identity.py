"""Audit charge recovery by independent activation and transport checks."""
import numpy as np
import pytest

from ..chime import sphere
from ..unison import charge_modes as cm, charge_paths as cp
from ..unison.candidate import appointments
from ..unison_loom import reader
from ..unison_loom.test_late_signal import visit
from . import charge_identity as ci, charged_flight as cf


def alternatives(info, initial, fired):
    """Count complete paths by advancing loads in a different legal order."""
    visits, pairs, index, _, _ = appointments(info)
    layers = sphere._layers(pairs, visits, True)
    a, b = cm.contacts(info)[:2]
    sequence = np.concatenate([index[r] for r, *_ in layers])
    frontier = {tuple(initial):1}
    for t, hits in enumerate(fired):
        # Inputs with a silent partner cannot change. Retain all contacts
        # incident to a possible charge to check compulsory pair losses.
        next_rows = {}
        for state, count in frontier.items():
            current = np.array(state)
            live = (current != 1) | hits
            active = sequence[(live[a] & live[b])[sequence]]
            last = {}
            for e in active:
                last[a[e]] = last[b[e]] = e
            if any(h not in last for h in np.flatnonzero(hits)):
                continue
            seen = np.zeros(len(state), bool)

            def advance(i):
                if i == len(active):
                    if (0 in current and 2 in current) == (t+1 < len(fired)):
                        key = tuple(current)
                        next_rows[key] = count+next_rows.get(key, 0)
                    return
                e = active[i]
                x, y = a[e], b[e]
                u, v = current[x], current[y]
                p, q = seen[x], seen[y]
                total = int(u+v)
                for z in range(total//2, (total+1)//2+1):
                    current[x], current[y] = z, total-z
                    changed = z != u
                    seen[x], seen[y] = p or changed, q or changed
                    if ((e != last[x] or seen[x] == hits[x])
                            and (e != last[y] or seen[y] == hits[y])):
                        advance(i+1)
                current[x], current[y] = u, v
                seen[x], seen[y] = p, q

            advance(0)
        frontier = next_rows
    return sum(frontier.values())


@pytest.mark.parametrize("key", list(cf.bookings()))
def test_paths(key):
    info, tape, signs = cf.delivery(key)
    contacts = cm.contacts(info)
    bits = tape["lo"] > tape["hi"]
    fired = signs != 0
    p = ci.PREFIX
    asked = []

    def direction(k, e):
        if k >= p:
            asked.append((k+1, e))
        return bits[k, e]

    rows, count, queries = ci.recover(contacts, fired, direction)
    assert count == alternatives(info, rows[0, :, 0], fired[p:])
    assert count == (2 if key in {"L1-9092", "L2-8093", "L2-9093"} else 1)
    assert len(asked) == count-1
    assert asked == [tuple(v[:2]) for v in queries]
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3).transpose(1, 0, 2)[p:]
    np.testing.assert_array_equal(rows[:, :, :3], words//27)
    np.testing.assert_array_equal(rows[:, :, 1:], words//3 % 3)
    # Each ambiguous case gives two distinct valid traces with the same
    # trigger mask. Replay both without the solver's path constraints.
    visits, pairs, index, _, _ = appointments(info)
    layers = sphere._layers(pairs, visits, True)
    a, _, i, _ = contacts
    for table in cp.completions(contacts, rows[0, :, 0], fired[p:]):
        loads = table[0, :, 0][None, :].astype(int)
        for t, step in enumerate(table):
            before = step[a, i]
            after = step[a, i+1]
            winner = after > step[contacts[1], contacts[3]+1]
            got = visit(layers, index, loads, winner[None, :])
            np.testing.assert_array_equal(got[0], after-before)
            np.testing.assert_array_equal(loads[0], step[:, -1])
            np.testing.assert_array_equal(np.any(np.diff(step) != 0, axis=1), fired[t+p])


def test_meter_and_longest_paths():
    key = "L2-6093"
    panel = ci.panel(key)
    assert panel["matched"] == dict(signs=2829, changed=863)
    assert panel["start"] == 4 and panel["online_queries"] == 359
    assert panel["forecast"]["reverse"]["gain"] == pytest.approx(233.054934)
    assert panel["initial"] == 38 and panel["losses"] == 18
    assert set(panel["final"]) == {"15", "85"}
    assert panel["final"]["15"] == panel["final"]["85"] == [118, 128, 131, 186, 300]
    for name, count, value in (("vacancy", 100, -1.34656), ("double", 239, 1.14664)):
        r = panel[name]["longest"]
        assert r["all"]["count"] == count
        assert r["all"]["value"] == pytest.approx(value, abs=.0001)
        assert np.sign(r["early"]["value"]) == np.sign(r["late"]["value"]) == np.sign(value)

    info, tape, signs = cf.delivery(key)
    different = dict(tape, close=-tape["close"])
    with pytest.raises(ValueError, match="unmatched Loom"):
        ci.matched(key, info, different, signs)
    mesh = reader.layout(info)
    period = ci.PREFIX
    y, B = ci.meter(info, tape, period)
    loops = tape["rate"][period:]
    z = (2*loops[:, :, 1]-3*loops[:, :, 3])/5
    # Directly add each loop correction to its incident contacts.
    corrected = tape["close"][period:]-(tape["lo"][period:]+tape["hi"][period:])/2
    for corners, ids, backwards in mesh.rings:
        for h, row, reverse in zip(corners, ids, backwards, strict=True):
            corrected[:, row] += 2/len(row)*z[:, h, None]*np.where(reverse, -1, 1)
    np.testing.assert_allclose(corrected, y, atol=1.e-12)
    # Two opposite detector displacements have predictable charge and covariance.
    events = [(0, 1, 1, 0, 1), (0, 2, -1, 1, 2)]
    out = ci.charge(y, B, events)
    assert out["value"] == pytest.approx((y[0, 1]-y[0, 2])/2)
    assert out["error"]**2 == pytest.approx(3+.39*np.sum((B[1]-B[2])**2))
