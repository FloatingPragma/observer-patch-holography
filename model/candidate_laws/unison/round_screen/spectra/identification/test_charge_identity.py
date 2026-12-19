"""Cross-check the Arc charge reader without private simulator variables."""
from itertools import product

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from model.candidate_laws.unison import charge_modes, charge_paths as cp
from model.candidate_laws.unison.round_screen import geometry, law, receive
from model.candidate_laws.unison.round_screen.spectra.identification import charge_identity as ci


def test_support_for_every_pair():
    assert len(cp.PATHS) == 41
    paths = np.array(cp.PATHS)
    for i, j, win in product(range(3), range(3), (False, True, None)):
        for k, p in enumerate(paths):
            x, y = p[i], paths[:, j]
            u, v = p[i+1], paths[:, j+1]
            possible = (x+y == u+v) & (abs(u-v) <= 1)
            if win is not None:
                possible &= (u >= v) if win else (u <= v)
            bits = sum(1 << int(h) for h in np.flatnonzero(possible))
            assert cp.support(1 << k, i, j, win) == bits


@pytest.mark.parametrize("seed", [1801, 1802, 1803])
def test_bundled_arc(seed):
    info, tape, hands, _ = receive.both_with_hands(seed)
    contacts = charge_modes.contacts(info)
    winners = tape["lo"] > tape["hi"]
    fired = hands != 0
    requests = []

    def ask(t, e):
        requests.append((t, e))
        return winners[t, e]

    missing, (path, flux, late) = cp.decode(contacts, fired, ask)
    start = len(missing)
    assert start == {1801:4, 1802:4, 1803:5}[seed]
    assert len(requests) == start*winners.shape[1]+len(late)
    # Changing every direction outside the requested set is invisible to
    # the decoder. A changed vote can of course change an unconditioned run.
    blind = ~winners
    t, e = np.array(requests).T
    blind[t, e] = winners[t, e]
    _, (second, other, later) = cp.decode(contacts, fired, lambda k, i: blind[k, i])
    np.testing.assert_array_equal(second, path)
    np.testing.assert_array_equal(other, flux)
    assert later == late
    # A sign convention reversal exchanges vacancies and doubles.
    _, (negative, back, _) = cp.decode(contacts, fired, lambda k, i: not winners[k, i])
    np.testing.assert_array_equal(negative, 2-path)
    np.testing.assert_array_equal(back, -flux)
    held = receive.loads(info, tape)
    row = ci.compare(info, tape, hands, held)
    assert row["moves"]+row["losses"] == np.count_nonzero(held[start:])
    assert row["survivors"] == np.count_nonzero(path[0]-1)-2*row["losses"]
    with pytest.raises(ValueError, match="unmatched transfer"):
        ci.compare(info, tape, hands, -held)
    assert cp.decode(contacts, fired, ask, bound=1)[1] is None


def test_charge_scale_and_noise():
    info, tape, hands, _ = receive.both_with_hands(1802)
    chart = geometry.chart(info["faces"])
    g = ci.restoring.matrix(chart)
    pin = np.sqrt(1.5)/(2*chart.radius)
    # Independent dense coefficients on every opening/closing noise.
    rng = np.random.default_rng(42)
    w = rng.normal(size=(len(hands)-1, len(chart.area)))
    result = ci.estimate(tape, g, pin, 1, csr_matrix(w))
    coeff = np.diff(w, axis=0, prepend=np.zeros_like(w[:1]), append=np.zeros_like(w[:1]))
    drive = np.column_stack([w@g.toarray().T, pin*w])
    expected = ((coeff**2).sum()/(2*law.S)
                + (drive**2).sum()*(law.H**2/law.S+law.S/2))
    rate = tape["rate"]
    close = np.column_stack([tape["close"][:-1], rate[:-1, :, 2]])
    dot = (law.H*drive*close).sum()-(coeff*rate[:, :, 1]).sum()
    assert result["error"] == pytest.approx(np.sqrt(expected)/(w*w).sum())
    assert result["value"] == pytest.approx(dot/(w*w).sum())
    # A unit change along the template adds one to the estimated charge.
    shifted = rate.copy()
    shifted[1:, :, 1] += w.cumsum(axis=0)
    perturbed = ci.estimate(dict(tape, rate=shifted), g, pin, 1, csr_matrix(w))
    assert perturbed["value"] == pytest.approx(1+result["value"])
    assert ci.estimate(tape, g, pin, 1, csr_matrix(w.shape)) is None


def test_settled_or_inconsistent():
    info, tape, hands, _ = receive.both_with_hands(1801)
    contacts = charge_modes.contacts(info)
    # A lone firing cannot come from a transfer.
    single = np.zeros_like(hands[:1], bool)
    single[0, 0] = True
    with pytest.raises(ValueError, match="inconsistent"):
        cp.prefix(contacts, single, tape["lo"][:1] > tape["hi"][:1])
    assert not list(cp.completions(contacts, np.ones(single.shape[1], int), single))
    tape["rate"][0, 0, 3] = 1.
    with pytest.raises(ValueError, match="unforced"):
        ci.compare(info, tape, hands, None)


def test_clock_noise_and_alias():
    # Hundreds of turns fit the same signs at integer local waits.
    q = np.pi/6
    homes = np.arange(4000)
    gaps = np.ones_like(homes)
    plus = np.zeros_like(homes, bool)
    plus[0:3732:2] = True
    plus[1:1000:2] = True
    low, high = ci.hand_angle(gaps, homes, plus)["radians"]
    assert low < q < high
    assert "radians" not in ci.hand_angle(2*gaps, homes, plus)
    t = np.arange(1, 200)
    np.testing.assert_allclose(np.exp(1j*q*t), np.exp(1j*(q+16*np.pi)*t), atol=1.e-10)
    # A two-contact route followed by a later return. Check the actual
    # reset of the arrival home one write before the return.
    hands = np.array([[1, 0, 0], [1, 1, 1], [1, 0, 0], [1, 0, -1]])
    events = [(0, 1, 1, 0, 1), (0, 2, 1, 1, 2), (2, 3, -1, 2, 0)]
    row = ci.clocks(hands, 1, events)
    assert row["log_gain"] == pytest.approx(np.log((1+.99*np.cos(q))/2))
    assert row["intervals"] == 1 and row["labels"] == 2
    hands[2, 2] = -1
    with pytest.raises(ValueError, match="intervening reset"):
        ci.clocks(hands, 1, events)


def test_opening_aliases():
    # Check every reported alternative against the independent contact
    # schedule and the two-site fair split on a short actual prefix.
    info, tape, hands, _ = receive.both_with_hands(1801)
    contacts = charge_modes.contacts(info)
    bits = tape["lo"] > tape["hi"]
    data = ci.aliases(contacts, info["initial_loads"], hands[:1] != 0, bits[:1],
                      info["stop_flags"][:2])
    assert data
    for alias in data:
        q = np.array(info["initial_loads"])
        q[alias["home"]] = alias["load"]
        active = np.zeros(len(q), bool)
        index = {tuple(p):i for i, p in enumerate(np.array(contacts[:2]).T)}
        for layer in charge_modes.stages(info):
            for x, y in reversed(layer):
                total = q[x]+q[y]
                z = (total+int(bits[0, index[x, y]]))//2
                if z != q[x]:
                    active[x] = active[y] = True
                q[x], q[y] = z, total-z
        np.testing.assert_array_equal(active, hands[0] != 0)
        end = charge_modes.sphere._codes(info)[:, 2]//3 % 3
        assert np.flatnonzero(q != end).tolist() == alias["differs"]


def test_forecast_every_outcome():
    stages = [np.array([[0, 1], [2, 3]]), np.array([[1, 2]]), np.array([[0, 2]])]
    openings = np.array(list(product(range(3), repeat=4)))
    contacts = np.concatenate(stages)
    expected = cp.predict(stages, openings-1)
    actual = []
    for bits in product(range(2), repeat=len(contacts)):
        q = openings.copy()
        for (x, y), bit in zip(contacts, bits, strict=True):
            total = q[:, x]+q[:, y]
            q[:, x] = (total+bit)//2
            q[:, y] = total-q[:, x]
        actual.append(q-1)
    np.testing.assert_array_equal(np.mean(actual, axis=0), expected)
    # Check losses against a dense product, including the batch boundary.
    targets = np.vstack(actual)+1
    given = np.tile(openings, (len(actual), 1))
    row = cp.forecast(stages, given, targets)
    q = given-1
    R = np.eye(4)
    for x, y in contacts:
        R[[x, y]] = (R[x]+R[y])/2
    mean = q@R.T
    assert np.any(mean != q@R)
    for key, alt in (("stay", q), ("uniform", q.mean(axis=1, keepdims=True)), ("reverse", q@R)):
        gain = np.sum((targets-1-alt)**2)-np.sum((targets-1-mean)**2)
        assert row[key]["gain"] == row[key]["separation"] == gain
    with pytest.raises(ValueError, match="unmatched"):
        cp.forecast(stages, given, targets[1:])


def test_online_prefix_and_common_field():
    info, tape, hands, _ = receive.both_with_hands(1803)
    contacts = charge_modes.contacts(info)
    lo, hi = tape["lo"], tape["hi"]
    bits = lo > hi
    detector = hands != 0
    start, (path, _, _) = cp.decode(contacts, detector, lambda t, e: bits[t, e])
    # Hide everything past each current close. The next mean is unchanged.
    for k in range(len(start), len(hands)):
        seen = []

        def read(t, e):
            assert t < k
            seen.append((t, e))
            return bits[t, e]

        earlier, (prefix, _, _) = cp.decode(contacts, detector[:k], read)
        assert earlier == start and seen
        np.testing.assert_array_equal(prefix[-1], path[k-len(start)])
    # A common shift of both detector readings leaves every vote fixed.
    # A differential shift beyond the margin can change an odd outcome.
    shift = np.where(np.arange(lo.size).reshape(lo.shape) % 2, 9., -31.)
    same = lo+shift > hi+shift
    np.testing.assert_array_equal(same, bits)
    a, b = contacts[:2]
    q = np.array(info["initial_loads"])
    for e in cp.order(contacts):
        x, y = a[e], b[e]
        total = q[x]+q[y]
        if total % 2:
            changed = lo[0, e]+2*(hi[0, e]-lo[0, e]) > hi[0, e]
            assert (total+changed)//2 != (total+bits[0, e])//2
            break
        q[x] = q[y] = total//2
    else:
        pytest.fail("no odd contact")
