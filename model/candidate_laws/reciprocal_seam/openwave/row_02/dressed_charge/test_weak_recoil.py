"""Direct generator matrix elements and unseen counterflow settings."""
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_recoil as w


@pytest.fixture(scope="module")
def result():
    return w.run()


def exact_curvature(name, col, field):
    """Sum over unordered transitions. A lower and an upper can move oppositely."""
    f = w.f
    state = f.states(name)[:, col]
    # The distance classes to the receiving axis give four heights.
    adj = f.cur.ob.marker.geometry()[0]
    axis = 10
    z = (2*adj[axis]-1)/np.sqrt(5)
    z[axis] = 1.
    z[f.cur.ob.chamber()[2][axis]] = -1.
    words = [(l, u) for l, u in f.cur.ob.WORDS] if name == "held" else [
        (l, k, u) for u, l, k in f.weak.WORDS]
    loc = np.array([[sum(z[i] for i in word[:-1]), z[word[-1]]] for word in words])
    index = {x: i for i, x in enumerate(words)}
    response = np.zeros((2, 2))
    for e, (a, b) in enumerate(f.cur.EDGES):
        swap = {a: b, b: a}
        r = f.overlap()[e] if field else 1.
        for i, word in enumerate(words):
            dest = [swap.get(x, x) for x in word]
            j = index[(*sorted(dest[:-1]), dest[-1])]
            if j <= i:
                continue
            weight = r if (a in word[:-1]) != (b in word[:-1]) else 1.
            d = loc[j]-loc[i]
            response += np.real(state[i].conjugate()*state[j])*weight*np.outer(d, d)
    return response


@pytest.mark.parametrize("panel", ("internal", "electrical"))
def test_both_stocks_and_every_weight(result, panel):
    data = result[panel]
    assert data["contrast"][0] > .009
    assert min(data["floors"]) > .08
    for j, k in enumerate((0, 2)):
        d = np.zeros((2, 2))
        for name in ("held", "doublet"):
            a = exact_curvature(name, k, panel == "electrical")
            bank = data["banks"][j]
            b = w.read(np.array(bank[name]))
            assert np.max(abs(a-b)) < 1.5*w.DERR
            d += a if name == "doublet" else -a
        assert np.linalg.eigvalsh(d)[0] >= data["floors"][j]
        opposite = np.array([1., -1.])
        for lo, hi in data["opposite"][j].values():
            assert lo < opposite@d@opposite < hi


def test_reader_rejects_missing_settings_and_counts(result):
    bank = result["internal"]["banks"][0]
    with pytest.raises(ValueError):
        w.read(np.array(bank["doublet"])[:2])
    with pytest.raises(ValueError):
        w.counterflow(np.array(bank["opposite"]["held"])[:, :-1])
    with pytest.raises(ValueError):
        w.assess([bank])
