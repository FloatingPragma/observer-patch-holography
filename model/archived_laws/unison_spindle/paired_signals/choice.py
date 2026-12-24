"""Two decisions on the same contact. Rebuild all four words before reading meters."""
import base64
from hashlib import sha256
from itertools import combinations, product
import zlib

import numpy as np
from scipy.sparse.csgraph import shortest_path

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import balance, connection, later, reader
from .. import spread

LENGTH = 32
LONG = 48
STOP = 128


def choose(info, bits):
    _, events = later.marked(info, dict(lo=bits, hi=0))
    n = min(STOP, info['passes'])
    return min(((u, t, e) for (t, e, _), (u, f, _) in combinations(events, 2)
                if e == f and t+LENGTH <= u and u+LENGTH < n), default=None)


def gains(layout, words):
    code = words[layout.pair[:, 0], :, layout.slot[:, 0]].T.astype(int)
    return code//3 % 3-code//27


def disclosed(info, bits, pair):
    """Erase both choices. Check that the neutral ledger is identical on the orbit."""
    u, t, e = pair
    layout = reader.layout(info)
    visits, order, index, _, _ = appointments(info)
    words = sphere._codes(info).reshape(layout.n, -1, 3)
    ledger = gains(layout, words)
    hidden = bits[[t, u], e].astype(int)
    ledger[[t, u], e] -= hidden
    ledger[[t+1, u+1], e] += hidden
    for assignment in product((False, True), repeat=2):
        test = bits.copy()
        test[[t, u], e] = assignment
        candidate = words.copy()
        for rev in (False, True):
            layers = sphere._layers(order, visits, rev)
            for k in (t, u):
                loads = words[:, k, 0]//27
                for i in (k, k+1):
                    current = sphere._pass(loads, layers, test[i, index].astype(np.uint8))
                    flags = int((loads == 0).any())+2*int((loads == 2).any())
                    if flags != info['stop_flags'][i+1]:
                        return None
                    if rev:
                        np.testing.assert_array_equal(current, candidate[:, i])
                    candidate[:, i] = current
                np.testing.assert_array_equal(loads, words[:, k+1, -1]//3 % 3)
        check = gains(layout, candidate)
        check[[t, u], e] -= assignment
        check[[t+1, u+1], e] += assignment
        np.testing.assert_array_equal(ledger, check)
        raw = candidate.tobytes()
        changed = dict(info, records=base64.b64encode(zlib.compress(raw)).decode(),
                       records_sha256=sha256(raw).hexdigest())
        if choose(changed, test) != pair:
            return None
    return ledger


def forecasts(mesh, initial, ledger, sender, when, length=LENGTH):
    """Positive and negative settings. Nothing after the last requested meter enters."""
    link = initial
    electric = np.zeros_like(initial)
    for gain in ledger[:when]:
        link, electric = mesh.step(link, electric, gain)
    out = []
    for bit in (1, 0):
        v, field = link, electric
        expected = []
        for j in range(length):
            gain = ledger[when+j].copy()
            if j < 2:
                gain[sender] += (1-2*j)*bit
            v, field = mesh.step(v, field, gain)
            expected.append(connection.channels(mesh.loops(v)))
        out.append(np.asarray(expected))
    return out


def hypotheses(info, initial_contrast, pair, ledger, first, *, second=None):
    """The extended windows can overlap. Then disclose only the opposite bit."""
    u, t, e = pair
    layout = reader.layout(info)
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, layout.pair)
    z = np.sqrt(connection.S)*initial_contrast/2
    c = np.expm1(1j*z)[:, None, None]
    link = np.eye(5)+c*ports.P[layout.port]+c.conj()*ports.Q[layout.port]
    for k in (t, u):
        settings = ledger.copy()
        if k == u:
            settings[t:t+2, e] += int(first)*np.array([1, -1])
        elif second is not None:
            settings[u:u+2, e] += int(second)*np.array([1, -1])
        length = LENGTH if second is None else LONG
        positive, negative = forecasts(mesh, link, settings, e, k, length)
        yield k, positive, negative


def axes(info, initial_contrast, pair, ledger, first, *, second=None):
    incidence = abs(balance.loops(info, balance.design(info)[0]))
    path = shortest_path(incidence.T@incidence > 0, directed=False, unweighted=True)
    dist = path[incidence[pair[2]] != 0].min(axis=0)
    bands = {'near': (dist >= 1) & (dist <= 3), 'far': dist >= 7}
    for k, positive, negative in hypotheses(info, initial_contrast, pair, ledger,
                                             first, second=second):
        # A fixed orientation in the unresolved bins, independent of the actual sign.
        main, side = spread.axes(positive, negative, 1)
        for axis in (main, side):
            np.testing.assert_allclose(spread.dot(axis, axis), 1., atol=1.e-10, rtol=0.)
        np.testing.assert_allclose(spread.dot(main, side), 0., atol=1.e-10, rtol=0.)
        yield k, bands, main, side


def measure(info, tape, *, extended=False):
    bits = tape['lo'] > tape['hi']
    pair = choose(info, bits)
    if pair is None:
        return 'no pair', None
    ledger = disclosed(info, bits, pair)
    if ledger is None:
        return 'selection changes', None
    u, t, e = pair
    if extended and u+LONG >= info['passes']:
        return 'short follow-up', None
    settings = axes(info, tape['lo'][0]-tape['hi'][0], pair, ledger, bits[t, e],
                    second=bits[u, e] if extended else None)
    matches = []
    for k, bands, main, side in settings:
        y = tape['rate'][k+1:k+1+len(main)]
        sign = 2*int(bits[k, e])-1
        readings = [spread.dot(y, axis) for axis in (main, side)]
        result = dict(label=k+1, sign=sign)
        for name, mask in bands.items():
            traces = np.array([a[:, mask].sum(axis=1) for a in readings])
            result[name] = (int(mask.sum()), sign*traces)
        matches.append(result)
    return 'paired', (int(e), reader.layout(info).pair[e].tolist(), matches)
