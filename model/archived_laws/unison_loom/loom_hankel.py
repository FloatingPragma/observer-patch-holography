"""Isolated Loom hands. Keep ideal conditional tables separate from archive signs."""
from itertools import permutations, product
import json

import numpy as np

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_weave import algebra, extension, extension_check as bins, hankel
from . import law, reader


def exact():
    """Six modular minors in the specified port calibration, no sampled inputs."""
    return dict(
        prime=algebra.PRIME,
        single_write=[hankel.certificate(order) for order in permutations(algebra.FACE)],
        locked_port_rank=len(hankel.pivots(hankel.coefficients([0, 0, 0]))),
        lie_rank=algebra.bracket_rank([algebra.H[j] for j in algebra.FACE]),
    )


def probability(order, angles, basis):
    """Conditional probability of one plus sign on an isolated home."""
    ray = reader.RESET.copy()
    for triple in angles:
        ray[3:] *= np.exp(-1j*np.pi/6)
        for port, angle in zip(order, triple, strict=True):
            ray = ports.pulse(int(port), angle) @ ray
    return float(abs(ray[0] + (-1j if basis else 1)*ray[3])**2/2)


def isolated(info, tape, mask):
    """Select by contacts. Neither sign outcomes nor electric estimates enter."""
    t, n = info['passes'], len(info['faces'])
    mesh = reader.layout(info)
    edges = np.empty((n, 3), int)
    edges[mesh.pair, mesh.slot] = np.arange(len(mesh.pair))[:, None]
    codes = sphere._codes(info).reshape(n, t, 3).transpose(1, 0, 2).astype(int)
    if not np.array_equal((codes//27 != codes//3 % 3).any(axis=2), mask):
        raise ValueError('missing sign or false trigger')
    z = (tape['lo']-tape['hi'])*np.sqrt(reader.S)/2
    events = []
    for length in (2, 3):
        for end, home in np.argwhere(hankel.events(codes, length)):
            start = end+1-length
            order = mesh.port[edges[home]]
            if sorted(order) != list(algebra.FACE):
                raise ValueError('not a complete face')
            peers = np.asarray(info['partners'][home])
            angles = z[start:end+1, edges[home]]*np.sign(peers-home)
            word = codes[start:end+1, home]
            total = word//27 + word//9 % 3
            if np.any(angles == 0) or not np.array_equal(
                    word//3 % 3, (total+(angles > 0))//2):
                raise ValueError('contrast and recorded split differ')
            probs = dict(
                native=probability(order, angles, home % 2),
                reset_before_last=probability(order, angles[-1:], home % 2),
                one_port=probability([0, 0, 0], angles, home % 2),
                reversed_slots=probability(order[::-1], angles[:, ::-1], home % 2),
                fair=.5,
                uniform_five=.2,
            )
            events.append(dict(
                home=int(home), start=int(start+1), read=int(end+1), length=length,
                order=order.tolist(), contrasts=angles.tolist(), p_plus=probs,
            ))
    return events


def trial(key, entry):
    info, tape, signs, receipts = receive(law.HERE/'records'/key)
    if (receipts != entry['receipts'] or info['passes'] != entry['writes']
            or info['stop_flags'][-1] == 3 or np.count_nonzero(signs) != entry['signs']):
        raise ValueError('wrong delivery')
    events = isolated(info, tape, signs != 0)
    for e in events:
        e['sign'] = int(signs[e['read']-1, e['home']])
    return dict(writes=info['passes'], all_signs=entry['signs'], receipts=receipts,
                two=sum(e['length'] == 2 for e in events),
                three=sum(e['length'] == 3 for e in events), events=events)


def scores(events):
    """Each gain compares probabilities on the same observed signs, in nats."""
    plus = np.array([e['sign'] > 0 for e in events])
    p = {k: np.array([e['p_plus'][k] for e in events]) for k in events[0]['p_plus']}
    native = p.pop('native')
    count = np.ones(1)
    for a in native:
        count = np.convolve(count, [1-a, a])
    result = {}
    for k, rival in p.items():
        for prob in (native, rival):
            if not np.all((0 < prob) & (prob < 1)):
                raise ValueError('boundary probability')
        a, b = np.log(native/rival), np.log((1-native)/(1-rival))
        result[k] = dict(nats=float(np.where(plus, a, b).sum()),
                         expected=float((native*a + (1-native)*b).sum()),
                         sd=float(np.sqrt(np.sum(native*(1-native)*(a-b)**2))))
    return dict(n=len(events), positive=int(plus.sum()), expected_plus=float(native.sum()),
                lower_tail=float(count[:plus.sum()+1].sum()), gains=result)


def ideal(event):
    """Calculate ideal bin laws at the observed order, parity and fixed sign pattern.

    No recorded final outcome or empirical frequency enters this function.
    The sign of a contrast differs from the sign measured on the hand.
    """
    order = tuple(event['order'])
    sigma = np.sign(event['contrasts'])
    if sigma.shape != (3, 3) or not np.all(sigma) or sorted(order) != list(algebra.FACE):
        raise ValueError('need one isolated three-write context')
    harmonics, moments = bins._moments()
    native = dict(zip(bins.FACE, bins._native(), strict=True))
    clock = bins._action(np.diag([1, 1, 1] + [np.exp(-1j*np.pi/6)]*2))

    def channel(signs):
        layers = [bins._bins(f*native[j], moments) for f, j in zip(signs, order, strict=True)]
        return np.array([c @ b @ a @ clock for a, b, c in product(*layers)])

    prefix, middle, suffix = map(channel, sigma)
    initial = np.array([1, 0, 0, 1, 0])/np.sqrt(2)
    view = initial.astype(complex)
    if event['home'] % 2:
        view[3] *= 1j
    left = np.outer(view.conj(), view).ravel() @ suffix
    right = (prefix @ np.outer(initial, initial).ravel()).T
    probabilities = left @ middle @ right
    if (np.max(abs(probabilities.imag)) > 1e-12 or probabilities.real.min() < 0
            or probabilities.real.max() > 1):
        raise ValueError('invalid probability table')
    slopes, rows, cols, zero = bins.identify(probabilities.real, harmonics, moments)
    # Interpolation used magnitudes. Convert to derivatives in signed local angle.
    slopes *= sigma[1, :, None, None]
    answer, rotations = extension.complete(slopes, order, bins.CELL_SEAMS)
    gram = -np.einsum('ijk,lkj->il', answer, answer)/10
    return dict(
        input='Calculated conditional bin probabilities, no sampled frequencies',
        order=list(order), contrast_signs=sigma.astype(int).tolist(),
        bin_edges=list(range(6)), shape=list(probabilities.shape),
        baseline_condition=float(np.linalg.cond(zero)),
        rotations=rotations, gram_eigenvalues=np.linalg.eigvalsh(gram).tolist(),
        validation=bins.validate(answer, (left[rows], clock @ right[:, cols], zero)),
    )


def audit():
    manifest = json.loads((law.HERE/'manifest.json').read_text())
    if set(manifest) != {f'L{l}-{s}' for l, s in law.BOOKINGS}:
        raise ValueError('incomplete archive')
    runs = {k: trial(k, entry) for k, entry in manifest.items()}
    events = [(k, e) for k, run in runs.items() for e in run['events']]
    triples = [(k, e) for k, e in events if e['length'] == 3]
    if len(triples) != 1:
        raise ValueError('expected a unique three-write context')
    key, example = triples[0]
    groups = dict(L1='L1', L2='L2', pooled='L')
    return dict(exact=exact(), deliveries=runs,
                scores={name: scores([e for k, e in events if k.startswith(prefix)])
                        for name, prefix in groups.items()},
                ideal=dict(key=key, home=example['home'], read=example['read'], **ideal(example)))


if __name__ == '__main__':
    (law.HERE/'loom_hankel.json').write_text(json.dumps(audit(), indent=2, allow_nan=False)+'\n')
