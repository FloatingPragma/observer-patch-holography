"""Two concealed sends. Count reports until the receivers can decide either sign."""
import argparse
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse.csgraph import shortest_path
from scipy.stats import chi2

from ...chime import ports
from ...unison_loom import balance, reader
from ..paired_signals import choice
from . import meters

WORDS = np.array([[0, 0], [0, 1], [1, 0], [1, 1]])
SAMPLE = 14
PANELS = SAMPLE*2*2*2  # two bands, two instruments and two implementations
BIT_LIMIT = np.log(PANELS*2*2/.001)  # two sends, two wrong words
WORD_LIMIT = np.log(PANELS*3/.001)
READERS = ('calibrated', 'direction')


def forecasts(info, initialization, pair, ledger):
    """Neither answer enters. Keep common reports only once for the joint test."""
    u, t, _ = pair
    times, first = np.unique((np.array([t, u])[:, None]+1+np.arange(choice.LONG)).ravel(),
                             return_index=True)
    by_send = [{}, {}]
    for fixed in (0, 1):
        for k, p, q in choice.hypotheses(info, initialization, pair, ledger,
                                         fixed, second=fixed):
            j = int(k == u)
            for bit, x in enumerate((q, p)):
                label = (bit, fixed) if j == 0 else (fixed, bit)
                by_send[j][label] = x
    shared = max(0, t+choice.LONG-u)
    fields = []
    for word in map(tuple, WORDS):
        a, b = [v[word] for v in by_send]
        if shared:
            np.testing.assert_array_equal(a[-shared:], b[:shared])
        fields.append(np.concatenate([a, b])[first])
    return times, np.stack(fields)


def groups(info, edge):
    links = abs(balance.loops(info, balance.design(info)[0]))
    hops = shortest_path(links.T@links > 0, directed=False, unweighted=True)
    d = hops[links[edge] != 0].min(axis=0)
    return dict(near=(d >= 1) & (d <= 3), far=d >= 7)


def alternate(info, initialization, pair, ledger, times):
    """Rebuild the four fields with Taylor drift and independent loop derivatives."""
    u, t, e = pair
    mesh = reader.layout(info)
    start = reader.pulses(ports.H[mesh.port], np.sqrt(reader.S)/2*initialization)
    predictions = []
    for word in WORDS:
        gain = ledger.copy()
        gain[[t, u], e] += word
        gain[[t+1, u+1], e] -= word
        link, field = start, np.zeros_like(start)
        out = []
        for k in range(times[-1]+1):
            loops, gradient = reader.loops_and_gradient(mesh, link)
            out.append(loops)
            field += gain[k, :, None, None]*reader.Y-reader.H*gradient
            link = link@reader.drift(field)
        predictions.append(np.array(out)[times])
    return np.stack(predictions)


def remove_common(diff, common):
    """Per loop and label, project off the common direction of the two words."""
    norm = np.sum(common**2, axis=-1, keepdims=True)
    dot = np.sum(common*diff, axis=-1, keepdims=True)
    return diff-common*np.divide(dot, norm, out=np.zeros_like(dot), where=norm != 0.)


def increments(fields, y, other=None):
    """Per report, both readers' evidence for each ordered pair of words."""
    if fields.shape != (4,)+y.shape or y.ndim != 3 or y.shape[-1] != 4:
        raise ValueError('incomplete loop records')
    score = np.zeros((2, len(y), 4, 4))
    for a, b in combinations(range(4), 2):
        diff = fields[a]-fields[b]
        mean = (fields[a]+fields[b])/2
        score[0, :, a, b] = np.sum(diff*(y-mean), axis=(1, 2))/3
        score[0, :, b, a] = -score[0, :, a, b]
        projected = remove_common(diff, mean)
        if other is not None:
            # Charge the worst conditional mean at each loop to the null.
            for i, j, v in ((a, b, diff), (b, a, -diff)):
                shift = np.sum(v*(other[j]-fields[j]), axis=-1)
                score[0, :, i, j] -= np.maximum(shift, 0.).sum(axis=1)/3
            # An arbitrary positive gain could amplify any wrong-way component.
            # Drop this loop on both orientations of the comparison if needed.
            for version in (fields, other):
                bad = ((np.sum(projected*version[b], axis=-1) > 0) |
                       (np.sum(projected*version[a], axis=-1) < 0))
                projected[bad] = 0.
        signal = np.sum(projected*y, axis=(1, 2))/6
        cost = np.sum(projected**2, axis=(1, 2))/24
        score[1, :, a, b] = signal-cost
        score[1, :, b, a] = -signal-cost
    return score


def decide(logs, lags, classes, limit):
    """At the first accepted prefix one word beats every rival class."""
    rival = classes[None, :] != classes[:, None]
    worst = np.where(rival, np.cumsum(logs, axis=0), np.inf).min(axis=2)
    hit = np.flatnonzero(worst.max(axis=1) > limit)
    if not len(hit):
        return None
    t = hit[0]
    answers = np.unique(classes[worst[t] > limit])
    if len(answers) != 1:
        raise ArithmeticError('simultaneous opposite decisions')
    return [int(lags[t]), int(answers[0])]


def decode(times, pair, scores):
    """Use only the tested window for a bit. Use the union for both bits."""
    u, t, _ = pair
    result = []
    for j, k in enumerate([t, u]):
        keep = (times > k) & (times <= k+choice.LONG)
        if keep.sum() != choice.LONG:
            raise ValueError('missing reports')
        result.append(decide(scores[keep], times[keep]-k, WORDS[:, j], BIT_LIMIT))
    # A joint result cannot identify the second choice before its first effect.
    result.append(decide(scores, times-u, np.arange(4), WORD_LIMIT))
    if result[2] is not None and result[2][0] <= 0:
        raise ValueError('premature second answer')
    return result


def decode_both(pair, layout, initial, ledger, readings):
    """Only the public layout, first contrasts, erased gains and loop readings."""
    times, fields = forecasts(layout, initial, pair, ledger)
    second = alternate(layout, initial, pair, ledger, times)
    answer, original, residuals = {}, {}, {}
    for band, mask in groups(layout, pair[2]).items():
        y = readings[times][:, mask]
        panel = fields[:, :, mask]
        scores = increments(panel, y, second[:, :, mask])
        original[band] = {name:decode(times, pair, s)
                          for name, s in zip(READERS, increments(panel, y), strict=True)}
        answer[band] = {name:decode(times, pair, s)
                        for name, s in zip(READERS, scores, strict=True)}
        residuals[band] = ((panel-y)**2).sum(axis=(1, 2, 3))/3, y.size
    return answer, original, residuals, len(times), float(abs(fields-second).max())


def compare(pair, info, tape, ledger):
    u, t, e = pair
    if not 0 < t < u or u+choice.LONG >= len(ledger):
        raise ValueError('missing initial or final comparison')
    layout = {key:info[key] for key in ('level', 'faces', 'neighbors', 'partners', 'ballots')}
    initial = tape['lo'][0]-tape['hi'][0]
    answer, original, residuals, size, error = decode_both(
        pair, layout, initial, ledger, tape['rate'])
    truth = (tape['lo'][[t, u], e] > tape['hi'][[t, u], e]).astype(int)
    index = int(2*truth[0]+truth[1])
    tails = {}
    for name, (values, n) in residuals.items():
        tails[name] = float(2*min(chi2.cdf(values[index], n), chi2.sf(values[index], n)))
    return dict(launch=[t+1, u+1, e], truth=[*truth.tolist(), index], union=size,
                decisions=answer, residual_tail=tails, max_difference=error,
                original=original if original != answer else None)


def summary(cases):
    result = {}
    for band in ('near', 'far'):
        for method in READERS:
            counts = []
            for j in range(3):
                right, wrong = [], 0
                for item in cases.values():
                    hit = item['decisions'][band][method][j]
                    if hit is None:
                        continue
                    if hit[1] == item['truth'][j]:
                        right.append(hit[0])
                    else:
                        wrong += 1
                counts.append(dict(right=len(right), wrong=wrong, censored=len(cases)-len(right)-wrong,
                                   lags=[min(right), float(np.median(right)), max(right)]
                                   if right else None))
            result[band+'_'+method] = counts
    return result


def report(root):
    out = {}
    for arm in ('spindle', 'javascript'):
        cases = {key:compare(pair, info, tape, ledger)
                 for key, pair, info, tape, _, ledger in meters.sample(root, arm)}
        if len(cases) != SAMPLE:
            raise ValueError('wrong repeated sample')
        out[arm] = dict(summary=summary(cases), cases=cases)
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    print(json.dumps(report(parser.parse_args().root), allow_nan=False, separators=(',', ':')))
