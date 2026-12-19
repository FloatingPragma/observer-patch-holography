"""A necessary ordering for any lossless translation of a binary comparison."""
import numpy as np


def traces(rec):
    p = rec['pair']
    difference = (p[:, 1]-p[:, 0])*(2*rec['bits']-1)[:, None, None, None]
    likelihood = np.sum((rec['y']-p.mean(1))*difference, axis=3)/3
    information = np.sum(difference**2, axis=3)/6
    return np.cumsum(information, axis=2), np.cumsum(likelihood, axis=2)


def margins(info, ratio):
    a = info[:, 0, :, None]
    b = info[:, 1, None, :]
    return ((a-ratio*b)/(1+ratio)).reshape(len(a), -1)


def reversal(info, lo, hi):
    """Find two pairs of prefixes. Check the worst endpoint of each inequality."""
    pos, neg = margins(info, hi), -margins(info, lo)
    pair = np.minimum(pos[:, None], neg[None, :])
    best = pair.max(axis=2)
    size = np.minimum(best, best.T)
    i, j = np.unravel_index(size.argmax(), size.shape)
    p = [pair[i, j].argmax(), pair[j, i].argmax()]
    labels = np.array(np.unravel_index(p, (info.shape[2],)*2)).T+1
    return i, j, labels, float(size[i, j])


def certificate(info, sources, lo=.1, hi=10.):
    i, j, labels, margin = reversal(info, lo, hi)
    if margin < .05:
        if hi-lo < 1.e-6:
            raise ValueError('no robust reversal')
        mid = np.sqrt(lo*hi)
        return certificate(info, sources, lo, mid)+certificate(info, sources, mid, hi)
    return [dict(lo=lo, hi=hi, sources=sources[[i, j]].tolist(),
                 labels=labels.tolist(), margin=margin)]


def witness(rec):
    I, L = traces(rec)
    sources = rec['design']['sources']
    midpoint = sources >= 12
    I, L, sources = I[midpoint], L[midpoint], sources[midpoint]
    i, j, labels, margin = reversal(I, 1., 1.)
    cells = []
    for a, b in labels-1:
        for s in [i, j]:
            m, n = I[s, 0, a], I[s, 1, b]
            cells.append(dict(source=int(sources[s]), writes=[int(a+1), int(b+1)],
                              first=float(m), second=float(n), difference=float(m-n),
                              measured=float(L[s, 0, a]-L[s, 1, b]),
                              sd=float(np.sqrt(2*(m+n)))))
    return dict(equal=cells, margin=margin, cover=certificate(I, sources))


def decisions(rec):
    info, ll = traces(rec)
    return dict(sources=rec['design']['sources'].tolist(), answers=rec['bits'].tolist(),
                correct=(ll[:, :, -1] > 0).sum(0).tolist(),
                minimum_log_lead=ll[:, :, -1].min(0).tolist(),
                minimum_expected=info[:, :, -1].min(0).tolist(),
                signed_correct=(rec['x'].sum(2) > 0).sum(0).tolist())
