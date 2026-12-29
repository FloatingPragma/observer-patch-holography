"""Read local contacts. Only opening verdicts and fresh B verdicts enter the wave scores."""
import numpy as np


def opposite(near):
    edge = np.array([3*j+near[j].index(i) for i, row in enumerate(near) for j in row])
    if not np.array_equal(edge[edge], np.arange(len(edge))):
        raise ValueError("Nonreciprocal slots")
    return edge


def unpack(raw, edge):
    """Match the three recipients, then retain only the page sent on each contact."""
    size, m, length = raw.shape
    # On disk, a home keeps the contact words in each successive entry.
    books = raw.reshape(size, m//3, 3*length)
    opening = books[:, :, :9].reshape(size, m, 1, 3)
    later = books[:, :, 9:].reshape(size, m//3, -1, 3, 9)
    copies = np.concatenate((opening, later.swapaxes(2, 3).reshape(size, m, -1, 3)), axis=2)
    # The whole word reaches each neighbour. Move to author order.
    grouped = copies[:, edge].reshape(size, m//3, 3, -1, 3)
    if not np.all(grouped == grouped[:, :, :1]):
        raise ValueError("Conflicting copies")
    if np.any(raw >= 16) or np.any((((raw ^ (raw >> 1) ^ (raw >> 2)) & 1) != 1)):
        raise ValueError("Bad page")
    incoming = copies[:, np.arange(m), :, edge % 3].transpose(1, 0, 2)
    if incoming.shape != (size, m, length//3):
        raise ValueError("Wrong detector dimensions")
    if np.any(incoming[:, :, 0] >> 3):
        raise ValueError("Opening question")
    words = incoming[:, :, 1:].reshape(size, m, -1, 3)
    if np.any((words >> 3) != (1, 0, 0)):
        raise ValueError("Question order")
    return incoming.astype(np.int64)


def verdict(page):
    return 2*((page >> 2) & 1)-1


def second(page):
    return 2*((page >> 1) & 1)-1


def propagate(x, edge):
    """Three times the reflected field followed by transfer."""
    rows = x.reshape(len(x), -1, 3)
    return (2*rows.sum(axis=2, keepdims=True)-3*rows).reshape(x.shape)[:, edge]


def scores(x, fresh, edge):
    """One integer numerator per settlement. No other readings available here."""
    if fresh.shape[:2] != x.shape or fresh.shape[2] < 5:
        raise ValueError("Five fresh panels required")
    f = x
    values = []
    for t in range(5):
        values.append((f*fresh[:, :, t]).sum(axis=1))
        f = propagate(f, edge)
    # Compare with a received answer one contact away, then with the
    # next cyclic slot at the starting home.
    values.append((x[:, edge]*fresh[:, :, 1]).sum(axis=1))
    stepped = np.roll(x.reshape(len(x), -1, 3), 1, axis=2).reshape(x.shape)
    values.append((stepped*fresh[:, :, 2]).sum(axis=1))
    values.append(fresh[:, :, 1].sum(axis=1))
    values.append((x*fresh[:, edge, 1]).reshape(len(x), -1, 3).prod(axis=2).sum(axis=1))
    return np.stack(values, axis=1)


def clocks(pages, edge, reverse, literal):
    """Audit the local decisions separately. Marks come from unused pairs at home 0."""
    size, m, _ = pages.shape
    active = pages.shape[2]//3

    def triples(data):
        return data.reshape(size, m//3, 3, active).transpose(0, 1, 3, 2)

    previous = pages[:, :, :-1:3]
    a, b = triples(pages[:, edge, 1::3]), triples(pages[:, edge, 2::3])
    initial = triples(verdict(previous))
    sent = triples(verdict(pages[:, edge, 3::3]))
    outcome = triples(second(previous))
    prior = triples(second(previous[:, edge]))

    def minority(s):
        return np.where((s == -s.sum(axis=-1, keepdims=True)).any(axis=-1),
                        (s == -s.sum(axis=-1, keepdims=True)).argmax(axis=-1), 3)

    local, remote = minority(prior), minority(outcome)
    selector = np.where(local == 3, remote, local)
    k = selector % 3
    turns = np.take_along_axis(second(a), k[..., None], axis=-1)[..., 0]
    failed = verdict(b) != initial
    changed = second(a) != second(b)
    gate = (failed if not literal else (verdict(a)*initial != verdict(b))) & ~changed
    back = np.take_along_axis(gate, k[..., None], axis=-1)[..., 0]
    rotated = np.take_along_axis(initial, (np.arange(3)-turns[..., None]) % 3, axis=-1)
    expected = np.where(back[..., None], -initial if reverse else initial, rotated)
    if not np.array_equal(expected, sent):
        raise ValueError("The arriving verdicts violate the local choice")
    order = (k[..., None]+np.arange(3)) % 3
    flags = np.take_along_axis(2*failed+changed, order, axis=-1)
    counts = np.stack([np.bincount(flags[..., i].ravel(), minlength=4) for i in range(3)])
    route = np.where(back, 0, turns)
    hist = np.array([(local == 3).sum(), (selector == 3).sum(),
                     (route == 0).sum(), (route == 1).sum(), (route == -1).sum()])
    marks = flags[:, 0, :4]
    return counts, hist, (marks[:, :, 1] % 2, marks[:, :, 2]//2), route


def stopping(values, marks):
    """Digit zero through three for a first mark. Digit four means no mark."""
    data = []
    for bits in marks:
        when = np.column_stack((bits, np.ones(len(values), dtype=int))).argmax(axis=1)
        timed = np.column_stack((values[:, 1:5]*[27, 9, 3, 1], np.zeros(len(values), dtype=int)))
        data.append((np.bincount(when, minlength=5), timed[np.arange(len(values)), when]))
    return np.stack([x[0] for x in data]), np.stack([x[1] for x in data], axis=1)
