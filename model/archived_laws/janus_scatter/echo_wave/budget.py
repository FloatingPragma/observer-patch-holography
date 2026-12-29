"""A gateway's joint record and a separate return test for its transmission."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .budget_panel import COUNT, START
from .detector import clocks, opposite, second, unpack, verdict
from .reader import paired_blocks


def words(route, x, left, right, outward):
    """Retain the route, one input and both outside outputs. Add one report."""
    if np.any((route == 1) & (left != x)) or np.any((route == -1) & (right != x)):
        raise ValueError("The indicated turn failed to transmit")
    reflection = 4*(x > 0) + 2*(left > 0) + (right > 0)
    free = np.where(route == 1, right, left)
    turn = 8 + 4*(route == 1) + 2*(x > 0) + (free > 0)
    coarse = np.where(route == 0, reflection, turn)
    fine = np.where(route == 0, reflection+8*(outward > 0), turn+8)
    return coarse, fine


def products(original, returned, fresh):
    """No slot selection or routing information enters this comparison."""
    return np.stack((original*returned, original*fresh), axis=-1)


def first(pages, edge, reverse):
    size, m, _ = pages.shape

    def triples(values):
        return values.reshape(size, m//3, 3)

    x = triples(verdict(pages[:, :, 0]))
    y = triples(verdict(pages[:, edge, 3]))
    reading = products(x[:, :, 0], y[:, :, 0], triples(verdict(pages[:, :, 4]))[:, :, 0])
    parity = np.prod(x*y, axis=2)
    incoming = triples(second(pages[:, :, 0]))
    local = triples(second(pages[:, edge, 0]))
    prior = np.where(np.abs(local.sum(axis=2, keepdims=True)) == 3, incoming, local)
    # The minority differs from both other reports. All ties use slot zero.
    selected = (prior == -prior.sum(axis=2, keepdims=True)).argmax(axis=2)

    def report(position):
        signs = triples(second(pages[:, edge, position]))
        return np.take_along_axis(signs, selected[..., None], axis=2)[..., 0]

    outward = report(1)
    changed = outward != report(2)
    route = clocks(pages, edge, reverse, False)[-1][:, :, 0]
    if np.any(parity != (np.where(route == 0, -1, 1) if reverse else 1)):
        raise ValueError("Sender parity contradicts the service")
    coarse, fine = words(route, x[:, :, 0], y[:, :, 1], y[:, :, 2], outward)
    return coarse, fine, changed, route, reading


def readings(directory):
    edge = opposite(contacts(20))
    digest, packets = sha256(), sha256()
    data = []
    for block in paired_blocks(directory, START, COUNT, 20, 48, False):
        digest.update(block["digest"].tobytes())
        packets.update(block.tobytes())
        a, b = [unpack(block["words"][:, arm], edge) for arm in (0, 1)]
        if np.any(a[:, :, 0] != b[:, :, 0]) or np.any((a ^ b) & 2):
            raise ValueError("Different openings or second signs")
        coarse, fine, changed, route, reverse = first(a, edge, True)
        _, _, control, other, positive = first(b, edge, False)
        if np.any(other != route) or np.any(control != changed):
            raise ValueError("Mismatched control")
        data.append((coarse, fine, changed, route, reverse, positive))

    coarse, fine, changed, route, reverse, positive = map(np.concatenate, zip(*data, strict=True))
    groups = []
    for flag in (False, True):
        idx = changed == flag
        groups.append(dict(changed=flag, count=int(idx.sum()), turns=int((route[idx] != 0).sum()),
                           reverse=reverse[idx].sum(axis=0).tolist(),
                           positive=positive[idx].sum(axis=0).tolist()))
    return dict(count=len(coarse), digest=digest.hexdigest(), packets=packets.hexdigest(),
                coarse=np.bincount(coarse.ravel(), minlength=16).tolist(),
                fine=np.bincount(fine.ravel(), minlength=24).tolist(), groups=groups)


if __name__ == "__main__":
    print(json.dumps(readings(Path(sys.argv[1])), indent=2))
