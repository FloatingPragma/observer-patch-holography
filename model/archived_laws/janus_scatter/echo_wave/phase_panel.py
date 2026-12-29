"""Run the phase test only on the unmodified service in the three-arm survey."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ...janus.fields.transit.erasure import contacts
from .detector import opposite, unpack, verdict
from .mixture import limits
from .phase import identify, modes
from .survey import blocks


def panels(directory, record):
    n = record["n"]
    edge = np.array(record["edge"])
    if not np.array_equal(edge, opposite(contacts(n))):
        raise ValueError("Different survey")
    first = {20: 54100000, 80: 54200000}[n]
    pairs = []
    for start, expected in zip((first, first+1024), record["packets"], strict=True):
        digest = sha256()
        for block in blocks(directory, n, start, 1024):
            digest.update(block.tobytes())
            pages = unpack(block["words"][:, 2], edge)
            pairs.append((verdict(pages[:, :, 0]), verdict(pages[:, edge, 1:14:3])))
        if digest.hexdigest() != expected:
            raise ValueError("Packets differ from the survey")
    x, answers = [np.concatenate(t) for t in zip(*pairs, strict=True)]
    projectors = list(modes(edge))
    out = []
    for t in (3, 0, 4, 2, 1):
        panel = answers[:, :, t].copy()
        real = identify(edge, projectors, x, panel)
        control = identify(edge, projectors, np.roll(x, len(x)//2, axis=0), panel)
        out.append(dict(t=t, measured=real, disconnected=control))
    return dict(n=n, readings=out, mixture=limits(edge, x, answers))


if __name__ == "__main__":
    for line in Path(sys.argv[2]).read_text().splitlines():
        print(json.dumps(panels(Path(sys.argv[1]), json.loads(line)), separators=(",", ":")))
