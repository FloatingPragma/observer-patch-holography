"""Time the two-proposal hand with its own records, without fixing its output."""

from argparse import ArgumentParser
import json
from pathlib import Path
from ..spindle_projection import wait
from ..unison_spindle.relative_orientation import step
from .measure import KEYS, ARMS, receive
from .generate import HERE
from hashlib import sha256


def run(root):
    pins = json.loads((HERE / "measured.json").read_bytes())
    rows = []
    unread = 0
    data = []
    ledgers = {k: {} for k in ARMS}
    for key in KEYS:
        packets = {}
        for arm in ARMS:
            ledgers[arm][key], packets[arm] = receive(root / arm, key)
        data.append((key, [packets["two"], packets["one"]]))
        routes = wait.histories(*packets["two"])
        pairs, censored = wait.pairs(routes, packets["two"][2])
        rows.extend(pairs)
        unread += censored
    for arm in ARMS:
        book = (json.dumps(ledgers[arm], sort_keys=True, indent=2) + "\n").encode()
        if sha256(book).hexdigest() != pins[arm]["pin"]:
            raise ValueError("unexpected panel")
    return dict(
        field=step.measure_step(data), two=wait.invert(rows, unread, "projection")
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    opt = p.parse_args()
    print(json.dumps(run(opt.root), allow_nan=False, indent=2))
