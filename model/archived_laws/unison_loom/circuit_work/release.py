"""Condition only the supplied comparisons, then release until consent."""

from contextlib import contextmanager
from hashlib import sha256
from pathlib import Path
import json
import subprocess as sp
import sys
import numpy as np
from ...unison import versions
from ...unison_spindle import law as spindle
from .. import law as loom
from .opening import Draws, require
from .measure import read

PIN = "5e1371f8276a9b01989c3dbc855c178da660f31d"
BOOKINGS = [
    (31100000 + n + (1000 if direction < 0 else 0), direction, n, run)
    for direction in (1, -1)
    for n in (8, 32, 64, 128)
    for run in (True, False)
]


@contextmanager
def collider(root):
    def git(*args):
        return sp.check_output(["git", "-C", root, *args], text=True).strip()

    require(
        git("rev-parse", "HEAD") == PIN and not git("status", "--porcelain"), "Collider checkout"
    )
    with sp.Popen(
        ["node", spindle.HERE / "repair.mjs", root], stdin=sp.PIPE, stdout=sp.PIPE, text=True
    ) as proc:

        def serve(order, peers, loads, winner):
            msg = dict(order=order, visits=peers, start=loads.tolist(), coins=winner.tolist())
            print(json.dumps(msg), file=proc.stdin, flush=True)
            after, codes = json.loads(proc.stdout.readline())
            loads[:] = after
            return np.array(codes, dtype="u1").reshape(len(loads), 3)

        try:
            yield serve
        finally:
            proc.stdin.close()
            require(proc.wait() == 0, "Collider failure")


def settle(name, booking, service=None):
    exchange, stream = {"spindle": (spindle.Spindle, 638), "loom": (loom.Loom, 637)}[name]
    seed, direction, n, run = booking
    draws = Draws(seed, direction, n, run)
    sample = loom.simulate(
        1, seed, exchange=exchange, hand_stream=stream, draws=draws, collider=service
    )
    require(draws.left == 0, "early stop")
    versions.audit(*sample)
    return sample


def compare(x, y, *, hands):
    require(x[0] == y[0], "different journals")
    for a, b in zip(x[1 : 3 if hands else 2], y[1 : 3 if hands else 2], strict=True):
        require(a.keys() == b.keys(), "columns")
        for key in a:
            require(
                a[key].dtype == b[key].dtype
                and a[key].shape == b[key].shape
                and a[key].tobytes() == b[key].tobytes(),
                "replay " + key,
            )


def save(sample, folder):
    folder.mkdir()
    (folder / "home.json").write_text(
        json.dumps(sample[0], sort_keys=True) + "\n", encoding="utf8", newline="\n"
    )
    for name, obj in zip(("pass", "versions"), sample[1:], strict=True):
        np.savez_compressed(folder / (name + ".npz"), **obj)
    return {p.name: sha256(p.read_bytes()).hexdigest() for p in sorted(folder.iterdir())}


def load(folder):
    def arrays(name):
        with np.load(folder / name, allow_pickle=False) as data:
            return dict(data)

    return (
        json.loads((folder / "home.json").read_bytes()),
        arrays("pass.npz"),
        arrays("versions.npz"),
    )


def run(ld, output):
    output.mkdir(exist_ok=False)
    laws = ("spindle", "loom")
    reports = {}
    for name in laws:
        (output / name).mkdir()
        reports[name] = dict(
            law="Unison " + name.capitalize(),
            kernel=PIN,
            numpy=np.__version__,
            status="The final law remains open.",
            releases=[],
        )
    with collider(ld) as service:
        for booking in BOOKINGS:
            seed, direction, n, move = booking
            label = f"{seed}-" + ("circuit" if move else "hold")
            pair = []
            for name in laws:
                original = settle(name, booking, service)
                check = settle(name, booking)
                compare(original, check, hands=True)
                folder = output / name / label
                hashes = save(original, folder)
                sample = load(folder)
                compare(original, sample, hands=True)
                score = read(sample, n, direction, move)
                pair.append(sample)
                reports[name]["releases"].append(
                    dict(booking=booking, folder=label, files=hashes, **score)
                )
            compare(*pair, hands=False)
            print(
                label,
                score["writes"],
                round(score["four"]["reading"], 3),
                round(score["all"]["reading"], 3),
                flush=True,
            )
    for name, report in reports.items():
        p = output / name / "manifest.json"
        p.write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf8", newline="\n"
        )
        print(name, sha256(p.read_bytes()).hexdigest())


if __name__ == "__main__":
    print("Unison Spindle and Unison Loom. The final law remains open.")
    run(Path(sys.argv[1]), Path(sys.argv[2]))
