"""Full fresh-detector runs. Save receiver readings and digests of the full replays."""

from hashlib import sha256
from pathlib import Path
import json
import sys

import numpy as np

from ...unison_loom import reader
from .run import BASE, HERE, pin, s

SETTINGS = dict(b15=(16, 167150), b109=(110, 1671090))


def design(baseline, treatments):
    return {
        f"{k}-{i}": (k, i, baseline if i == 0 else treatments)
        for k in SETTINGS
        for i in range(2)
    }


def receive(root, key):
    case = json.loads((root / "manifest.json").read_bytes())["cases"][key]
    folder = root / key
    if case["files"] != {k: s.digest(folder / k) for k in s.run.booking.FILES}:
        raise ValueError("wrong archive")
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as a, np.load(folder / "versions.npz") as b:
        sample = log, dict(a), dict(b)
    if (log["level"], log["seed"], log["passes"], log["strict_repairs"]) != (
        3,
        1663001,
        case["writes"],
        case["strict"],
    ) or s.run.check_copies(*sample) != case["seals"]:
        raise ValueError("different settlement or receiver")
    return s.law.deliver(*sample, 0)[:3]


def address(info, a, b):
    pair = reader.layout(info).pair
    (e,) = np.flatnonzero(np.all(pair == sorted((a, b)), axis=1))
    return int(e)


def local(info, tape, home):
    edges = np.any(reader.layout(info).pair == home, axis=1)
    return {k: tape[k][:, edges] for k in ("lo", "hi", "close")} | dict(
        rate=tape["rate"][:, info["faces"][home]]
    )


def one(job):
    kernel, root, key, (arm, i, training) = job
    trainkey = BASE + ("-" + arm if i else "")
    old, meters, sign = receive(training, trainkey)
    if arm == "reply":
        write, stream = 174, 1671740
        edge = address(old, 0, 256)
    else:
        write, stream = SETTINGS[arm]
        edge = address(old, 1279, 1278 if arm == "b15" else 1276)
    setting = dict(exchange=(write, [edge] if i else []), meter_stream=stream + i)
    with s.versions.active_reads(s.law.trigger):
        sample = s.law._tag(*s.shuttle.settle(3, 1663001, kernel, **setting))
        s.check_replay(
            sample, s.law._tag(*s.shuttle.simulate(3, 1663001, 0, late=True, **setting))
        )
    seals = s.run.check_copies(*sample)
    info, tape, hands, _ = s.law.deliver(*sample, 0)
    if info != old:
        raise ValueError("different contact history")
    np.testing.assert_array_equal(hands, sign)
    for k in ("close", "lab"):
        np.testing.assert_array_equal(tape[k], meters[k])
    for k in ("lo", "hi", "rate"):
        np.testing.assert_array_equal(tape[k][:write], meters[k][:write])
        if np.array_equal(tape[k][write:], meters[k][write:]):
            raise ValueError("no new detector draw")
    np.testing.assert_array_equal(tape["lo"] > tape["hi"], meters["lo"] > meters["hi"])
    path = root / (key + ".npz")
    views = [("", 0)] if arm != "reply" else [("a", 0), ("b", 1279)]
    np.savez_compressed(
        path,
        **{
            prefix + k: a[write:]
            for prefix, h in views
            for k, a in local(info, tape, h).items()
            if k != "close"
        },
    )
    log = sample[0]
    print(key, log["passes"], flush=True)
    return key, dict(
        training=trainkey,
        edge=edge if i else None,
        write=write,
        stream=stream + i,
        seals=seals,
        writes=log["passes"],
        strict=log["strict_repairs"],
        file=s.digest(path),
        log=sha256(
            json.dumps(log, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest(),
        arrays=[
            {k: sha256(a.tobytes()).hexdigest() for k, a in columns.items()}
            for columns in sample[1:]
        ],
    )


def meta(arms):
    return dict(
        **pin(),
        experiment=s.digest(HERE / "DETECT.md"),
        arms=s.digest(arms / "manifest.json"),
    )


if __name__ == "__main__":
    repo, baseline, arms, dest = map(Path, sys.argv[1:])
    if pin()["baseline"] != s.digest(baseline / "manifest.json"):
        raise ValueError("different opening")
    s.repeat.generate(repo, dest, design(baseline, arms), meta(arms), task=one)
