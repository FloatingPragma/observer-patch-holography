"""Two copies, opposite endpoints and a four-setting test of the first return."""

import sys
import json
from pathlib import Path
import numpy as np
from . import settle as s
from ...unison_loom import reader


def original(key, root):
    meta = json.loads((root / "manifest.json").read_bytes())
    if any(meta[k] != v for k, v in s.pin().items()) or list(meta["cases"]) != list(
        s.BOOK
    ):
        raise ValueError("changed study")
    level, seed, _, _ = s.BOOK[key]
    case = meta["cases"][key]
    src = root / key
    if {f: s.digest(src / f) for f in s.run.booking.FILES} != case["files"]:
        raise ValueError("different record")
    with np.load(src / "pass.npz") as a, np.load(src / "versions.npz") as b:
        sample = json.loads((src / "home.json").read_bytes()), dict(a), dict(b)
    log = sample[0]
    if (log["level"], log["seed"], log["passes"], log["strict_repairs"]) != (
        level,
        seed,
        case["writes"],
        case["strict"],
    ) or case["strict"] != 2:
        raise ValueError("different setup")
    if s.copies(sample, level) != case["seals"]:
        raise ValueError("unmatched receipt")
    return sample


def delivered(sample, home):
    info, tape, y, seal = s.law.deliver(*sample, home)
    if seal["receiver"] != home or "seed" in info:
        raise ValueError("different origin")
    return info, tape, y, seal


def identify(info, tape, reverse=False):
    # Recover the circuit from both sets of first partner lists alone.
    # A double with a vacancy as last partner also has two distinct
    # single partners at the opening. Inspect every possible start.
    peers = tape["lab"][0].tolist()
    loads = info["initial_loads"]
    options = []
    for i, n in enumerate(loads):
        if n != 2 or loads[peers[i][2]] != 0:
            continue
        steps = [i]
        old, h = i, peers[i][1 if reverse else 0]
        while h != i and h not in steps and loads[h] == 1:
            if peers[h][int(reverse)] != old:
                break
            steps.append(h)
            old, h = h, peers[h][1 - int(reverse)]
        if h == i and old == peers[i][0 if reverse else 1]:
            options.append(steps[:1] + steps[:0:-1] if reverse else steps)
    if len(options) != 1:
        raise ValueError("ambiguous circuit")
    return options[0]


def check(key, root):
    level, _, launch, passing = s.BOOK[key]
    sample = original(key, root)
    expected = s.design(level)[0]
    a, b = expected[0], expected[len(expected) // 2]
    info, tape, signs, se = delivered(sample, a)
    alt, meter, y, sb = delivered(sample, b)
    if info != alt or se["active_sha256"] != sb["active_sha256"]:
        raise ValueError("different active reports")
    for col in tape:
        np.testing.assert_array_equal(tape[col], meter[col], strict=True)
    np.testing.assert_array_equal(signs, y, strict=True)
    r = identify(info, tape)
    if r != expected or r != identify(alt, meter, True):
        raise ValueError("unexpected route")
    mesh = reader.layout(info)
    words = s.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)[:, 0]
    index = {tuple(p): e for e, p in enumerate(mesh.pair)}
    addresses = [
        index[min(i, j), max(i, j)] for i, j in zip(r, r[1:] + [a], strict=True)
    ]
    trace = np.array(
        [
            [words[i, 0 if i == a else 1], words[j, 1 if j == a else 0]]
            for i, j in zip(r, r[1:] + [a], strict=True)
        ]
    )
    q = len(r) if launch and passing else (len(r) // 2 if launch else 0)
    wanted = np.array(
        [[68, 52]] * q
        + (
            [[70, 50]] + [[40, 40]] * (len(r) - q - 2) + [[50, 70]]
            if q == 0
            else [[70, 50]] + [[40, 40]] * (len(r) - q - 1)
            if q < len(r)
            else []
        )
    )
    np.testing.assert_array_equal(trace, wanted)
    if np.count_nonzero(words == 68) != q or np.count_nonzero(words == 52) != q:
        raise ValueError("unexpected transfer")
    if not np.array_equal(abs(signs[0]), s.law.trigger(words)):
        raise ValueError("missing read")
    if (words[a, 2], int(signs[0, a] != 0)) != (
        30 if launch and not passing else 58,
        1,
    ):
        raise ValueError("wrong release")
    for t, i, j in ((0, a, r[1]), (len(r) // 2, b, r[len(r) // 2 + 1])):
        e = addresses[t]
        if int((tape["lo"][0, e] > tape["hi"][0, e]) == (j < i)) != (
            launch if i == a else passing
        ):
            raise ValueError("branch address")
    record = dict(
        ring=r,
        edge=addresses,
        steps=q,
        trace=trace.tolist(),
        start=a,
        remote=b,
        origin_words=words[a].tolist(),
        far_words=words[b].tolist(),
        signs=[int(signs[0, a]), int(signs[0, b])],
        seals=[se["seal"], sb["seal"]],
    )
    return record, info, tape


def panel(level, root):
    controls = {}
    for suffix in ("00", "01", "10", "11"):
        rec, info, tape = check(f"L{level}-{suffix}", root)
        r = rec["ring"]
        if not controls:
            baseline = info, tape
        init, ref = baseline
        for k in ("initial_loads", "neighbors", "faces", "partners", "ballots"):
            if info[k] != init[k]:
                raise ValueError("preparation drift")
        for key in ("lo", "hi"):
            other = "hi" if key == "lo" else "lo"
            x = ref[key][0].copy()
            for i, j in zip((0, len(r) // 2), suffix, strict=True):
                if j == "1":
                    e = rec["edge"][i]
                    x[e] = ref[other][0, e]
            np.testing.assert_array_equal(tape[key][0], x)
        np.testing.assert_array_equal(tape["lab"][0], ref["lab"][0])
        controls[suffix] = rec
    return controls


def report(root):
    return dict(
        manifest=s.digest(root / "manifest.json"),
        cases={str(level): panel(level, root) for level in (1, 2, 3)},
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), separators=(",", ":"), allow_nan=False))
