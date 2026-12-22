"""Distinguish a local prefix at 247 from the later settled comparison."""

from pathlib import Path
import json
import sys
import numpy as np
from . import receipt, settle as s, forecast
from ...chime import memory

BOOK = {f"renew-{i}": s.BOOK["L2-pp"] for i in range(1, 9)}


def pin():
    return dict(
        **s.pin(),
        local=s.digest(s.HERE / "LOCAL_PLAN.md"),
        source=s.digest(forecast.VIEW / "manifest.json"),
    )


def one(job):
    return s.one(job, renew=int(job[2].split("-")[-1]))


if __name__ == "__main__" and sys.argv[1] == "run":
    s.repeat.generate(*map(Path, sys.argv[2:]), BOOK, pin(), task=one)


def read(key, path, *, book=BOOK, plan=pin):
    opt = {} if key == "L2-pp" else dict(settings=book, pin=plan)
    info, tape, y = receipt.delivery(key, path, reveal=True, **opt)
    _, _, words = receipt.observe(key, info, tape, settings=opt.get("settings", s.BOOK))
    src = path / key
    with np.load(src / "pass.npz") as signals, np.load(src / "versions.npz") as book:
        sample = json.loads((src / "home.json").read_bytes()), dict(signals), dict(book)
    snapshots = np.array(s.law.audit(*sample))
    active = receipt.manifest(
        path, book=opt.get("settings", s.BOOK), pin=opt.get("pin", s.pin)
    )[key]["seals"][0]["active_sha256"]
    for h in (164, 244, 247):
        log, meters, sign, seal = s.law.deliver(*sample, h)
        if seal["receiver"] != h or log != info or seal["active_sha256"] != active:
            raise ValueError("wrong delivery")
        for n in meters:
            np.testing.assert_array_equal(tape[n], meters[n])
        np.testing.assert_array_equal(y, sign)
    return info, tape, y, words, snapshots


def compare(key, run, original):
    info, tape, sign, words, roots = run
    base, signals, y, codes, ref = original
    pairs = s.layout(2)[0]
    index = {tuple(p): i for i, p in enumerate(pairs)}
    e = index[164, 244]

    def agree(x, y):
        np.testing.assert_array_equal(x, y, strict=True)

    for k in ("neighbors", "ballots", "initial_loads"):
        agree(info[k], base[k])
    agree(sign[:70], y[:70])
    agree(words[:70], codes[:70])
    agree(roots[:70], ref[:70])
    # The only fresh difference through 70 is a close at a nonincident edge.
    for k in ("rate", "lab", "lo", "hi"):
        agree(tape[k][:70], signals[k][:70])
    agree(tape["close"][:69], signals["close"][:69])
    keep = np.arange(len(pairs)) != e
    agree(tape["close"][69, keep], signals["close"][69, keep])
    changed = np.flatnonzero(np.any(roots[70] != ref[70], axis=1)).tolist()
    if changed != ([] if key == "L2-pp" else [164, 244]):
        raise ValueError("different inherited history")
    agree(roots[70, 247], ref[70, 247])
    agree(roots[69, info["neighbors"][247]], ref[69, info["neighbors"][247]])
    # Compare all own opening meters, prior to receipt of 244's input.
    slots = memory.chart(info)[2][247]
    for column in ("lo", "hi"):
        agree(tape[column][70], signals[column][70])
        agree(tape[column][70, slots], signals[column][70, slots])
    agree(tape["lab"][70, 247], signals["lab"][70, 247])
    if words[70, 247, 0] != 40 or tape["lab"][70, 247].tolist() != [246, 244, 245]:
        raise ValueError("other early contact")

    def ordered(i):
        loads = words[69, :, -1] // 3 % 3

        def rank(j):
            q = int(loads[i]) - int(loads[j])
            close = tape["close"][69, index[min(i, j), max(i, j)]] * (
                1 if i < j else -1
            )
            return (-q * close + abs(q) / 2, -info["ballots"][j])

        partners = sorted(info["neighbors"][i], key=rank)
        if partners != tape["lab"][70, i].tolist():
            raise ValueError("wrong ranking")
        return partners

    score = float(tape["close"][69, e] - 0.5)
    visits = ordered(164)
    count = visits.index(244)
    expected = 0 if score < 0 else 1 / (4 * 2**count)
    if score == 0 or (ordered(244).index(247) == 1) != (score > 0):
        raise ValueError("rank tie")
    # Reconstruct the entire past of the encounter, excluding all other
    # incoming loads that might affect the conditional probability.
    seen = set()

    def walk(i, j):
        p = tuple(sorted((i, j)))
        if p in seen:
            return
        seen.add(p)
        for a, b in ((i, j), (j, i)):
            v = ordered(a)
            for h in v[: v.index(b)]:
                walk(a, h)

    walk(244, 247)
    need = {(165, 246), (246, 247), (244, 247)}
    if score > 0:
        need.add((164, 244))
        need.update((164, j) for j in visits[:count])
    if seen != need or any(
        words[69, h, -1] // 3 % 3 != (2 if h == 164 else 1)
        for edge in seen
        for h in edge
    ):
        raise ValueError("additional contact", key, seen, need)
    hit = words[70, 247, 1] == 52
    if hit != (score > 0):
        raise ValueError("different reception", key)
    return dict(
        score=score,
        before=visits[:count],
        past=sorted(seen),
        probability=expected,
        word=int(words[70, 247, 1]),
        root=roots[70, 247].tobytes().hex(),
        root244=roots[70, 244].tobytes().hex(),
        answer=bool(hit),
    )


def report(raw, other):
    if s.digest(raw / "manifest.json") != pin()["source"]:
        raise ValueError("different pp")
    original = read("L2-pp", raw)
    cases = {"L2-pp": compare("L2-pp", original, original)}
    for key in BOOK:
        cases[key] = compare(key, read(key, other), original)
    return dict(
        manifest=json.loads((other / "manifest.json").read_bytes()), cases=cases
    )


if __name__ == "__main__" and sys.argv[1] == "read":
    print(json.dumps(report(*map(Path, sys.argv[2:])), indent=1, allow_nan=False))
