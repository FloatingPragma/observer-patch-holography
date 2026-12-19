"""Identify residents and check every owner's packet delivery and private seal."""

import json
from pathlib import Path
import sys

import numpy as np

from ...chime import delivery, sphere
from ...unison import observer, versions
from ...unison_shuttle import records
from ...unison_weave.law import setup
from .. import law, run
from ..compass import archive, diamond, late
from ..radial import project

HERE = Path(__file__).parent
PLAN = "1e6ca65659d53999c06a243e2a0eba777c41202094a8d653d59cb3fb9e3d7fa6"
STARTS = [k for k in archive.cases() if k.startswith("L3-")]


def receive(root, key):
    case = archive.cases()[key]
    path = root / key
    if case["files"] != {f: archive.digest(path / f) for f in run.booking.FILES}:
        raise ValueError("changed settlement")
    log = json.loads((path / "home.json").read_bytes())
    with np.load(path / "pass.npz") as data, np.load(path / "versions.npz") as saved:
        tape, book = dict(data), dict(saved)
    if (
        key != f"L{log['level']}-{log['seed']}"
        or case["writes"] != log["passes"]
        or case["strict"] != log["strict_repairs"]
    ):
        raise ValueError("different preparation")
    law.audit(log, tape, book)
    packets = list(observer.packets(log, tape, book))
    n, T = len(packets), log["passes"]
    signs = np.empty(n, dtype=np.int8)
    for h in range(n):
        inbox, routes = delivery.receive(log, packets, h)
        # Decoding sorts by home. Identical objects after sorting imply the
        # same active packets, so we can decode this part exactly once.
        if len(inbox) != n or any(
            x is not packets[j]
            for j, x in enumerate(sorted(inbox, key=lambda p: p["home"]))
        ):
            raise ValueError("not the common active delivery")
        if h == 0:
            with versions.active_reads(law.trigger):
                info, meters, hands, digest = records.decode(inbox)
            if "seed" in info or len(hands) != T:
                raise ValueError("bad public history")
        arrival = T + routes[-1][1]
        if arrival + 1 != book["seal"][h] or inbox[0]["home"] != h:
            raise ValueError("wrong local clock")
        signs[h] = book["hand"][arrival, h]
        versions.check_seal(
            routes, T, h, inbox[0]["root"], digest, signs[h], book["local_root"][h]
        )
        if h in (0, n - 1):
            receipt = dict(
                receiver=h,
                first=0,
                last_repair=T,
                last_receipt=arrival,
                seal=arrival + 1,
                active_sha256=digest,
                local_sha256=book["local_root"][h].tobytes().hex(),
            )
            if receipt != case["seals"][int(h != 0)]:
                raise ValueError("wrong reference seal")
    return (
        info,
        meters,
        hands != 0,
        book["seal"],
        signs,
        book["active_root"],
        book["local_root"],
    )


def residents(info, mask):
    n, T = len(info["faces"]), info["passes"]
    final = np.asarray(info["final_loads"])
    homes = np.flatnonzero(final == 1)
    code = sphere._codes(info).reshape(n, T, 3)
    np.testing.assert_array_equal(mask.T, law.trigger(code))
    reset = np.max(np.arange(1, T + 1)[:, None] * mask[:, homes], axis=0)
    before, after = code[homes] // 27, code[homes] // 3 % 3
    live = np.arange(T) >= reset[:, None]
    if np.any((before[live] != 1) | (after[live] != 1)):
        raise ValueError("movement after reset")
    return homes, reset


def exposures(info, tape, key):
    frame = project.frame(info)
    x, g = diamond.band(info, frame)
    x = x[late.FIRST - 1 :]
    avg = (tape["lo"][late.FIRST :] + tape["hi"][late.FIRST :]) / 2
    y = avg @ g
    pin = json.loads((late.ROOT / "hashes.json").read_bytes())
    name = key + ".npz"
    if archive.digest(late.ROOT / name) != pin["reports"][name]:
        raise ValueError("different dipole view")
    with np.load(late.ROOT / name) as early:
        np.testing.assert_allclose(x, early["signal"], atol=1e-9, rtol=0)
        np.testing.assert_allclose(y, early["meters"], atol=1e-9, rtol=0)
    power = np.sum(x**2)
    # The gain checks the template, and never changes it.
    gain, se = np.sum(x * y) / power, np.sqrt(3 / power)
    mean = np.sum(x**2, axis=1) / 12
    edges = frame[2]
    n = len(info["faces"])
    local = np.zeros((n, len(x)))
    # Each unoriented edge contributes to exactly its two endpoint owners.
    terms = (x @ g.T).T ** 2 * (n / 24)
    for h in edges.T:
        np.add.at(local, h, terms)
    np.testing.assert_allclose(local.mean(0), mean, atol=1e-9, rtol=0)
    return local.T, mean, gain, se, edges


def extract(key, root, dest):
    info, tape, mask, seal, signs, active, roots = receive(root, key)
    homes, reset = residents(info, mask)
    q, mean, gain, se, ends = exposures(info, tape, key)
    idx = records.verify(info, tape)[:, homes]
    t = np.arange(info["passes"])[:, None, None]
    low, high = ends[idx].transpose(3, 0, 1, 2)
    peers = tape["lab"][:, homes]
    if not (
        np.array_equal(low, np.minimum(homes[:, None], peers))
        and np.array_equal(high, np.maximum(homes[:, None], peers))
    ):
        raise ValueError("contact address")
    sign = np.where(homes[:, None] == low, 1, -1)
    angle = sign * (tape["lo"][t, idx] - tape["hi"][t, idx]) / np.sqrt(12)
    np.savez(
        dest / (key + ".npz"),
        homes=homes,
        reset=reset,
        seal=seal[homes],
        links=np.asarray(info["neighbors"]),
        angle=angle,
        port=setup(info)[-1][idx],
        q=q[:, homes],
        mean=mean,
        gain=gain,
        se=se,
    )
    # Keep all private outcomes outside the forecasting file.
    np.savez(
        dest / (key + "-owners.npz"),
        signs=signs[homes],
        active=active,
        local=roots[homes],
    )


def export(root, dest):
    if archive.digest(HERE / "PLAN.md") != PLAN:
        raise ValueError("changed plan")
    dest.mkdir(parents=True, exist_ok=False)
    for key in STARTS:
        extract(key, root, dest)
        print("verified each owner", key, flush=True)


if __name__ == "__main__":
    export(*map(Path, sys.argv[1:]))
