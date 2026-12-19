"""Terminal packet receipts at the five homes of one original vertex.

    python -m model.candidate_laws.unison_thread.receipt_ring.read \
        ../runs/thread-clock-161 ../runs/thread-clock-161-blank

Read the prior runs, without simulating a new clock, signal or intervention.
"""

from collections import deque
from hashlib import sha256
from pathlib import Path
import json
import sys
import numpy as np

from ...chime import delivery, sphere
from ...unison import observer
from .. import law, run

HERE = Path(__file__).parent
TRIAL = HERE.parent / "paired_clock"
digest = run.booking.digest


def ring(faces):
    return [i for i, face in enumerate(faces) if 0 in face]


def distances(neighbors, home):
    d = {home: 0}
    q = deque([home])
    while q:
        i = q.popleft()
        for k in neighbors[i]:
            if k not in d:
                d[k] = d[i] + 1
                q.append(k)
    if len(d) != len(neighbors):
        raise ValueError("disconnected reception")
    return d


def local_root(origin, received, last_sign, shared):
    """Recompute one local terminal chain from actual sets of arrivals."""
    root = bytes.fromhex(origin)
    count = len(received)
    steps = max(received.values())
    if abs(last_sign) != 1 or sorted(received) != list(range(count)):
        raise ValueError("incomplete seal")
    for k in range(1, steps + 2):
        bits = sum(1 << j for j, t in received.items() if t == k)
        if bool(bits) != (k <= steps):
            raise ValueError("empty reception before final check")
        last = k > steps
        report = bits.to_bytes((count + 7) // 8, "little") + bytes(
            [last_sign % 256 if last else 0]
        )
        root = sha256(
            root + report + (bytes.fromhex(shared) if last else bytes(32))
        ).digest()
    return root.hex()


def arrivals(sample, packets, h, homes, ref):
    log, tape, book = sample
    info, meters, signs, se = law.deliver(*sample, h)
    if "seed" in info or se["active_sha256"] != ref or se["receiver"] != h:
        raise ValueError("wrong active history")
    inbox, routes = delivery.receive(log, packets, h)
    obtained = {source: delay for source, delay, _ in routes}
    if [p["home"] for p in inbox] != [item[0] for item in routes]:
        raise ValueError("packet order")
    if obtained != distances(info["neighbors"], h):
        raise ValueError("receipts differ from hop counts")
    t = info["passes"]
    last = t + max(obtained.values())
    if (se["last_repair"], se["last_receipt"], se["seal"]) != (t, last, last + 1):
        raise ValueError("different receipt labels")
    if any(p["hand"].shape != (t,) for p in inbox):
        raise ValueError("private hand disclosed")
    owner_sign = int(book["hand"][last, h])
    origin = packets[h]["root"].tobytes().hex()
    local = local_root(origin, obtained, owner_sign, ref)
    if local != se["local_sha256"] or local != book["local_root"][h].tobytes().hex():
        raise ValueError("different owner seal")
    return dict(
        receiver=h,
        arrivals=[t + obtained[i] for i in homes],
        last=last,
        seal=last + 1,
        origin_root=origin,
        private_seal_sign=owner_sign,
        local_root=local,
    )


def trips(info, tape, signs):
    """A narrower control comparing transactions with reference ancestry."""
    words = sphere._codes(info).reshape(len(info["faces"]), -1, 3)
    lab = tape["lab"]
    if distances(info["neighbors"], 0)[2] != 2:
        raise ValueError("shortcut")

    def at(h, k, t):
        return lab[t - 1, h].tolist().index(k)

    def moves(h, k):
        ts = []
        for t in range(1, 68):
            c = words[h, t - 1, at(h, k, t)]
            if c == 68:
                if words[k, t - 1, at(k, h, t)] != 52:
                    raise ValueError("different endpoints")
                ts.append(t)
        return ts

    pairs = [(0, 3), (3, 2), (2, 3), (3, 0)]
    groups = [moves(i, j) for i, j in pairs]
    out = []
    for ix, (d, r, s, u) in enumerate(zip(*groups, strict=True)):
        if not d < r < s < u or (r - d, s - r, u - s) != (
            1 + ix // 4,
            (1, 3, 5, 8)[ix % 4],
            1 + ix // 4,
        ):
            raise ValueError("different controlled delay")
        if d + 2 > info["passes"] or s + 2 > info["passes"]:
            raise ValueError("post-stop dependency")
        # Full prior-version ancestry and direct contacts are distinct.
        for t, h in ((d, 0), (r, 3), (s, 2), (u, 3)):
            if abs(signs[t - 1, h]) != 1:
                raise ValueError("missing disclosure")
        between = [
            3 * (r - d) + at(3, 2, r) - at(3, 0, d) - 1,
            3 * (u - s) + at(3, 0, u) - at(3, 2, s) - 1,
        ]
        out.append(
            dict(
                transfers=[d, r, s, u],
                full_launch_at_2=d + 2,
                full_reply_at_0=s + 2,
                intervening_contacts_at_3=between,
            )
        )
    if len(out) != 8:
        raise ValueError("missing comparison")
    return out


def panel(path, case):
    if case["files"] != {f: digest(path / f) for f in run.booking.FILES}:
        raise ValueError("changed archive")
    log = json.loads((path / "home.json").read_bytes())
    with np.load(path / "pass.npz") as f, np.load(path / "versions.npz") as v:
        sample = log, dict(f), dict(v)
    law.audit(*sample)
    if log["passes"] != case["writes"] or log["strict_repairs"] != case["strict"]:
        raise ValueError("different run")
    packets = list(observer.packets(*sample))
    homes = ring(log["faces"])
    if len(homes) != 5:
        raise ValueError("wrong original vertex")
    ref = case["seals"][0]["active_sha256"]
    receipts = [arrivals(sample, packets, h, homes, ref) for h in homes]
    for j, row in enumerate(receipts):
        delays = np.array(row["arrivals"]) - log["passes"]
        np.testing.assert_array_equal(delays, np.roll([0, 1, 2, 2, 1], j))
    return dict(
        stop=log["passes"],
        active_sha256=ref,
        homes=homes,
        receipts=receipts,
        controlled=(
            trips(*law.deliver(*sample, 0)[:3]) if path.name.endswith("-pp") else []
        ),
    )


def report(original, blank):
    roots = [original, blank]
    pins = [
        json.loads((TRIAL / "forecast/lock.json").read_bytes())["manifest"],
        json.loads((TRIAL / "audit_blank.json").read_bytes())["blank_manifest"],
    ]
    panels = {}
    for root, pin, arms in zip(roots, pins, [("pp", "pm"), ("blank",)], strict=True):
        if digest(root / "manifest.json") != pin:
            raise ValueError("wrong run")
        book = json.loads((root / "manifest.json").read_bytes())["cases"]
        for level in (2, 3):
            for arm in arms:
                key = f"L{level}-{arm}"
                panels[key] = panel(root / key, book[key])
    return dict(manifests=pins, panels=panels)


if __name__ == "__main__":
    print(json.dumps(report(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
