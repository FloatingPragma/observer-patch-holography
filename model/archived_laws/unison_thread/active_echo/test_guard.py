"""Recover each guard decision online, then compare with the full delivered route."""

from collections import Counter
from hashlib import sha256
import json
from math import log

import numpy as np
import pytest

from model.candidate_laws.unison_thread.active_echo import read, run, test_echo as audit

ROOT = audit.HERE / "guard_view"


def packet(seed):
    raw = (ROOT / "manifest.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "88e5484ed452275b90c7183e833022b60062f5c0492475863c1827f644f629b6"
    )
    meta = json.loads(raw)
    for key, name in [("guard", "GUARD_PLAN.md"), ("plan", "PLAN.md")]:
        assert meta[key] == sha256((audit.HERE / name).read_bytes()).hexdigest()
    assert list(meta["cases"]) == ["1781001", "1781002"]
    r = meta["cases"][str(seed)]
    path = ROOT / f"{seed}.npz"
    assert sha256(path.read_bytes()).hexdigest() == r["file"]
    with np.load(path) as z:
        return r, dict(z)


def station(a, h):
    """Give the station a stream of its own reports only, including the tail."""
    i = 0 if h == 0 else 1
    return zip(
        a["lab"][:, h].copy(),
        a["word"][:, h].copy(),
        a["lo"][:, i].copy(),
        a["hi"][:, i].copy(),
        strict=True,
    )


def online(h, stream):
    """Stop from local events. Each outgoing switch is set before today's report."""
    gate = {}
    launches = {}
    events = []
    pending = None
    for t in range(1, 4417):
        direction = gate.get(t)
        lab, word, lo, hi = next(stream)
        change = np.flatnonzero(word // 27 != word // 3 % 3)
        assert len(change) <= 1
        m, v = abs(lo[:2] - hi[:2])
        assert m != v
        z = 1 if m > v else -1
        if t == 2 and h == 0:
            pending = dict(start=3, x=z)
        if len(change):
            j = change[0]
            peer = int(lab[j])
            if word[j] // 27 == 1:
                if h == 0:
                    assert peer == 4 and pending and pending["start"] < t
                    duration = t - pending["start"]
                    guess = pending["x"] if duration <= 11 else -pending["x"]
                    events.append(
                        dict(
                            **pending, stop=t, duration=duration, guess=guess, retries=0
                        )
                    )
                    if len(events) == 192:
                        break
                    pending = dict(start=t + 2, x=z)
                else:
                    assert peer in (9, 20) and pending is None
                    x = 1 if peer == 9 else -1
                    pending = dict(
                        receive=t, send=t + 2 + 10 * (x != z), x=x, k=z, retries=0
                    )
            else:
                assert pending and peer == direction
                launches[t] = peer
                if h == 6:
                    assert pending["send"] == t
                    events.append(pending)
                    pending = None
                    if len(events) == 192:
                        break
        if pending:
            due = pending["start" if h == 0 else "send"]
            if due > t:
                gate[due] = gate[due + 1] = (
                    7 if h == 6 else (16 if pending["x"] > 0 else 3)
                )
    assert len(launches) == len(events) == 192
    assert sorted(launches) == [r["start" if h == 0 else "send"] for r in events]
    assert len(gate) == 384
    return events, gate


def check_switches(a, c, q, win, ag, bg):
    """All expected directions from the local policies, including idle contacts."""
    nodes = set(audit.BACK).union(*audit.OUT.values())
    along = {
        frozenset((u, v)): v
        for route in [*audit.OUT.values(), audit.BACK]
        for u, v in zip(route, route[1:])
    }
    changed = np.unpackbits(a["mask"], axis=1)
    assert len(along) == 19 and len(nodes) == 18
    for e, (u, v) in enumerate(audit.PAIRS):
        pair = {u, v}
        if pair & {0, 6}:
            home, gate = (0, ag) if 0 in pair else (6, bg)
            partner = u + v - home
            targets = np.full(c, home)
            for t, b in gate.items():
                if t <= c and b == partner:
                    targets[t - 1] = partner
        elif pair <= nodes:
            targets = along[frozenset(pair)]
        elif nodes & pair:
            (targets,) = nodes & pair
        elif v == 79:
            targets = u
        else:
            assert not changed[:, e].any()
            continue
        assert np.all(win[:c, e] == ((targets == u) == (q > 0))), (u, v)


def local_check(a, h, c, events, gate):
    """Redact the opposite station, the rest of the screen and all future rows."""
    i = 0 if h == 0 else 1
    stop = events[-1]["stop" if h == 0 else "send"]
    assert stop <= c
    only = {}
    for name in ("lo", "hi", "lab", "word"):
        col = i if name in ("lo", "hi") else h
        z = a[name][:stop]
        only[name] = np.full_like(z, np.nan if z.dtype.kind == "f" else 255)
        only[name][:, col] = z[:, col]
    fields = read.inputs(only, i, stop)
    if h == 0:
        assert read.sender(fields, 11) == (events, None)
    else:
        assert read.responder(fields) == events
    actor = run.Endpoint(i, "guard", 10)
    for t, (lab, word, lo, hi) in enumerate(station(a, h), 1):
        if t > c:
            break
        assert actor.sending() == gate.get(t)
        actor.commit(lab, word, lo, hi)


@pytest.mark.parametrize(
    "seed,q,joint", [(1781001, 1, [58, 37, 50, 47]), (1781002, -1, [51, 46, 41, 54])]
)
def test_guard(seed, q, joint):
    r, a = packet(seed)
    c, n = r["controlled"], r["writes"]
    assert c < 4416 and c < n
    assert r["setting"] == [seed, q, "guard"] and r["strict"] == 1
    # Freeze all of A's predictions before reconstructing B, the masks or paths.
    replies, ag = online(0, station(a, 0))
    assert replies[-1]["stop"] == c
    keys, bg = online(6, station(a, 6))
    local_check(a, 0, c, replies, ag)
    local_check(a, 6, c, keys, bg)
    audit.check_seals(r)
    win = audit.check_draws(a, seed, n, c)
    audit.check_words(a, win, q, n)
    check_switches(a, c, q, win, ag, bg)
    line = audit.track(a, c, q)
    assert len(line) == 192 * 11
    counts = Counter()
    recovered = []
    for i, (a0, b) in enumerate(zip(replies, keys, strict=True)):
        assert a0["guess"] == b["k"] and a0["x"] == b["x"]
        counts[a0["x"], b["k"]] += 1
        seq = line[11 * i : 11 * (i + 1)]
        route = audit.OUT[a0["x"]] + audit.BACK[1:]
        assert [(u, v) for t, u, v in seq] == list(zip(route, route[1:]))
        t = [s[0] for s in seq]
        assert [t[j] for j in (0, 7, 8, 10)] == [
            a0["start"],
            b["receive"],
            b["send"],
            a0["stop"],
        ]
        assert all(dt in (0, 1) for j, dt in enumerate(np.diff(t)) if j != 7)
        hold = t[8] - t[7] - 2
        adjusted = a0["duration"] - hold
        assert hold == 10 * (b["x"] != b["k"]) and 2 <= adjusted <= 11
        recovered.append(
            dict(
                **a0,
                reply=b,
                steps=11,
                adjusted=adjusted,
                outward=t[7] - t[0],
                inward=t[-1] - t[8],
            )
        )
    assert [counts[x, k] for x in (-1, 1) for k in (-1, 1)] == joint
    published = json.loads((audit.HERE / "guard.json").read_bytes())[str(seed)]
    assert published["cycles"] == recovered
    assert published["key"]["correct"] == 192
    assert published["key"]["log_e"] == pytest.approx(192 * log(1.5))
    # Removing the request direction yields the correct key iff X was positive.
    assert published["without_request"]["correct"] == sum(joint[2:])
    # A one-write gate leaves all launch labels unchanged. Idle directions expose it.
    early = ag.copy()
    del early[4]
    with pytest.raises(AssertionError):
        check_switches(a, c, q, win, early, bg)
