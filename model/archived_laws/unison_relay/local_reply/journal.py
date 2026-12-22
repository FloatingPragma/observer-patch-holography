"""Independent audit of local receipt, version ancestry and terminal delivery."""

from hashlib import sha256
import json

import numpy as np

from ...chime import memory
from ...unison_reply import front, packet


def roots(info, tape, signs, through):
    """Rebuild exactly the public prefix through a chosen local commit.

    Construct each origin's row independently. All neighbouring references
    come from the previous layer, irrespective of same-pass transfers.
    """
    neighbors = np.asarray(info["neighbors"], dtype="<i4")
    faces = np.asarray(info["faces"], dtype="<i4")
    peers = np.asarray(info["partners"], dtype="<i4")
    slots = memory.chart(info)[2]
    flags = info["stop_flags"]
    n = len(faces)
    if n != 20 or through < 0 or through > len(signs):
        raise ValueError("expected L0 prefix")
    old = [
        sha256(
            b"".join(
                (
                    a.to_bytes(4, "little"),
                    faces[a].tobytes(),
                    neighbors[a].tobytes(),
                    peers[a].tobytes(),
                    bytes((info["initial_loads"][a],)),
                    int(info["ballots"][a]).to_bytes(4, "little"),
                    bytes((flags[0],)),
                )
            )
        ).digest()
        for a in range(n)
    ]
    yield old
    for k, words in enumerate(front._words(info)[:through].astype("u1")):
        nxt = []
        for a in range(n):
            cols = slots[a]
            chunks = [old[a], *(old[b] for b in neighbors[a]), words[a].tobytes()]
            for channel in ("lo", "hi", "rate", "close"):
                addresses = faces[a] if channel == "rate" else cols
                chunks.append(
                    np.asarray(tape[channel][k, addresses], dtype="<f8").tobytes()
                )
            chunks.extend(
                (
                    bytes((flags[k + 1], int(signs[k, a]) % 256)),
                    np.asarray(tape["lab"][k, a], dtype="<i4").tobytes(),
                )
            )
            nxt.append(sha256(b"".join(chunks)).digest())
        old = nxt
        yield old


def distances(neighbors, start):
    """Shortest reference path under previous-version copying."""
    depth = {start: 0}
    pending = [start]
    for a in pending:
        for b in neighbors[a]:
            if b not in depth:
                depth[b] = depth[a] + 1
                pending.append(b)
    if len(depth) != len(neighbors):
        raise ValueError("disconnected")
    return depth


def vacant(word):
    """The only input to the live read is one local contact code."""
    if not 0 <= int(word) <= 80:
        raise ValueError("invalid code")
    return int(int(word) // 3 % 3 == 0)


def chronology(info, row):
    """Compare journal availability with receipt of an origin's full packet."""
    neighbors = info["neighbors"]
    t = row["writes"]
    seals = row["seals"]
    if t != info["passes"] or [s["receiver"] for s in seals] != list(range(20)):
        raise ValueError("incomplete delivery")
    for h, other in ((1, 12), (12, 1)):
        depth = distances(neighbors, h)
        s = seals[h]
        if (
            depth[other] != 5
            or max(depth.values()) != 5
            or (s["last_repair"], s["last_receipt"], s["seal"]) != (t, t + 5, t + 6)
        ):
            raise ValueError("incorrect chronology")


def observe(arm, row, enabled):
    i, t, h = arm
    chronology(i, row)
    history = list(roots(i, t, h, len(h)))
    stamp = sha256(b"".join(history[-1])).hexdigest()
    if any(s["active_sha256"] != stamp for s in row["seals"]):
        raise ValueError("terminal commitment")
    w = front._words(i)
    expected = [
        dict(
            write=k,
            home=station,
            code=int(w[k - 1, station, -1]),
            root=history[k][station].hex(),
        )
        for k in range(1, min(len(h), 3) + 1)
        for station in (1, 12)
    ]
    if row["live"] != expected:
        raise ValueError("live receipt")
    live = {(r["home"], r["write"]): r["code"] for r in row["live"]}
    request = bool(len(h) >= 2 and vacant(live[12, 2]))
    fire = bool(len(h) >= 3 and enabled and request)
    if row["reply"] != fire:
        raise ValueError("feedback disagrees with local read")
    return dict(
        request=request,
        fire=fire,
        answer=bool(len(h) >= 3 and vacant(live[1, 3])),
        early=sum(r["write"] < len(h) for r in expected),
        live=len(expected),
        stop=len(h),
        stamp=stamp,
        station_1=expected[::2],
    )


def pair(off, on, edge, act):
    """Audit the first difference and exclude hidden changes on unused B."""
    previous = 1 if edge == (0, 1) else 2
    a, x = off
    b, y = on
    if not act:
        if (
            x["stamp"] != y["stamp"]
            or a[0] != b[0]
            or not np.array_equal(a[2], b[2])
            or any(not np.array_equal(a[1][k], b[1][k]) for k in a[1])
        ):
            raise ValueError("change without actuation")
        return
    i, t, h = a
    j, u, g = b
    if min(len(h), len(g)) <= previous:
        raise ValueError("actuation after stop")
    for field in ("initial_loads", "partners", "neighbors", "ballots", "faces"):
        if i[field] != j[field]:
            raise ValueError("changed preparation")
    for first, last in [(front._words(i), front._words(j)), (h, g)] + [
        (t[k], u[k]) for k in t
    ]:
        np.testing.assert_array_equal(first[:previous], last[:previous], strict=True)
    for channel in ("lab", "lo", "rate"):
        np.testing.assert_array_equal(
            t[channel][previous], u[channel][previous], strict=True
        )
    # In both switches the actuator is the larger home, hence 'hi'.
    edges = front.field.layout(i).pair
    (e,) = np.flatnonzero((edges == edge).all(axis=1))
    change = u["hi"][previous] - t["hi"][previous]
    np.testing.assert_array_equal(np.flatnonzero(change), [e])
    np.testing.assert_allclose(change[e], 24 * np.sqrt(6), rtol=0, atol=1e-10)


def vacancy_arrival(arm, station, write):
    """Where a vacancy was recorded, identify the slot of its last entry."""
    words = front._words(arm[0])[write - 1, station]
    if not vacant(words[-1]):
        raise ValueError("no vacancy")
    incoming = words // 27
    outgoing = words // 3 % 3
    entered = np.flatnonzero((incoming != 0) & (outgoing == 0))
    if not len(entered):
        return 0
    last = int(entered[-1])
    if np.any(incoming[last + 1 :] != 0):
        raise ValueError("unverified vacancy")
    return last + 1


def departure(arm):
    """Verify continuity into write 3. Count the transfer only if 12's
    vacancy actually passes to 11 at that contact.
    """
    i, t, _ = arm
    words = front._words(i)[2, 12]
    if words[0] // 27 != 0:
        raise ValueError("request lost before the next contact")
    (j,) = np.flatnonzero(t["lab"][2, 12] == 11)
    return bool(words[j] == 12)


def witness(off, on):
    """Compare home 1 only on actual writes in both histories. Never use
    either history's stopping time as a detector.
    """

    def readings(arm):
        i, t, h = arm
        sides = memory.chart(i)[2][1]
        return dict(
            words=front._words(i)[:, 1],
            visits=t["lab"][:, 1],
            hand=h[:, 1],
            flags=i["stop_flags"][1:],
            rate=t["rate"][:, i["faces"][1]],
            **{k: t[k][:, sides] for k in ("lo", "hi", "close")},
        )

    a, b = readings(off), readings(on)
    first = {
        k: next(
            (
                j
                for j, (x, y) in enumerate(zip(a[k], b[k]), 1)
                if not np.array_equal(x, y)
            ),
            None,
        )
        for k in a
    }
    return dict(
        words_12_on_2=front._words(on[0])[1, 12].tolist(),
        words_12_on_3=[front._words(r[0])[2, 12].tolist() for r in (off, on)],
        sign_12_on_2=int(on[2][1, 12]),
        sign_12_on_3=[int(r[2][2, 12]) for r in (off, on)],
        common_writes=min(len(off[2]), len(on[2])),
        first_at_1=first,
    )


def report():
    from . import runs

    receipts = json.loads(runs.BOOK.read_bytes())["cases"]
    groups = {}
    totals = {}
    for case, (name, arm) in zip(runs.cases(), runs.load(), strict=True):
        key, panel, n, a, b = case
        if key != name or key not in receipts:
            raise ValueError("case")
        audit = observe(arm, receipts[key], b)
        group = groups.setdefault((panel, n), {})
        if (a, b) in group:
            raise ValueError("duplicate arm")
        group[a, b] = (arm, audit)
        if len(group) < 4:
            continue
        del groups[panel, n]
        v = totals.setdefault(
            panel,
            dict(
                groups=0,
                writes=0,
                live=0,
                strictly_before_stop=0,
                missed_write_2=0,
                missed_write_3=0,
                launch_changes=0,
                feedback_changes=0,
                unused_B_pairs=0,
                witnesses={},
                transfers=[],
                transferred_only_when_enabled=[],
                request_entry=[0, 0, 0, 0],
                answer_entry=[0, 0, 0, 0],
                fires=[],
                answers=[],
            ),
        )
        v["groups"] += 1
        for _, r in group.values():
            v["writes"] += r["stop"]
            v["live"] += r["live"]
            v["strictly_before_stop"] += r["early"]
            v["missed_write_2"] += int(r["stop"] < 2)
            v["missed_write_3"] += int(r["stop"] < 3)
        for B in (0, 1):
            left, right = group[0, B], group[1, B]
            launch = left[1]["stop"] >= 2
            pair(left, right, (0, 1), launch)
            v["launch_changes"] += int(launch)
        for A in (0, 1):
            left, right = group[A, 0], group[A, 1]
            fire = right[1]["fire"]
            pair(left, right, (11, 12), fire)
            if left[1]["request"] != right[1]["request"]:
                raise ValueError("reply precedes receipt")
            v["unused_B_pairs"] += int(not fire)
            if fire:
                v["feedback_changes"] += 1
                v["fires"].append([n, A])
                v["request_entry"][vacancy_arrival(right[0], 12, 2)] += 1
                before, after = departure(left[0]), departure(right[0])
                detail = witness(left[0], right[0])
                detail["same_live_at_1"] = left[1]["station_1"] == right[1]["station_1"]
                v["witnesses"][f"{n}-{A}"] = detail
                if after:
                    v["transfers"].append([n, A])
                    if not before:
                        v["transferred_only_when_enabled"].append([n, A])
            if right[1]["answer"] and not left[1]["answer"]:
                if not fire:
                    raise ValueError("answer without feedback")
                v["answers"].append([n, A])
                v["answer_entry"][vacancy_arrival(right[0], 1, 3)] += 1
    if groups or sum(v["groups"] for v in totals.values()) * 4 != len(receipts):
        raise ValueError("incomplete group")
    return dict(
        receipt=packet.digest(runs.BOOK),
        journal_distance=5,
        first_import_of_write_2=7,
        first_import_of_write_3=8,
        by_panel=totals,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
