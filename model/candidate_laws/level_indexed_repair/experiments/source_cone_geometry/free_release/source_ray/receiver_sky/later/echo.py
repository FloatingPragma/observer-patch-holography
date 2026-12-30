"""Follow one funded outward payment to the receiver and its unpowered tagged return."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "gates.py"))
SOURCE = G["SOURCE"]
M = SOURCE["MOTION"]
GATES = M["load"](HERE / "gates.json.gz")
ARMS = G["LAB"]["ARMS"]
PAY = run_path(str(M["SOURCE"] / "acquire.py"))["OLD"]["WORK"]
TURNS = 30


def capture(width):
    import numpy as np
    from continuation import reserve, advance_reserved

    reference = GATES[str(width)]
    sources = reference["sources"]
    roster = reference["roster"]
    ids = {int(u) % 1000000: int(u) for u in roster}
    arms = iter(ARMS)

    def expose(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        out = {}
        for r, ms in (("5", 788046), ("8", 788135)):
            old = reference["trials"][arm]["continuation"][r]
            e, v = old["emitter"], old["receiver"]
            relay = ids[ms]
            paths = set()
            for control in ARMS:
                record = reference["trials"][control]["continuation"][r]["settings"][
                    "8/1"
                ]
                paths.update(M["flight"](e, record["science"], roster))
            remote = min(
                d
                for d in register(relay)["doors"]
                if d not in paths
                and d is not None
                and None not in register(d)["doors"]
                and not set(register(d)["doors"]) & set(sources)
            )
            assert not set(register(relay)["doors"]) & set(sources)
            grants = [loc(h) for h in old["grants"]]
            quiet = reserve(opening, grants)
            advance_reserved(quiet, grants)
            assert (
                quiet.settled
                and not words(opening, quiet)
                and bids(quiet) == old["bids"]
            )
            row = out[r] = {
                "emitter": e,
                "receiver": v,
                "relay": relay,
                "remote": remote,
                "cases": {},
            }
            for mode in ("bare", "direct", "relayed"):
                for dose in (0, 1):
                    i = loc(e)
                    j = loc(v)
                    motor = remote if mode == "relayed" else relay
                    k = loc(motor)
                    m = loc(relay)
                    budget = {i: 2}
                    if mode != "bare":
                        assert quiet.stock[k] == 1
                        budget[k] = 3 * TURNS
                    if mode == "relayed":
                        budget[m] = 3 * TURNS
                    shot = reserve(quiet, budget)
                    if mode != "bare":
                        advance_reserved(shot, {k: 3 * TURNS}, limit=0)
                    turns = 0
                    admitted = False
                    heard = False
                    landed = False
                    stop_turn = None
                    path = [e]
                    retired = []
                    reply_bids = None

                    def launch():
                        shot.mask[i] |= 8
                        if dose:
                            advance_reserved(shot, [i], limit=0)

                    if mode == "bare":
                        launch()
                        admitted = True

                    def physical(slot):
                        return 2 * shot.a.names[slot // 2] + slot % 2

                    def retire(p, q, from_ver, to_ver):
                        assert shot.stock[loc(q)] > 0
                        shot.stock[loc(q)] -= 1
                        shot.stock[shot.a.sink] += 1
                        retired.append([p, q, from_ver, to_ver])

                    while not shot.settled:
                        old_lengths = shot.credit + shot.debit
                        shot.advance(limit=1)
                        lengths = shot.credit + shot.debit
                        changed = np.flatnonzero(old_lengths != lengths)
                        issues = []
                        receipts = {}
                        for slot in changed:
                            if slot == shot.a.sink:
                                continue
                            h = physical(int(slot))
                            for version, word in enumerate(
                                shot.words(int(slot))[old_lengths[slot] :],
                                int(old_lengths[slot]) + 1,
                            ):
                                op = int(word) % 8
                                if op < 3:
                                    target = register(h)["doors"][op]
                                    issues.append((h, target, version))
                                else:
                                    payer = register(h)["incoming"][op - 3]
                                    receipts[payer, h] = version
                        paid_turn = False
                        science = []
                        for p, q, issue in issues:
                            if mode != "bare" and p == motor and turns < TURNS:
                                retire(p, q, issue, receipts[p, q])
                                paid_turn = True
                            else:
                                science.append((p, q))
                        if paid_turn:
                            assert sum(p == motor for p, _, _ in issues) == 3
                            turns += 1
                        assert len(science) <= 1
                        if science:
                            p, q = science[0]
                            assert admitted and dose and p == path[-1] and q is not None
                            path.append(q)
                            if q == e and heard and not landed:
                                landed = True
                                stop_turn = turns
                            if q == v and not heard:
                                heard = True
                                shot.mask[j] |= 16
                        if paid_turn and mode == "relayed":
                            balance = int(shot.stock[m])
                            door = int(shot.hand[m])
                            advance_reserved(shot, {m: 3}, limit=0)
                            for _ in range(3):
                                ticket = PAY(shot, m)
                                assert ticket is not None
                                op = int(shot.words(m)[-1]) % 8
                                q = register(relay)["doors"][op]
                                retire(
                                    relay,
                                    q,
                                    sum(clock(shot, relay)),
                                    sum(clock(shot, q)),
                                )
                            assert shot.stock[m] == balance and shot.hand[m] == door
                        if landed and reply_bids is None:
                            reply_bids = bids(shot)
                        if landed and (
                            mode == "bare" or turns > stop_turn or turns == TURNS
                        ):
                            break
                        if mode != "bare" and not admitted and turns >= 3:
                            launch()
                            admitted = True
                        if not dose and (turns == TURNS or mode == "bare"):
                            break
                    signed = words(quiet, shot)
                    row["cases"][f"{mode}/{dose}"] = {
                        "science_path": path,
                        "words": signed,
                        "retired": retired,
                        "heard": heard,
                        "returned": landed,
                        "turns": turns,
                        "return_turn": stop_turn,
                        "reply_bids": reply_bids,
                        "end_bids": bids(shot),
                        "prior": {
                            h: bytes(quiet.words(loc(int(h)))).hex() for h in signed
                        },
                    }
        return out

    return SOURCE["MOUNT"](width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Keep assertions enabled.")
    books = {}
    for w in (14, 18):
        panel = books[str(w)] = capture(w)
        for arm in ARMS:
            for r, p in panel["trials"][arm]["continuation"].items():
                print(
                    w,
                    arm,
                    r,
                    [
                        (mode, s["returned"], s["return_turn"], s["turns"])
                        for mode, s in p["cases"].items()
                        if mode.endswith("/1")
                    ],
                    flush=True,
                )
    raw = json.dumps(books, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "echo.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(archive.read_bytes())
