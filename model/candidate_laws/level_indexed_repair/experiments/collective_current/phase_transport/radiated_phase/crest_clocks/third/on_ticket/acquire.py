"""Write a request and a reply only on local witnessed events and release ordinary service."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "acquire.py"))
LAB, RIG = THREE["LAB"], THREE["RIG"]
F, R, CLOCK, PILOT = 62737, 62742, 63112, 62741
DETECTORS = (64157, 62751, F)
REQUEST = (1, 2)
REPLY = (4, 8)


def native_trial(design, wait, mute=False, *, survey=None, blind=False):
    family, gap, delay, radius, reverse, pair, arm = design
    triple = family == "three"
    paths = (
        THREE["paths"](gap) if triple else RIG["LONG_TRAIN" if gap == 4 else "TRAIN"]
    )
    phases = THREE["ARMS"][arm] if triple else RIG["ARMS"][arm]
    bank, coords, _ = LAB["WIDE"](radius, bool(reverse))
    names, _, contacts = RIG["layout"](202, paths)
    ix = {2 * int(bank.a.names[u // 2]) + u % 2: u for u in range(bank.a.sink)}
    physical = {v: k for k, v in ix.items()}
    roster = set(DETECTORS) | {R, PILOT, CLOCK}
    if survey:
        roster.add(62832)
    for u in (*DETECTORS, R, PILOT, *((62832,) if survey else ())):
        roster.update(physical[int(j)] for j in bank.near[ix[u]])
    chart = {
        u: [[physical[int(j)] for j in a[ix[u]]] for a in (bank.near, bank.priority)]
        for u in sorted(roster)
    }
    if delay:
        source = coords[RIG["CENTRE"]]
        tick = 3 + list(bank.priority[source]).index(coords[contacts(RIG["CENTRE"])[1]])
        while tick not in bank.words(source):
            bank.advance(limit=1, reverse=bool(reverse))
    early = []
    for j in phases:
        for p, q in zip(paths[j], paths[j][1:]):
            ticket = LAB["BASE"]["PAY"](bank, coords[p])
            assert tuple(map(int, ticket[:2])) == (names[p], names[q])
            early.append(ticket)

    f_dates = (
        (5 + delay, 7 + delay, 7 + gap + delay)
        if triple
        else (5 + delay, 5 + gap + delay)
    )
    if pair == "trough":
        appointments = (f_dates[0], f_dates[0] + 1)
    elif pair == "last":
        appointments = f_dates[1:]
    else:
        appointments = f_dates[:2]
    values = (1, -1) if pair == "trough" else (1, 1)
    authored = []
    seen, sent, heard, answered = [], set(), set(), set()
    f_date = 0
    r_issue = 0
    registered = {}
    pilot_ord = 0
    # A delayed launch has a prefix of ordinary traffic. Its existing records
    # count on the same books as the undelayed launch.
    starts = {F: 0, R: 0}

    def mark(u, bit, event):
        assert not int(bank.mask[ix[u]]) & bit
        bank.mask[ix[u]] |= bit
        authored.append([u, bit, event])

    pilot = 62739 if wait == "other" else PILOT
    for step in range(89):
        if step:
            bank.advance(limit=1, reverse=bool(reverse))
        for u in (F, R):
            raw = bank.words(ix[u])
            local = raw[starts[u] :]
            for n, byte in enumerate(local, starts[u] + 1):
                op, colour = int(byte) % 8, int(byte) // 8
                incoming = op >= 3
                peer = chart[u][int(incoming)][op % 3]
                if u == F:
                    if incoming:
                        f_date += int(peer == CLOCK)
                        seen.append(peer)
                    for i, (date, sign) in enumerate(
                        zip(appointments, values, strict=True)
                    ):
                        if blind:
                            # One writer for all inputs. Neither spacing nor arm is available.
                            if (
                                wait == "plain"
                                or f_date < 8
                                or len(sent) != i
                                or len(seen) != 3
                            ):
                                continue
                            if authored and authored[-1] == [F, REQUEST[0], n]:
                                continue
                        elif i in sent or (mute and i == 1) or f_date != date:
                            continue
                        if (
                            sign == 1 and incoming and set(seen) == set(chart[F][1])
                        ) or (sign == -1 and not incoming and seen == [CLOCK]):
                            mark(F, REQUEST[i], n)
                            sent.add(i)
                    if not incoming:
                        seen.clear()
                else:
                    if not incoming:
                        r_issue += 1
                    if incoming and peer == pilot:
                        pilot_ord += 1
                    for i in range(2):
                        if i in answered:
                            continue
                        if (
                            i not in heard
                            and incoming
                            and peer == F
                            and colour & REQUEST[i]
                        ):
                            heard.add(i)
                            registered[i] = pilot_ord, r_issue
                        if i not in heard:
                            continue
                        old_pilot, old_issue = registered[i]
                        ready = wait == "prompt" or (
                            incoming
                            and peer == pilot
                            and pilot_ord > old_pilot
                            and (wait != "cycle" or r_issue > old_issue)
                            and (
                                pilot_ord
                                >= old_pilot
                                + {"period": 2, "third": 3, "fourth": 4}.get(wait, 1)
                            )
                        )
                        if ready:
                            mark(R, REPLY[i], n)
                            answered.add(i)
            starts[u] = len(raw)
    books = {u: bank.words(ix[u]).tobytes().hex() for u in roster}
    if survey:
        return dict(
            early=early,
            chart=chart,
            authored=authored,
            books=books,
            cuts=survey(bank, ix, roster, reverse, wait),
        )
    if blind:
        return dict(early=early, chart=chart, authored=authored, books=books)
    return dict(
        appointments=appointments,
        values=values,
        early=early,
        chart=chart,
        authored=authored,
        books=books,
    )


def run():
    records = {}
    for reverse in (0, 1):
        tests = [
            ("two", 4, 0, 44, reverse, "first", "both"),
            ("two", 2, 0, 44, reverse, "trough", "both"),
            ("three", 2, 0, 44, reverse, "first", "three"),
            ("three", 2, 0, 44, reverse, "last", "three"),
            ("three", 4, 0, 44, reverse, "first", "three"),
            ("three", 4, 0, 44, reverse, "last", "three"),
            ("three", 4, 1, 44, reverse, "last", "three"),
            ("three", 4, 1, 52, reverse, "last", "three"),
            ("three", 4, 0, 44, reverse, "last", "first_two"),
            ("three", 4, 0, 44, reverse, "last", "blank"),
        ]
        for design in tests:
            for wait in ("prompt", "pilot", "cycle", "period", "other", "muted"):
                key = "/".join(map(str, (*design, wait)))
                records[key] = native_trial(
                    design, "period" if wait == "muted" else wait, wait == "muted"
                )
            print(*design, flush=True)
    return records


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    payload = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] == ["--record"] and not path.exists():
        path.write_bytes(gzip.compress(payload, mtime=0))
    assert payload == gzip.decompress(path.read_bytes())
