"""Retiming the two ordinary donor jobs and hearing each writer's positive answer."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent / "acquire.py"))
REPORT = J["REPORT"]
load = J["load"]
DATES = J["PHASE"] / "dates.json.gz"
FIXED = J["GUIDE"] / "books.json.gz"


def forward(bank, rig, record, decisions, edge, other, reverse):
    from continuation import reserve, advance_reserved

    loc = rig["loc"]
    address = [loc(h) for rail in edge for h in rail[:2]]
    grants = {h: 7 for h in address}
    assert len(grants) == 4
    stage = reserve(bank, grants)
    advance_reserved(stage, grants, limit=0)

    def ops(h):
        j = loc(h)
        return [
            int(w) % 8 for w in stage.words(j)[int(bank.credit[j] + bank.debit[j]) :]
        ]

    def input_port(h, u):
        return 3 + list(stage.a.priority[loc(h)]).index(loc(u))

    def until(h, wanted, count):
        for _ in range(6):
            token = REPORT["pay"](stage, loc(h))
            assert token
            count -= token[1] == str(wanted)
            if not count:
                return
        raise AssertionError("Missing paid relay")

    collected = []
    for (writer, donor, receiver), bit in zip(edge, decisions, strict=True):
        until(writer, donor, 1 + bit)
        assert all(op >= 3 for op in ops(donor))
        n = ops(donor).count(input_port(donor, writer))
        assert n in (1, 2)
        until(donor, receiver, n)
        assert all(op >= 3 for op in ops(receiver))
        assert REPORT["pay"](stage, loc(receiver)) is not None
        local = ops(receiver)
        first = next(i for i, z in enumerate(local) if z < 3)
        m = local[:first].count(input_port(receiver, donor))
        assert m == n
        collected.append(m - 1)
    if other:
        collected[0] = 1 - collected[0]
    packet = REPORT["ask"](stage, rig, record, collected, reverse)
    return dict(first=record(bank, stage), pooled=packet)


def capture(width):
    from engine import Settlement

    rig = J["MOUNT"](int(width))
    mesh, loc, homes, give = (rig[k] for k in ("mesh", "loc", "homes", "give"))
    facts, panel = rig["src"], rig["panel"]
    hubs = facts["hubs"]
    writers = panel["writers"]
    stable = give(Settlement(mesh).advance(), hubs)
    old = load(J["PHASE"] / "books.json.gz")[width]["shots"]
    dated = load(DATES)[width]["tests"]
    fixed = load(FIXED)[width]
    z = fixed["landmarks"][-1]
    roster = {}

    def record(a, b):
        sa = a.credit + a.debit
        sb = b.credit + b.debit
        out = {}
        for i in np.flatnonzero(sa != sb):
            h = str(homes[i])
            out[h] = b.words(i)[int(sa[i]) : int(sb[i])].tobytes().hex()

            def site(j):
                return homes[j] if 0 <= j < mesh.sink else None

            roster[h] = dict(
                doors=[site(k) for k in mesh.near[i]],
                incoming=[site(k) for k in mesh.priority[i]],
            )
        return out

    panel_journals = {}
    for k in J["KEYS"]:
        source, msg = k.split("/")
        case = {}
        for timing, order in (("early", "psx"), ("between", "spx"), ("late", "sxp")):
            row = {}
            bank = stable

            def admit(sites):
                nonlocal bank
                prev = bank
                bank = give(bank, sites)
                return record(prev, bank)

            for symbol in order:
                bits = source if symbol == "s" else msg
                sites = (
                    hubs
                    if symbol == "p"
                    else [
                        h
                        for bit, hub, three in zip(
                            bits, hubs, facts["groups"], strict=True
                        )
                        for h in ([hub] * 3 if bit == "1" else three)
                    ]
                )
                row[symbol] = admit(sites)
            if timing == "late":
                assert (
                    row["s"] == facts["cases"][source]["pre"]
                    and row["x"] == old[k]["frames"][0]
                    and row["p"] == old[k]["frames"][1]
                )
            row["through"] = [admit([h for h in panel["callers"] for _ in range(4)])]
            for i in range(len(old[k]["frames"]) - 3):
                row["through"].append(
                    admit(
                        [
                            h
                            for h in (panel["path"][i], panel["path"][-1 - i])
                            for _ in range(4)
                        ]
                    )
                )
            reference = dated[k]["ordinary"]
            selected = []
            for j, (h, writer, st) in enumerate(reference["meters"]):
                date, author = divmod(int(bank.page[loc(h), (0, 7)[j // 3]]), 1 << 32)
                assert author and homes[author - 1] == writer and date == st == 3
                if date - 2 == j % 3:
                    selected.append(h)
            assert selected == reference["funded"]
            row["report"] = admit([h for h in selected for _ in range(16)])
            assert (
                row["report"] == reference["words"] and int(bank.credit[loc(z)]) == 17
            )
            decisions = []
            for writer in writers:
                idx = loc(writer)
                a = int(stable.credit[idx] + stable.debit[idx])
                word = bank.words(idx)[a:]
                paid = 0
                received = 0
                for value in word:
                    if int(value) % 8 < 3:
                        paid += 1
                    else:
                        received += 1
                    if received == 2:
                        break
                assert received == 2 and paid in (0, 1)
                decisions.append(1 - paid)
            rails = list(zip(writers, hubs, (7, 5), strict=True))
            row["requests"] = {
                "ordinary": forward(bank, rig, record, decisions, rails, False, False)
            }
            if timing == "between":
                row["requests"]["invert"] = forward(
                    bank, rig, record, decisions, rails, True, False
                )
                row["requests"]["reverse"] = forward(
                    bank, rig, record, decisions, rails, False, True
                )
            surveys = {}
            for mode, setting in fixed["cases"][k]["settings"].items():
                at = give(bank, setting["early"])
                cols = {}
                for h, target in setting["book"]["columns"]["96"].items():
                    surveyed = give(at, [int(h)] * 96)
                    orders = record(at, surveyed)
                    cols[h] = {j: orders.get(j, "") for j in target}
                    assert cols[h] == target
                    assert give(surveyed, setting["late"]).settled
                surveys[mode] = cols
            row["surveys"] = surveys
            case[timing] = row
        panel_journals[k] = case
    path, ack = REPORT["enrolled"](homes)
    return dict(
        roster=roster,
        hubs=hubs,
        writers=writers,
        witness=[7, 5],
        z=z,
        path=path,
        ack=ack,
        cases=panel_journals,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = {w: capture(w) for w in ("3", "5")}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, compresslevel=9, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Both collars reproduce all native pings, reports and surveys.")
