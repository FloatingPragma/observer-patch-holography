"""Acquire source-off timing standards and score their local payment books."""

from collections import Counter
from dataclasses import replace
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
BOOKS = HERE / "standards.json.gz"
SCHEDULES = ("UUCC", "UCUC", "UCCU", "UCBC", "BCBC")
THRESHOLDS = {"fine": F(17, 8), "low": F(5, 2), "high": F(13, 4)}


def acquire(width):
    import ctypes
    import numpy as np

    science = runpy.run_path(str(HERE / "acquire.py"))
    probe, physical, chart = (science[k] for k in ("probe", "physical", "chart"))
    prior = probe["prior"]
    s, u, t, b, *_ = next(iter(prior["guides"]()))
    (c,) = set(chart(t)) - {u, b}
    (x,) = set(chart(u)) - {s, t}
    marker = min(v for v in chart(b) if v != t and not physical.drain(v // 2))
    ids_by_role = dict(S=s, X=x, U=u, T=t, B=b, C=c, M=marker)
    assert len(set(ids_by_role.values())) == len(ids_by_role)
    mesh, ids, _ = prior["assemble"](width, 0, False)
    physical_id = {k: v for v, k in ids.items()}
    donors = (u, c, b)
    stock = np.zeros_like(mesh.stock)
    stock[[ids[v] for v in donors]] = 1
    hands = np.zeros_like(mesh.hand)
    # Use the science mount's first orientation for T and B. Every burst
    # makes one full turn, independent of the initial doors of U and C.
    hands[ids[t]] = chart(t).index(u)
    hands[ids[b]] = chart(b).index(t)
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
    grants = [ids[v] for v in donors for _ in range(6)]
    roster, cases = {}, {}
    for schedule in SCHEDULES:
        bank = physical.reserve(cold, grants)
        physical.advance_reserved(bank, grants, limit=0)
        actions = np.array(
            [ids[ids_by_role[r]] for r in schedule for _ in range(3)], dtype=np.int32
        )
        view = probe["View"](*(getattr(bank, f).ctypes.data for f in probe["FIELDS"]))
        assert (
            probe["native"]().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                actions.ctypes.data,
                len(actions),
            )
            == 0
        )
        calibration = {}
        for k in np.flatnonzero(bank.credit + bank.debit):
            site = physical_id[k]
            doors = list(chart(site))
            payers = [physical_id[j] for j in bank.priority[k] if j >= 0]
            assert set(payers) == {v for v in doors if not physical.drain(v // 2)}
            assert roster.setdefault(site, [doors, payers]) == [doors, payers]
            calibration[site] = bank.words(k).tobytes().hex()
        slot = 3 + roster[t][1].index(u)
        power, hits = science["pickup"](bank.words(ids[t]), slot)
        reports = {
            mode: {
                name: science["transmit"](bank, ids, t, b, marker, value > cut, roster)
                for name, cut in THRESHOLDS.items()
            }
            for mode, value in (("coherent", power), ("reset", hits))
        }
        cases[schedule] = dict(entries=calibration, reports=reports)
    # Standardize integer roster keys before either acquisition is compared
    # to the JSON archive.
    return json.loads(
        json.dumps(
            dict(
                roles=ids_by_role,
                residents=list(donors),
                grants={v: 6 for v in donors},
                reportingGrants={v: 4 for v in (t, marker)},
                roster=roster,
                cases=cases,
            )
        )
    )


def paired(entries, roster):
    """Decode every ticket independently on both ends and recover local order."""
    sent, received = Counter(), Counter()
    local = {}
    for key, raw in entries.items():
        site = int(key)
        doors, payers = roster[key]
        actions = []
        for word in bytes.fromhex(raw):
            assert 0 <= word < 6
            if word < 3:
                v = doors[word]
                sent[site, v] += 1
                actions.append(("out", v))
            else:
                v = payers[word - 3]
                received[v, site] += 1
                actions.append(("in", v))
        local[site] = actions
    assert sent == received
    return sent, local


def score(data):
    forecast = runpy.run_path(str(HERE / "forecast.py"))
    intervals = forecast["bands"]()
    r = data["roles"]
    u, t, b, marker = (r[k] for k in ("U", "T", "B", "M"))
    assert set(data["cases"]) == set(SCHEDULES)
    assert data["grants"] == {str(r[k]): 6 for k in ("U", "C", "B")}
    assert set(data["residents"]) == {r[k] for k in ("U", "C", "B")}
    assert data["reportingGrants"] == {str(v): 4 for v in (t, marker)}
    roster = data["roster"]
    for schedule, case in data["cases"].items():
        traffic, local = paired(case["entries"], roster)
        bursts = Counter(r[k] for k in schedule)
        assert traffic == Counter(
            {
                (v, dest): repeats
                for v, repeats in bursts.items()
                for dest in roster[str(v)][0]
            }
        )
        assert local[t] == [("in", r[k]) for k in schedule]
        credits = [j for j, (_, payer) in enumerate(local[t], 1) if payer == u]
        hits = len(credits)
        assert not any(k == "in" for k, _ in local.get(b, []))
        reset = forecast["reset_power"](hits)
        span = intervals[credits[1] - credits[0]] if hits == 2 else (reset, reset)
        for mode in ("coherent", "reset"):
            bounds = span if mode == "coherent" else (reset, reset)
            for name, threshold in THRESHOLDS.items():
                assert (bounds[0] > threshold) == (bounds[1] > threshold)
                paid, after = paired(case["reports"][mode][name], roster)
                assert paid == Counter(
                    {(v, j): 1 for v in (t, marker) for j in roster[str(v)][0]}
                )
                order = (t, marker) if bounds[0] > threshold else (marker, t)
                assert after[b] == [("in", payer) for payer in order]
    print(
        "5 source-off standards, 20 received calibration pulses, 30 matched threshold reports."
    )


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in ([], ["--read"], ["--record"]):
        raise SystemExit(
            "Use --read for archived books, --record for a missing archive, or no option for replay."
        )
    if args != ["--read"]:
        result = acquire(4)
        assert result == acquire(7)
        if args == ["--record"]:
            raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
            with BOOKS.open("xb") as stream:
                stream.write(gzip.compress(raw, mtime=0))
    with gzip.open(BOOKS, "rt") as stream:
        stored = json.load(stream)
    if args != ["--read"]:
        assert stored == result
    score(stored)
