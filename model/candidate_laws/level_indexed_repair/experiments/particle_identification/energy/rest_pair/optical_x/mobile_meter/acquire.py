"""Carry one active surplus to a separately commissioned signed instrument."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "chart.py"))
TRAP = run_path(str(HERE.parent / "capture.py"))
DRV = run_path(str(HERE.parent / "common_radar/acquire.py"))
X, P, Y, END, GUIDE, REMOTE, OUT, MAP = [
    G[n] for n in ("X", "P", "Y", "END", "GUIDE", "REMOTE", "OUT", "MAP")
]
SCOPE = set(GUIDE) | set(MAP.values())
for u in list(SCOPE):
    SCOPE.update(G["PEERS"](u))


def clone(b, ids, space=6500, *, roster=None):
    cp = DRV["fork"](b)
    used = cp.credit + cp.debit
    cap = used.copy()
    if roster is None:
        roster = SCOPE
    cap[[ids[u] for u in roster if u in ids]] += space
    cp.start = np.r_[np.int64(0), np.cumsum(cap)]
    cp.tape = np.zeros(int(cp.start[-1]), dtype=np.uint8)
    owners = np.repeat(np.arange(len(used)), used)
    steps = np.arange(len(owners)) - np.repeat(np.cumsum(used) - used, used)
    cp.tape[cp.start[owners] + steps] = b.tape[b.start[owners] + steps]
    return cp


class Lab:
    def __init__(self, b, ids):
        self.b, self.ids = b, ids
        self.names = {int(i): u for u, i in ids.items()}
        self.view = DRV["View"](*(getattr(b, f).ctypes.data for f in DRV["FIELDS"]))
        self.engine = DRV["native"]()

    def copy(self):
        return Lab(clone(self.b, self.ids), self.ids)

    def command(self, actions):
        if not actions:
            return
        b = self.b
        script = np.asarray(actions, dtype=np.int32)
        assert (
            self.engine.mounted(
                ctypes.byref(self.view),
                b.a.sink,
                b.a.bea,
                b.front.shape[1],
                script.ctypes.data,
                len(script),
            )
            == 0
        )

    def funds(self, u, n):
        if n:
            self.command([-self.ids[u] - 1, n])

    def park(self, u):
        b, i = self.b, self.ids[u]
        assert b.stock[i] > 0
        b.stock[i] -= 1
        b.stock[b.a.sink] += 1

    def price_state(self, roster):
        return {
            str(u): [int(self.b.stock[self.ids[u]]), int(self.b.hand[self.ids[u]])]
            for u in roster
        }

    def pages(self, old):
        b = self.b
        return {
            str(self.names[int(i)]): b.words(i)[old[i] :].tobytes().hex()
            for i in np.flatnonzero(b.debit + b.credit != old)
        }

    def ticket(self, u):
        b, i = self.b, self.ids[u]
        op = int(b.words(i)[-1])
        j = int(b.near[i, op % 8])
        v = self.names[j]
        inc = int(b.words(j)[-1])
        assert op < 3 and 3 <= inc < 6 and b.priority[j, inc - 3] == i
        return [u, v, op, inc, int(b.debit[i]), int(b.credit[j])]

    def face(self, u, v, jobs):
        b, i = self.b, self.ids[u]
        if b.stock[i] == 0:
            self.funds(u, 1)
            jobs.append(["fill", u])
        assert b.stock[i] == 1
        while b.near[i, b.hand[i]] != self.ids[v]:
            self.funds(u, 1)
            self.command([i])
            receipt = self.ticket(u)
            self.park(receipt[1])
            jobs.append(["turn", receipt])

    def emission(self, donor, n):
        # Keep every exterior receiver closed to outgoing service.
        b = self.b
        old = b.debit + b.credit
        self.funds(donor, n)
        while any(b.stock[self.ids[u]] > 1 for u in REMOTE):
            for u in REMOTE:
                i = self.ids[u]
                self.command([i] * max(int(b.stock[i]) - 1, 0))
        return self.pages(old)

    def standard(self, setting):
        jobs = []
        B = MAP[G["METER"]["B"]]
        for u in REMOTE:
            first = (
                (Y if setting == "merged" else B)
                if u == P
                else END
                if u == Y
                else G["PEERS"](u)[0]
            )
            self.face(u, first, jobs)
        return jobs


def report(lab, arrival):
    # The actual arrival produced a two-unit working pocket. Set aside one;
    # subsequent sensor commissioning preserves the parked amount.
    lab = lab.copy()
    assert lab.b.stock[lab.ids[arrival]] == 2
    lab.park(arrival)
    reports = {}
    for setting in ("split", "merged"):
        arm = lab.copy()
        jobs = arm.standard(setting)
        standard = arm.price_state(REMOTE)
        row = {"preparation": jobs, "standard": standard}
        for mode in ("held", "release", "fresh"):
            shot = arm.copy()
            if mode == "release":
                shot.b.stock[shot.b.a.sink] -= 1
            row[mode] = shot.emission(arrival, int(mode != "held"))
        reports[setting] = row
    return reports


def calibrate(lab):
    cp = lab.copy()
    cp.standard("split")
    buyers = [MAP[u] for u in (*G["CHARGE"]["REF"], G["D"], X)]
    rows = {}
    for u in buyers:
        shot = cp.copy()
        before = shot.price_state(REMOTE)
        book = shot.emission(u, 822)
        assert before == shot.price_state(REMOTE)
        rows[str(u)] = book
    return dict(standard=cp.price_state(REMOTE), columns=rows)


def campaign(width, sense):
    b, ids, source = TRAP["mounted"](width, sense, "flight", X)
    lab = Lab(clone(b, ids), ids)
    assert not lab.b.mask.any()
    original = {
        str(u): [int(b.stock[ids[u]]), int(b.hand[ids[u]])] for u in G["WORKERS"]
    }
    assert G["CHARGE"]["check"](original) == -3
    prep = []
    for u, v in zip(GUIDE, (*GUIDE[1:], END)):
        lab.face(u, v, prep)
    assert lab.b.stock[ids[X]] == 1 and all(
        lab.b.stock[i] <= 1 for i in range(lab.b.a.sink)
    )
    openings = lab.price_state(SCOPE.intersection(ids))
    watches = set(MAP.values()) | set(GUIDE) | {END}
    for job in prep:
        if job[0] == "turn":
            watches.update(job[1][:2])
    for u in REMOTE:
        watches.update(G["PEERS"](u))
    charts = {
        str(u): [
            [lab.names.get(int(j)) for j in a[ids[u]]] for a in (b.near, b.priority)
        ]
        for u in watches
    }
    cases = {}
    for mode in ("real", "vacant", "restocked"):
        arm = lab.copy()
        b = arm.b
        if mode != "real":
            arm.park(X)
            if mode == "restocked":
                arm.funds(X, 1)
        arm.funds(X, 1)
        b.progress[1] = 0
        path = []
        captures = {}
        sink = int(b.stock[b.a.sink])
        for _ in range(42):
            old = b.debit.copy()
            assert (
                arm.engine.advance(
                    ctypes.byref(arm.view), b.a.sink, b.a.bea, b.front.shape[1], 0, 1
                )
                == 0
            )
            changed = np.flatnonzero(old != b.debit)
            assert len(changed) <= 1
            if len(changed):
                u = arm.names[int(changed[0])]
                t = arm.ticket(u)
                path.append(t)
                if u == X:
                    arm.park(X)
                if t[1] in (P, Y):
                    assert b.stock[ids[X]] == 0
                    captures[str(t[1])] = report(arm, t[1])
                if u == Y:
                    arm.park(t[1])
            if b.settled:
                break
        assert b.settled
        if mode == "vacant":
            assert not path
        else:
            assert [t[:2] for t in path] == [
                list(x) for x in zip(GUIDE, (*GUIDE[1:], END))
            ]
            assert int(b.stock[b.a.sink]) - sink == 2
        cases[mode] = dict(
            tickets=path, captures=captures, end=arm.price_state([X, P, Y, END])
        )
    return dict(
        source=source,
        original=original,
        prep=prep,
        opening=openings,
        charts=charts,
        cases=cases,
        calibration=calibrate(lab),
    )


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for sense in (-1, 1):
        a, b = (campaign(w, sense) for w in (3, 4))
        # Names of passive neighbours at the slice boundary may differ.
        for k in ("source", "original", "prep", "cases"):
            assert json.loads(json.dumps(a[k])) == json.loads(json.dumps(b[k])), k
        data[f"{sense}/3"] = a
        data[f"{sense}/4"] = b
        print(sense, "both native collars", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
