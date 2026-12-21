"""Local certificate receipt and first subsequent questions on 24 free streams."""

from collections import Counter
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.receipts import same
from . import late, start

OUT = Path(__file__).with_suffix(".json")
LIMIT = 65536
HOME = late.FACES


def join(rows, homes):
    """Union by longest received contiguous prefix, independently per author."""
    out = np.maximum(rows[homes[0]], rows[homes[1]])
    for h in homes[2:]:
        np.maximum(out, rows[h], out=out)
    return out


class Mail:
    """Past is bookkeeping for checking prerequisites. Only got is delivered."""

    def __init__(self, cycles):
        self.cycles = cycles
        self.got = [np.zeros(20, int) for _ in range(20)]
        self.past = [np.zeros(20, int) for _ in range(20)]
        self.strict = []
        self.releases = []
        self.writes = []
        self.checked = {}

    def contact(self, homes, questions, approved):
        # Every contact includes previous questions at all its participants.
        # A joint approval carries their *prior* copies. No relay on a wait.
        cone = join(self.past, homes)
        if approved:
            old = join(self.got, homes)
        for h in homes:
            cone[h] = questions[h]
            self.past[h] = cone
            if approved:
                self.got[h] = old.copy()
            self.got[h][h] = questions[h]
        return cone

    def change(self, sim, op, rec, cone, homes):
        old, new = rec["before"]["electric"], rec["after"]["electric"]
        if old == new:
            return
        kind = rec["outcome"]
        h = homes[0]
        ids = sim.face_edges[op.index] if kind == "released" else [op.index]
        self.writes.append((h, int(cone[h]), ids, old, new))
        if kind == "strict":
            self.strict.append((homes, cone))
        elif kind == "released":
            self.releases.append(cone)
        else:
            assert kind == "odd"

    def certificate(self, h):
        # Only complete cones can contribute. Before delivery of the
        # second strict cone the certificate always returns None.
        bank = self.got[h]
        if len(self.strict) < 2 or any((bank < v).any() for _, v in self.strict):
            return None
        cut = np.maximum(self.strict[0][1], self.strict[1][1])
        for v in self.releases:
            if (v <= bank).all():
                np.maximum(cut, v, out=cut)
        assert (cut <= bank).all()
        key = cut.tobytes()
        if key not in self.checked:
            # Intersect delivered histories with this closed cut, from blank.
            # Changes sharing an edge have the same order at both ends.
            edges = np.zeros(30, int)
            for a, n, ids, old, new in self.writes:
                if n <= cut[a]:
                    assert edges[ids].tolist() == old
                    edges[ids] = new
            self.checked[key] = max(abs(self.cycles.T @ edges)) <= 2
        if self.checked[key]:
            return cut.tolist()
        return None

    def strict_ids(self):
        return [[p[0], int(v[p[0]]), p[1], int(v[p[1]])] for p, v in self.strict]


def run(n, fast=True):
    s, t = late.SIGNS[n % 4]
    sim = start.opening(s, t)
    engine = late.Fast(sim)
    rng = np.random.default_rng([late.SEED, n])
    box = Mail(sim.cycles)
    q = [0] * 20
    ticks = [0] * 20
    starts = {}
    finished = set()
    pairs = {h: {} for h in HOME}
    prior = {}
    controls = {}
    while len(finished) < len(HOME):
        if fast:
            op, homes = engine.proposal(rng)
            rec, replies = engine.ask(sim, rng, op, homes, bool(starts))
        else:
            op = law.proposal(rng, sim)
            homes = sim.actors(op)
            rec, replies = sim.compare(op, rng)
        for h, r in zip(homes, replies):
            q[h] += 1
            ticks[h] += int(r["answer"] == "ready")
        approved = rec["outcome"] != "waiting"
        cone = box.contact(homes, q, approved)
        if "before" in rec and rec["outcome"] in ("odd", "strict", "released"):
            box.change(sim, op, rec, cone, homes)

        for h in homes:
            if h not in HOME or h in finished:
                continue
            # Record any first target strictly after receipt, waits included.
            if op.kind == "face" and op.index in HOME[h]:
                f = op.index
                if h in starts and f not in pairs[h]:
                    incoming = rec["before"]["electric"]
                    signs = sim.cycles[sim.face_edges[f], f].tolist()
                    d = sum(x * y for x, y in zip(signs, incoming, strict=True))
                    assert q[h] > starts[h]["question"]
                    pairs[h][f] = dict(
                        face=f,
                        question=q[h],
                        tick=ticks[h],
                        contrast=d,
                        event=[homes[0], q[homes[0]]],
                        answer=replies[homes.index(h)]["answer"],
                        electric=incoming,
                        orientation=signs,
                    )
                    if len(pairs[h]) == 2:
                        finished.add(h)
                if h == 1 and h not in starts:
                    # Save the latest two pre-certificate readings. For an
                    # unchanged face the incoming and outgoing edges agree.
                    idx = sim.face_edges[f]
                    d = int(
                        sim.cycles[idx, f]
                        @ (
                            rec["before"]["electric"]
                            if "before" in rec
                            else sim.electric[idx]
                        )
                    )
                    prior[f] = [f, q[h], ticks[h], d]
            if h == 1 and h not in starts and len(prior) == 2:
                values = (prior[0][-1], prior[5][-1])
                if values not in controls:
                    controls[values] = dict(
                        pair=[prior[0], prior[5]], got=box.got[h].tolist()
                    )
            if approved and h not in starts:
                cut = box.certificate(h)
                if cut is not None:
                    starts[h] = dict(
                        question=q[h],
                        tick=ticks[h],
                        got=box.got[h].tolist(),
                        cut=cut,
                        event=[homes[0], q[homes[0]]],
                        kind=op.kind,
                        index=int(op.index),
                    )
            if q[h] >= LIMIT:
                finished.add(h)

    ids = box.strict_ids()
    early = None
    if len(pairs[1]) == 2:
        early = controls.get((pairs[1][0]["contrast"], pairs[1][5]["contrast"]))
        if early:
            got = early["got"]
            early["missing"] = [r for r in ids if got[r[0]] < r[1] or got[r[2]] < r[3]]
            # Strictly later by its own received history, not by replay index.
            end = max(r[1] for r in early["pair"])
            early["later"] = [
                r
                for r, (_, v) in zip(ids, box.strict, strict=True)
                if r in early["missing"] and v[1] >= end
            ]
            if not early["missing"]:
                early = None
    return dict(
        n=n,
        strict=sorted(ids),
        early=early,
        starts={str(h): starts.get(h) for h in HOME},
        reports={str(h): list(pairs[h].values()) for h in HOME},
    )


def assess(runs, reference):
    summary = Counter(misses=0)
    for r, base in zip(runs, reference, strict=True):
        assert base["n"] == r["n"]
        events = {}
        for h, reports in r["reports"].items():
            if len(reports) < 2:
                summary["misses"] += 1
                continue
            summary["complete"] += 1
            assert r["starts"][h]["question"] <= LIMIT
            assert reports[0]["question"] < reports[1]["question"] <= LIMIT
            original = {z["face"]: z for z in base["reports"][h]}
            for z in reports:
                before = original[z["face"]]
                assert z["contrast"] == before["contrast"]
                assert z["question"] >= before["question"]
                summary["different_from_seal"] += int(z["event"] != before["event"])
                f = z["face"]
                if f in events:
                    summary[
                        f"F{f}_same" if z["event"] == events[f] else f"F{f}_different"
                    ] += 1
                events[f] = z["event"]
        summary["earlier_match_missing_strict"] += int(r["early"] is not None)
        summary["earlier_match_before_strict"] += int(
            bool(r["early"] and r["early"]["later"])
        )
    return dict(summary)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    runs = [run(n) for n in range(late.COUNT)]
    for n in late.CHECK:
        assert run(n, fast=False) == runs[n]
    data = json.loads(late.OUT.read_text())
    return dict(summary=assess(runs, data["runs"]), local_limit=LIMIT, runs=runs)


def verify():
    d = collect()
    assert same(d, json.loads(OUT.read_text()))
    return d


if __name__ == "__main__":
    print(verify()["summary"])
