"""Recover two outward and two return contacts from signed home words."""

from collections import Counter
import json
import sys
import numpy as np

from ..compass import archive
from . import packet


class Contacts:
    """Position 3(t-1)+k is slot k in a home's own write t."""

    def __init__(self, words, peers, first, address):
        self.last = len(words)
        self.c = words.transpose(1, 0, 2).reshape(len(address), -1)
        self.peers = peers.transpose(1, 0, 2).reshape(len(address), -1)
        self.first = first
        self.edge = address

    def find(self, home, other, t):
        k = 3 * (t - 1)
        return k + self.peers[home, k : k + 3].tolist().index(other)

    def until(self, i, q, start, stop):
        """First loss of an isolated q, or stop (exclusive)."""
        for k in range(start, stop):
            c = int(self.c[i, k])
            if c // 27 != q + 1:
                raise ValueError("missing incoming deviation")
            if c // 9 % 3 != 1:
                return ("like" if c // 9 % 3 == q + 1 else "cancel"), k
            if c // 3 % 3 == 1:
                return "move", k
        return "stay", stop

    def outward(self, rows):
        """Descriptive immediate outbound control. Require A's first slot."""
        counts = Counter()
        for row in rows:
            t, a, q = row["t"], row["a"], row["q"]
            m = int(self.peers[a, 3 * t])
            if int(self.c[a, 3 * t]) // 9 % 3 != 1:
                continue
            i = self.find(m, a, t + 1)
            if i % 3 == 2:
                continue
            b = int(self.peers[m, i + 1])
            if self.edge[a, b] >= 0 or b == a:
                continue
            lower_won = bool(self.first[t, self.edge[a, m]])
            sent = (lower_won == (m < a)) == (q == 1)
            c = int(self.c[b, self.find(b, m, t + 1)])
            if c // 9 % 3 - 1 != q * int(sent):
                raise ValueError("bad outward display")
            counts["sent_and_shown" if sent else "withheld_and_blank"] += 1
            if sent and c // 27 == 1 and c // 3 % 3 == q + 1:
                if (row.get("b"), row.get("r")) != (b, t + 1):
                    raise ValueError("missing B receipt")
                counts["taken"] += 1
        return dict(counts)

    def eligible(self, row):
        """Resolve only the history through the stationary B hold, plus order."""
        t, a, q = row["t"], row["a"], row["q"]
        d = t + 1
        how, k = self.until(a, q, 3 * t, 3 * d)
        if how != "move":
            return "launch_" + how
        m = int(self.peers[a, k])
        i = self.find(m, a, d)
        row.update(m=m, d=d)
        how, j = self.until(m, q, i + 1, 3 * min(self.last, d + 1))
        if how != "move":
            return "relay_end" if how == "stay" and self.last == d else "relay_" + how
        b = int(self.peers[m, j])
        if b == a or self.edge[b, a] >= 0:
            return "relay_near"
        r = j // 3 + 1
        back = self.find(b, m, r)
        row.update(b=b, r=r, out_immediate=(r == d and j == i + 1))
        how, _ = self.until(b, q, back + 1, 3 * min(r + 1, self.last))
        if how != "stay":
            return "hold_" + how
        if self.last < r + 1:
            return "hold_end"
        row.update(hold=True)
        s = r + 2
        if s > self.last:
            return "offer_end"
        ma, mb = self.find(m, a, s), self.find(m, b, s)
        row.update(s=s, immediate=(ma == mb + 1))
        return None

    def response(self, row):
        """Check the remote offer then the first M display available at A."""
        s, a, m, b, q = [row[k] for k in ("s", "a", "m", "b", "q")]
        p = self.find(b, m, s)
        how, _ = self.until(b, q, 3 * (s - 1), p)
        if how != "stay":
            return "before_offer_" + how
        c = int(self.c[b, p])
        if c // 27 != q + 1:
            raise ValueError("lost B")
        if c // 9 % 3 != 1:
            return "busy"
        # M must win for a double to pass, lose for a vacancy to pass.
        lower_won = bool(self.first[s - 1, self.edge[b, m]])
        send = (lower_won == (m < b)) == (q == 1)
        if send != (c // 3 % 3 == 1):
            raise ValueError("emission disagrees with comparison")
        row.update(send=send)
        mb = self.find(m, b, s)
        u = s + int(self.find(m, a, s) < mb)
        if u > self.last:
            return "return_end"
        ma = self.find(m, a, u)
        before = int(self.c[a, self.find(a, m, u - 1)]) // 9 % 3 - 1
        word = int(self.c[a, self.find(a, m, u)])
        shown = word // 9 % 3 - 1
        take = word // 27 == 1 and word // 3 % 3 == q + 1 and shown == q
        link = send and self.until(m, q, mb + 1, ma)[0] == "stay"
        if (link and shown != q) or (row["immediate"] and shown != q * int(send)):
            raise ValueError("broken relay")
        row.update(u=u, shown=shown, take=take, before=before, link=link)
        if link:
            return "accepted" if take else "displayed"
        if shown == q:
            return "unmatched"
        return "interrupted" if send else "no_send"

    def rows(self):
        attempts = []
        ready = {}
        for t in range(22, self.last):
            q = self.c[:, 3 * t - 1].astype(int) // 3 % 3 - 1
            for a in np.flatnonzero(q).tolist():
                row = dict(t=t, a=a, q=int(q[a]))
                attempts.append(row)
                row["result"] = self.eligible(row)
                if row.get("immediate"):
                    s = row["s"]

                    def key(r):
                        return r["a"], r["m"], r["b"], r["t"]

                    if s not in ready or key(row) < key(ready[s]):
                        ready[s] = row
        # Each choice above uses only earlier writes and this write's order.
        for row in ready.values():
            row["chosen"] = True
        for row in attempts:
            if row["result"] is None:
                row["result"] = self.response(row)
        return attempts


def sensitivity(rows):
    chosen = [r for r in rows if r.get("chosen")]
    trials = [r for r in chosen if "send" in r]
    if len({r["s"] for r in chosen}) != len(chosen):
        raise ValueError("duplicate time")
    hits = sum((r["shown"] == r["q"]) == r["send"] for r in trials)
    return dict(
        chosen=len(chosen),
        tested=len(trials),
        transmit=sum(r["send"] for r in trials),
        correct=hits,
        score=2**hits if hits == len(trials) else 0,
        previous_correct=sum((r["before"] == r["q"]) == r["send"] for r in trials),
    )


def breakdown(rows, labels):
    rows = [r for r in rows if r["t"] in labels]

    def count(key):
        return sum(key in r for r in rows)

    trials = [r for r in rows if "u" in r]

    def bins(items):
        return dict(
            n=len(items),
            match=sum(r["shown"] == r["q"] for r in items),
            opposite=sum(r["shown"] == -r["q"] for r in items),
            previous=sum(r["before"] == r["q"] for r in items),
            traced=sum(r["link"] for r in items),
            take=sum(r["take"] and r["link"] for r in items),
        )

    split = {}
    for name, items in (
        ("all", trials),
        ("immediate", [r for r in trials if r["immediate"]]),
    ):
        split[name] = {
            k: bins([r for r in items if r["send"] == v])
            for k, v in (("sent", True), ("held", False))
        }
    contacts = Counter((r["r"] - r["d"], r["u"] - r["s"]) for r in trials if r["link"])
    return dict(
        labels=len(labels),
        empty=len(labels - {r["t"] for r in rows}),
        candidates=len(rows),
        launched=count("m"),
        received=count("b"),
        out_immediate=sum(r.get("out_immediate", False) for r in rows),
        held=count("hold"),
        eligible=count("send"),
        sent=sum(r.get("send", False) for r in rows),
        results=dict(sorted(Counter(r["result"] for r in rows).items())),
        comparisons=split,
        traced_by_labels={
            f"{i},{j}": contacts[i, j] for i in range(2) for j in range(2)
        },
    )


def starts(key):
    reference = json.loads((archive.HERE / "late.json").read_bytes())["starts"][key]
    labels = {k: set(reference[k]["labels"]) for k in ("low", "high")}
    table = Contacts(*packet.read(key))
    rows = table.rows()
    labels["all"] = set(range(22, table.last))
    if (
        labels["low"] & labels["high"]
        or not labels["low"] | labels["high"] <= labels["all"]
    ):
        raise ValueError("bad labels")
    return rows, dict(
        **{k: breakdown(rows, v) for k, v in labels.items()},
        sensitivity=sensitivity(rows),
        outward_first_slot=table.outward(rows),
    )


def report():
    return dict(
        packets=archive.digest(packet.VIEW / "hashes.json"),
        starts={k: starts(k)[1] for k in packet.keys()},
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for attempt in starts(sys.argv[1])[0]:
            print(json.dumps(attempt))
    else:
        print(json.dumps(report(), indent=1))
