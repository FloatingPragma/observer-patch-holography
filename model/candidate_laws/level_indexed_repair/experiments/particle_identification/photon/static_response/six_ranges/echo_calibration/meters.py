"""Two locally prepaid clocks. A tick is a real receipt from the observer's rim.

Internal station indices are used throughout. Reserve the study's science grants
in addition to reserve_budget(), then admit funding() once. The extra unspent
reservation is journal headroom for the active withdrawals, not a science grant.
"""

from collections import Counter
from operator import index
from typing import NamedTuple


class Clock(NamedTuple):
    receiver: int
    rim: int
    motor: int


class MeterPair:
    def __init__(self, mesh, clocks):
        self.clocks = tuple(clocks)
        self.writers = tuple(dict.fromkeys(u for c in clocks for u in (c.motor, c.rim)))
        self.ports = {u: tuple(map(int, mesh.near[u])) for u in self.writers}
        self.retain = {(c.motor, c.rim) for c in clocks if c.motor != c.rim}
        self.targets = tuple(
            sorted({v for peers in self.ports.values() for v in peers})
        )
        self.incoming_slot = {
            (u, v): 3 + list(mesh.priority[v]).index(u)
            for u in self.writers
            for v in self.ports[u]
        }

    def with_priorities(self, mesh, caller_order="native", reflector_order="native"):
        """Move the clock payer before or after the other actual payers at each endpoint."""
        from dataclasses import replace

        changed = mesh.priority.copy()
        for clock, order in zip(
            self.clocks, (caller_order, reflector_order), strict=True
        ):
            if order == "native":
                continue
            if order not in ("first", "last"):
                raise ValueError("Clock priority is native, first or last")
            row = list(map(int, changed[clock.receiver]))
            others = [u for u in row if u >= 0 and u != clock.rim]
            assert row.count(clock.rim) == 1
            payers = [clock.rim, *others] if order == "first" else [*others, clock.rim]
            changed[clock.receiver] = payers + [-1] * (3 - len(payers))
        new_mesh = replace(mesh, priority=changed)
        return new_mesh, MeterPair(new_mesh, self.clocks)

    def prepare(self, stock, hand):
        """Leave the science ring alone. A divided clock first ticks on its third paid arrival."""
        for receiver, rim, motor in self.clocks:
            stock[motor] = 1
            stock[rim] = 1
            hand[rim] = self.ports[rim].index(receiver)
            if motor != rim:
                hand[rim] = (int(hand[rim]) + 1) % 3
                hand[motor] = self.ports[motor].index(rim)

    def funding(self, turns):
        """Pay for complete motor turns. An integer applies to both clocks, or pass a pair."""
        try:
            counts = (index(turns),) * 2
        except TypeError:
            counts = tuple(map(index, turns))
        if len(counts) != 2 or min(counts) < 0:
            raise ValueError("Choose two nonnegative motor turn counts")
        return {c.motor: 3 * n for c, n in zip(self.clocks, counts, strict=True)}

    def reserve_budget(self, turns):
        budget = self.funding(turns)
        budget[self.clocks[0].motor] += 1
        return budget

    def readings(self, bank):
        """Cross-check each tick in its motor/rim issue log and the observer's own journal."""
        readings = []
        for receiver, rim, _ in self.clocks:
            incoming = self.incoming_slot[rim, receiver]
            received = int((bank.words(receiver) == incoming).sum())
            door = self.ports[rim].index(receiver)
            assert int(bank.sent[rim, door]) == received
            readings.append(received)
        return tuple(readings)

    def step(self, bank, accept_terminal=None):
        """Run one ordinary visit. Remove exactly the deposits paid by hardware this visit.

        The divided motor's delivery to its divider stays available for ordinary
        service. The eventual divider-to-motor feedback is received and retired,
        so the only drive is the original prepaid motor budget. Unrelated incoming
        deposits at a shared payee, including either science receiver, are left there.
        """
        if getattr(bank, "clock_terminal", None) is not None:
            raise ValueError(
                "Science has entered a clock; this journal stops at the terminal ticket"
            )
        if accept_terminal is not None:
            caller, issue = map(index, accept_terminal)
            assert caller in {c.receiver for c in self.clocks} and issue > 0
            debit_before = int(bank.debit[caller])
            version_before = int(bank.credit[caller]) + debit_before
        old_sent = {u: bank.sent[u].copy() for u in self.writers}
        old_credit = {u: int(bank.credit[u]) for u in self.writers}
        cuts = {
            v: int(bank.credit[v] + bank.debit[v])
            for v in (*self.targets, *self.writers)
        }
        bank.advance(limit=1)
        events = []
        arrived = Counter()
        for u in self.writers:
            for j, count in enumerate(bank.sent[u] - old_sent[u]):
                assert count in (0, 1)
                if count:
                    v = self.ports[u][j]
                    added = bank.words(v)[cuts[v] :]
                    assert int((added == self.incoming_slot[u, v]).sum()) == 1
                    arrived[v] += 1
                    retire = (u, v) not in self.retain
                    if retire:
                        assert bank.stock[v] >= 1
                        bank.stock[v] -= 1
                        bank.stock[bank.a.sink] += 1
                    events.append((u, v, retire))
        # Permit an explicitly named final payment into the apparatus only at
        # the exact caller issue. Leave its stock intact and stop at this cut.
        if accept_terminal is not None and debit_before < issue <= bank.debit[caller]:
            additions = bank.words(caller)[version_before:]
            issues = [int(w) for w in additions if w < 3]
            door = issues[issue - debit_before - 1]
            v = int(bank.near[caller, door])
            if v in self.writers:
                code = 3 + list(bank.priority[v]).index(caller)
                assert (bank.words(v)[cuts[v] :] == code).sum() == 1
                arrived[v] += 1
                bank.clock_terminal = (caller, issue, v)
        # Any other arrival into a motor or divider could buy an extra clock
        # ticket and invalidates this sample.
        for u in self.writers:
            assert int(bank.credit[u]) - old_credit[u] == arrived[u], (
                "Science entered a clock"
            )
        return events


def mount_meters(mesh, ring, a, b, divided=False):
    """Use the exterior rim at ring slot a and b. Only b may receive a divided clock."""
    ring = tuple(map(index, ring))
    if (
        len(ring) != 6
        or len(set(ring)) != 6
        or not (0 <= a < 6 and 0 <= b < 6 and a != b)
    ):
        raise ValueError("Choose distinct slots of the six-station ring")
    receivers = (ring[a], ring[b])
    rims = []
    for u in receivers:
        (rim,) = set(map(int, mesh.near[u])) - set(ring)
        rims.append(rim)
    if len(set(rims)) != 2 or mesh.sink in rims:
        raise ValueError("Clock rims must be distinct physical stations")

    def complete(u):
        return (
            0 <= u < mesh.sink
            and bool(mesh.active[u])
            and len(set(mesh.near[u])) == 3
            and all(
                v != mesh.sink and mesh.active[v] and u in mesh.priority[v]
                for v in mesh.near[u]
            )
        )

    if not all(complete(u) for u in rims):
        raise ValueError("Truncated clock rim; widen the physical collar")
    motors = rims.copy()
    if divided:

        def physical(u):
            return 2 * int(mesh.names[u // 2]) + u % 2

        candidates = sorted(
            set(map(int, mesh.near[rims[1]])) - set(ring) - set(rims), key=physical
        )
        motors[1] = next(
            (
                u
                for u in candidates
                if complete(u) and set(mesh.near[u]).isdisjoint(set(ring) | {rims[0]})
            ),
            None,
        )
        if motors[1] is None:
            raise ValueError(
                "No independently funded complete outer motor at this collar"
            )
    clocks = [Clock(u, r, m) for u, r, m in zip(receivers, rims, motors, strict=True)]
    for clock in clocks:
        other = clocks[1 - clocks.index(clock)]
        assert set(mesh.near[clock.rim]).intersection(ring) == {clock.receiver}
        assert set(mesh.near[clock.rim]).isdisjoint({other.rim, other.motor})
    return MeterPair(mesh, clocks)


def check(level, width):
    """Buy two science contacts, or leave the launcher dark, with and without clocks."""
    from dataclasses import replace
    from pathlib import Path
    from runpy import run_path
    import numpy as np

    bench = run_path(
        str(Path(__file__).resolve().parent.parent / "work_ruler/acquire.py")
    )
    mesh, ids, ref = bench["mount"](level, width)
    service = bench["STATIC_API"]["S"]
    ring = [ids[u] for u in ref["sites"][:6]]
    a, relay, b = ring[:3]
    for divided in (False, True):
        meters = mount_meters(mesh, ring, 0, 2, divided)
        stock = np.zeros_like(mesh.stock)
        hand = np.zeros_like(mesh.hand)
        stock[[a, relay]] = 1
        hand[a] = list(mesh.near[a]).index(relay)
        hand[relay] = list(mesh.near[relay]).index(b)
        sources_off_hand = hand[ring].copy()
        meters.prepare(stock, hand)
        assert np.array_equal(hand[ring], sources_off_hand)
        cold = service.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
        for science in (0, 1):
            quiet = None
            for turns in (0, 12):
                budget = meters.reserve_budget(turns) | {a: science}
                bank = service.reserve(cold, budget)
                service.advance_reserved(
                    bank, meters.funding(turns) | {a: science}, limit=0
                )
                while not bank.settled:
                    meters.step(bank)
                    if divided:
                        clock = meters.clocks[1]
                        n = int(bank.debit[clock.rim])
                        assert int(bank.credit[clock.rim]) in (n, n + 1)
                        assert meters.readings(bank)[1] == n // 3
                assert meters.readings(bank) == (
                    turns,
                    turns // 3 if divided else turns,
                )
                assert int(bank.stock[mesh.sink]) == 6 * turns
                assert all(
                    bank.stock[c.motor] == bank.stock[c.rim] == 1 for c in meters.clocks
                )
                assert bank.stock[b] == science
                science_words = []
                for u in ring:
                    clock_words = {
                        meters.incoming_slot[c.rim, u]
                        for c in meters.clocks
                        if u == c.receiver
                    }
                    science_words.append(
                        bytes(word for word in bank.words(u) if word not in clock_words)
                    )
                observed = (
                    science_words,
                    tuple(bank.stock[ring]),
                    tuple(bank.hand[ring]),
                )
                if quiet is None:
                    quiet = observed
                assert observed == quiet
        # With retirement disconnected a dark launcher issues a false science
        # ticket. Stop at that issue, before its payment can change other jobs.
        bad = service.reserve(cold, meters.reserve_budget(12))
        service.advance_reserved(bad, meters.funding(12), limit=0)
        while not bad.debit[a]:
            assert not bad.settled
            bad.advance(limit=1)
        assert int(bad.sent[a, hand[a]]) == 1
    return level, width


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the native controls.")
    for mounting in ((1, 4), (202, 4), (202, 6)):
        print(
            "Clocked, clock-off, dark and unretired controls passed:", check(*mounting)
        )
