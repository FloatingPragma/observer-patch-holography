"""Flood addressed load and gateway reports; seal each reader on local evidence."""

from collections import deque
from dataclasses import dataclass
from operator import index

from .enrollment import enrolled_preparation


class LocalSealReader:
    """Track four obligations per discovered address using only received reports."""

    def __init__(self, owner):
        owner = index(owner)
        if owner < 0:
            raise ValueError("invalid owner address")
        self.book = {}
        self.obligations = set()
        self.missing = set()
        self.seal_version = -1
        self.last_arrival_version = 0
        self.post_seal_entries = 0
        self._require(owner)

    def _require(self, owner):
        if owner not in self.obligations:
            self.obligations.add(owner)
            self.missing.update(range(4 * owner, 4 * owner + 4))

    def observe(self, entries, cut):
        """Commit one cut as a batch and return its first receipts in FIFO insertion order."""
        fresh = {}
        for token, value in entries:
            token, value = index(token), index(value)
            if token < 0 or value < -1 or (token % 4 == 0 and not 0 <= value <= 2):
                raise ValueError("invalid load or gateway disclosure")
            if token in self.book:
                if self.book[token] != value:
                    raise ValueError("conflicting payload for an immutable report")
            elif token in fresh and fresh[token] != value:
                raise ValueError("conflicting simultaneous reports")
            else:
                fresh[token] = value

        # Validation and completion run on whole cuts. A later report in a
        # batch can introduce an address whose disclosures are still missing.
        ordered = sorted(fresh.items())
        for token, value in ordered:
            origin, kind = divmod(token, 4)
            self._require(origin)
            if kind and value >= 0:
                self._require(value)
            self.book[token] = value
            self.missing.remove(token)

        if ordered:
            self.last_arrival_version = cut
            if self.seal_version >= 0:
                self.post_seal_entries += len(ordered)
        if self.seal_version < 0 and not self.missing:
            self.seal_version = cut
        return ordered


@dataclass
class SealRun:
    books: list[dict[int, int]]
    seal_versions: list[int]
    last_arrival_versions: list[int]
    post_seal_entries: list[int]
    broadcasts: list[int]
    broadcasts_after_seal: list[int]
    directed_packets: int
    directed_by_kind: list[int]
    last_send_cut: int
    quiet_cut: int


def local_seal_run(peers, loads, *, withheld=None):
    """Transport a FIFO of reports per owner on the given enrolled three-slot table.

    The optional (origin, slot) omission suppresses issuance, including the
    issuer's book entry. Ports continue to carry traffic. Completion of a
    book affects only its reader. Senders run until their queues drain.
    """
    peers, loads, edges = enrolled_preparation(peers, loads)
    size = len(peers)

    suppressed = None
    if withheld is not None:
        origin, slot = map(index, withheld)
        if not (0 <= origin < size and 0 <= slot < 3):
            raise ValueError("withheld report must identify an owner's native slot")
        suppressed = 4 * origin + 1 + slot

    readers = []
    queues = []
    for owner, slots in enumerate(peers):
        reader = LocalSealReader(owner)
        reports = [
            (4 * owner + kind, int(value))
            for kind, value in enumerate((loads[owner], *slots))
            if 4 * owner + kind != suppressed
        ]
        issued = reader.observe(reports, 0)
        readers.append(reader)
        queues.append(deque(issued) if edges[owner] else deque())

    broadcasts = [0] * size
    broadcasts_after_seal = [0] * size
    directed_by_kind = [0] * 4
    cut = 0
    while True:
        cut += 1
        # Freeze every outgoing packet before delivering any of them.
        outgoing = [queue.popleft() if queue else None for queue in queues]
        if all(packet is None for packet in outgoing):
            break
        for owner, packet in enumerate(outgoing):
            if packet is not None:
                broadcasts[owner] += 1
                if 0 <= readers[owner].seal_version < cut:
                    broadcasts_after_seal[owner] += 1
                directed_by_kind[packet[0] % 4] += len(edges[owner])
        for owner, row in enumerate(edges):
            offers = (outgoing[peer] for _, peer in row if outgoing[peer] is not None)
            queues[owner].extend(readers[owner].observe(offers, cut))

    return SealRun(
        books=[reader.book for reader in readers],
        seal_versions=[reader.seal_version for reader in readers],
        last_arrival_versions=[reader.last_arrival_version for reader in readers],
        post_seal_entries=[reader.post_seal_entries for reader in readers],
        broadcasts=broadcasts,
        broadcasts_after_seal=broadcasts_after_seal,
        directed_packets=sum(directed_by_kind),
        directed_by_kind=directed_by_kind,
        last_send_cut=cut - 1,
        quiet_cut=cut,
    )
