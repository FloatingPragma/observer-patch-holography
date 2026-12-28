"""Level Indexed Repair. Ordered journals on a finite prepared opening."""

import ctypes as C
from functools import cache
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np

if __package__:
    from .opening import prepare
    from .ports import gateway
    from .three_phase import bright
else:
    from opening import prepare
    from ports import gateway
    from three_phase import bright

VERSION = "level_indexed_repair/0.1"
HERE = Path(__file__).resolve().parent
PAIRS = list(combinations(range(5), 2))
FIELDS = (
    "near priority start stock hand sent credit debit tape mask page offer ack "
    "known front direct progress first"
).split()
MUTABLE = FIELDS[3:]


class View(C.Structure):
    _fields_ = [(key, C.c_void_p) for key in FIELDS]


@cache
def native():
    with TemporaryDirectory() as tmp:
        so = Path(tmp) / "service.so"
        subprocess.run(
            [
                "cc",
                "-std=c11",
                "-O3",
                "-Wall",
                "-Wextra",
                "-Werror",
                "-fPIC",
                "-shared",
                str(HERE / "rotor.c"),
                str(HERE / "service.c"),
                "-o",
                str(so),
            ],
            check=True,
        )
        lib = C.CDLL(str(so))
    p, i = C.c_void_p, C.c_int
    lib.settle.argtypes = [i, p, p, p, i, p]
    lib.advance.argtypes = [C.POINTER(View), i, i, i, i, C.c_int64]
    lib.mounted.argtypes = [C.POINTER(View), i, i, i, p, i]
    return lib


def totals(a):
    """Independent legal queue order. Used for reservation and end checks only."""
    stock, hand = a.stock.copy(), a.hand.copy()
    sent = np.zeros_like(a.near, dtype=np.int64)
    if native().settle(
        a.sink + 1,
        a.near.ctypes.data,
        stock.ctypes.data,
        hand.ctypes.data,
        -1,
        sent.ctypes.data,
    ):
        raise MemoryError("Native queue allocation failed")
    return stock, hand, sent


def dial(credit, orientation=1):
    sector = next(k for k in range(3) if bright(0, credit, orientation, k))
    return dict(
        credit=int(credit), laps=int(credit // 3 if orientation else 0), sector=sector
    )


class Settlement:
    def __init__(self, opening):
        a = self.a = opening
        self.near, self.priority = a.near, a.priority
        n = a.sink + 1
        if (
            a.sink % 2
            or a.bea % 2 != 1
            or not 0 < a.bea < a.sink
            or any(
                arr.dtype != np.int32
                or arr.shape != (n, 3)
                or not arr.flags.c_contiguous
                for arr in (self.near, self.priority)
            )
            or self.near.min() < 0
            or self.near.max() > a.sink
            or self.priority.min() < -1
            or self.priority.max() >= a.sink
            or a.hand.dtype != np.int32
            or a.stock.dtype != np.int32
            or a.hand.shape != (n,)
            or a.stock.shape != (n,)
            or a.mask.shape != (n,)
            or a.mask.dtype != np.uint8
            or a.mask.max() > 31
            or a.hand.min() < 0
            or a.hand.max() > 2
        ):
            raise ValueError("Malformed register arrays")
        self.expected = totals(a)
        sent = self.expected[2]
        incoming = np.zeros(n, np.int64)
        np.add.at(incoming, a.near.ravel(), sent.ravel())
        incoming[-1] = 0
        self.start = np.r_[np.int64(0), np.cumsum(incoming + sent.sum(axis=1))]
        if self.start[-1] > 1_000_000_000 or incoming.max() >= 2**31:
            raise ValueError("Opening exceeds this implementation's journal capacity")
        self.tape = np.zeros(int(self.start[-1]), np.uint8)
        self.stock, self.hand, self.mask = a.stock.copy(), a.hand.copy(), a.mask.copy()
        self.sent = np.zeros_like(sent)
        self.credit = np.zeros(n, np.int64)
        self.debit = np.zeros(n, np.int64)
        self.page = np.zeros((n, 10), np.int64)
        self.offer = np.zeros(10, np.int64)
        self.ack = np.zeros(10, np.int64)
        self.known = np.zeros((n, 2), np.int64)
        width = max(1, int(incoming[0]), int(incoming[a.bea]))
        self.front = np.zeros((2, width), np.int64)
        self.direct = np.zeros(6, np.int64)
        self.progress = np.zeros(2, np.int64)
        self.first = np.zeros(4, np.int64)

    @property
    def settled(self):
        return bool(self.progress[1] >= 2)

    def advance(self, limit=-1, reverse=False):
        if limit < -1 or limit >= 2**63:
            raise ValueError("Invalid work limit")
        view = View(*(getattr(self, k).ctypes.data for k in FIELDS))
        error = native().advance(
            C.byref(view),
            self.a.sink,
            self.a.bea,
            self.front.shape[1],
            bool(reverse),
            int(limit),
        )
        if error:
            raise RuntimeError(f"Service invariant failed ({error})")
        if self.stock.sum() != self.expected[0].sum() or (self.stock < 0).any():
            raise RuntimeError("Funding changed")
        if self.settled:
            for x, y in zip(
                (self.stock, self.hand, self.sent), self.expected, strict=True
            ):
                if not np.array_equal(x, y):
                    raise RuntimeError("Disagreement with the independent queue")
            if not np.array_equal(self.credit + self.debit, np.diff(self.start)):
                raise RuntimeError("Missing contacts")
        return self

    @classmethod
    def after_device(cls, a, bank):
        """Commit the actual, funded device prefix before releasing its holds."""
        from dataclasses import replace

        # Total grants bound the allocation. Neither the initial balance
        # nor the live program sees a future grant.
        full = replace(a, stock=a.stock + bank.grants)
        b = cls(full)
        b.stock[:] = a.stock
        script = np.asarray(bank.actions, dtype=np.int32)
        view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
        err = native().mounted(
            C.byref(view),
            a.sink,
            a.bea,
            b.front.shape[1],
            script.ctypes.data,
            len(script),
        )
        if err:
            raise RuntimeError(f"Invalid device transfer ({err})")
        for k in ("stock", "hand", "sent", "credit", "debit"):
            if not np.array_equal(getattr(b, k), getattr(bank, k)):
                raise RuntimeError(f"Device replay changed {k}")
        b.a = a
        b.grants = bank.grants
        return b

    def fingerprint(self):
        h = sha256()
        for arr in (self.a.hand, self.a.stock, self.a.mask):
            h.update(arr.tobytes())
        if hasattr(self, "instrument"):
            h.update(json.dumps(self.instrument, sort_keys=True).encode())
        for k in FIELDS:
            h.update(memoryview(getattr(self, k)).cast("B"))
        return h.hexdigest()

    def save(self, path, settings):
        """Save at any completed half-service. The initial data come from settings."""
        if hasattr(self, "grants"):
            raise ValueError("Checkpointing applies to ordinary openings")
        meta = dict(version=VERSION, settings=settings, digest=self.fingerprint())
        with Path(path).open("xb") as f:
            np.savez_compressed(
                f,
                metadata=json.dumps(meta, sort_keys=True),
                **{k: getattr(self, k) for k in MUTABLE},
            )

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as z:
            meta = json.loads(str(z["metadata"]))
            if meta["version"] != VERSION:
                raise ValueError("Different law version")
            settings = meta["settings"]
            b = cls(prepare(**settings))
            for k in MUTABLE:
                src, dst = z[k], getattr(b, k)
                if src.dtype != dst.dtype or src.shape != dst.shape:
                    raise ValueError(f"Invalid checkpoint field {k}")
                dst[:] = src
        if (
            b.fingerprint() != meta["digest"]
            or np.any(b.hand < 0)
            or np.any(b.hand > 2)
            or np.any(b.credit < 0)
            or np.any(b.debit < 0)
            or np.any(b.credit > np.diff(b.start))
            or np.any(b.debit > np.diff(b.start))
            or np.any(b.debit + b.credit > np.diff(b.start))
            or np.any(b.stock < 0)
            or b.stock.sum() != b.a.stock.sum()
            or b.mask.max() > 31
            or np.any(b.progress < 0)
            or b.progress[0] > 2 * len(b.tape) + 2
        ):
            raise ValueError("Invalid checkpoint")
        return b, settings

    def words(self, h):
        if not 0 <= h < self.a.sink or not self.a.active[h]:
            raise ValueError("Choose a working register")
        begin = self.start[h]
        return self.tape[begin : begin + self.debit[h] + self.credit[h]]

    def journal(self, h):
        """Expand one register's local ordered entries. No worker order."""
        a = self.a
        me = a.address(h)
        credit = 0
        outgoing = [0] * 3
        incoming = [0] * 3
        notes = {}
        labels = int(a.mask[h])
        grants = {}
        if h == 0:
            for row in self.witnesses():
                notes.setdefault(row["AdaAcknowledgementCredit"], {}).setdefault(
                    "acknowledged", []
                ).append(row)
        if hasattr(self, "instrument"):
            result = self.instrument
            for register, previous, amount in result["funding"]:
                if register == h:
                    grants.setdefault(previous, []).append(amount)
            for s in result["shots"]:
                receipt = s["receipt"]
                if receipt and receipt[2] == h:
                    notes.setdefault(receipt[4], {})["click"] = receipt
            for key, count in (("agreementBeforeNextLaunch", 1), ("mail", 2)):
                msg = result[key]
                if msg and h in (0, a.bea):
                    stamp = msg["BeaCredit" if h == a.bea else "AdaReturnCredit"]
                    notes.setdefault(stamp, {})["publicMail"] = dict(
                        digest=msg["frameSHA256"], shots=result["shots"][:count]
                    )
        yield dict(
            owner=me,
            version=0,
            kind="opening",
            clock=dial(0),
            labels=int(a.mask[h]),
            stock=int(a.stock[h]),
            hand=int(a.hand[h]),
        )
        for version, word in enumerate(self.words(h), 1):
            op = int(word) & 7
            if op < 3:
                outgoing[op] += 1
                peer = int(a.near[h, op])
                other = a.address(peer) if peer != a.sink else None
                key = [me, op, outgoing[op]]
                side = op
                kind = "debit"
            else:
                credit += 1
                slot = op - 3
                peer = int(a.priority[h, slot])
                other = a.address(peer)
                incoming[slot] += 1
                # A contact is identified at both ends by the sender,
                # sender's side and ordinal on this directed contact.
                send_side = int(np.flatnonzero(a.near[peer] == h).item())
                side = int(np.flatnonzero(a.near[h] == peer).item())
                key = [other, send_side, incoming[slot]]
                kind = "credit"
            details = {}
            if version - 1 in grants:
                details["grantsSincePrevious"] = grants[version - 1]
            if kind == "credit":
                joined = labels | (int(word) >> 3)
                if joined != labels and joined.bit_count() == 2:
                    details["original"] = dict(
                        sources=[i for i in range(5) if joined & (1 << i)],
                        writer=me,
                        writerCredit=credit,
                    )
                labels = joined
                details.update(notes.get(credit, {}))
                if h in (0, a.bea):
                    details["latestForeignCredit"] = int(
                        self.front[int(h == a.bea), credit - 1]
                    )
                    if peer == (a.bea if h == 0 else 0):
                        details["peerFirstGateway"] = gateway(
                            int(self.first[int(h == a.bea)]) - 1
                        )
            yield dict(
                owner=me,
                version=version,
                previous=version - 1,
                kind=kind,
                peer=other,
                gateway=gateway(side),
                clock=dial(credit),
                packetLabels=int(word) >> 3,
                contact=key,
                **details,
            )

    def witnesses(self):
        """Return Ada's acknowledged offers. Joint retention requires both readers' pages."""
        rows = []
        for k in np.flatnonzero(self.ack):
            stamp, h = divmod(int(self.page[0, k]), 1 << 32)
            rows.append(
                dict(
                    sources=list(PAIRS[k]),
                    writer=self.a.address(h - 1),
                    writerCredit=stamp,
                    AdaAcknowledgementCredit=int(self.ack[k]),
                )
            )
        return rows

    def report(self):
        a = self.a
        readers = []
        for side, h in enumerate((0, a.bea)):
            cut = int(self.direct[4 + side])
            readers.append(
                dict(
                    address=a.address(h),
                    clock=dial(int(self.credit[h])),
                    confirmedCredits=int(self.direct[2 + side]),
                    cutConfirmed=cut,
                    peerFirstGateway=gateway(int(self.first[side]) - 1)
                    if self.first[side]
                    else None,
                    firstGatewayEcho=gateway(int(self.first[2 + side]) - 1)
                    if self.first[2 + side]
                    else None,
                    lastForeignAtCut=self.front[side, :cut].tolist(),
                )
            )
        return dict(
            law=VERSION,
            domain="bounded patch" if a.level == 202 else "whole sphere",
            level=a.level,
            triangles=len(a.names),
            settled=self.settled,
            fallbackCollector=a.fallback_collector,
            sourceAddresses=[a.address(h) for h in a.sources if a.mask[h]],
            payments=int(self.sent.sum()),
            absorbed=int(self.stock[-1]),
            odometer=sha256(self.sent.astype("<i8", copy=False)).hexdigest(),
            readers=readers,
            reachedAda200=bool(self.credit[0] >= 200),
            witnesses=self.witnesses(),
            historyDigest=self.fingerprint(),
        )
