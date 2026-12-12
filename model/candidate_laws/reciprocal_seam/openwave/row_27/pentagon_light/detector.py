"""Timed signed launches on the complete 5,120-owner sphere."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

from ...row_26.vacuum_release.sphere import SEED
from ...row_26.operational_coarea.consensus_code.optics import collider
from ..charged_wave_ranging import clock_reader as hands
from .atlas import first, oriented, rim, neighbours, separation, require, Q

UNIT = 10**13
THRESHOLD = 10**6
MAX_BANKS = 8192
SEED_HAND = 207459


class Detector:
    def __init__(self, s):
        build, Stepper, self.digests = collider()
        self.s = s
        w = dict(
            level=4,
            seed=str(SEED),
            owners=len(s.g),
            peers=s.g,
            back=s.back,
            enrolled=np.ones_like(s.g, bool),
        )
        ch = self.ch = build(w, full=True, observer=0)
        self.step = Stepper(ch)
        self.rng = np.random.default_rng(SEED_HAND)
        self.banks = 0
        self.id = {}
        self.idx = {
            (int(a), int(b)): i
            for i, (a, b) in enumerate(zip(ch.seam_a, ch.seam_b, strict=True))
        }
        cols = ch.C.tocsc()
        for z in range(ch.F):
            ix = slice(cols.indptr[z], cols.indptr[z + 1])
            loop = tuple(
                sorted(
                    (int(ch.seam_a[j]), int(ch.seam_b[j]), int(d))
                    for j, d in zip(cols.indices[ix], cols.data[ix], strict=True)
                )
            )
            self.id[loop] = z
        self.faces = {f: self.id[oriented(s, f)] for f in s.dual}
        require(len(set(self.faces.values())) == 2562, "Wiring mismatch")
        require(
            all(6 * s.full.areas[v] == ch.area6[j] for v, j in self.faces.items()),
            "Weights",
        )

    def hand(self, a, b, start, stop):
        # A neutral vacancy/upper single exchange on the source ring in
        # the light-only replica. Read the travel interval on this hand.
        edge = next(
            e for e in rim(self.s, a) if not (set(e) & set(sum(rim(self.s, b), ())))
        )
        require(tuple(sorted(edge)) in self.idx, "Clock not mounted")
        log = hands.hand_counts(
            start, stop, 1.0, self.rng.uniform(-3, 3), hands.CHECKPOINTS, self.rng
        )
        self.banks += 2 * hands.CHECKPOINTS
        require(self.banks <= MAX_BANKS, "Clock budget exhausted")
        lo, hi = hands.elapsed(log, MAX_BANKS)
        require(lo <= stop - start <= hi, "Clock discrepancy")
        return dict(
            edge=edge,
            banks=log["moved_and_quarter_turned"],
            radians=hands.outward((lo, hi)),
        )

    def echo(self, a, b, reply=True, reverse=False):
        """Independent blank, leading mark, checked pair and two returns.
        Trigger only on receiver records; no forecast time in this function."""
        ch = self.ch
        face = (self.faces[a], self.faces[b])
        drive = [ch.C[:, v].toarray().ravel() for v in face]
        sides = [[self.idx[tuple(sorted(e))] for e in rim(self.s, x)] for x in (a, b)]
        E = np.zeros((ch.S, 5))
        B = np.zeros((ch.F, 5))
        send = None
        signs = (-1, 1) if reverse else (1, -1)
        events = []
        for n in range(20):
            if n in (0, 1):
                E[:, 1 + n :] += signs[0] * (1 - 2 * n) * drive[0][:, None]
            if send is not None and n - send in (0, 1):
                E[:, 3 + n - send :] += (
                    signs[1] * (1 - 2 * (n - send)) * drive[1][:, None]
                )
            leg = len(events) // 2
            check = len(events) % 2
            sense = signs[leg] * (1 - 2 * check)
            j = 1 - leg
            q = len(events)
            ports = sides[j]
            before = np.rint(UNIT * E[ports, q : q + 2]).astype(np.int64)
            self.step.step(E, B)
            signal = np.rint(UNIT * B[face[j], q : q + 2]).astype(np.int64)
            diff = sense * (signal[1] - signal[0])
            if abs(diff) <= THRESHOLD:
                continue
            require(diff > 0, "Wrong polarity")
            incident = -sense * (before[:, 1] - before[:, 0]) * drive[j][ports]
            require(
                min(incident) >= -1 and max(incident) > THRESHOLD,
                "Wrong incoming signs",
            )
            counts = [int(w) for w in incident]
            if check:
                require(abs(events[-1]["delta"] - diff) <= 2, "Invalid successor")
                require(
                    max(
                        abs(v - w)
                        for v, w in zip(events[-1]["sides"], counts, strict=True)
                    )
                    <= 2,
                    "Changed direction at second mark",
                )
            events.append(
                dict(at=n + 1, magnetic=signal.tolist(), delta=int(diff), sides=counts)
            )
            if len(events) == 2:
                if not reply:
                    return events
                send = n + 1
            if len(events) == 4:
                return events
        raise ValueError("Missing mark")

    def parked(self, a, b):
        """Check all six possible charge locations on a parked tag copy.
        The mean c5 radiation is zero and the centered charge is stationary."""
        ch = self.ch
        ids = np.arange(ch.S)
        D = coo_matrix(
            (
                np.r_[np.ones(ch.S), -np.ones(ch.S)],
                (np.r_[ch.seam_a, ch.seam_b], np.r_[ids, ids]),
            ),
            shape=(ch.owners, ch.S),
        ).tocsr()
        columns = []
        for charge in (-3, 1):
            for x, _ in rim(self.s, a):
                z = np.zeros(ch.owners)
                z[x] = charge
                z[[3583, 3582, 3579]] = (1, 1, 1) if charge == -3 else (1, 1, -3)
                require(z.sum() == 0, "Compensators")
                columns.append(z)
        rhs = np.column_stack(columns)
        G = D[1:, :]
        initial = G.T @ spsolve((G @ G.T).tocsc(), rhs[1:])
        np.testing.assert_allclose(D @ initial, rhs, atol=5e-11, rtol=0)
        np.testing.assert_allclose(ch.C.T @ initial, 0, atol=5e-11, rtol=0)
        E = np.column_stack((initial, initial.copy()))
        E[:, 12:] += ch.C[:, self.faces[a]].toarray()
        B = np.zeros((ch.F, 24))
        for n in range(1, 10):
            self.step.step(E, B)
            d = B[self.faces[b], 12:] - B[self.faces[b], :12]
            if max(abs(d)) > THRESHOLD / UNIT:
                require(np.ptp(d) < 1e-11, "Charge-dependent shift")
                return dict(
                    first=n,
                    columns=12,
                    magnetic=round(float(np.mean(d)), 11),
                    compensators=[3583, 3582, 3579],
                    charge_thirds=[-3, 1],
                )
        raise ValueError("No marked arrival on parked copy")


def match(z, report, start):
    require(report["at"] == start + z["first"], "Handoff depth changed")
    require(abs(report["delta"] - Q(z["magnetic"]) * UNIT) <= 1, "Magnetic mismatch")
    for x, y in zip(z["sides"], report["sides"], strict=True):
        require(abs(Q(x) * UNIT - y) <= 1, "Directional mismatch")


def trial(det, pole, a, b):
    expected = first(det.s, pole, a, b)
    reverse = first(det.s, pole, b, a)
    stamps = det.echo(a, b)
    match(expected, stamps[0], 0)
    match(reverse, stamps[2], stamps[1]["at"])
    check = det.echo(b, a, reverse=True)
    match(reverse, check[0], 0)
    match(expected, check[2], check[1]["at"])
    require(check[-1]["at"] == stamps[-1]["at"], "Reciprocal comparison failed")
    pilot = det.echo(pole, b, reply=False)[0]
    match(first(det.s, pole, pole, b), pilot, 0)
    return dict(
        source=a,
        receiver=b,
        ring_edges=rim(det.s, b),
        neighbor_faces=neighbours(det.s, b),
        forecast=expected,
        observed=stamps,
        return_from_other_end=check,
        home=det.hand(a, b, 0, stamps[-1]["at"]),
        other=det.hand(b, a, 0, check[-1]["at"]),
        central_mark=pilot,
        opening_degrees=separation(pilot["sides"], stamps[0]["sides"]),
    )
