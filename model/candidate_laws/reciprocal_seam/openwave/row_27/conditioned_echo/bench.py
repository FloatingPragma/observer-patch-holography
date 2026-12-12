"""Optical ring picks on stationary and evolving backgrounds, followed by a signed reply."""

from fractions import Fraction as Q
import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from ...row_26.operational_coarea.consensus_code import optics
from .routes import CENTER, PEERS, RINGS, HANDS, edges, oriented, bearing, require

UNIT = 10**10
TRIGGER = 1000  # magnetic differences of 10⁻⁷, in these divisions


def sources(chart, k, step):
    """Keep both sharp orientations. Compare an exact-charge stationary
    preparation and the unmodified field returned by each strict opening."""
    bank, _ = optics.backgrounds(chart, CENTER, PEERS, k)
    raw = np.asarray(bank).T
    n = len(chart.member)
    D = np.zeros((n, chart.S))
    i = np.arange(chart.S)
    D[chart.seam_a, i] = 1
    D[chart.seam_b, i] = -1
    charge = D @ raw
    # A pinned potential selects the longitudinal field for these same charges.
    G = D[1:]
    steady = G.T @ np.linalg.solve(G @ G.T, charge[1:])
    np.testing.assert_allclose(D @ steady, charge, atol=2e-12, rtol=0)
    np.testing.assert_allclose(chart.C.T @ steady, 0, atol=2e-12, rtol=0)
    test = steady.copy()
    B = np.zeros((chart.F, test.shape[1]))
    for _ in range(15):
        step.step(test, B)
    np.testing.assert_allclose(test, steady, atol=2e-12, rtol=0)
    np.testing.assert_allclose(B, 0, atol=2e-12, rtol=0)
    for i, j in set(HANDS.values()):
        # Reserve a neutral vacancy and upper single at the distant clock.
        # Neither changes the optical background or the source contacts.
        require(np.all(charge[[i, j]] == 0), "Charged clock endpoint")
        require(
            tuple(sorted((i, j))) in [optics.edge(chart, t) for t in range(chart.S)],
            "Missing clock",
        )
        require(CHARGE_THIRDS[0] == CHARGE_THIRDS[4] == 0, "Unequal charges")
        for a, b in ((0, 4), (4, 0)):
            test = swap_term(a, b, Q(13, 7))
            require(
                (test.left, test.right, test.flux) == (b, a, Q(13, 7)),
                "Clock writes a charge",
            )
    return np.column_stack((steady, raw)), dict(
        projected_exits=raw.shape[1],
        stationary_columns=steady.shape[1],
        steady_B_tolerance=2e-12,
        smallest_initial_curl_norm=round(
            float(np.min(np.linalg.norm(chart.C.T @ raw, axis=0))), 7
        ),
    )


class Bench:
    def __init__(self, w, k, build, Stepper):
        chart = build(w, observer=CENTER)
        self.c = chart
        self.step = Stepper(chart)
        self.E, self.prep = sources(chart, k, self.step)
        ids = {optics.loop(chart, i): i for i in range(chart.F)}
        self.face = {r: ids[oriented(r)] for r in RINGS}
        self.launch = {r: chart.C[:, j].toarray().ravel() for r, j in self.face.items()}
        si = {optics.edge(chart, i): i for i in range(chart.S)}
        self.port = {r: [si[min(a, b), max(a, b)] for a, b in edges(r)] for r in RINGS}

    def echo(self, a, b, wait=0, polarity=1, mode="prompt"):
        """The receiver sees five matched trials. The chart distance and the
        prediction are never supplied to the trigger. Each reply is sent
        after the receiver has independently verified the second sign."""
        require(
            mode in ("prompt", "omit", "wrong_sign", "no_reply", "pause"), "Bad control"
        )
        # Blank, call, call with opposite successor, complete call with
        # reply, complete call with reply and its opposite successor.
        cols = self.E.shape[1]
        E = np.tile(self.E, (1, 5))
        B = np.zeros((self.c.F, 5 * cols))
        event = None
        sent = None
        call = reply = None
        opposite = False

        def add(r, start, sign):
            E[:, start * cols :] += sign * self.launch[r][:, None]

        def pickup(r, copy):
            z = self.face[r]
            pair = B[z, (copy - 1) * cols : (copy + 1) * cols].reshape(2, cols)
            counts = np.rint(UNIT * pair).astype(np.int64)
            v = counts[1] - counts[0]
            require(np.ptp(v) <= 2, "Mark depends on the charged preparation")
            return int(v[0]), counts[:, 0].tolist()

        def rim(r, copy):
            s = self.port[r]
            pair = E[s, (copy - 1) * cols : (copy + 1) * cols].reshape(len(s), 2, cols)
            reports = np.rint(UNIT * pair).astype(np.int64)
            v = -(reports[:, 1] - reports[:, 0]) * self.launch[r][s, None]
            require(
                np.max(np.ptp(v, axis=1)) <= 2,
                "Angular reading changed with the background",
            )
            return [int(z) for z in v[:, 0]], reports[:, :, 0].tolist()

        def recorded(n, z, pair, rim_data, positive):
            counts, copies = rim_data
            signed = [positive * w for w in counts]
            require(
                min(signed) >= -1 and sum(signed) > TRIGGER, "Ambiguous side incidence"
            )
            return dict(
                first=n,
                magnetic_counts=pair,
                mark=positive * z,
                electric_counts=copies,
                rim=signed,
                **bearing(signed),
            )

        for n in range(16):
            if n == 0 and mode != "omit":
                add(a, 1, polarity)
            if n == 1 and mode != "omit":
                add(a, 2, polarity if mode == "wrong_sign" else -polarity)
            if sent is not None and n == sent:
                add(b, 3, -polarity)
            if sent is not None and n == sent + 1:
                add(b, 4, polarity)
            ring1 = rim(b, 1) if call is None else None
            ring2 = rim(a, 3) if reply is None else None
            if mode != "pause" or n != 1:
                self.step.step(E, B)
            t = n + 1
            if call is None:
                z, p = pickup(b, 1)
                if polarity * z > TRIGGER:
                    call = recorded(t, z, p, ring1, polarity)
            if call and event is None:
                z, p = pickup(b, 2)
                if abs(z) > TRIGGER:
                    event = t
                    signed = -polarity * z
                    call["check_counts"] = p
                    call["check"] = signed
                    opposite = abs(signed - call["mark"]) <= 2
                    if opposite and mode != "no_reply":
                        sent = t + wait
            if reply is None:
                z, p = pickup(a, 3)
                if -polarity * z > TRIGGER:
                    reply = recorded(t, z, p, ring2, -polarity)
            if reply:
                z, p = pickup(a, 4)
                if abs(z) > TRIGGER:
                    reply["check_counts"] = p
                    reply["check"] = polarity * z
                    require(
                        abs(polarity * z - reply["mark"]) <= 2, "Unidentified reply"
                    )
                    return dict(
                        call=call,
                        call_checked=event,
                        sent=sent,
                        reply=reply,
                        home_checked=t,
                    )
        require(
            mode in ("omit", "wrong_sign", "no_reply") and sent is None,
            "No confirmed echo",
        )
        return dict(heard=call is not None, opposite=opposite, returned=False)


def check(prediction, actual, start):
    require(prediction["first"] + start == actual["first"], "Arrival mismatch")
    require(
        abs(Q(prediction["magnetic"]) * UNIT - actual["mark"]) <= 1, "Pulse mismatch"
    )
    for z, v in zip(prediction["rim"], actual["rim"], strict=True):
        require(abs(Q(z) * UNIT - v) <= 1, "Incorrect port amplitude")
