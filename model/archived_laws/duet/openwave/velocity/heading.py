"""Read directional persistence and the price of turning back from Duet releases."""

from collections import Counter
from dataclasses import dataclass
import gzip
from hashlib import sha256
import json
from math import log, log1p, sqrt
from pathlib import Path
from statistics import stdev
import sys

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.openwave.calorimeter.flight import KINDS, OUT

RECEIPT = Path(__file__).with_suffix(".json")
ROOT = Path(law.__file__).resolve().parent / "openwave"
SOURCES = (
    (
        "frames/launch",
        96,
        "3e662e452abf572dac6dc70e327d92c79f240586d53d0a1ed287a11b2da2de09",
    ),
    (
        "frames/second",
        48,
        "d39d5d0c0ba30746d5ce0d83288fc4a60de966b1735636b9ec5aef5583555063",
    ),
    (
        "radar/fresh",
        192,
        "c6c3bf748497aaf7574605170c58067ab8c1bb11b0af1e2e540f1843bcc725e8",
    ),
)
MESH, _, CYCLES = law.graph()
PAIRS = MESH.pair.tolist()
FACES = [[(k, int(c)) for k, c in enumerate(col) if c] for col in CYCLES.T]
MEMBERS = [sorted({h for k, _ in face for h in PAIRS[k]}) for face in FACES]
CATEGORIES = ("odd", "waiting", "strict", "insufficient_reserve")


def census():
    """Count all directed load, face and reserve slots at each possible holder."""
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10)
    assert law.MINIMUM2 == 6 and KINDS == ("load", "face", "reserve")
    assert len(PAIRS) == 30 and len(FACES) == 12 and all(len(f) == 5 for f in MEMBERS)
    for h in range(20):
        edges = sum(h in pair for pair in PAIRS)
        faces = sum(h in face for face in MEMBERS)
        assert (edges, faces) == (3, 3)
        assert (2 * 13 + 2 * 2) * edges + 5 * 5 * faces == 165


@dataclass
class Arrival:
    """Relative to the last move from old to new. Prices are spare halves."""

    old: int
    new: int
    edge: int
    f: int
    cost: int
    a_old: int
    a_new: int
    d_old: int = 0
    d_new: int = 0
    de: int = 0
    rewrites: int = 0

    def update(self, home, change):
        if home == self.old:
            self.d_old += change
        if home == self.new:
            self.d_new += change

    def veto(self, opposite, *, use_faces=True, use_balances=True):
        """Counterfactual return bill compared with the two incoming balances.

        The original edge cost cancels from the two inequalities. This calculation
        uses neither the current on-edge integer nor the current balances.
        """
        due = -2 * int(opposite)
        if use_faces:
            due -= 2 * self.f * self.de
        left, right = self.a_new, self.a_old
        if use_balances:
            left += self.d_old
            right += self.d_new
        return min(left, right) < due

    def audit(self, count, opposite, observed):
        # The approved outcome is used only to score the predictions.
        assert self.veto(opposite) == observed
        count["return"] += 1
        count["veto"] += int(observed)
        for label, guess in (
            ("omit_faces", self.veto(opposite, use_faces=False)),
            ("omit_balances", self.veto(opposite, use_balances=False)),
            ("omit_both", self.veto(opposite, use_balances=False, use_faces=False)),
        ):
            if guess != observed:
                count[label, "false_veto" if guess else "missed_veto"] += 1
        if not self.rewrites:
            assert self.de == 0
            if observed:
                assert self.cost < 0 and min(self.d_old, self.d_new) < 0


def read_trial(sign, rows):
    """Replay integer changes from contacts. Preserve both clocks within one trial."""
    positions = [0, 13]
    legs = [None, None]
    counts = [Counter(), Counter()]
    load = [0] * 20  # signed excess above one
    load[0], load[13] = sign, -sign
    price = [17 - law.MINIMUM2] * 20
    writing = [0] * len(PAIRS)
    ended = False

    def pay(h, change):
        price[h] += change
        assert price[h] >= 0
        for arrival in legs:
            if arrival is not None:
                arrival.update(h, change)

    def release(k, recipient):
        boundary = FACES[k]
        contrast = sum(writing[e] * u for e, u in boundary)
        assert abs(contrast) > 2
        for e, u in boundary:
            delta = -u if contrast > 0 else u
            writing[e] += delta
            for arrival in legs:
                if arrival is not None and arrival.edge == e:
                    arrival.rewrites += 1
                    arrival.de += delta
        pay(recipient, 2 * (2 * abs(contrast) - 5))

    for kind, k, setting, mask, status, *tags in rows:
        homes = MEMBERS[k] if kind == 1 else PAIRS[k]
        joint = mask == (1 << len(homes)) - 1
        outcome = OUT[status]
        assert (outcome == "waiting") == (not joint)
        if not ended:
            for side, home in enumerate(positions):
                if home not in homes:
                    continue
                count = counts[side]
                end = homes.index(home)
                ready = (mask >> end) & 1
                count["questions"] += 1
                count["ready"] += ready
                leg = legs[side]
                if leg is None or not ready:
                    continue
                incoming = "paid" if leg.cost > 0 else "refunded"
                count[incoming, "ticks"] += 1
                if kind != 0:
                    continue
                assert outcome in CATEGORIES and home == leg.new
                peer = homes[1 - end]
                back = peer == leg.old
                # Assign a potential heading even if there is no motion.
                moving = setting == int((end == 1) != (load[home] < 0))
                count[outcome, moving, back] += 1
                count[incoming, outcome, back] += 1
                if outcome == "odd" and moving:
                    count[incoming, "move", back] += 1
                if outcome == "insufficient_reserve":
                    count[
                        incoming, "rewritten" if leg.rewrites else "intact", back
                    ] += 1
                if back and joint:
                    assert k == leg.edge
                    assert price[home] == leg.a_old - leg.cost + leg.d_new
                    assert price[peer] == leg.a_new - leg.cost + leg.d_old
                    leg.audit(count, load[peer] != 0, outcome == "insufficient_reserve")

        # Independently check the decision with the current prices and writing.
        if not joint:
            assert not tags
            continue
        if kind == 1:
            assert not tags
            active = abs(sum(writing[e] * u for e, u in FACES[k])) > 2
            assert outcome == ("released" if active else "stable")
            if active:
                release(k, homes[setting])
            continue
        if kind == 2:
            assert not tags
            a, b = homes[setting], homes[1 - setting]
            assert outcome == ("transferred" if price[a] else "empty_reserve")
            if price[a]:
                pay(a, -1)
                pay(b, 1)
            continue
        a, b = homes
        if load[a] == load[b]:
            assert outcome == "quiet" and not tags
            continue
        assert not ended
        opposite = abs(load[a] - load[b]) == 2
        f = 1 if load[b] > load[a] else -1
        cost = 1 + 2 * f * writing[k]
        debit = cost - 2 * int(opposite)
        if min(price[a], price[b]) < debit:
            assert outcome == "insufficient_reserve" and not tags
            continue
        assert outcome == ("strict" if opposite else "odd")
        moves = opposite or setting == int(f > 0)
        assert len(tags) == (4 if opposite else 2 * int(moves))
        if not moves:
            continue
        old, new = (a, b) if load[a] else (b, a)
        side = positions.index(old)
        incoming = Arrival(old, new, k, f, cost, price[old], price[new])
        qa, qb = price[a], price[b]
        pay(a, qb - qa - debit)
        pay(b, qa - qb - debit)
        writing[k] += f
        load[a] += f
        load[b] -= f
        if opposite:
            ended = True
            legs = [None, None]
        else:
            positions[side] = new
            legs[side] = incoming
            counts[side]["steps"] += 1

    assert ended and not any(load)
    assert all(abs(sum(writing[e] * u for e, u in boundary)) <= 2 for boundary in FACES)
    assert sum(price) + 2 * sum(e * e for e in writing) == 20 * 11 + 4
    for count in counts:
        assert count["steps"] == int(count["steps"] > 0) + sum(
            count["odd", True, b] for b in (False, True)
        )
    return counts


def score(back, ahead):
    return dict(back=back, onward=ahead, signed=ahead / 2 - back)


def predict(beta, moves, holds):
    """Log likelihood relative to fair settings on the funded contacts only."""
    assert -1 < beta < 1
    return (
        moves["back"] * log1p(-beta)
        + holds["back"] * log1p(beta)
        + moves["onward"] * log1p(beta / 2)
        + holds["onward"] * log1p(-beta / 2)
    )


def support(moves, holds):
    # The score is concave, tends to minus infinity at both endpoints
    # and is zero at beta=0. Locate both level crossings.
    assert moves["back"] and holds["back"]
    result = []
    for side in (-1, 1):
        lo, hi = 0.0, 1.0
        for _ in range(48):
            mid = (lo + hi) / 2
            if predict(side * mid, moves, holds) >= -log(100):
                lo = mid
            else:
                hi = mid
        result.append(round(side * hi, 9))
    return dict(
        interval=result,
        fair_gain_at_minus_05=round(-predict(-0.05, moves, holds), 8),
        fair_gain_at_plus_05=round(-predict(0.05, moves, holds), 8),
    )


def panel(clusters):
    """Each cluster is one launch. The two travelled lists can share contacts."""
    sums = Counter()
    for c in clusters:
        sums.update(c)
    headings = {}
    for key in CATEGORIES:
        pieces = [score(sums[key, m, True], sums[key, m, False]) for m in (True, False)]

        def pair(c):
            back = c[key, True, True] + c[key, False, True]
            ahead = c[key, True, False] + c[key, False, False]
            return ahead / 2 - back, back + ahead

        series = [pair(c) for c in clusters]
        num, den = map(sum, zip(*series))
        ratio = num / den
        se = sqrt(len(series)) * stdev(n - ratio * d for n, d in series) / den
        headings[key] = dict(
            move_setting=pieces[0],
            hold_setting=pieces[1],
            mean=round(ratio, 9),
            cluster_se=round(se, 9),
        )
    funded = headings["odd"]
    arrivals = {}
    for incoming in ("paid", "refunded"):
        arrivals[incoming] = dict(
            ticks=sums[incoming, "ticks"],
            **{
                label: score(sums[incoming, label, True], sums[incoming, label, False])
                for label in (*CATEGORIES, "move", "intact", "rewritten")
            },
        )
    veto = dict(
        joint_returns=sums["return"],
        vetoes=sums["veto"],
        **{
            k: dict(
                false_veto=sums[k, "false_veto"], missed_veto=sums[k, "missed_veto"]
            )
            for k in ("omit_faces", "omit_balances", "omit_both")
        },
    )
    total_ticks = arrivals["paid"]["ticks"] + arrivals["refunded"]["ticks"]
    return dict(
        launches=len(clusters),
        questions=sums["questions"],
        ready=sums["ready"],
        steps=sums["steps"],
        live_ticks=total_ticks,
        headings=headings,
        arrivals=arrivals,
        veto=veto,
        setting_test=support(funded["move_setting"], funded["hold_setting"]),
    )


def analyze():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    census()
    trials = []
    for name, n, pin in SOURCES:
        raw = gzip.decompress((ROOT / (name + ".json.gz")).read_bytes())
        assert sha256(raw).hexdigest() == pin
        sets = json.loads(raw)
        assert len(sets) == n
        for sign, rows, _ in sets:
            assert sign == 2 * (len(trials) % 2) - 1
            both = read_trial(sign, rows)
            trials.append((sign, both))
    combined = [a + b for _, (a, b) in trials]
    return dict(
        archives=[
            dict(path=name + ".json.gz", launches=n, sha256=pin)
            for name, n, pin in SOURCES
        ],
        pooled=panel(combined),
        early=panel(combined[:144]),
        later=panel(combined[144:]),
        home_0=panel([arms[0] for _, arms in trials]),
        home_13=panel([arms[1] for _, arms in trials]),
        double=panel([arms[int(s < 0)] for s, arms in trials]),
        vacancy=panel([arms[int(s > 0)] for s, arms in trials]),
    )


def verify(write=False):
    result = analyze()
    if write and not RECEIPT.exists():
        with RECEIPT.open("x") as f:
            json.dump(result, f, indent=2)
            f.write("\n")
    assert result == json.loads(RECEIPT.read_text())
    return result


if __name__ == "__main__":
    print(json.dumps(verify(sys.argv[1:] == ["--write"])["pooled"], indent=2))
