"""Prepared two-pulse experiment on the complete level 5 mesh, placement 3."""

import argparse
from array import array
from collections import Counter, defaultdict, deque
from copy import copy
from fractions import Fraction
from hashlib import sha256
import json

import numpy as np

if __package__:
    from .opening import prepare
    from .payments import pay
    from .three_phase import bright as phase_bright
else:
    from opening import prepare
    from payments import pay
    from three_phase import bright as phase_bright


# The addresses, phase plate, reciprocal analyzer and service permissions are
# apparatus. No previous clicks, receipt stamps or optical fields are inputs.
ADA, GATE, PLATE = 0, 25571, 25579
DIGITS = (25480, 25297, 25302, 25299)
COLUMN = (-1, 2, 2)  # numerator of the first column of the three-door analyzer
SCALE = 3**5


def encode(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":")).encode()


def hit(field, q, x, y):
    """Test two comparator addresses for one pair of component lengths."""
    row = (*field, 0)
    base = min(row)
    lo, hi = sorted((row[q] - base, row[(q + 1) % 3] - base))
    return lo <= x < hi and lo <= y < hi


class Bank:
    def __init__(self, a, track=False):
        self.near = a.near
        self.stock = a.stock.copy()
        self.hand = a.hand.copy()
        self.credit = np.zeros_like(a.stock)
        self.debit = np.zeros_like(a.stock)
        self.sent = np.zeros_like(a.near, dtype=np.int64)
        self.cursor = 0
        self.actions = array("i") if track else None
        self.grants = np.zeros_like(a.stock)
        self.funding = []

    def fund(self, h, count):
        self.stock[h] += count
        self.grants[h] += count
        if self.actions is not None:
            self.actions.extend((-h - 1, count))
            self.funding.append(
                [int(h), int(self.credit[h] + self.debit[h]), int(count)]
            )

    def branch(self):
        result = copy(self)
        result.grants = self.grants.copy()
        if self.actions is not None:
            result.actions = self.actions[:]
            result.funding = self.funding.copy()
        for key in ("stock", "hand", "credit", "debit", "sent"):
            setattr(result, key, getattr(self, key).copy())
        return result

    def service(self, h):
        # After the pilot and optical prefix, *all* gate traffic advances
        # the cursor, even a blank debit or a message to another observer.
        port, dest = pay(self, h)
        if h == GATE and port == 2:
            self.cursor = (self.cursor + 1) % 27
        return port, dest

    def mail(self, path, payload, hops):
        for h, v in zip(path, path[1:]):
            arrived = None
            for _ in range(3):
                door, w = self.service(h)
                if w == v:
                    arrived = memoryview(payload).tobytes()
                    hops.append([h, door, v, int(self.credit[v])])
            if arrived is None:
                raise ValueError("No paid contact on the registered mail route")
            payload = arrived
        return payload


def pilot(b):
    pages = {}
    for _ in range(3):
        k, v = pay(b, GATE)
        field = (COLUMN[k], 0)
        pages[v] = (
            k,
            sum(
                int(hit(field, q, r, r)) << (3 * q + r)
                for q in range(3)
                for r in range(3)
            ),
        )
    masks = [None] * 3
    for v, (k, mask) in sorted(pages.items(), key=lambda item: item[1][0]):
        for _ in range(3):
            if pay(b, v)[1] == GATE:
                masks[k] = mask
    if None in masks:
        raise ValueError("Incomplete pilot")
    return masks


def optical_prefix(b, source):
    """Propagate the unmarked and plate-crossing terms in a single linear pass."""
    zero = (Fraction(0), Fraction(0))
    memory = {source: [(Fraction(c, 3), zero[1]) for c in COLUMN]}
    limit = int(b.credit[GATE]) + 9
    # The installed exposure ends at the ninth gate credit after the pilot.
    # Serve at most a full turn per visit, even addresses before odd ones.
    for _ in range(3):
        for lane in (0, 1):
            for h in range(lane, len(b.stock) - 1, 2):
                for _ in range(min(3, int(b.stock[h]) - 1)):
                    k, v = pay(b, h)
                    incoming = zero
                    if h in memory:
                        incoming, memory[h][k] = memory[h][k], zero
                    if h == PLATE and b.debit[h] == 1:
                        incoming = (zero[0], incoming[0])
                    if v == GATE and b.credit[GATE] == limit:
                        # In the (1, omega) basis a 60-degree phase is 1+omega,
                        # a 180-degree phase is -1. Keep exact rational fields.
                        x, y = (part * SCALE for part in incoming)
                        if x.denominator != 1 or y.denominator != 1:
                            raise ValueError("Optical input beyond detector rails")
                        return (int(x + y), int(y)), (int(x - y), 0)
                    if v == len(b.stock) - 1 or (v not in memory and incoming == zero):
                        continue
                    local = memory.setdefault(v, [zero] * 3)
                    j = list(b.near[v]).index(h)
                    weights = [-1 if i == j else 2 for i in range(3)]
                    # Replace the component along the reciprocal input column.
                    for axis in range(2):
                        old = sum(w * u[axis] for w, u in zip(weights, local)) / 3
                        delta = (incoming[axis] - old) / 3
                        for i, w in enumerate(weights):
                            a, c = local[i]
                            local[i] = (
                                (a, c + w * delta) if axis else (a + w * delta, c)
                            )
    raise ValueError("No stored packet before the end of the exposure")


def route(near, start, end, avoid=()):
    """Shortest path with lowest next register breaking ties."""
    blocked = (set(avoid) | {len(near) - 1}) - {start, end}
    distance = {end: 0}
    todo = deque([end])
    while todo and start not in distance:
        v = todo.popleft()
        for h in map(int, near[v]):
            if h not in blocked and h not in distance:
                distance[h] = distance[v] + 1
                todo.append(h)
    path = [start]
    while path[-1] != end:
        choices = map(int, near[path[-1]])
        path.append(
            min(h for h in choices if distance.get(h) == distance[path[-1]] - 1)
        )
    return path


def wind(b, wraps):
    # One low-end deposit. Only an actual carry enables the next digit.
    b.fund(DIGITS[0], 1)
    for h, wrap in zip(DIGITS, wraps):
        if pay(b, h)[0] != wrap:
            break


def read_digits(b, wraps, routes):
    values = []
    hops = []
    for h, wrap, path in zip(DIGITS, wraps, routes):
        first, _ = b.service(h)
        for _ in range(2):
            b.service(h)
        page = encode([h, (first - wrap - 1) % 3])
        author, trit = json.loads(b.mail(path, page, hops))
        if author != h:
            raise ValueError("Wrong digit author")
        values.append(trit)
    return values


def pulse(b, masks, bank, skip, source, field, pages, stored=None):
    address = None
    for _ in range(3):
        if b.service(bank)[1] == GATE:
            address = [int(b.credit[GATE]), int(b.debit[GATE])]
    if address is None:
        raise ValueError("Missing bank pulse")
    if stored is not None:
        address = stored
    accepted = hit(field, 0, (address[0] - 1) % SCALE, address[1] % SCALE)
    start = int(b.debit[GATE])
    passed = 0
    receipt = None
    if accepted:
        for _ in range(81):
            q, rem = divmod(b.cursor, 9)
            x, y = divmod(rem, 3)
            p = int(b.hand[GATE])
            flags = masks[p] >> (3 * q)
            eligible = (flags >> x) & (flags >> y) & 1
            label = eligible and passed == skip
            port, dest = b.service(GATE)
            if label:
                receipt = [source, port, dest, int(b.debit[GATE]), int(b.credit[dest])]
                pages[dest].append(receipt.copy())
                break
            passed += eligible
        else:
            raise ValueError("No qualifying payment in one complete search")
    return dict(
        pulse=source,
        coarseAddress=address,
        firingCredit=int(b.credit[GATE]),
        gateDebitBeforeScan=start,
        admitted=accepted,
        attempts=int(b.debit[GATE]) - start,
        eligiblePassed=passed,
        receipt=receipt,
    )


def publish(b, shots, pages, routes):
    hops = []
    collected = {GATE: shots}
    for h, page in pages.items():
        collected[h] = json.loads(b.mail([h, GATE], encode(page), hops))
    deposits = sorted(r for h in pages for r in collected[h])
    if deposits != sorted(s["receipt"] for s in shots if s["receipt"] is not None):
        raise ValueError("Gate and payees disagree")
    body = encode(collected)
    ada = b.mail(routes[0], body, hops)
    sent = int(b.credit[ADA])
    there = b.mail(routes[1], ada, hops)
    back = b.mail(routes[2], there, hops)
    if body != ada or ada != there or there != back:
        raise ValueError("Unmatched copies")
    return dict(
        frameSHA256=sha256(body).hexdigest(),
        routedLegs=len(hops),
        handoffsSHA256=sha256(encode(hops)).hexdigest(),
        AdaReleaseCredit=sent,
        BeaCredit=hops[-2][-1],
        AdaReturnCredit=hops[-1][-1],
    )


def records(*, donor=None, selected=None):
    """Yield matched alternatives, not a stream of independent launches."""
    a = prepare(5, 3)
    base = Bank(a, selected is not None)
    source = int(a.sources[1])
    peers = list(map(int, base.near[GATE]))
    bank = peers[0]
    for h in peers:
        base.fund(h, 2)
    base.fund(bank, 3 * 54)
    base.fund(GATE, 512)
    masks = pilot(base)
    bright, dark = optical_prefix(base, source)
    stored = [int(base.credit[GATE]), int(base.debit[GATE])]
    wraps = [list(base.near[h]).index(v) for h, v in zip(DIGITS, DIGITS[1:])] + [0]
    private = [route(base.near, h, GATE, DIGITS) for h in DIGITS]
    public = [route(base.near, GATE, ADA), [ADA, int(a.bea)], [int(a.bea), ADA]]

    # Reserve the whole cost before either shot. The detector reads no stock
    # levels to choose a door. Routes and questions specify the service order.
    def costs(paths):
        return Counter(h for path in paths for h in path[:-1])

    issue = Counter(DIGITS) + costs(private) + Counter({bank: 2})
    publication = Counter(peers) + costs(public)
    for index in range(81):
        modes = ["deferred", "early", "reuse"]
        if index == 0:
            modes.append("dark")
        for mode in modes:
            if donor is not None and mode != "early":
                continue
            if selected is not None and selected != (mode, index):
                continue
            b = base.branch()
            grants = issue + publication
            if mode == "early":
                grants += publication
            for h, n in grants.items():
                b.fund(h, 3 * n)
            digits = read_digits(b, wraps, private)
            lo, hi = digits[0] + 3 * digits[1], digits[2] + 3 * digits[3]
            pages = {h: [] for h in peers}
            first = pulse(
                b,
                masks,
                bank,
                lo,
                source,
                dark if mode == "dark" else bright,
                pages,
                stored,
            )
            before = publish(b, [first], pages, public) if mode == "early" else None
            if donor is not None:
                # A separate lab grant, after the first acknowledgement only.
                b.fund(donor, 3)
                grants[donor] += 1
                for _ in range(3):
                    b.service(donor)
            second = pulse(
                b, masks, bank, lo if mode == "reuse" else hi, bank, (SCALE, 0), pages
            )
            booked = int(b.debit.sum() - base.debit.sum())
            final = publish(b, [first, second], pages, public)
            if int(b.stock.sum()) != int(base.stock.sum()) + 3 * sum(grants.values()):
                raise ValueError("Unbalanced trial")
            row = dict(
                mode=mode,
                appointment=index,
                shots=[first, second],
                mail=final,
                agreementBeforeNextLaunch=before,
                grantCost=3 * sum(grants.values()),
                assayPayments=booked,
                assayAndDisclosurePayments=int(b.debit.sum() - base.debit.sum()),
            )
            if selected is not None:
                yield row, a, b
                return
            yield row
        wind(base, wraps)


def settle(mode, appointment, donor=False, reverse=False):
    """Release the mount after the final mail and keep every later payment."""
    if __package__:
        from .engine import Settlement
    else:
        from engine import Settlement
    if donor and mode != "early":
        raise ValueError("The donor follows early confirmation")
    it = records(donor=25531 if donor else None, selected=(mode, appointment))
    branch = next(it, None)
    if branch is None:
        raise ValueError("Use appointments 0 to 80, or 0 for dark")
    row, a, bank = branch
    run = Settlement.after_device(a, bank)
    row["paymentsThroughMail"] = int(run.sent.sum())
    row["grantsIncludingPilot"] = int(bank.grants.sum())
    row["funding"] = sorted(bank.funding, key=lambda entry: entry[0])
    run.instrument = row
    run.advance(reverse=reverse)
    return row, run


def _matches(rows, path):
    """Only the optional comparator has access to the earlier observations."""
    with open(path, "rb") as stream:
        reference = json.load(stream)
    names = {
        "deferred": "two pairs",
        "early": "share first before second",
        "reuse": "repeat low pair",
        "dark": "dark first packet",
    }
    for row in rows:
        i = row["appointment"]
        mode = row["mode"]
        block = (
            reference["darkControl"] if mode == "dark" else reference["orbitBlocks"][i]
        )
        old = block[names[mode]]
        for key in (
            "shots",
            "mail",
            "agreementBeforeNextLaunch",
            "grantCost",
            "assayPayments",
            "assayAndDisclosurePayments",
        ):
            actual = row[key]
            if isinstance(actual, dict):
                actual = {k: v for k, v in actual.items() if k != "AdaReleaseCredit"}
            if actual != old.get(key):
                raise ValueError(f"Mismatch at {mode} appointment {i}, field {key}")
    if len(reference["orbitBlocks"]) != 81 or len(rows) != 244:
        raise ValueError("Incomplete appointment census")
    return len(rows)


def _score(rows):
    pairs = [[0] * 3 for _ in range(3)]
    pages = defaultdict(lambda: [0, 0, 0])
    visits = returns = 0
    for row in rows:
        first, second = row["shots"]
        door, credit = second["receipt"][1], second["receipt"][-1]
        pairs[first["receipt"][1]][door] += 1
        # Only early disclosure makes this page a shared pre-launch record.
        key = encode([first, row["agreementBeforeNextLaunch"]])
        pages[key][door] += 1
        if door == 2:
            visits += 1
            returns += int(phase_bright(0, credit, 1, 0))
    return dict(
        pairs=pairs,
        first_public_pages=len(pages),
        second_counts_by_first_page=sorted(pages.values()),
        second_door_2_visits=visits,
        second_door_2_phase_zero=returns,
    )


def summary(rows):
    by_mode = defaultdict(list)
    echoes = Counter()
    for row in rows:
        by_mode[row["mode"]].append(row)
        for stage in ("agreementBeforeNextLaunch", "mail"):
            mail = row[stage]
            if mail is not None:
                stamps = (
                    mail["AdaReleaseCredit"],
                    mail["BeaCredit"],
                    mail["AdaReturnCredit"],
                )
                if stamps[-1] - stamps[0] != 1:
                    raise ValueError("Another credit intervened in the direct echo")
                echoes[stamps] += 1
    report = {m: _score(by_mode[m]) for m in ("deferred", "early", "reuse")}
    changed = 0
    for x, y in zip(by_mode["deferred"], by_mode["early"], strict=True):
        if x["appointment"] != y["appointment"] or x["shots"][0] != y["shots"][0]:
            raise ValueError("Mismatched first shots")
        changed += x["shots"][1]["receipt"][1] != y["shots"][1]["receipt"][1]
    report.update(
        level=5,
        placement=3,
        appointments=len(by_mode["early"]),
        changed_second_exits=changed,
        dark=by_mode["dark"][0]["shots"],
        echo_stamps=[
            dict(AdaReleaseCredit=a, BeaCredit=b, AdaReturnCredit=c, count=n)
            for (a, b, c), n in sorted(echoes.items())
        ],
        branches=len(rows),
        records_sha256=sha256(encode(rows)).hexdigest(),
    )
    return report


def donor_control(rows):
    """One extra paid turn at a fixed non-gate neighbour after the first echo."""
    donor = 25531
    changed = Counter()
    held = list(records(donor=donor))
    baseline = (x for x in rows if x["mode"] == "early")
    for x, y in zip(baseline, held, strict=True):
        if (
            x["appointment"] != y["appointment"]
            or x["shots"][0] != y["shots"][0]
            or x["agreementBeforeNextLaunch"] != y["agreementBeforeNextLaunch"]
        ):
            raise ValueError("Earlier public page changed")
        left, right = x["shots"][1], y["shots"][1]
        predicted = left["receipt"].copy()
        predicted[-1] += int(predicted[2] == 25524)
        if dict(left, receipt=predicted) != right:
            raise ValueError("Donor prediction failed")
        if left != right:
            changed[right["receipt"][2]] += 1
    return dict(
        donor=donor,
        tested=len(held),
        changed_credits=dict(changed),
        second_door_2_phase_zero=_score(held)["second_door_2_phase_zero"],
        records_sha256=sha256(encode(held)).hexdigest(),
    )


def run():
    return summary(list(records()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compare",
        metavar="FILE",
        help="Compare after generation with archived two_clicks.json",
    )
    parser.add_argument(
        "--records", action="store_true", help="Print all shot and mail receipts"
    )
    parser.add_argument(
        "--donor",
        action="store_true",
        help="Test an extra local turn between the shots",
    )
    args = parser.parse_args()
    cases = list(records())
    result = summary(cases)
    if args.compare:
        result["verified_branches"] = _matches(cases, args.compare)
    if args.donor:
        result["donor_control"] = donor_control(cases)
    if args.records:
        result["records"] = cases
    print(json.dumps(result, sort_keys=True))
