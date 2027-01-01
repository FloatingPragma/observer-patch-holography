"""What can Ada tell about Bea's reply, with the entire native journal?"""

from dataclasses import replace
from functools import cache
from itertools import groupby, product
from pathlib import Path


ADA, BEA = 0, 11
ARMS = (14, 18)
SWITCHES = (13, 31)
# Order by compact register. Final entry is the sink.
HANDS = (
    1, 0, 2, 1, 1, 1, 0, 0, 1, 2, 1, 2, 2, 2, 2, 2, 1, 2, 0, 1,
    1, 0, 2, 1, 1, 1, 0, 2, 1, 1, 0, 2, 1, 1, 1, 0, 2, 0, 2, 0, 0,
)


def prepare_trial(opening, turns):
    """Three extra units. Change only the two indicated initial hands."""
    assert opening.level == 0 and opening.bea == BEA and opening.fallback_collector == 19
    assert opening.near[BEA].tolist() == [*ARMS, ADA]
    assert opening.sources == [16, 0, 26, 36, 14]
    hand = opening.hand.copy()
    hand[:] = HANDS
    stock = opening.stock.copy()
    stock[BEA] = 2
    for v, side in zip(SWITCHES, turns, strict=True):
        hand[v] = side
        stock[v] = 2
    return replace(opening, stock=stock, hand=hand)


def dispatch_number(data):
    """From the receipt of a request up to and including the issue of its reply."""
    receipt = [op % 8 >= 3 for op in data]
    assert receipt and receipt[0] and not receipt[-1]
    # Any dispatch that misses the requester is short. Another issue then
    # requires a new receipt. No empty visit writes anything.
    number = sum(1 for received, _ in groupby(receipt) if not received)
    assert 1 <= number <= 3
    return number


def compare(books):
    """Confirm Bea's reports from the two arm journals. No service counters."""
    ada, bea = books[ADA], books[BEA]
    assert [row["kind"] for row in ada] == ["opening", "credit", "debit", "credit", "debit"]
    assert [ada[i]["latestForeignCredit"] for i in (1, 3)] == [0, 3]
    assert len(bea) == 8
    for i, j in ((1, 1), (2, 2), (3, 7)):
        assert ada[i]["contact"] == bea[j]["contact"]
        assert ada[i]["packetLabels"] == bea[j]["packetLabels"]
        assert {ada[i]["kind"], bea[j]["kind"]} == {"credit", "debit"}
    answers = []
    for arm in ARMS:
        other = books[arm]
        contacts = []
        for j, event in enumerate(bea[3:7], 3):
            if event["peer"] != other[0]["owner"]:
                continue
            k, = [k for k, item in enumerate(other[1:], 1) if item["contact"] == event["contact"]]
            assert event["packetLabels"] == other[k]["packetLabels"]
            assert {event["kind"], other[k]["kind"]} == {"credit", "debit"}
            contacts.append((j, k, event["kind"]))
        left, right = contacts
        assert left[1] < right[1]
        answers.append(left[2] == "debit")
    return tuple(answers)


def routes(books):
    """Match the longest chain and all possible label origins on the answer."""
    def key(event):
        (home, lane), side, ordinal = event["contact"]
        return 2 * int(home) + lane, side, ordinal

    request = key(books[ADA][2])
    reply = key(books[ADA][3])
    prior = {}
    sent, received = {}, {}
    for u, entries in books.items():
        incoming = []
        for event in entries[1:]:
            ticket = key(event)
            if event["kind"] == "credit":
                assert ticket not in received
                received[ticket] = (u, event["packetLabels"])
                incoming.append(ticket)
            elif event["peer"] is not None:
                home, lane = event["peer"]
                assert u == ticket[0] and ticket not in sent
                sent[ticket] = (2 * int(home) + lane, event["packetLabels"])
                prior[ticket] = tuple(incoming)
    assert sent == received

    @cache
    def chain(ticket):
        if ticket == request:
            return (ADA, BEA)
        before = max((chain(t) for t in prior[ticket]), key=len, default=())
        return before + (received[ticket][0],) if before else ()

    @cache
    def support(ticket):
        # A sender always contributes its opening mask, even on a first issue.
        return frozenset([ticket[0]]).union(*(support(t) for t in prior[ticket]))

    return chain(reply), support(reply)


def marker(mesh, settlement, reference):
    """Relocate the existing bit 4 from register 26 to 4. No extra unit or mark."""
    sources = mesh.sources.copy()
    assert sources[2] == 26 and not mesh.mask[4] and mesh.mask[26] == 4
    sources[2] = 4
    mask = mesh.mask.copy()
    mask[26], mask[4] = 0, 4
    tagged = replace(mesh, sources=sources, mask=mask)
    run = settlement(tagged).advance()
    reverse = settlement(tagged).advance(reverse=True)
    assert run.settled and reverse.settled and run.fingerprint() == reverse.fingerprint()
    # Mask changes must not change any paid door, incoming slot or reader mark.
    for u in range(mesh.sink):
        if mesh.active[u]:
            assert (run.words(u) % 8).tolist() == (reference.words(u) % 8).tolist()
    assert run.front.tolist() == reference.front.tolist()
    receipt = list(run.journal(ADA))[3]
    assert receipt["contact"] == [["5", 1], 2, 2]
    return receipt["packetLabels"]


def square(prepare, settlement):
    a = prepare(0, stock=1)
    common = None
    pair = None
    # The first four settings form the square. Turn 18 alone on the
    # second setting to test whether both endpoint journals suffice.
    for left, right, arm in (*product((2, 0), (2, 0), (0,)), (2, 0, 2)):
        turns = left, right
        mesh = prepare_trial(a, turns)
        mesh.hand[18] = arm
        run = settlement(mesh).advance()
        control = settlement(mesh).advance(reverse=True)
        assert run.settled and control.settled
        assert run.fingerprint() == control.fingerprint()
        books = {v: list(run.journal(v)) for v in range(a.sink) if a.active[v]}
        assert books == {v: list(control.journal(v)) for v in books}
        if common is None:
            common = books[ADA]
        assert books[ADA] == common
        # Audit the auxiliary frame fields too. These are control checks,
        # not additional information for the reader.
        assert run.direct.tolist() == [1, 3, 1, 0, 1, 0]
        assert run.first.tolist() == [3, 2, 2, 3]
        assert run.front[1, :3].tolist() == [1, 1, 1]
        assert run.words(ADA).tolist() == [5, 17, 149, 146]
        if turns == (2, 0):
            if arm == 0:
                pair = books[BEA]
            else:
                assert books[BEA] == pair
        arms = compare(books)
        assert arms == tuple(side == 0 for side in turns)
        number = dispatch_number(run.words(BEA)[1:].tobytes())
        route, origins = routes(books)
        even = {u for u in origins if u % 2 == 0}
        assert even == ({0, 4, 14, 18} if arm else {0, 14, 18})
        assert (13 in origins, 31 in origins) == (left == 2, right == 2)
        prediction = sum(1 << j for j, v in enumerate([16, 0, 4, 36, 14]) if v in origins)
        payload = marker(mesh, settlement, run)
        assert prediction == payload
        yield (left, right, arm), arms, number, route, payload, run.fingerprint()


if __name__ == "__main__":
    import sys

    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(Path(__file__).resolve().parents[3]))
    from engine import Settlement, prepare

    for result in square(prepare, Settlement):
        print(*result)
