"""Choose branches before unsealing either terminal receipt."""
from hashlib import sha256
import json

DESTINATIONS = (27, 44, 46, 69, 71, 96, 98, 100, 106, 129, 131, 133,
                135, 143, 168, 170, 172, 174, 182, 215, 219, 260, 264, 268)


def first(roster, books, source, target):
    """Stop when the payer names target. Never open target's book."""
    assert str(target) not in books and target != source
    begin = [x & 7 for x in bytes.fromhex(books[str(source)][:6])]
    if len(begin) < 2 or max(begin[:2]) >= 3 or (len(begin) == 3 and begin[2] < 3):
        return None
    used = {source}
    branches = []
    for door in begin[:2]:
        path = [source, roster[str(source)][0][door]]
        while path[-1] != target:
            v = path[-1]
            if v in used or len(path) > 12 or str(v) not in books:
                return None
            used.add(v)
            near, priority = roster[str(v)]
            op = [x & 7 for x in bytes.fromhex(books[str(v)][:6])]
            if len(op) < 2 or op[0] < 3 or op[1] >= 3 or (len(op) == 3 and op[2] < 3):
                return None
            if priority[op[0]-3] != path[-2]:
                return None
            path.append(near[op[1]])
        branches.append(tuple(path))
    return tuple(sorted(branches))


def eligible(roster, books, source):
    for target in DESTINATIONS:
        if source != target:
            sealed = books.copy()
            sealed.pop(str(target), None)
            pair = first(roster, sealed, source, target)
            if pair is not None:
                yield target, pair


def select(panel):
    """Retain every eligible purchase including those with no timing forecast."""
    hashes, kept = {}, {}
    for u, runs in panel["runs"].items():
        raw = json.dumps(runs, sort_keys=True, separators=(",", ":")).encode()
        hashes[u] = sha256(raw).hexdigest()
        for i, (ticket, books) in enumerate(runs, 1):
            if any(eligible(panel["roster"], books, int(u))):
                kept[f"{u}/{i}"] = [ticket, books]
    return dict(roster=panel["roster"], hashes=hashes, runs=kept,
                arm=panel["arm"], preparation=panel["preparation"])
