"""Rebuild all ten journals, check the local choices, and bound every cheaper split."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
N = run_path(str(HERE / "collect.py"))
C = run_path(str(N["ARMS"] / "check_local.py"))
U = run_path(str(HERE / "control.py"))
load, readout = N["load"], C["readout"]
HASH = {
    "books": "8ee27612b0111ed33603c4bd598bf8beef2852f121af5737afc1f56e51f6b06d",
    "enrolled": "ea169cff16be8589b91dffdc2cec8033331ae7ae35daabb21cb855b2295b5d39",
}
NEXT = (2, 3, 1, 0)


def cycle(state, side, role):
    """One purchase. The H arm answers the preceding purchase in this cycle."""
    near, far, x, y = state
    for lane in (0, 1):
        if lane == role:
            paid = min(3, far)
            near += 1 + int((-y) % 3 < paid)
            y = (y + paid) % 3
            far -= paid
        else:
            paid = min(3, near)
            bit = int((-x) % 3 < paid)
            far += int((side - x) % 3 < paid)
            x = (x + paid) % 3
            near -= paid
    return (near, far, x, y), bit


def dynamics():
    for side, role in product((1, 2), (0, 1)):

        def step(state, m, n):
            a, b, x, y = state
            state = (a + m, b + n, x, y)
            word = []
            for _ in range(32):
                state, bit = cycle(state, side, role)
                word.append(bit)
            return state, tuple(word[15 + role : 31 + role])

        base, report = step((0, 0, 0, 0), 0, 0)
        template = report[:8]
        assert template == tuple(map(int, ("01010010", "01001010")[side - 1]))
        phases = [base]
        for _ in range(8):
            phases.append(cycle(phases[-1], side, role)[0])
        assert phases.pop() == base and len(set(phases)) == 8
        for j, state in enumerate(phases):
            for m in range(11):
                for n in range(11 - m):
                    final, seen = step(state, m, n)
                    k = (j + m + 3 * n) % 8
                    assert final == phases[k] and seen == 2 * C["shift"](template, k)
        for m in range(5):
            final, seen = step((0, 0, 0, 0), m, 4 - m)
            k = (m + 3 * (4 - m)) % 8
            assert final == phases[k] and seen == 2 * C["shift"](template, k)


def all_orders():
    for word in ("01010010", "01001010"):
        w = tuple(map(int, word))
        costs = Counter()
        for four in product([C["shift"](w, k) for k in range(0, 8, 2)], repeat=4):
            amounts = []
            for role in range(2):
                own, peer = (four[2:], four[:2]) if role else (four[:2], four[2:])
                pair = U["unordered"](own[0], C["add"](*peer)[:7])
                answer = U["signal"](1 - role, peer, own)
                observed = C["add"](*U["changed"](peer, answer))[:7]
                assert U["finish"](role, own, pair, observed) == peer
                early = U["signal"](role, own, pair)
                amounts.extend(C["add"](early, U["pay"](role, own, peer, early)))
            assert U["changed"](four, amounts) == tuple(four[i] for i in NEXT)
            costs[sum(amounts)] += 1
        assert sum(costs.values()) == 256 and max(costs) == 10


def cut(lab, row, role, j):
    book = bytes.fromhex(row["words"][role])
    direct = 3 + lab["priority"][role].index(lab["ids"][1 - role])
    end = [i + 1 for i, b in enumerate(book) if b == direct][j - 1]
    return book[:end], row["front"][role][: sum(b >= 3 for b in book[:end])]


def check(lab, entry, enrolled, swap, name):
    C["C"]["replay"](lab, entry, "", 0)
    streams = C["part"](lab, entry)
    actions = entry["actions"]
    turns = 1 if swap and enrolled else 4
    if turns == 1:
        assert not any(map(any, actions[2:]))
    saved = [None, None]
    for k in range(turns):
        s = 96 * k
        early, late = actions[2 * k : 2 * k + 2]
        if k or enrolled:
            assert not any(early[:4])
        if k:
            assert not any(early)
        for role in (0, 1):
            slots = tuple(
                3 + lab["priority"][role].index(lab["ids"][i])
                for i in (1 - role, 2 + role * 4, 4 + role * 4)
            )
            for end, dose in enumerate((early, late)):
                book, marks = cut(lab, entry, role, s + (87 if end else 64))
                bill, saved[role] = N["decide"](
                    role, slots, book, marks, k, end, saved[role], enrolled
                )
                assert list(bill) == dose[4 * role : 4 * role + 4]
        old = tuple(x[s + 15 : s + 23] for x in streams)
        for offset, grants in ((64, early), (96, C["add"](early, late))):
            for i, x in enumerate(old):
                m, n = grants[2 * i : 2 * i + 2]
                predicted = C["shift"](x, (m + 3 * n) % 8)
                assert streams[i][s + offset + 15 : s + offset + 23] == predicted
        match = [
            streams[i][s + 111 : s + 154] == streams[j][s + 15 : s + 58]
            for i, j in enumerate(NEXT)
        ]
        assert match == [True, True, turns == 4, turns == 4]
        score = [
            x[1:] + x[:1] == y
            for x, y in zip(readout(streams, s), readout(streams, s + 96), strict=True)
        ]
        assert all(x == (turns == 4) for x in score)
        lower = 2 * sum(old[i] != old[j] for i, j in enumerate(NEXT))
        cost = sum(early) + sum(late)
        assert lower == (8 if "Z" in name else 6)
        if k == 0 and not enrolled and "Z-" in name:
            assert cost in (8, 10)
        else:
            assert cost == lower


def audit(name):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASH[name]
    labs = {
        (r["level"], r["side"], r["priority_reversed"]): r
        for lev in (2, 202)
        for r in load("arms" + str(lev))
        if r["bias"]
    }
    poles = {(r["level"], r["side"]): dict(N["preparations"](r)) for r in load("poles")}
    for trial in json.loads(raw):
        key = trial["level"], trial["side"]
        lab = labs.pop((*key, trial["priority_reversed"]))
        rows = trial["rows"]
        assert rows.keys() == poles[key].keys() and len(rows) == 10
        costs = []
        for label, row in rows.items():
            check(
                lab,
                dict(stock=poles[key][label], **row),
                name == "enrolled",
                label.startswith("swap"),
                label,
            )
            if "Z-" in label:
                costs.append(sum(map(sum, row["actions"][:2])))
        for prefix in ("", "swap"):
            x, y = (rows[prefix + "Z-" + sign] for sign in "+-")
            assert cut(lab, x, 0, 64) == cut(lab, y, 0, 64)
            assert cut(lab, x, 0, 87) != cut(lab, y, 0, 87)
        for sign in "+-":
            x, y = (rows[prefix + "Z-" + sign] for prefix in ("", "swap"))
            assert cut(lab, x, 1, 64) == cut(lab, y, 1, 64)
            assert (cut(lab, x, 1, 87) == cut(lab, y, 1, 87)) == (name == "enrolled")
        assert sorted(costs) == ([8] * 4 if name == "enrolled" else [8, 8, 10, 10])
    assert not labs
    print(name, "80 settlements including 16 order controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    dynamics()
    all_orders()
    for archive in HASH:
        audit(archive)
