"""One buyer reads two receipts. The audit also checks each private and relay word."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
D = BASE["D"]


def observe(word: bytes) -> int:
    """At the second local receipt. No program, setting, chart or remote book."""
    a, b = word[:2]
    if not all(3 <= byte % 8 <= 5 and byte // 8 in (3, 5, 7) for byte in (a, b)):
        raise ValueError("Expected two incoming trine signals")
    return 1 if (a // 8 == 7) == (b // 8 == 7) else -1


def replay(chart, cells, config, flip, choices, parent, root):
    """Rebuild all buyer words, routing only receipts that actually arrived."""
    words = {u: bytearray() for u in chart}
    arrivals = []
    used = set()
    for c, cfg, side in zip(cells, config, choices, strict=True):
        _, source = BASE["replay"](chart, c, cfg, flip, side)
        for u, w in source.items():
            words[int(u)].extend(bytes.fromhex(w))
        # Both private grants are in place at release. Lane zero opens first.
        depth = side
        u = c["xy"[side]]
        while u != root:
            # One dormant unit, one incoming mark, one issue, then quiet.
            assert u not in used
            used.add(u)
            (byte,) = words[u]
            assert 3 <= byte % 8 <= 5
            payload = 8 * (byte // 8)
            v = parent[u]
            words[u].append(payload + chart[u][0].index(v))
            slot = chart[v][1].index(u)
            depth += 1
            if v == root:
                arrivals.append((depth, slot, payload + 3 + slot))
            else:
                assert not words[v]
                words[v].append(payload + 3 + slot)
            u = v
    # Service order is used only to audit bytes. Priority resolves a tie.
    assert len({slot for _, slot, _ in arrivals}) == 2
    a, b = (byte for _, _, byte in sorted(arrivals))
    words[root].extend((a, b))
    end = parent[root]
    payload = 8 * ((a // 8) | (b // 8))
    words[root].append(payload + chart[root][0].index(end))
    words[end].append(payload + 3 + chart[end][1].index(root))
    return {str(u): w.hex() for u, w in words.items()}, used


def audit(data, original):
    chart = {int(u): v for u, v in data["chart"].items()}
    parent = {int(u): v for u, v in data["parent"].items()}
    root = data["root"]
    cells = data["cells"]
    private = {c[k] for c in cells for k in D["template"]()}
    assert len(private) == 26 and private.isdisjoint(parent)
    assert parent[root] not in parent and parent[root] not in private
    assert set(chart) == private | set(parent) | {parent[root]}
    assert all(c[k] in parent for c in cells for k in ("x", "y"))
    assert set(data["records"]) == set(original["records"])
    assert cells[0] == original["cells"][0]
    if data["mount"][0] == 4:
        assert cells[1] == original["cells"][1]
    else:
        # In the earlier mount B's y register has no spare exterior exit.
        old = original["cells"][1]["y"]
        exits = original["chart"][str(old)][0]
        blocked = {c[k] for c in original["cells"] for k in D["template"]()}
        assert set(exits) <= {-1, *blocked}
    prefixes = defaultdict(Counter)
    final = defaultdict(Counter)
    used = set()
    answers = {}
    matched = {}
    positive = Counter()
    for name, axis, sign, ticket, flip in D["programs"]():
        config = D["source"](axis, sign, ticket)
        for label, choices in zip(D["AXES"], D["CHOICES"], strict=True):
            key = name + label
            actual = data["records"][key]
            expected, path = replay(chart, cells, config, flip, choices, parent, root)
            assert actual == expected
            used.update(path)
            # Comparator access ends at the second incoming byte.
            word = bytes.fromhex(actual[str(root)])
            answer = observe(word[:2])
            if label == "Z":
                if not flip:
                    matched[axis, sign, ticket] = word
                else:
                    assert word == matched[axis, sign, ticket]
            if axis == "L" and sign == 0 and answer == 1:
                positive[flip, label] += 1
            x, y = BASE["observe"](original["cells"], original["records"][key], label)
            assert answer == x * y
            prefixes[label, word[0]][answer] += 1
            final[label, word[-1]][answer] += 1
            answers[key] = answer
    assert used == set(parent) - {root}
    assert [[positive[f, z] for z in D["AXES"]] for f in (0, 1)] == [
        [2, 8, 2, 4],
        [2, 2, 8, 4],
    ]
    assert len(prefixes) == 8 and all(c == {-1: 16, 1: 16} for c in prefixes.values())
    assert sum(max(c.values()) for c in final.values()) == 160
    return answers


def check():
    BASE["check"]()
    old = json.loads(decompress((HERE.parent / "orders.json.gz").read_bytes()))
    raw = decompress((HERE / "shared.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "067a72a6909f6daf226ad6f1ae4774aaf4f7e287ba309795181cd910b6c4dec5"
    )
    rows = json.loads(raw)
    assert [d["mount"] for d in rows] == [[4, 1], [5, 1], [6, -1]]
    a, b, c = (audit(d, o) for d, o in zip(rows, old, strict=True))
    assert a == b == c and len(a) == 256
    return len(a) * 3


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "local products verified")
