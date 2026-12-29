"""Decode both endpoint clocks and find the first affirmative return per receipt."""

from bisect import bisect_left
from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
INFO = HERE.parents[2] / "joint/pair_line/return_scan/natural/information"


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def distances(graph, source):
    depth = {source: 0}
    queue = deque([source])
    while queue:
        u = queue.popleft()
        for v in graph[u]:
            if v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    return depth


def receipts(endpoint, quiet, bit, clearance):
    raw = bytes.fromhex(endpoint["words"])
    assert bytes.fromhex(quiet["words"]) == bytes(w & ~(bit << 3) for w in raw)
    assert all(
        endpoint[k] == quiet[k] for k in ("name", "ports", "slots", "peer", "service")
    )
    service = endpoint["service"]
    assert (
        len(service) == len(raw)
        and service == sorted(service)
        and service[-1] <= clearance
    )
    dates = []
    for h, w in zip(service, raw, strict=True):
        op = w & 7
        assert op < 6
        if op < 3:
            assert h % 2 != endpoint["name"] % 2
        else:
            assert h % 2 == endpoint["name"] % 2
            payer = endpoint["slots"][op - 3]
            assert payer is not None and payer in endpoint["ports"]
            dates.append((h, w >> 3, payer))
    peer = endpoint["peer"]
    assert len(dates) == len(peer) and peer == sorted(peer) and peer[0] == 0
    return dates, peer


def first(front, stamp):
    index = bisect_left(front, stamp)
    return None if index == len(front) else index


def read(path, row, info, graph):
    on, off = (row["shots"][arm] for arm in ("marked", "erased"))
    assert on["clearance"] == off["clearance"]
    bit, d = row["bit"], row["depth"]
    S, T = (on["endpoints"][e] for e in "ST")
    s, s_front = receipts(S, off["endpoints"]["S"], bit, on["clearance"])
    t, t_front = receipts(T, off["endpoints"]["T"], bit, on["clearance"])
    assert str(S["name"]) == info["sources"][bit.bit_length() - 1]
    depths = distances(graph, str(S["name"]))
    assert depths[str(T["name"])] == d
    if path == "far":
        actual = info["examples"]["local/new/8"][1]
        assert str(T["name"]) == actual["name"] and T["words"].startswith(actual["raw"])
    else:
        assert T["name"] == min(int(u) for u, dep in depths.items() if dep == 5)
    m = next(k for k, (_, marks, _) in enumerate(t) if marks & bit)
    back = first(s_front, m + 1)
    assert back is not None
    # Markers present at release can travel before the first *positive*
    # source timestamp. A receipt marker is thresholded after it exists.
    assert t[m][0] == d and t_front[m - 1] == t_front[m] == 0
    assert s[back][0] - t[m][0] >= d
    assert s_front[back - 1] < m + 1 <= s_front[back]
    closed = []
    for i, (sent, _, _) in enumerate(s, 1):
        j = first(t_front, i)
        if j is None:
            continue
        outward = t[j][0] - sent
        assert outward >= d and (outward - d) % 2 == 0
        k = first(s_front, j + 1)
        if k is not None:
            returning = s[k][0] - t[j][0]
            assert returning >= d and (returning - d) % 2 == 0
            closed.append((i, j + 1, k + 1, outward, returning, k + 1 - i))
    assert [r[0] for r in closed] == list(range(1, len(closed) + 1))
    reached = t_front[-1]
    first_echo = (m + 1, back + 1, s_front[back], s[back][0])
    assert (first_echo, closed[0], len(closed), reached, len(s)) == {
        "far": ((45, 245, 45, 194), (1, 46, 248, 99, 97, 247), 751, 781, 792),
        "near": ((7, 13, 9, 10), (1, 10, 16, 5, 5, 15), 1738, 1741, 1741),
    }[path]
    return first_echo, closed, reached, len(s)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = load(HERE / "books.json.gz")
    info = load(INFO / "books.json.gz")["202"]
    graph = run_path(str(INFO / "read.py"))["working_chart"](info["sources"])
    for path in ("near", "far"):
        echo, closed, reached, count = read(path, data["rows"][path], info, graph)
        print(
            path,
            "target arrival / source return / reported target credit / return service",
            echo,
        )
        print(
            "First positive source round trip (source, target, source; two leg lengths, local elapsed)",
            closed[0],
        )
        print("Closed / outward / starts", len(closed), reached, count)
