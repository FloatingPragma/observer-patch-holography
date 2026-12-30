"""Project the full recorded orders onto the two designated clock sequences."""

from array import array
from collections import deque
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE / "clock_read.py"))
F, R = CLOCK["F"], CLOCK["R"]
PILOT, RECEIVER = 1945, 1950


def project(raw):
    logs, matches = CLOCK["G"]["signed"](raw, False)
    offsets = {}
    count = 0
    for home, page in logs.items():
        offsets[home] = count
        count += len(page)
    local = array("i", [-1]) * count
    receipt = array("i", [-1]) * count
    degree = bytearray(count)
    identified = bytearray(count)
    for home, page in logs.items():
        for j, (side, peer, _) in enumerate(page, offsets[home]):
            if j > offsets[home]:
                degree[j] = 1
                local[j - 1] = j
            if side == "out":
                if (home, peer) == (F, R):
                    identified[j] = 1
                elif (home, peer) == (PILOT, RECEIVER):
                    identified[j] = 2
    for (recipient, j), (issuer, i) in matches.items():
        a, b = offsets[issuer] + i, offsets[recipient] + j
        assert receipt[a] < 0
        receipt[a] = b
        degree[b] += 1
    del matches, logs
    # Latest marked ancestor of each type, inherited only through local
    # entries and matched transmissions. Ordinals begin at one.
    latest_f = array("i", [0]) * count
    latest_g = array("i", [0]) * count
    pending = deque(i for i, v in enumerate(degree) if v == 0)
    seen = n_f = n_g = linked = 0
    first = last = None
    while pending:
        i = pending.popleft()
        seen += 1
        if identified[i] == 1:
            n_f += 1
            assert latest_f[i] == n_f - 1 and latest_g[i] == 0
            latest_f[i] = n_f
        elif identified[i] == 2:
            n_g += 1
            assert latest_g[i] == n_g - 1
            if latest_f[i]:
                linked += 1
                last = (latest_f[i], n_g)
                if first is None:
                    first = last
            latest_g[i] = n_g
        for j in (local[i], receipt[i]):
            if j >= 0:
                latest_f[j] = max(latest_f[j], latest_f[i])
                latest_g[j] = max(latest_g[j], latest_g[i])
                degree[j] -= 1
                if degree[j] == 0:
                    pending.append(j)
    assert seen == count and linked and n_f > 1
    # A new order placing every F mark before every G mark remains acyclic:
    # any new cycle would need an original G -> F path, excluded above.
    return n_f, n_g, linked, first, last


def main():
    for archive in ("long.json.gz", "reports.json.gz"):
        panels = CLOCK["G"]["load"](HERE / archive)
        assert len(panels) == (2 if archive == "long.json.gz" else 9)
        for key, raw in panels.items():
            n_f, n_g, linked, first, last = project(raw)
            if archive == "long.json.gz":
                assert (n_f, n_g, linked, first, last) == (
                    2053,
                    4310,
                    4125,
                    (1, 186),
                    (2049, 4310),
                )
            else:
                periods = int(key.split("/")[0])
                assert n_f == periods + 5 and n_g == 214 + 2 * periods
            print(archive, key, n_f, n_g, linked, first, last)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
