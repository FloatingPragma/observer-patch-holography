"""Score the local books, then audit every payment and the finite drive search."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "replay.py"))
N, W, P, Z = CREW = R["LAB"]["CREW"]
BUYERS = (32670726, 32676864, 33360896, 33363974, 33358338, 33358340)
DIGEST = "96f96d2b95d479eb86061901372777e30e82cd30057ae40c52d06b3c98c627a0"
CYCLES = {"WWP": "WPZWPWWPW", "WPW": "PWZWPWWPW", "ZZP": "ZPZZPZWPZ"}


def receipts(row, priority):
    """N hears the sender on each credit. Drop the commissioning contact."""
    codes = bytes.fromhex(row["words"][str(N)])
    assert all(
        3 <= x <= 5 and y < 3 for x, y in zip(codes[::2], codes[1::2], strict=True)
    )
    senders = "".join("NWPZ"[CREW.index(priority[k - 3])] for k in codes[::2])
    assert senders.startswith("W")
    return senders[1:]


def savings(row):
    """Each pair runs the same number of jobs, with its own fresh-grant requests."""
    jobs = [row["requested"][str(u)].count("0") for u in BUYERS]
    assert jobs[::2] == jobs[1::2]
    return dict(zip("WPZ", jobs[::2], strict=True))


def gaps(word, letter):
    where = [j for j, x in enumerate(word) if x == letter]
    return [b - a for a, b in zip(where, where[1:])]


def period(word):
    return next(
        n for n in range(1, len(word) + 1) if word == word[:n] * (len(word) // n)
    )


def periods(word):
    return tuple(period([c == k for c in word]) for k in "WPZ")


def correlation(word, letter, p):
    """Average over all cyclic starts. Include the wrap only in this diagnostic."""
    mean = F(word.count(letter), len(word))
    x = [int(c == letter) - mean for c in word]
    assert mean == F(1, p)
    products = [sum(v * w for v, w in zip(x, x[k:] + x[:k])) for k in range(len(x))]
    assert [v / products[0] for v in products] == [
        F(-1, p - 1) if k % p else 1 for k in range(len(x))
    ]


def score(data):
    """Fit one Z gap. Forecast using only the short terminal bills for all arms."""
    priority = data["graph"][str(N)][1]
    calibration = receipts(data["WWP-12"], priority)
    (z_gap,) = gaps(calibration, "Z")
    scale = z_gap * savings(data["WWP-12"])["Z"]
    predictions = {
        drive: {k: F(scale, v) for k, v in savings(data[drive + "-12"]).items()}
        for drive in CYCLES
    }
    assert z_gap == 9 and scale == 18
    results = {}
    for drive, prediction in predictions.items():
        row = data[drive + "-24"]
        word = receipts(row, priority)
        jobs = savings(row)
        dense, sparse = ("Z", "W") if drive == "ZZP" else ("W", "Z")
        for k, delta in prediction.items():
            assert delta * word.count(k) == len(word)
            assert jobs[k] == word.count(k)
        assert prediction[dense] == F(9, 5)
        assert prediction[sparse] == 9 and gaps(word, sparse) == [9] * 3
        assert prediction["P"] == 3
        pgaps = gaps(word, "P")
        if drive == "WPW":
            assert pgaps == [4, 3, 2] * 3 + [4, 3]
        else:
            assert pgaps == [3] * 11
            correlation(word, "P", 3)
        correlation(word, sparse, 9)
        if drive == "WWP":
            # P immediately before Z is observable, the reverse never occurs.
            pairs = list(zip(word, word[1:] + word[:1]))
            assert pairs.count(("P", "Z")) == 4 and pairs.count(("Z", "P")) == 0
        cycle = word[:9]
        assert cycle == CYCLES[drive] and word == cycle * 4
        assert receipts(data[drive + "-12"], priority) == cycle * 2
        results[drive] = (cycle, tuple(jobs[k] for k in "WPZ"), periods(word))
    return results


def audit(data, drive, repeats):
    """Replay paid issues, paired receipts and peer reports independently of NumPy."""
    row = data[f"{drive}-{repeats}"]
    graph = {int(k): v for k, v in data["graph"].items()}
    raw = {int(k): bytes.fromhex(v) for k, v in row["words"].items()}
    pos = dict.fromkeys(raw, 0)
    hand = {int(u): x[1] for u, x in data["start"].items()}
    stock = {int(u): x[0] for u, x in data["start"].items()}
    before = stock.copy()
    seen = {N: [1], W: [0]}

    def take(u, code):
        assert raw[u][pos[u]] == code
        pos[u] += 1

    def issue(u):
        d = hand[u]
        take(u, d)
        assert stock[u] > 1
        stock[u] -= 1
        hand[u] = (d + 1) % 3
        v = graph[u][0][d]
        if v is None:
            assert u in BUYERS
            return None
        take(v, 3 + graph[v][1].index(u))
        stock[v] += 1
        if v in seen:
            peer = W if v == N else N
            seen[v].append(len(seen[peer]) if u == peer else seen[v][-1])
        return v

    def grant(letter):
        u = CREW["NWPZ".index(letter)]
        stock[u] += 1
        while u in CREW:
            assert stock[u] == 2
            u = issue(u)
        assert u in BUYERS
        return u

    stock[grant("W")] -= 1
    opening = hand.copy()
    assert stock == before and len(seen[N]) == 2
    for k in range(repeats):
        for letter in drive:
            grant(letter)
        assert (hand == opening) == (k % 6 == 5)
    assert set(map(int, row["requested"])) == set(BUYERS)
    for u in sorted(BUYERS):
        requests = row["requested"][str(u)]
        assert len(requests) == repeats
        for bit in requests:
            assert bit == str(int(stock[u] == 1))
            stock[u] += int(bit)
            v = issue(u)
            assert v == CREW[1 + BUYERS.index(u) // 2]
            stock[v] -= 1
            stock[u] += 2
            for _ in range(2):
                v = issue(u)
                if v is not None:
                    assert v not in (*CREW, *BUYERS)
                    stock[v] -= 1
    assert (stock, hand) == (before, opening)
    assert all(pos[u] == len(raw[u]) for u in raw)
    assert all(row["front"][str(u)] == seen[u] for u in seen)


def orbit(command):
    """Rotate N through W,P,Z and each leaf through N and its two buyers."""
    h = list(R["BEGIN"])
    visited, incoming = set(), []
    while tuple(h) not in visited:
        visited.add(tuple(h))
        for letter in command:
            i = "NWPZ".index(letter)
            while True:
                k = h[i]
                h[i] = (k + 1) % 3
                if i == 0:
                    i = 1 + k
                elif k == 0:
                    incoming.append("NWPZ"[i])
                    i = 0
                else:
                    break
    assert tuple(h) == R["BEGIN"]
    return "".join(incoming)


def check():
    raw = (HERE / "records.json").read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    for lab in R["LAB"]["read"]("books.json.gz").values():
        assert all(data["graph"][u] == v for u, v in lab["chart"].items())
        assert all(
            data["start"][u] == v for u, v in lab["preparation"]["start"].items()
        )
    result = score(data)
    for drive, cycle in CYCLES.items():
        for repeats in (12, 24):
            audit(data, drive, repeats)
        assert orbit(drive) == cycle
    hits = []
    for n in (1, 2, 3):
        for command in product("NWPZ", repeat=n):
            ps = periods(orbit(command))
            if len(set(ps) - {1}) >= 2:
                hits.append("".join(command))
    assert hits == ["WWP", "ZZP"]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for label, value in check().items():
        print(label, value)
