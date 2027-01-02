"""Check a pair of copies at each station, using only its own entries."""

from gzip import decompress
from hashlib import sha256
from json import loads
from pathlib import Path
from runpy import run_path

R = run_path(str(Path(__file__).resolve().parents[2] / "transfer_price.py"))
P = R["P"]


def contrast(a, b):
    """Compare the direction and slot in each entry. Ignore origin tags."""
    assert min(len(a), len(b)) >= 60
    bits = [int(x % 8 != y % 8) for x, y in zip(a[30:60], b[30:60], strict=True)]
    if not any(bits):
        return 0
    return next(j for j in range(1, 31) if bits[j:] == bits[:-j])


def run():
    raw = decompress(R["EMPTY"].read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    vacancies = loads(raw)
    data = P["load"]()
    _, roles = R["C"]["panel"](202, 0)
    assert tuple(roles[:7]) == (65180, 65183, 65176, 65165, 65166, 65163, 65178)
    for panel in (0, 1):
        paid = list(P["trials"](data[f"202/{panel}/0"]))
        answers = {}
        for rev, i, words in vacancies:
            if rev == panel and i in (1, 2, 3):
                empty = R["C"]["pages"](roles, words)
                answers[i] = [contrast(paid[i][u], empty[u]) for u in roles[:7]]
        assert answers == {
            1: [12] * 7,
            2: [6, 6, 6, 0, 1, 1, 6],
            3: [0, 0, 6, 6, 6, 6, 6],
        }
        print(panel, answers)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    run()
