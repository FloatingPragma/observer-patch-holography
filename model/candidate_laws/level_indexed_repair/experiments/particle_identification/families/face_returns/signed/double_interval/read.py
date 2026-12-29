"""Read the two original flights without inserting a measurement during the release."""
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIGNED = run_path(str(HERE.parent / "read.py"))
OPENING = (0, 2, 0, 2, 0, 0)


def main():
    archive = SIGNED["read"](HERE.parent / "books.json.gz")
    corners = archive["ring"][1::2]
    assert corners == [33358336, 33360896, 32676864]
    sites = archive["ring"] + archive["rim"]
    index = list(product(range(3), repeat=6)).index(OPENING)
    for arm in archive["priorities"]:
        keys = arm["flights"][index]
        for j, source in enumerate(corners[:2]):
            path = SIGNED["match"](arm["books"][keys[j]], arm["roster"], sites, source, OPENING)
            assert [path[k] for k in (0, 2, 4)] == [source, source, corners[j + 1]]
            assert all(u in archive["ring"] for u in path[:5])
    print("Both receipt priorities: 33358336 returns then reaches 33360896; 33360896 returns then reaches 32676864.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
