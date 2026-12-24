"""Check all local journal versions through settlement against A, B and C."""

import json
from hashlib import sha256
from collections import Counter
from itertools import product
from .run_stock import run, ROOT, ARMS


def public(books, h, version):
    if version <= 3:
        return books[h][0][h][0][:version]
    return books[h][version - 4]


def labels(views):
    # Compare full public records, prior to digesting. The last collection includes all earlier ones by known schedule of radii.
    masks = []
    for h in range(20):
        row = []
        for v in range(1, 10):
            ids = {}
            classes = {}
            for w, b in sorted(views.items()):
                assert len(b[h]) == 6
                reading = json.dumps(
                    public(b, h, v), sort_keys=True, separators=(",", ":")
                )
                classes[w] = ids.setdefault(reading, len(ids))
            for a, bc in product(range(2), range(3)):
                select = {w: w[: 3 * a] + w[3 : 3 + 3 * bc] for w in classes}
                if (
                    len(set(zip(classes.values(), select.values())))
                    == len(ids)
                    == 4 ** (a + bc)
                ):
                    row.append("A" * a + "BC"[:bc] or "-")
                    break
            else:
                raise AssertionError((h, v))
        masks.append(row)
    return masks


def receipt(views):
    return {
        w: sha256(
            json.dumps(b, sort_keys=True, separators=(",", ":")).encode()
        ).hexdigest()
        for w, b in sorted(views.items())
    }


if __name__ == "__main__":
    import sys

    arm = sys.argv[1]
    assert arm in ARMS
    views = {}
    assert run(arm, views) == json.loads((ROOT / f"{arm}.json").read_text())
    out = dict(arm=arm, public=receipt(views))
    if arm == "00":
        out["masks"] = labels(views)
        out["histogram"] = dict(Counter(label for row in out["masks"] for label in row))
    print(json.dumps(out, sort_keys=True, indent=2))
