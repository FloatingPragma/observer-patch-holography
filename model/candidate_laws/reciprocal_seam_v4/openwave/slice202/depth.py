"""Compare productive local clock budgets and expose exact per-tick observations."""

import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.read_selected import packed_blocks
from .peers import CENTRE


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def budgets(counts, levels=(1000, 2582, 7904, 10000, 12000)):
    """Lower bounds certified by the triangle inequality, not all-pairs materialization."""
    h = len(counts) - 1
    if h < 1 or counts[0] != 1 or min(counts) <= 0:
        raise ValueError("Home or intermediate shell missing")
    widths = np.cumsum(counts, dtype=np.int64)[::-1]
    area = widths * np.arange(h + 1, dtype=np.int64)
    best = int(np.argmax(area))
    return dict(
        maximizer=best,
        threshold_counts=[
            dict(
                local_ticks=t,
                through=h - t,
                receivers=int(widths[t]),
                product=int(area[t]),
            )
            for t in sorted({0, h // 2, h, best, *levels})
            if 0 <= t <= h
        ],
        summed_productive_lower_bound=int(widths[1:].sum()),
    )


def history(folder, r, website):
    k = r["receiver"]
    compressed = folder / f"{k}.tsv.gz"
    pack = folder / f"{k}.npz"
    assert digest(compressed) == r["histogram_sha256"]
    assert digest(pack) == r["journal_sha256"]
    table = np.loadtxt(compressed, dtype=np.int64)
    n = r["productive_ticks"] + 1
    assert table.shape == (n, 13) and np.array_equal(table[:, 0], np.arange(n))
    hist = table[:, 1:].reshape(n, 4, 3)
    assert hist[0, 3].sum() == 1 and not hist[1:, 3].any() and not hist[0, :3].any()
    assert hist.sum() == r["origins"] and hist.min() >= 0
    # Rebuild every (local tick, ingress, load) bin from the per-origin journal.
    flat = np.zeros(n * 12, dtype=np.int64)
    for _, t, code in packed_blocks(pack, r["origins"]):
        assert (
            t.min() >= 0
            and t.max() < n
            and (code < 15).all()
            and not (code % 4 == 3).any()
        )
        flat += np.bincount(
            12 * t.astype("i8") + 3 * (code // 4) + code % 4, minlength=flat.size
        )
    assert np.array_equal(flat, hist.ravel())
    counts = hist.sum(axis=(1, 2))
    if website:
        website.mkdir(exist_ok=True, parents=True)
        data = dict(
            receiver=k,
            journal=r["journal_sha256"],
            home=int(np.argmax(hist[0, 3])),
            arrivals=hist[1:, :3].reshape(n - 1, 9).tolist(),
        )
        (website / f"{k}.json").write_text(
            json.dumps(data, separators=(",", ":")) + "\n"
        )
    return dict(
        **r,
        ingress=hist.sum(axis=(0, 2)).tolist(),
        loads=hist.sum(axis=(0, 1)).tolist(),
        peak=int(counts.max()),
        first_peak_tick=int(counts.argmax()),
        last_arrivals=int(counts[-1]),
        budget=budgets(counts),
    )


def run(folder, central, website=None):
    data = json.loads((folder / "histories.json").read_bytes())
    assert digest(folder / "exchanges.json") == data["exchanges_sha256"]
    receipt = json.loads(central.read_bytes())
    records = [history(folder, r, website) for r in data["records"]]
    by_id = {r["receiver"]: r for r in records}
    assert len(records) == len(by_id) == 7
    root = by_id[CENTRE]
    assert root["origins"] == receipt["origin_count"]
    assert root["raw_origin_rows_sha256"] == receipt["raw_origin_rows_sha256"]
    assert root["journal_sha256"] == receipt["journal_file_sha256"]
    assert root["productive_ticks"] == receipt["last_exact_version"] == 13952
    for i, j, t, _, _ in json.loads((folder / "exchanges.json").read_bytes())["rows"]:
        assert abs(by_id[i]["productive_ticks"] - by_id[j]["productive_ticks"]) <= t
    return dict(
        manifest_sha256=digest(central.with_name("manifest.json")),
        central_receipt_sha256=digest(central),
        histories_sha256=digest(folder / "histories.json"),
        records=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("central", type=Path)
    p.add_argument("--web", type=Path)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if not __debug__:
        p.error("Run with checks enabled")
    result = run(args.folder, args.central, args.web)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
