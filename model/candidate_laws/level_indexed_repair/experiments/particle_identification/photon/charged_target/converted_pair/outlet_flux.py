"""Run complete funding batches and let six exterior workers count what leaves the star."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "paired_star.py"))
PHASE, LAB, EXP, DRIVE = (RIG[k] for k in ("PHASE", "LAB", "EXP", "DRIVE"))
ARMS = {"N": RIG["NEGATIVE_ARM"], "C": RIG["STAR"]["STAR"]}


def batches(cut, ids, star, warm_sites, doses):
    workers = [ids[u] for u in star]
    sinks = sorted({v for u in star for v in LAB["peers"](u) if v not in star})
    warm = workers + [ids[u] for u in warm_sites]
    ready = LAB["reserve"](cut, warm)
    LAB["admit"](ready, warm, limit=0)
    PHASE["clear"](ready, workers)

    def prices(bank):
        return {u: EXP["assay"](bank, ids, u) for u in star}

    opening = prices(ready)
    sizes = {u: len(ready.words(ids[u])) for u in (*star, *sinks)}
    rows = {}
    for name, dose in doses.items():
        funds = [ids[u] for u in dose]
        bank = LAB["reserve"](ready, funds)
        LAB["admit"](bank, funds, limit=0)
        PHASE["clear"](bank, workers)

        def suffix(sites):
            return {u: bank.words(ids[u])[sizes[u] :].tobytes().hex() for u in sites}

        rows[name] = {
            "opening": opening,
            "final": prices(bank),
            "exits": suffix(sinks),
            "internal": suffix(star),
        }
    return rows


def take(width):
    settings = {}
    for case in ("blank", "flight", "last"):
        cut, ids, _, _, _ = DRIVE["prepare"](width, 1, case, "V-first")
        for name, star in ARMS.items():
            hub, *leaves = star
            doses = {str(u): [u] * 18 for u in star}
            doses.update(hub3=[hub] * 3, three=leaves)
            for source, row in batches(cut, ids, star, leaves * 18, doses).items():
                settings[f"{name}/{case}/{source}"] = row
    return {"settings": settings}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take(3)
    assert data == take(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "outlet_flux.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Six exterior exit books and four internal challenge panels matched on both collars."
    )
