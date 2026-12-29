"""Compare whole-Level-4 and bounded-202 paid optical pages and independent bands."""

import base64
from hashlib import sha256
from pathlib import Path
import runpy
import zlib

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parents[4] / "openwave/chamber/verify.py"))


def compare():
    load = reader["load"]
    calibrations = reader["read_all"](load("books.json"))
    groups = {}
    for row in calibrations:
        if row["label"] in ("original", "doubled"):
            group = groups.setdefault(row["label"], {})
            group[row["level"]] = {k: v for k, v in row.items() if k != "level"}
    assert all(g[4] == g[202] for g in groups.values())
    bands = {label: reader["predict"](g[4]) for label, g in groups.items()}
    reader["spectral_pages"](bands)
    pages = load("signed-pages.json")
    panels = {(r["level"], r["arm"]): r for r in load("concrete-spectrum.json")}
    for arm in ("fillable", "alreadyFull"):
        small, large = [panels[level, arm] for level in (4, 202)]
        assert small["nativeJournalSHA256"] != large["nativeJournalSHA256"]
        assert (
            small["views"] == large["views"]
            and small["checkedSamples"] == large["checkedSamples"] == 131072
        )
        for name in ("Ada", "Bea"):
            digest = small["views"][name]["signedPageSHA256"]
            assert (
                sha256(zlib.decompress(base64.b64decode(pages[digest]))).hexdigest()
                == digest
            )
            assert (
                digest
                != panels[4, "alreadyFull" if arm == "fillable" else "fillable"][
                    "views"
                ][name]["signedPageSHA256"]
            )
    print(
        "Two distinct native settlements share all 131072 signed samples and local clock increments at both observers, in each source arm."
    )
    print(
        "The independently decoded chamber calibrations also coincide. The source-present bins are 6828, 9217, 10323, 10924."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare()
