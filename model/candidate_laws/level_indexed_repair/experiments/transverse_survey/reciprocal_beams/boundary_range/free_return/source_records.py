"""Registered clearings for the four original source grants, on four bounded openings."""

from functools import lru_cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from read_beams import AMP, CUT, after_source, book, load  # noqa: E402


@lru_cache(maxsize=1)
def source_archive(seed):
    if seed == 1503:
        cases = load(AMP / "parity_report/recovery/held/work_assay/books.json.gz")["1503"]
        return dict(sites=cases["sites"], modes={"location": {"runs": {
            k: {"words": v} for k, v in cases["sourceWords"].items()}}})
    if seed == 1502:
        return load(AMP / "parity_report/recovery/held/books.json.gz")
    region = CUT / "nested_sources" if seed == 1501 else CUT
    return load(region / f"books-202-{seed}.json.gz")


def site_books(seed, placement):
    source = source_archive(seed)
    sites = {int(h): s for h, s in source["sites"].items()}
    return after_source(
        sites, book(source["modes"]["location"]["runs"][str(placement)]["words"])
    )
