"""Export the two self-contained planning pages for GitHub Pages."""

import argparse
from pathlib import Path

from .planning import STATIC_PAGES, page, read_assessments, read_row_titles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    atlas = Path(__file__).resolve().parent
    grades = read_assessments(atlas.parent)
    titles = read_row_titles(atlas.parent)
    args.destination.mkdir(parents=True, exist_ok=True)
    for route, filename in STATIC_PAGES.items():
        (args.destination / filename).write_text(page(route, grades, titles, static=True), encoding="utf-8")
    (args.destination / ".nojekyll").touch()


if __name__ == "__main__":
    main()
