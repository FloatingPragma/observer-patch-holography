"""Export the two self-contained planning pages for GitHub Pages."""

import argparse
from pathlib import Path

from .planning import PLAN_BEGIN, PLAN_END, STATIC_PAGES, page, read_assessments, read_row_titles


def update_plan(existing, rendered, route):
    """Refresh the route while retaining the published navigation and research sections."""
    start = rendered.index(PLAN_BEGIN)
    stop = rendered.index(PLAN_END, start) + len(PLAN_END)
    if PLAN_BEGIN in existing or PLAN_END in existing:
        left = existing.index(PLAN_BEGIN)
        right = existing.index(PLAN_END, left) + len(PLAN_END)
    else:
        # Older exports have no plan markers. The smart route ends with the
        # row register and the showy route ends with the checklist.
        left = existing.index('<div class="plan-scroll"')
        end_tag = '</details></section></div></section>' if route == "smart" else '</div></li></ol></section>'
        right = existing.index(end_tag, existing.index('<section id="checklist"', left)) + len(end_tag)
    updated = existing[:left] + rendered[start:stop] + existing[right:]
    summary = '<p id="source" class="plan-summary">' if route == "smart" else '<p id="baseline" class="plan-summary">'
    old_at, new_at = updated.index(summary), rendered.index(summary)
    return (updated[:old_at] + rendered[new_at:rendered.index("</p>", new_at) + 4]
            + updated[updated.index("</p>", old_at) + 4:])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    atlas = Path(__file__).resolve().parent
    grades = read_assessments(atlas.parent)
    titles = read_row_titles(atlas.parent)
    args.destination.mkdir(parents=True, exist_ok=True)
    for route, filename in STATIC_PAGES.items():
        target = args.destination / filename
        rendered = page(route, grades, titles, static=True)
        if target.is_file():
            rendered = update_plan(target.read_text(encoding="utf-8"), rendered, route)
        target.write_text(rendered, encoding="utf-8")
    (args.destination / ".nojekyll").touch()


if __name__ == "__main__":
    main()
