"""Export the Structural plan and the Smart and Showy research archives."""

import argparse
from pathlib import Path
import re

from .planning import (
    PLAN_BEGIN, PLAN_END, ROUTES, STATIC_PAGES, page, read_assessments, read_row_titles, research_hold, route_url,
)


DIST = Path(__file__).with_name("dist")
HOLD_STYLE_BEGIN = "/* Structural route and research hold */"
HOLD_STYLE_END = "/* End Structural route and research hold */"
ARCHIVED_LABELS = {
    "Next comparisons · parallel": "Held deciding tests",
    "Then · take the next unblocked experiment": "Held supporting follow-ups",
    "Deciding tests": "Held deciding tests",
    "Supporting experiments": "Held supporting experiments",
    "Supporting follow-ups": "Held supporting follow-ups",
    "Start here · photon and electron": "Held photon and electron tests",
    "After a source-linked arrival": "Held tests after source-linked arrival",
    "Other families · independent comparisons": "Held comparisons for other families",
    "Complete the spectrum": "Held spectrum tests",
}


def apply_route_hold(existing, route, *, static=True):
    """Apply the publication hold to a preserved Smart or Showy archive."""
    if route not in {"smart", "showy"}:
        raise ValueError("Only the Smart and Showy archives have planning controls")
    href = route_url("structural", static)
    if f'href="{href}">Structural</a>' not in existing:
        existing = re.sub(r'<nav aria-label="(?:Routes|Atlas pages)">',
                          lambda nav: f'{nav[0]}<a href="{href}">Structural</a>', existing, count=1)

    hold = research_hold(static=static)
    existing, count = re.subn(r'<section id="next-experiments"[^>]*>.*?</section>',
                              lambda _: hold, existing, count=1, flags=re.DOTALL)
    if not count:
        if PLAN_BEGIN in existing:
            existing = existing.replace(PLAN_BEGIN, f'{PLAN_BEGIN}\n{hold}', 1)
        else:
            start = existing.index('<div class="plan-scroll"')
            existing = existing[:start] + hold + existing[start:]
    def archive_page_nav(match):
        page_nav = match[0]
        for target, label in (
            ("next-experiments", "Research hold"),
            ("submission-readiness", "Archived preparations"),
            ("checklist", "Archived checklist"),
        ):
            page_nav = re.sub(fr'(<a href="#{target}">)[^<]*(</a>)', fr'\g<1>{label}\2', page_nav)
        return page_nav

    existing = re.sub(r'<nav aria-label="Page">.*?</nav>', archive_page_nav, existing, count=1, flags=re.DOTALL)
    title = ROUTES[route][1]
    existing = re.sub(r'(<h1 id="goal">)[^<]*(</h1>)', fr'\g<1>{title}\2', existing, count=1)

    def archive_checklist(match):
        opening, content = match[0].split(">", 1)
        opening = re.sub(r' data-held="[^"]*"', "", opening)
        content = re.sub(r'(<h2(?: id="checklist-title")?>)[^<]*(</h2>)',
                         r'\1Archived experiment checklist\2', content, count=1)
        content = re.sub(r'Checks save in this browser\.', "Pending items are on hold.", content, count=1)
        for label, held in ARCHIVED_LABELS.items():
            content = content.replace(f'>{label}</h3>', f'>{held}</h3>')
        content = re.sub(r'<input\b(?=[^>]*\btype="checkbox")[^>]*>',
                         lambda item: item[0] if re.search(r'\sdisabled(?:\s|=|>)', item[0])
                         else item[0][:-1] + " disabled>", content)
        return f'{opening} data-held="true">{content}'

    existing, count = re.subn(r'<section id="checklist"[^>]*>.*?</section>',
                              archive_checklist, existing, count=1, flags=re.DOTALL)
    if not count:
        raise ValueError(f"{route} archive has no experiment checklist")

    def archive_preparations(match):
        if match[2] == "Archived row preparations":
            return match[0]
        return (f'{match[1]}Archived row preparations</h2>'
                f'<details><summary>Earlier publication planning</summary>{match[3]}</details></section>')

    existing = re.sub(r'(<section id="submission-readiness"[^>]*><h2>)([^<]*)(?:</h2>)(.*?)</section>',
                      archive_preparations, existing, count=1, flags=re.DOTALL)
    existing = existing.replace("<summary>Supporting experiment dependencies</summary>",
                                "<summary>Archived experiment dependencies</summary>", 1)
    if "<summary>Archived experiment dependencies</summary>" not in existing:
        existing = re.sub(r'<div class="plan-scroll"[^>]*>.*?</div>',
                          r'<details><summary>Archived experiment dependencies</summary>\g<0></details>',
                          existing, count=1, flags=re.DOTALL)
    return refresh_hold_assets(existing) if static else existing


def refresh_hold_assets(existing):
    """Refresh the hold rules and checklist script while retaining authored styles."""
    stylesheet = (DIST / "planning.css").read_text(encoding="utf-8")
    start = stylesheet.index(HOLD_STYLE_BEGIN)
    end = stylesheet.index(HOLD_STYLE_END, start) + len(HOLD_STYLE_END)
    styles = stylesheet[start:end]
    if HOLD_STYLE_BEGIN in existing:
        existing = re.sub(re.escape(HOLD_STYLE_BEGIN) + ".*?" + re.escape(HOLD_STYLE_END),
                          lambda _: styles, existing, count=1, flags=re.DOTALL)
    else:
        existing = existing.replace("</head>", f"<style>{styles}</style></head>", 1)

    script = (DIST / "planning.js").read_text(encoding="utf-8")
    script_tag = f'<script id="atlas-planning-script">{script}</script>'
    existing, count = re.subn(r'<script(?: id="atlas-planning-script"|(?=>\s*const checklist\b))>.*?</script>',
                              lambda _: script_tag, existing, count=1, flags=re.DOTALL)
    return existing if count else existing.replace("</body>", f"{script_tag}</body>", 1)


def update_plan(existing, rendered, route):
    """Refresh the route while retaining the published navigation and research sections."""
    start = rendered.index(PLAN_BEGIN)
    stop = rendered.index(PLAN_END, start) + len(PLAN_END)
    if PLAN_BEGIN in existing or PLAN_END in existing:
        left = existing.index(PLAN_BEGIN)
        right = existing.index(PLAN_END, left) + len(PLAN_END)
    elif route != "structural":
        # Older exports have no plan markers. The smart route ends with the
        # row register and the showy route ends with the checklist.
        left = existing.index('<div class="plan-scroll"')
        end_tag = '</details></section></div></section>' if route == "smart" else '</div></li></ol></section>'
        right = existing.index(end_tag, existing.index('<section id="checklist"', left)) + len(end_tag)
    else:
        raise ValueError("An existing Structural page must have plan markers")
    updated = existing[:left] + rendered[start:stop] + existing[right:]
    if route == "structural":
        return refresh_hold_assets(updated)
    summary = '<p id="source" class="plan-summary">' if route == "smart" else '<p id="baseline" class="plan-summary">'
    old_at, new_at = updated.index(summary), rendered.index(summary)
    updated = (updated[:old_at] + rendered[new_at:rendered.index("</p>", new_at) + 4]
               + updated[updated.index("</p>", old_at) + 4:])
    return apply_route_hold(updated, route)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination", type=Path)
    parser.add_argument("--hold-only", action="store_true",
                        help="Publish the Structural route and apply the hold to existing Smart and Showy archives")
    args = parser.parse_args()
    atlas = Path(__file__).resolve().parent
    grades = {} if args.hold_only else read_assessments(atlas.parent)
    titles = {} if args.hold_only else read_row_titles(atlas.parent)
    outputs = {}
    for route, filename in STATIC_PAGES.items():
        target = args.destination / filename
        if args.hold_only and route != "structural":
            outputs[target] = apply_route_hold(target.read_text(encoding="utf-8"), route)
        else:
            rendered = page(route, grades, titles, static=True)
            outputs[target] = update_plan(target.read_text(encoding="utf-8"), rendered, route) if target.is_file() else rendered
    args.destination.mkdir(parents=True, exist_ok=True)
    for target, content in outputs.items():
        target.write_text(content, encoding="utf-8")
    (args.destination / "atlas-theme.css").write_bytes((DIST / "atlas-theme.css").read_bytes())
    (args.destination / ".nojekyll").touch()


if __name__ == "__main__":
    main()
