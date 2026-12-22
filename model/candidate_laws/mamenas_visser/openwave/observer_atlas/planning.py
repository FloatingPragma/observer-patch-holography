"""Render the atlas's research routes and their evidence."""

import json
from collections import Counter
from html import escape
from pathlib import Path, PurePosixPath
from textwrap import wrap
from urllib.parse import quote, urlsplit

from .checklists import SHOWY_ORDER, SHOWY_OUTCOMES, SMART_CLOSURE, SMART_FOLLOWUPS, SMART_OUTCOMES
from .roadmaps import BRANCHES, SHOWY_DEMONSTRATED, SHOWY_RECORDED, SHOWY_STAGES, SMART_COMPLETED, SMART_JOINS, Task
from .structural import STRUCTURAL_GATES, STRUCTURAL_HOLD, STRUCTURAL_SUMMARY
from .structural_checklist import STRUCTURAL_CHECKS
from .structural_program import PROGRAM_RULES, PROGRAM_SUMMARY, VARIANTS, WORK_PACKAGES
from .submission_route import OTHER_PREPARATIONS, SUBMISSION_ROUTE


ROUTES = {
    "structural": ("Structural", "Structural research route"),
    "smart": ("Smart", "OpenWave research archive"),
    "showy": ("Showy", "Particle-spectrum research archive"),
}
STATIC_PAGES = {"structural": "structural.html", "smart": "index.html", "showy": "showy.html"}
SITE_NAME = "Observer Patch Holography"
SITE_SUBTITLE = "Repair Law Experiments and Simulations"
OBSERVER_METHOD = (
    "IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, "
    "COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS."
)
PLAN_BEGIN = "<!-- atlas:plan start -->"
PLAN_END = "<!-- atlas:plan end -->"
GITHUB_SOURCE = "https://github.com/FloatingPragma/observer-patch-holography/blob/main/"

STATUSES = ("demonstrated", "partial", "open")
GATE_STATUSES = {
    "unresolved": ("open", "Unresolved"),
    "blocked": ("partial", "Blocked"),
    "passed": ("demonstrated", "Passed review"),
}
PREMISE_STATUSES = {
    "verified": ("demonstrated", "Established in scope"),
    "open": ("open", "Open"),
    "obstruction": ("partial", "Obstruction"),
}


def route_url(route, static):
    return STATIC_PAGES[route] if static else f"/planning/{route}"


def masthead(route, *, static):
    pages = [(key, route_url(key, static), name) for key, (name, _) in ROUTES.items()]
    if static:
        pages.extend((
            ("sphere", "sphere.html", "Sphere capacity"),
            ("data", "lss202-data.html", "Simulation data"),
            ("files", "lss202-files.html", "Archive files"),
        ))
    nav = []
    for key, href, name in pages:
        current = ' aria-current="page"' if key == route else ""
        nav.append(f'<a href="{href}"{current}>{name}</a>')
    return f'''<header class="atlas-masthead">
  <div class="atlas-brand">
    <a href="{route_url('structural', static)}">
      <svg class="atlas-mark" viewBox="0 0 15 14" aria-hidden="true" fill="currentColor" shape-rendering="crispEdges">
        <path d="M6 0h3v2H6z M5 2h5v2H5z M4 4h3v2H4z M8 4h3v2H8z M3 6h3v2H3z M9 6h3v2H9z M2 8h3v2H2z M10 8h3v2h-3z M1 10h3v2H1z M11 10h3v2h-3z M0 12h3v2H0z M12 12h3v2h-3z"/>
      </svg>
      {SITE_NAME}
    </a>
    <p>{SITE_SUBTITLE}</p>
  </div>
  <nav aria-label="Atlas pages">{"".join(nav)}</nav>
</header>'''


def research_hold(*, static, on_structural=False):
    href = "#gates" if on_structural else route_url("structural", static)
    return (
        '<section id="next-experiments" class="plan-hold" aria-labelledby="hold-title">'
        '<h2 id="hold-title">Smart and Showy are on hold</h2>'
        f'<p>{escape(STRUCTURAL_HOLD)} <a href="{href}">Review the Structural gates</a>.</p></section>'
    )


def structural_evidence_url(path, *, evidence_base=GITHUB_SOURCE):
    url = urlsplit(path)
    if url.scheme or url.netloc:
        return path if (url.scheme == "https" and url.netloc == "arxiv.org"
                        and url.path.startswith(("/abs/", "/pdf/"))) else ""
    file, _, fragment = path.partition("#")
    parts = PurePosixPath(file)
    if not file or parts.is_absolute() or ".." in parts.parts or ":" in file or "\\" in file:
        return ""
    return evidence_base + quote(file) + ("#" + quote(fragment) if fragment else "")


def structural_sources(sources, *, evidence_base=GITHUB_SOURCE):
    links = " · ".join(
        f'<a href="{escape(url, quote=True)}">{escape(label)}</a>'
        for label, path in sources
        if (url := structural_evidence_url(path, evidence_base=evidence_base))
    )
    return f'<p class="structural-evidence">{links}</p>' if links else ""


def programme_plan(*, evidence_base=GITHUB_SOURCE):
    deliveries = tuple(dict.fromkeys(delivery for _, delivery, _, _ in VARIANTS))
    quadrupoles = tuple(dict.fromkeys(quadrupole for _, _, quadrupole, _ in VARIANTS))
    matrix = {(delivery, quadrupole): (key, status) for key, delivery, quadrupole, status in VARIANTS}
    columns = "".join(f'<th scope="col">{escape(mode)}</th>' for mode in quadrupoles)
    variant_rows = []
    for delivery in deliveries:
        cells = []
        for quadrupole in quadrupoles:
            key, status = matrix[delivery, quadrupole]
            cells.append(f'<td><strong>{escape(key)}</strong><p>{escape(status)}</p></td>')
        variant_rows.append(f'<tr><th scope="row">{escape(delivery)}</th>{"".join(cells)}</tr>')
    rules = "".join(f'<li>{escape(rule)}</li>' for rule in PROGRAM_RULES)
    parts = [f'''<section id="programme" class="structural-programme" aria-labelledby="programme-title">
<h2 id="programme-title">Work programme</h2><p>{escape(PROGRAM_SUMMARY)}</p>
<div class="programme-variants" tabindex="0" role="region" aria-labelledby="variants-title">
<table><caption id="variants-title">Candidate variants</caption>
<thead><tr><th scope="col">Delivery</th>{columns}</tr></thead>
<tbody>{"".join(variant_rows)}</tbody></table></div>
<ul class="programme-rules">{rules}</ul><ol class="programme-packages">''']
    gate_titles = {gate.key: gate.title for gate in STRUCTURAL_GATES}
    package_titles = {package.key: package.title for package in WORK_PACKAGES}
    for package in WORK_PACKAGES:
        after = ", ".join(f'<a href="#package-{escape(key, quote=True)}">{escape(package_titles[key])}</a>'
                          for key in package.after)
        gates = ", ".join(f'<a href="#{escape(key, quote=True)}">{escape(gate_titles[key])}</a>'
                          for key in package.gates)
        dependencies = f'<p class="plan-note">After {after}</p>' if after else ""
        fields = (
            ("Smallest test", package.size),
            ("Method", package.method),
            ("Pass condition", package.pass_criterion),
            ("Stop condition", package.stop_criterion),
            ("Deliverable", package.deliverable),
        )
        details = "".join(f'<div><dt>{name}</dt><dd>{escape(value)}</dd></div>' for name, value in fields)
        expanded = " open" if not package.after else ""
        parts.append(f'''<li id="package-{escape(package.key, quote=True)}"><details{expanded}>
<summary>{escape(package.title)}</summary>
{dependencies}<p class="plan-note">Structural gates · {gates}</p>
<dl>{details}</dl>{structural_sources(package.sources, evidence_base=evidence_base)}</details></li>''')
    parts.append("</ol></section>")
    return "".join(parts)


def premise_checks(gate_key, *, evidence_base):
    checks = []
    for item in STRUCTURAL_CHECKS.get(gate_key, ()):
        key = escape(item.key, quote=True)
        status = item.status if item.status in PREMISE_STATUSES else "open"
        sources = structural_sources(item.sources, evidence_base=evidence_base)
        if status == "verified" and not sources:
            status = "open"
        checked = " checked" if status == "verified" else ""
        explanation = {"verified": "Law and readout", "open": "Still needed", "obstruction": "What fails"}[status]
        checks.append(f'''<li id="premise-{key}" class="structural-check">
<input type="checkbox" id="premise-check-{key}" aria-describedby="premise-scope-{key} premise-reason-{key}" disabled{checked}>
<div><label for="premise-check-{key}">{escape(item.title)}</label> {badges([PREMISE_STATUSES[status]])}
<p id="premise-scope-{key}" class="premise-scope">{escape(item.scope)}</p>
<p id="premise-reason-{key}" class="premise-reason"><strong>{explanation}</strong> {escape(item.reason)}</p>
{sources}</div></li>''')
    return f'<ul class="structural-checks">{"".join(checks)}</ul>' if checks else ""


def structural_plan(*, evidence_base=GITHUB_SOURCE):
    gates = {gate.key: gate for gate in STRUCTURAL_GATES}
    statuses = {}
    links = "".join(f'<li><a href="#{escape(gate.key, quote=True)}">{escape(gate.title)}</a></li>'
                    for gate in STRUCTURAL_GATES)
    parts = ['<section id="gates" aria-labelledby="gates-title"><h2 id="gates-title">Premise checklist</h2>',
             '<p class="premise-guide">Checkmarks record established results on the named construction and scope. '
             'The heading of each group gives its wider gate status.</p>',
             f'<nav class="structural-index" aria-label="Structural gates"><ol>{links}</ol></nav>',
             '<ol class="structural-gates">']
    for gate in STRUCTURAL_GATES:
        status = gate.status
        # Review considers all lanes and can release only its named scope.
        ready = (all(key in statuses for key in gate.after) if gate.key == "review"
                 else all(statuses.get(key) == "passed" for key in gate.after))
        if status not in GATE_STATUSES or (status == "passed" and not ready):
            status = "unresolved"
        statuses[gate.key] = status
        dependencies = ", ".join(
            f'<a href="#{escape(key, quote=True)}">{escape(gates[key].title)}</a>'
            if key in statuses and key != gate.key else f'{escape(key)} (unresolved)'
            for key in gate.after
        )
        fields = (
            ("Scope", gate.scope),
            ("Observer records", gate.records),
            ("Finite implication", gate.implication),
            ("Pass condition", gate.pass_criterion),
            ("Stop condition", gate.stop_criterion),
        )
        details = "".join(f'<div><dt>{name}</dt><dd>{escape(value)}</dd></div>' for name, value in fields)
        dependency_label = "Reviews" if gate.key == "review" else "Requires"
        after = f'<p class="plan-note">{dependency_label} {dependencies}</p>' if dependencies else ""
        parts.append(f'''<li id="{escape(gate.key, quote=True)}">
<h3>{escape(gate.title)} {badges([GATE_STATUSES[status]])}</h3>
{premise_checks(gate.key, evidence_base=evidence_base)}
<details class="structural-criteria"><summary>Gate criteria and dependencies</summary>
{after}<dl>{details}</dl>{structural_sources(gate.sources, evidence_base=evidence_base)}</details></li>''')
    parts.append("</ol></section>")
    return "".join(parts)


def read_assessments(openwave: Path):
    return json.loads((openwave / "assessments.json").read_text(encoding="utf-8"))


def read_row_titles(openwave: Path):
    criteria = openwave.parents[2] / "evaluation" / "openwave_criteria.json"
    group = next(group for group in json.loads(criteria.read_text(encoding="utf-8"))["groups"] if group["id"] == "openwave")
    return {row["id"]: row["title"] for row in group["criteria"]}


def count_parts(counts):
    return [(status, f"{counts[status]} {status}") for status in STATUSES if counts[status]]


def branch_counts(branch, grades):
    return Counter(grades[f"OW-{row:02}"]["status"] for row in branch.rows)


def task_status(task, grades):
    return grades[f"OW-{task.row:02}"]["status"] if task.row is not None else task.status


def roadmap(route):
    if route == "showy":
        return SHOWY_STAGES

    priorities = json.loads(Path(__file__).with_name("priorities.json").read_text(encoding="utf-8"))
    first = [
        Task(item.get("key", f'priority-{item["row"]}'), item["graph_title"], "/" + item["evidence"],
             heading=item["task"], row=item["row"],
             outcome=item["decision"], observed=item.get("observed", ""),
             observed_source=item.get("observed_source", ""))
        for item in priorities
    ]
    milestones = tuple(
        Task(f"branch-{index}", branch.title, f"#branch-{index}", branch.after)
        for index, branch in enumerate(BRANCHES)
    )
    return first, SMART_JOINS, milestones


def diagram(route, grades, *, inline=False):
    stages = roadmap(route)
    label, title = ROUTES[route]
    lane_height = 102
    lanes = max(map(len, stages))
    height = 56 + lane_height * lanes
    middle = 98 + (lanes - 1) * lane_height / 2
    centers = (77, *(278 + 268 * i for i in range(len(stages))), 274 + 268 * len(stages))
    graph_width = centers[-1] + 82
    start = Task("source" if route == "smart" else "baseline", "Evidence in hand", "")
    goal = Task("goal", "All 31 rows closed" if route == "smart" else "Full particle spectrum", "")
    positions = {start.key: (centers[0], middle, 126, 72), goal.key: (centers[-1], middle, 142, 84)}
    captions = {start.key: "", goal.key: ""}
    counts = Counter(row["status"] for row in grades.values())
    demonstrated = counts["demonstrated"] if route == "smart" else len(SHOWY_DEMONSTRATED)
    baseline_label = f"{demonstrated} demonstrated" if route == "smart" else f"{demonstrated} scoped results"
    statuses = {
        start.key: [("demonstrated", baseline_label)] if demonstrated else [],
        goal.key: [("open", "Open")] if route == "showy" or counts["open"] or counts["partial"] else [],
    }
    branches = {f"branch-{index}": branch for index, branch in enumerate(BRANCHES)}
    featured = {goal.key}

    for col, stage in enumerate(stages, 1):
        for row, task in enumerate(stage):
            if route == "smart":
                scale = 0.6
                caption = ""
            else:
                lead = task.key in {"photon-absorption", "electron-release", "photon-dispersion",
                                    "charged-species", "native-four-momentum", "lepton-shells", "lepton-masses"}
                scale = 1 if lead else 0.28
                caption = "All target masses held out" if task.key == "lepton-masses" else ""
                if col == 1 and row >= 2:
                    row += 1  # Align the other families with their downstream experiments.
                elif col == 3:
                    row = 1.5 if row == 0 else row + 2
                elif col == 4:
                    row = 1.5
            if task.completed:
                statuses[task.key] = [("demonstrated", "Run recorded")]
            elif task.key in branches:
                statuses[task.key] = count_parts(branch_counts(branches[task.key], grades))
            else:
                status = task_status(task, grades)
                label_prefix = f"OW-{task.row:02} " if task.row is not None else ""
                statuses[task.key] = [(status, label_prefix + status.title())]
            if scale == 1:
                featured.add(task.key)
            positions[task.key] = (centers[col], 98 + row * lane_height,
                                   round(184 + 42 * scale), round(76 + 14 * scale))
            captions[task.key] = caption

    edges = [(start.key, task.key) for task in stages[0]]
    checklist_only = {task.key: task.after for task in SHOWY_RECORDED if task.key not in positions}

    def visible_prerequisites(keys):
        for key in keys:
            if key in checklist_only:
                yield from visible_prerequisites(checklist_only[key])
            else:
                yield key

    for stage in stages[1:]:
        for task in stage:
            edges.extend((parent, task.key) for parent in dict.fromkeys(visible_prerequisites(task.after)))
    parents = {parent for parent, _ in edges}
    edges.extend((task.key, goal.key) for stage in stages for task in stage if task.key not in parents)

    edge_color, lead_color = "#639397", "#4af1f2"
    parts = [f'''<svg xmlns="http://www.w3.org/2000/svg" class="plan-graph" data-held="true" width="{graph_width}" height="{height}" viewBox="0 0 {graph_width} {height}" role="group" aria-labelledby="dag-title dag-desc">
<title id="dag-title">{label} dependency graph</title>
<desc id="dag-desc">{title}. Pending work is on hold. Arrows connect measured premises to the experiments that use them.</desc>
<defs>
  <marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerUnits="userSpaceOnUse" markerWidth="8" markerHeight="8" orient="auto"><path d="M0 0 10 5 0 10Z" fill="{edge_color}"/></marker>
  <marker id="lead" viewBox="0 0 10 10" refX="9" refY="5" markerUnits="userSpaceOnUse" markerWidth="11" markerHeight="11" orient="auto"><path d="M0 0 10 5 0 10Z" fill="{lead_color}"/></marker>
</defs>
<style>
  .plan-graph .node rect {{ fill: #0c191e; stroke: #56787b; stroke-width: 1.2; }}
  .plan-graph .featured rect {{ fill: #10272b; stroke: #2d9eab; stroke-width: 1.6; }}
  .plan-graph .goal rect {{ fill: #153338; stroke: #4af1f2; }}
  .plan-graph text {{ fill: #c9fbfb; }}
  .plan-graph .goal text {{ fill: #e9ffff; }}
  .plan-graph .label {{ font-size: 14px; font-weight: 650; }}
  .plan-graph .caption {{ fill: #a6c4c7; font-size: 12px; }}
  .plan-graph .status {{ font-size: 11px; font-weight: 650; }}
  .plan-graph .status-demonstrated {{ fill: #4af1f2; }}
  .plan-graph .status-partial {{ fill: #ffbf65; }}
  .plan-graph .status-open {{ fill: #a6c4c7; }}
  .plan-graph .goal .status tspan {{ fill: #c9fbfb; }}
  .plan-graph .heading {{ fill: #a6c4c7; font-size: 12px; font-weight: 650; letter-spacing: 1px; }}
  .plan-graph .hold-label {{ fill: #ffbf65; font-size: 14px; font-weight: 650; }}
  .plan-graph .node:hover rect, .plan-graph .node:focus rect {{ stroke: #e9ffff; stroke-width: 3; }}
</style>
<rect width="{graph_width}" height="{height}" rx="12" fill="#071115"/>
<g font-family="system-ui, sans-serif" text-anchor="middle">
<text x="{graph_width / 2}" y="17" class="hold-label">Pending work is on hold</text>''']
    headings = ("Starting point", "Proposed tests", "Join the records", "Research areas", "Target")
    if route == "showy":
        headings = ("Starting point", "Proposed tests", "Proposed premises", "Shells and spectra", "Lepton masses", "Target")
    for x, heading in zip(centers, headings, strict=True):
        parts.append(f'<text x="{x}" y="36" class="heading">{heading.upper()}</text>')

    for parent, child in edges:
        x1, y1, w1, _ = positions[parent]
        x2, y2, w2, _ = positions[child]
        begin, end = x1 + w1 / 2, x2 - w2 / 2 - 4
        bend = (begin + end) / 2
        lead = route == "showy" and child in featured and (parent in featured or parent == start.key)
        color, arrow, width = (lead_color, "lead", 2.6) if lead else (edge_color, "arrow", 1.45)
        parts.append(f'<path d="M{begin} {y1} C{bend} {y1} {bend} {y2} {end} {y2}" fill="none" stroke="{color}" stroke-width="{width}" marker-end="url(#{arrow})"/>')

    for task in (start, *(task for stage in stages for task in stage), goal):
        x, y, width, tall = positions[task.key]
        caption = captions[task.key]
        progress = statuses[task.key]
        lines = wrap(task.title, width=max(12, int((width - 20) / 7.3)), break_long_words=False, break_on_hyphens=False)
        label_height = 18 * (len(lines) - 1)
        top = y - (label_height + 16 * (bool(caption) + bool(progress))) / 2 + 5
        cls = "goal" if task == goal else "featured" if task.key in featured else ""
        aria = escape(". ".join(filter(None, (task.title, caption, ", ".join(text for _, text in progress)))), quote=True)
        href = f'#{task.key}' if inline else f'/planning/{route}#{task.key}'
        target = "" if inline else ' target="_top"'
        parts.append(f'<a class="node {cls}" href="{href}"{target} aria-label="{aria}"><rect x="{x-width/2}" y="{y-tall/2}" width="{width}" height="{tall}" rx="8"/>')
        for index, line in enumerate(lines):
            parts.append(f'<text class="label" x="{x}" y="{top+index*18}">{escape(line)}</text>')
        if caption:
            parts.append(f'<text class="caption" x="{x}" y="{top+label_height+16}">{escape(caption)}</text>')
        if progress:
            spans = " · ".join(f'<tspan class="status-{status}">{escape(text)}</tspan>' for status, text in progress)
            parts.append(f'<text class="status" x="{x}" y="{top+label_height+16*(1+bool(caption))}">{spans}</text>')
        parts.append("</a>")
    return "".join(parts) + "</g></svg>"


def submission_readiness(grades, *, static=False):
    def entry(step):
        href = evidence_url(step.source, grades, static)
        return (
            f'<strong>OW-{step.row:02} · {escape(step.title)}.</strong> {escape(step.established)} '
            f'<a href="{escape(href, quote=True)}">Evidence and filing assessment</a>'
        )

    active_entries = "".join(f'<li id="publication-ow-{step.row:02}">{entry(step)}</li>' for step in SUBMISSION_ROUTE)
    other_entries = "".join(f"<li>{entry(step)}</li>" for step in OTHER_PREPARATIONS)
    return (
        '<section id="submission-readiness"><h2>Archived row preparations</h2>'
        f'<ol>{active_entries}</ol>'
        f'<details><summary>Other row preparations</summary><ul>{other_entries}</ul></details></section>'
    )


def page(route, grades, titles, *, static=False, evidence_base=GITHUB_SOURCE):
    label, title = ROUTES[route]
    browser_title = f"{SITE_NAME} · {SITE_SUBTITLE}" if static and route == "smart" else f"{label} · {SITE_NAME}"
    theme_url = "atlas-theme.css" if static else "/atlas-theme.css"
    if static:
        dist = Path(__file__).with_name("dist")
        stylesheet = f'<style>{(dist / "planning.css").read_text(encoding="utf-8")}</style>'
        script = f'<script id="atlas-planning-script">{(dist / "planning.js").read_text(encoding="utf-8")}</script>'
    else:
        stylesheet = '<link rel="stylesheet" href="/planning.css">'
        script = '<script src="/planning.js"></script>'
    atlas_link = "" if static else '<a href="/#particles/map">Atlas</a>'

    if route == "structural":
        summary = ""
        links = '<a href="#gates">Premise checklist</a><a href="#programme">Work programme</a>'
        content = (f'<p class="atlas-method">{escape(OBSERVER_METHOD, quote=False)}</p>\n'
                   + research_hold(static=static, on_structural=True)
                   + f'<p class="structural-intro">{escape(STRUCTURAL_SUMMARY)}</p>'
                   + structural_plan(evidence_base=evidence_base)
                   + programme_plan(evidence_base=evidence_base))
    else:
        summary, links, content = archive_plan(route, grades, titles, static=static)
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{browser_title}</title>
<link rel="stylesheet" href="{theme_url}">
{stylesheet}</head>
<body class="atlas-page"><main>
{masthead(route, static=static)}
<div class="atlas-page-heading">
  <h1 id="goal">{title}</h1>
  <nav aria-label="Page">{links}{atlas_link}</nav>
</div>
{summary}
{PLAN_BEGIN}
{content}
{PLAN_END}
</main>{script}</body></html>'''


def archive_plan(route, grades, titles, *, static):
    stages = roadmap(route)
    if route == "smart":
        counts = Counter(row["status"] for row in grades.values())
        summary = f'<p id="source" class="plan-summary">Local grades {badges(count_parts(counts))}</p>'
        issues_link = '<a href="#submission-readiness">Archived preparations</a><a href="#completed">Completed</a><a href="#issues">Issues</a>'
        issues = issue_register(stages[-1], grades, titles, static=static)
    else:
        results = " · ".join(
            f'<a href="{escape(evidence_url(href, grades, static), quote=True)}">{escape(name)}</a>'
            for name, href in SHOWY_DEMONSTRATED
        )
        summary = f'<p id="baseline" class="plan-summary">{badges([("demonstrated", "Measured premises")])} {results}</p>'
        issues_link = '<a href="#completed">Completed</a>'
        issues = ""

    graph = f'<div class="plan-scroll" tabindex="0" aria-label="Scrollable dependency graph">{diagram(route, grades, inline=True)}</div>'
    graph = f'<details><summary>Archived experiment dependencies</summary>{graph}</details>'
    tasks = {task.key: task for stage in stages for task in stage}
    checks = checklist(route, *stages[:2], tasks, grades, static=static)
    links = f'<a href="#next-experiments">Research hold</a>{issues_link}<a href="#checklist">Archived checklist</a>'
    publication = submission_readiness(grades, static=static) if route == "smart" else ""
    return summary, links, "\n".join((research_hold(static=static), publication, graph, checks, issues))


def badges(parts):
    return " ".join(f'<span class="plan-grade plan-grade-{status}">{escape(label)}</span>' for status, label in parts)


def evidence_url(href, grades, static):
    if not static or not href.startswith("/"):
        return href
    if href.startswith("/planning/"):
        route, marker, fragment = href.removeprefix("/planning/").partition("#")
        return route_url(route, static) + marker + fragment if route in STATIC_PAGES else ""
    if not href.startswith("/sources/"):
        return ""
    key = href.removeprefix("/sources/")
    if key.startswith("plan_") and key[5:] in grades:
        path = grades[key[5:]]["demonstrated_measurement"]["source"]
    else:
        # Use the same source registry as the loopback atlas.
        from .serve import RER, SOURCES

        if key not in SOURCES:
            return ""
        path = SOURCES[key][1].relative_to(RER).as_posix()
    return GITHUB_SOURCE + path


def checklist(route, first, joins, tasks, grades, *, static):
    if route == "smart":
        deciding = tuple(task for task in SMART_CLOSURE if not task.completed)
        recorded = tuple(task for task in SMART_CLOSURE if task.completed)
        groups = (
            ("priorities", "Held deciding tests", deciding),
            ("supporting-experiments", "Held supporting experiments", first),
            ("", "Held supporting follow-ups", (*joins, *SMART_FOLLOWUPS)),
            ("completed", "Completed comparisons", (*recorded, *SMART_COMPLETED)),
        )
        outcomes = SMART_OUTCOMES
        guidance = "Checked items mark recorded comparisons. Each row grade tracks the full criterion on the stated construction."
    else:
        ordered = [tasks[key] for key in SHOWY_ORDER]
        groups = (
            ("priorities", "Held photon and electron tests", ordered[:2]),
            ("", "Held tests after source-linked arrival", ordered[2:7]),
            ("", "Held comparisons for other families", ordered[7:10]),
            ("", "Held spectrum tests", ordered[10:]),
            ("completed", "Completed Showy experiments", SHOWY_RECORDED),
        )
        outcomes = SHOWY_OUTCOMES
        guidance = "Checked items mark recorded experiments. The proposed mass tests hold all three target masses out of fitting."

    ordered_items = [item for _, _, group in groups for item in group]
    numbers = {item.key: number for number, item in enumerate(ordered_items, 1)}
    parts = [f'''<section id="checklist" aria-labelledby="checklist-title" data-route="{route}" data-held="true">
<div class="plan-section-heading"><h2 id="checklist-title">Archived experiment checklist</h2><output aria-live="polite" hidden></output></div>
<p class="plan-note">{guidance} Pending items are on hold.</p>''']
    for key, heading, items in groups:
        anchor = f' id="{key}"' if key else ""
        parts.append(f'<h3{anchor}>{escape(heading)}</h3>')
        if not items:
            continue
        parts.append(f'<ol class="plan-checklist" start="{numbers[items[0].key]}">')
        for item in items:
            scope = ""
            refs = []
            completed = isinstance(item, Task) and item.completed
            if isinstance(item, Task):
                title = item.heading or item.title
                outcome = item.outcome or outcomes[item.key]
                grade = task_status(item, grades)
                grade_label = f"OW-{item.row:02} {grade.title()}" if item.row is not None else grade.title()
                labels = [(grade, grade_label)]
                if completed and item.row is None:
                    labels = [("demonstrated", "Run recorded")]
                if item.row is not None:
                    refs.append(f'<a href="#assessment-ow-{item.row:02}">Row status</a>')
                if item.observed:
                    record = evidence_url(item.observed_source, grades, static)
                    source = f' <a href="{escape(record, quote=True)}">Record</a>' if record else ""
                    summary = "Previous result" if item.row is not None else "Scope"
                    scope = f'<details><summary>{summary}</summary><p>{escape(item.observed)}{source}</p></details>'
            else:
                title = item.title
                outcome = item.outcome
                labels = count_parts(Counter(grades[f"OW-{row:02}"]["status"] for row in item.rows))
            if item.after:
                links = ", ".join(f'<a href="#{key}" aria-label="Experiment {numbers[key]}">{numbers[key]}</a>'
                                  for key in item.after)
                refs.append(f"After {links}")
            href = evidence_url(item.evidence, grades, static)
            if href:
                refs.append(f'<a href="{escape(href, quote=True)}">Evidence</a>')
            references = f'<p class="plan-note">{" · ".join(refs)}</p>' if refs else ""
            attributes = " checked disabled" if completed else " disabled"
            label = f"<s>{escape(title)}</s>" if completed else escape(title)
            parts.append(f'''<li id="{item.key}">
<div class="plan-check-item">
<input type="checkbox" id="check-{item.key}" value="{item.key}" aria-describedby="outcome-{item.key}"{attributes}>
<div><label for="check-{item.key}">{label}</label> {badges(labels)}
<p id="outcome-{item.key}">{escape(outcome)}</p>{references}{scope}</div>
</div></li>''')
        parts.append("</ol>")
    return "".join(parts) + "</section>"


def issue_register(milestones, grades, titles, *, static):
    parts = ['<section id="issues"><div class="plan-section-heading"><h2 id="experiments">Issue status</h2></div>'
             '<p class="plan-note">Local grades on the declared constructions.</p><div class="plan-issues">']
    for task in milestones:
        branch = BRANCHES[int(task.key.split("-")[-1])]
        parts.append(f'<section id="{task.key}"><h3>{escape(task.title)}</h3>')
        for number in branch.rows:
            key = f"OW-{number:02}"
            row = grades[key]
            label = row["demonstrated_measurement"]["label"]
            status = row["status"]
            scoped = escape(label) + "."
            if not static:
                scoped += f' {escape(row["note"])} <a href="/sources/plan_{key}">Evidence</a>'
            parts.append(f'<details><summary><span>{key} · {escape(titles[key])}</span>'
                         f'{badges([(status, status.title())])}</summary>'
                         f'<p id="assessment-{key.lower()}">{scoped}</p></details>')
        parts.append("</section>")
    return "".join(parts) + "</div></section>"
