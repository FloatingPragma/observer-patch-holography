"""Render the atlas's research routes and their evidence."""

import json
from collections import Counter
from html import escape
from pathlib import Path
from textwrap import wrap

from .checklists import SHOWY_ORDER, SHOWY_OUTCOMES, SMART_FOLLOWUPS, SMART_OUTCOMES
from .roadmaps import BRANCHES, SHOWY_DEMONSTRATED, SHOWY_RECORDED, SHOWY_STAGES, SMART_COMPLETED, SMART_JOINS, Task
from .submission_route import SUBMISSION_ROUTE


ROUTES = {
    "smart": ("Smart", "Close the OpenWave rows"),
    "showy": ("Showy", "Measure the particle spectrum"),
}
STATIC_PAGES = {"smart": "index.html", "showy": "showy.html"}
PLAN_BEGIN = "<!-- atlas:plan start -->"
PLAN_END = "<!-- atlas:plan end -->"

STATUSES = ("demonstrated", "partial", "open")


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


def roadmap(route, grades):
    if route == "showy":
        return SHOWY_STAGES, {}

    priorities = json.loads(Path(__file__).with_name("priorities.json").read_text(encoding="utf-8"))
    first = [
        Task(item.get("key", f'priority-{item["row"]}'), item["graph_title"], "/" + item["evidence"],
             heading=item["task"], row=item["row"], effort=item["effort"],
             outcome=item["decision"], observed=item.get("observed", ""),
             observed_source=item.get("observed_source", ""))
        for item in priorities
    ]
    milestones = tuple(
        Task(f"branch-{index}", branch.title, f"#branch-{index}", branch.after)
        for index, branch in enumerate(BRANCHES)
    )
    reach = {
        task.key: {number for number in branch.rows if grades[f"OW-{number:02}"]["status"] != "demonstrated"}
        for task, branch in zip(milestones, BRANCHES)
    }
    for task in (*milestones, *SMART_JOINS):
        for prerequisite in task.after:
            reach.setdefault(prerequisite, set()).update(reach[task.key])

    first.sort(key=lambda task: -len(reach[task.key]) / task.effort)
    first_rank = {task.key: index for index, task in enumerate(first)}
    joins = sorted(SMART_JOINS, key=lambda task: first_rank[task.after[0]])
    join_rank = {task.key: index for index, task in enumerate(joins)}
    milestones = sorted(milestones, key=lambda task: join_rank[task.after[0]])
    return (first, joins, milestones), reach


def diagram(route, grades, *, inline=False):
    stages, reach = roadmap(route, grades)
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
    maximum = max((len(rows) for rows in reach.values()), default=1) or 1

    for col, stage in enumerate(stages, 1):
        for row, task in enumerate(stage):
            if route == "smart":
                count = len(reach[task.key])
                scale = count / maximum
                caption = f'{count} outstanding {"row" if count == 1 else "rows"}'
                if col == 1:
                    caption = f"{row + 1} · {caption}"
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

    parts = [f'''<svg xmlns="http://www.w3.org/2000/svg" class="plan-graph" width="{graph_width}" height="{height}" viewBox="0 0 {graph_width} {height}" role="group" aria-labelledby="dag-title dag-desc">
<title id="dag-title">{label} dependency graph</title>
<desc id="dag-desc">{title}. Arrows connect measured premises to the experiments that use them.</desc>
<defs>
  <marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerUnits="userSpaceOnUse" markerWidth="8" markerHeight="8" orient="auto"><path d="M0 0 10 5 0 10Z" fill="#668c81"/></marker>
  <marker id="lead" viewBox="0 0 10 10" refX="9" refY="5" markerUnits="userSpaceOnUse" markerWidth="11" markerHeight="11" orient="auto"><path d="M0 0 10 5 0 10Z" fill="#00796b"/></marker>
</defs>
<style>
  .plan-graph .node rect {{ fill: #fff; stroke: #8caaa1; stroke-width: 1.2; }}
  .plan-graph .featured rect {{ fill: #e8f4ee; stroke: #006d60; stroke-width: 1.6; }}
  .plan-graph .goal rect {{ fill: #064f49; stroke: #064f49; }}
  .plan-graph text {{ fill: #163b35; }}
  .plan-graph .goal text {{ fill: #fff; }}
  .plan-graph .label {{ font-size: 14px; font-weight: 650; }}
  .plan-graph .caption {{ font-size: 12px; opacity: .87; }}
  .plan-graph .status {{ font-size: 11px; font-weight: 650; }}
  .plan-graph .status-demonstrated {{ fill: #00604d; }}
  .plan-graph .status-partial {{ fill: #80521b; }}
  .plan-graph .status-open {{ fill: #4b626b; }}
  .plan-graph .goal .status tspan {{ fill: #dcf0e9; }}
  .plan-graph .heading {{ font-size: 12px; font-weight: 650; letter-spacing: 1px; }}
  .plan-graph .node:hover rect, .plan-graph .node:focus rect {{ stroke: #147688; stroke-width: 3; }}
</style>
<rect width="{graph_width}" height="{height}" rx="12" fill="#f1f7f5"/>
<g font-family="system-ui, sans-serif" text-anchor="middle">''']
    headings = ("Starting point", "Next comparisons", "Join the records", "Milestones", "Finish")
    if route == "showy":
        headings = ("Starting point", "First experiments", "Next premises", "Shells and spectra", "Lepton masses", "Finish")
    for x, heading in zip(centers, headings, strict=True):
        parts.append(f'<text x="{x}" y="36" class="heading">{heading.upper()}</text>')

    for parent, child in edges:
        x1, y1, w1, _ = positions[parent]
        x2, y2, w2, _ = positions[child]
        begin, end = x1 + w1 / 2, x2 - w2 / 2 - 4
        bend = (begin + end) / 2
        lead = route == "showy" and child in featured and (parent in featured or parent == start.key)
        color, arrow, width = ("#00796b", "lead", 2.6) if lead else ("#668c81", "arrow", 1.45)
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


def next_experiments(route):
    if route == "showy":
        text = ('The ranged optical line has a longitudinal component. The metered X switch, the shared marked tag and the controlled scalar return establish separate finite premises. '
                'The next tests seek <a href="#photon-dispersion">a different transverse receiver mode</a>, '
                '<a href="#native-four-momentum">independent momentum and a ruler-independent work increment</a>, '
                '<a href="#neutral-tags">a selective current that carries the tag beyond the separate turn</a> and '
                '<a href="#boson-tags">native field correction with matched separate work records</a>. '
                '<a href="#archive-cold-optical-carrier-phase">Read the four latest experiments</a>.')
    else:
        text = ('Qualify <a href="#priority-2-nondemolition-probe-coupling">a nondemolition lender probe</a>, '
                'reconstruct <a href="#priority-22-closed-marked-phase-loop">the marked return phases</a>, '
                'join <a href="#priority-20-native-reciprocal-current-loop">a native reciprocal current loop</a>, '
                'and read <a href="#priority-26-nonrotor-native-reservoir">an independent native reservoir</a>. '
                'The ranking follows the number of outstanding rows each comparison can support per estimated setup effort.')
    return f'<section id="next-experiments"><h2>Next experiments</h2><p>{text}</p></section>'


def submission_readiness(grades, *, static=False):
    entries = "".join(
        f'<li><strong>OW-{step.row:02} · {escape(step.title)}.</strong> {escape(step.established)} '
        f'{escape(step.next_step)} <a href="{escape(evidence_url(step.source, grades, static), quote=True)}">Evidence and filing assessment</a></li>'
        for step in SUBMISSION_ROUTE
    )
    return f'<section id="submission-readiness"><h2>Submission readiness</h2><ul>{entries}</ul></section>'


def page(route, grades, titles, *, static=False):
    stages, reach = roadmap(route, grades)
    label, title = ROUTES[route]
    if static:
        dist = Path(__file__).with_name("dist")
        stylesheet = f'<style>{(dist / "planning.css").read_text(encoding="utf-8")}</style>'
        script = f'<script>{(dist / "planning.js").read_text(encoding="utf-8")}</script>'
    else:
        stylesheet = '<link rel="stylesheet" href="/planning.css">'
        script = '<script src="/planning.js"></script>'
    nav = []
    for key, (name, _) in ROUTES.items():
        href = STATIC_PAGES[key] if static else f"/planning/{key}"
        current = ' aria-current="page"' if key == route else ""
        nav.append(f'<a href="{href}"{current}>{name}</a>')
    atlas_link = "" if static else '<a href="/#particles/map">Atlas</a>'

    if route == "smart":
        counts = Counter(row["status"] for row in grades.values())
        summary = f'<p id="source" class="plan-summary">Local grades {badges(count_parts(counts))}</p>'
        issues_link = '<a href="#submission-readiness">Submission readiness</a><a href="#completed">Completed</a><a href="#issues">Issues</a>'
        issues = issue_register(stages[-1], grades, titles, static=static)
    else:
        results = " · ".join(
            f'<a href="{escape(evidence_url(href, grades, static), quote=True)}">{escape(name)}</a>'
            for name, href in SHOWY_DEMONSTRATED
        )
        summary = f'<p id="baseline" class="plan-summary">{badges([("demonstrated", "Measured premises")])} {results}</p>'
        issues_link = '<a href="#completed">Completed</a>'
        issues = ""

    graph = diagram(route, grades, inline=True)
    tasks = {task.key: task for stage in stages for task in stage}
    checks = checklist(route, *stages[:2], tasks, grades, reach, static=static)
    return f'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{label} · Mamenas–Visser experiments</title>
{stylesheet}</head>
<body><main>
<header>
  <strong>Mamenas–Visser</strong>
  <nav aria-label="Routes">{"".join(nav)}</nav>
</header>
<div class="plan-title">
  <h1 id="goal">{title}</h1>
  <nav aria-label="Page"><a href="#next-experiments">Next experiments</a>{issues_link}<a href="#checklist">Checklist</a>{atlas_link}</nav>
</div>
{summary}
{PLAN_BEGIN}
{next_experiments(route)}
{submission_readiness(grades, static=static) if route == "smart" else ""}
<div class="plan-scroll" tabindex="0" aria-label="Scrollable dependency graph">{graph}</div>
{checks}
{issues}
{PLAN_END}
</main>{script}</body></html>'''


def badges(parts):
    return " ".join(f'<span class="plan-grade plan-grade-{status}">{escape(label)}</span>' for status, label in parts)


def rank_followups(first, joins, grades, reach):
    pending = [*joins, *SMART_FOLLOWUPS]
    ready = {task.key for task in first}
    scores = {task.key: len(reach[task.key]) / task.effort for task in joins}
    scores.update({
        task.key: sum(grades[f"OW-{row:02}"]["status"] != "demonstrated" for row in task.rows) / task.effort
        for task in SMART_FOLLOWUPS
    })
    ordered = []
    while pending:
        task = max((task for task in pending if ready.issuperset(task.after)), key=lambda task: scores[task.key])
        pending.remove(task)
        ready.add(task.key)
        ordered.append(task)
    return ordered


def evidence_url(href, grades, static):
    if not static or not href.startswith("/"):
        return href
    if href.startswith("/planning/showy#"):
        return STATIC_PAGES["showy"] + "#" + href.split("#", 1)[1]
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
    return "https://github.com/FloatingPragma/observer-patch-holography/blob/main/" + path


def checklist(route, first, joins, tasks, grades, reach, *, static):
    if route == "smart":
        groups = (
            ("Next comparisons · parallel", first),
            ("Then · take the next unblocked experiment", rank_followups(first, joins, grades, reach)),
            ("Completed comparisons", SMART_COMPLETED),
        )
        outcomes = SMART_OUTCOMES
        guidance = "Ranked by outstanding rows per estimated setup effort. Completed comparisons have a strikethrough. Row grades track the full criteria."
    else:
        ordered = [tasks[key] for key in SHOWY_ORDER]
        groups = (
            ("Start here · photon and electron", ordered[:2]),
            ("After a source-linked arrival", ordered[2:7]),
            ("Other families · independent comparisons", ordered[7:10]),
            ("Complete the spectrum", ordered[10:]),
            ("Completed Showy experiments", SHOWY_RECORDED),
        )
        outcomes = SHOWY_OUTCOMES
        guidance = "Completed runs have a strikethrough. Keep all three target lepton masses out of fitting."

    ordered_items = [item for _, group in groups for item in group]
    numbers = {item.key: number for number, item in enumerate(ordered_items, 1)}
    parts = [f'''<section id="checklist" aria-labelledby="checklist-title" data-route="{route}">
<div class="plan-section-heading"><h2 id="checklist-title">Experiment checklist</h2><output aria-live="polite" hidden></output></div>
<p class="plan-note">{guidance} Checks save in this browser.</p>''']
    for index, (heading, items) in enumerate(groups):
        anchor = ' id="priorities"' if index == 0 else ""
        if route == "smart" and items is SMART_COMPLETED:
            anchor = ' id="completed"'
        if route == "showy" and items is SHOWY_RECORDED:
            anchor = ' id="completed"'
        parts.append(f'<h3{anchor}>{escape(heading)}</h3><ol class="plan-checklist" start="{numbers[items[0].key]}">')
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
            attributes = " checked disabled" if completed else ""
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
