"""Render the law-specific planning map and its linked assessment register."""
import json
from html import escape
from pathlib import Path

# Each branch can proceed independently once its own source is identified.
BRANCHES = [
    ("Charged matter", "Compare charge relaxation across receivers", "Tie the residual to native material energy", "measurements/electron_inertia", (1, 2, 3, 4, 5, 6, 7, 11)),
    ("Pair and decay products", "Use the audited pair and ejectum records", "Identify species and count products on each event", "measurements/decay_products", (8, 9, 10, 24, 25)),
    ("Colour and nuclei", "Compare fusion signs on transported stocks", "Test which charges ordinary material can produce", "hypotheses/shared_frames", (12, 13, 14, 15, 16, 17, 18, 22)),
    ("Fields and motion", "Compare first arrivals and mechanical work", "Test field and dispersion laws on that construction", "forces", (20, 21, 23, 29, 30, 31)),
    ("Gravity and geometry", "Compare two conserved work deposits", "Test stress on a cell with measured stationarity", "masses/gravity", (19, 26, 27, 28)),
]


EXPERIMENT_LINKS = {
    "Charged matter": "sources/ordinary_dispersion",
    "Colour and nuclei": "sources/transported_fusion",
    "Gravity and geometry": "sources/conditioned_transport",
    "Fields and motion": "sources/boundary_arrival",
}


def read_priorities():
    return json.loads(Path(__file__).with_name("priorities.json").read_text())


def ordered_branches(priorities):
    ranked = []
    for index, branch in enumerate(BRANCHES):
        for rank, priority in enumerate(priorities, 1):
            if priority["row"] in branch[4]:
                ranked.append((index, branch, rank, priority))
                break
        else:
            ranked.append((index, branch, None, None))
    return sorted(ranked, key=lambda item: item[2] or len(priorities) + 1)


def diagram():
    parts = ['<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1060 440" role="img" aria-labelledby="title desc"><title id="title">Research planning dependencies</title><desc id="desc">Specify the preparation and readout for each row. Five independent branches link atlas measurements to proposed next comparisons and row assessments.</desc><defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto"><path d="M0 0 10 5 0 10" fill="#49756a"/></marker></defs><rect width="1060" height="440" fill="#f6f5ef"/>']
    def node(x, y, width, title, subtitle, href):
        parts.append(f'<a href="{href}" target="_top"><rect x="{x}" y="{y}" width="{width}" height="53" rx="7" fill="#fff" stroke="#92aaa2"/><text x="{x+12}" y="{y+21}" font-weight="bold">{escape(title)}</text><text x="{x+12}" y="{y+41}" font-size="13">{escape(subtitle)}</text></a>')
    parts.append('<g font-family="system-ui,sans-serif" font-size="15" fill="#173d34">')
    node(10, 189, 168, "Specify the source", "Preparation and readout", "planning#source")
    for position, (i, (title, first, next_test, bench, rows), rank, priority) in enumerate(ordered_branches(read_priorities())):
        y = 20 + position * 84
        for path in (f'M178 216 H200 V{y+26} H223', f'M590 {y+26} H632'):
            parts.append(f'<path d="{path}" fill="none" stroke="#49756a" stroke-width="2" marker-end="url(#arrow)"/>')
        node(225, y, 365, title, first, EXPERIMENT_LINKS.get(title, "./#" + bench))
        if priority:
            node(635, y, 414, f'{rank}. OW-{priority["row"]:02}', priority["task"], f'planning#priority-{priority["row"]}')
        else:
            node(635, y, 414, "Other work · " + title, next_test, f"planning#branch-{i}")
    return ''.join(parts) + '</g></svg>'


def page(openwave: Path):
    priorities = read_priorities()
    grades = json.loads((openwave / 'assessments.json').read_text())
    parts = ['<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Research plan · Observer atlas</title><link rel="stylesheet" href="atlas.css"><main class="wrap"><p><a href="./#particles/map">← Observer atlas</a></p><h1>Research plan</h1><p>Mamenas–Visser · Atlas measurements and OpenWave rows</p><p>Start with the exact preparation and the records both observers agree on. Follow each arrow from prerequisite to proposed next task. Branches can proceed in parallel. Select a measurement to open its bench, or a row group to inspect its evidence.</p><p>OW-08 and OW-09 have passed their local scientific audits on their declared constructions. Public filing remains on hold. <a href="sources/ow08_status">OW-08 decision</a> · <a href="sources/ow09_status">OW-09 decision</a>.</p><div style="overflow:auto"><object style="display:block;width:100%;min-width:900px" type="image/svg+xml" data="planning.svg" aria-label="Planning dependency graph"></object></div><p><a href="planning.svg">Open standalone SVG</a></p>']
    priorities_html = ['<section id="priorities"><h2>Current research priorities</h2><p>Assign the next available worker in this order. Independent branches can run in parallel. <a href="sources/theorem_review">Read the cross-row theorem review</a>.</p><ol>']
    for priority in priorities:
        row = priority["row"]
        priorities_html.append(f'<li id="priority-{row}"><strong>OW-{row:02} · {escape(priority["task"])}</strong><p>{escape(priority["decision"])} <a href="{escape(priority["evidence"], quote=True)}">Evidence behind this priority</a>.</p></li>')
    priorities_html.append('</ol></section>')
    parts[0] = parts[0].replace('<div style="overflow:auto">', ''.join(priorities_html) + '<div style="overflow:auto">')
    parts.append("""<section id="experiments"><h2>What the four experiments settled</h2>
        <p>Each station provides its own clock and compares records on the specified source and instrument.</p>
        <p><strong>OW-20.</strong> Source 0 received about 56.6% of first arrivals from port 25 and 65.0% from port 50. The original near-port gain and the boundary readings predicted the fresh work difference of 0.115 at both stations. <a href="sources/boundary_arrival">Predictions and held measurements</a>.</p>
        <p><strong>OW-22.</strong> After the original link recorded an odd write, the receiver could distinguish an arriving endpoint from a vacancy using two endpoint standards. Tracial standards erased that distinction. <a href="sources/transported_fusion">Joint write, transfer and fusion records</a>.</p>
        <p><strong>OW-26.</strong> Donor losses matched store gains on each retained event. The fixed-volume intervention changed the product of the deposits at the two stores while the summed mean stayed within counting uncertainty. <a href="sources/conditioned_transport">Donor and receiver work records</a>.</p>
        <p><strong>OW-02.</strong> Direct sector and independent SWAP receivers agreed on three spatial relaxation rates on the 18 donors. A terminal phase reader resolved opposite-winding controls and found no rotating phase on the localized releases. <a href="sources/ordinary_dispersion">Local releases and controls</a>.</p>
        </section>""")
    parts.append("""<section id="source"><h2>What produced the readings?</h2>
        <p>For each row, identify the particular preparation or event that produced the records used in its proof.</p>
        <ol><li>Write the observable claim and the exact measurable premise of the finite theorem.</li>
        <li>Specify how to reproduce the preparation, apply the intervention and recognize the relevant trials.</li>
        <li>Specify what each station records, how its instrument is calibrated and how the two records are matched.</li>
        <li>Compare the existing records and controls with the premise on that construction. If a comparison is missing, run that test.</li>
        <li>Record the uncertainty, cite the measurement with the theorem and credit the consequence once every premise holds.</li></ol>
        <p>For OW-08, both the disappearance of the opposite defects and the energy at the matched exterior receiver refer to the same prepared pair events. That comparison is already documented. <a href="sources/ow08_full_packet">OW-08 packet</a></p></section>""")
    for i, (title, first, next_test, bench, rows), _, priority in ordered_branches(priorities):
        if priority:
            next_test = escape(priority["task"])
        evidence = EXPERIMENT_LINKS.get(title, "./#" + bench)
        parts.append(f'<section id="branch-{i}"><h2>{title}</h2><p><a href="{evidence}">{first}</a> → {next_test}. <a href="./#{bench}">Open atlas bench</a>.</p>')
        for number in rows:
            key = f'OW-{number:02}'
            row = grades[key]
            parts.append(f'<details><summary>{key} · {escape(row["status"])} · {escape(row["demonstrated_measurement"]["label"])}</summary><p>{escape(row["note"])} <a href="sources/plan_{key}">Measurement report</a></p></details>')
        parts.append('</section>')
    return ''.join(parts) + '</main></html>'
