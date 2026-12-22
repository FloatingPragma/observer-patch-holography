"""Protect authored Atlas sections and enforce the structural research hold."""

from dataclasses import replace
from html import escape
from io import BytesIO
from pathlib import Path
import re
from types import SimpleNamespace

import pytest

from model.candidate_laws.mamenas_visser.openwave.observer_atlas import planning
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.checklists import SMART_CLOSURE
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.export_site import apply_route_hold, update_plan
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.planning import (
    PLAN_BEGIN, PLAN_END, page, read_assessments, read_row_titles, submission_readiness,
)
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.roadmaps import SMART_COMPLETED
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.serve import AtlasHandler


@pytest.mark.parametrize("route", ["smart", "showy"])
def test_update_keeps_authored_sections_and_is_repeatable(route):
    openwave = Path(__file__).resolve().parent.parent
    rendered = page(route, read_assessments(openwave), read_row_titles(openwave), static=True)
    # Recreate the original unmarked format, with an independently authored
    # section after the route and a custom menu before it.
    graph = rendered.index('<div class="plan-scroll"')
    legacy = rendered[:rendered.index(PLAN_BEGIN)] + rendered[graph:]
    note = '<section id="observer-readout"><h2>Observer readout</h2></section>'
    legacy = legacy.replace(PLAN_END, note)
    legacy = legacy.replace('<nav aria-label="Atlas pages">', '<nav aria-label="Research routes">')
    legacy = legacy.replace("Archived experiment checklist</h2>", "Previous checklist</h2>")
    updated = update_plan(legacy, rendered, route)
    assert note in updated
    assert '<nav aria-label="Research routes">' in updated
    assert "Previous checklist</h2>" not in updated
    assert updated.count(PLAN_BEGIN) == updated.count(PLAN_END) == 1
    assert update_plan(updated, rendered, route) == updated


def test_smart_puts_deciding_tests_before_supporting_experiments():
    openwave = Path(__file__).resolve().parent.parent
    rendered = page("smart", read_assessments(openwave), read_row_titles(openwave), static=True)
    publication_at = rendered.index('id="publication-ow-08"')
    neutral_publication_at = rendered.index('id="publication-ow-09"')
    deciding_at = rendered.index('id="priorities"')
    supporting_at = rendered.index('id="supporting-experiments"')
    completed_at = rendered.index('id="completed"')
    assert publication_at < neutral_publication_at < deciding_at < supporting_at < completed_at
    for task in SMART_CLOSURE:
        task_at = rendered.index(f'id="{task.key}"')
        if task.completed:
            assert task_at > completed_at
        else:
            assert deciding_at < task_at < supporting_at
    for task in (*SMART_COMPLETED, *(task for task in SMART_CLOSURE if task.completed)):
        control = (
            f'id="check-{task.key}" value="{task.key}" '
            f'aria-describedby="outcome-{task.key}" checked disabled'
        )
        assert control in rendered[completed_at:]


@pytest.mark.parametrize("route", ["smart", "showy"])
def test_held_routes_keep_recorded_checks_and_disable_pending_work(route):
    openwave = Path(__file__).resolve().parent.parent
    rendered = page(route, read_assessments(openwave), read_row_titles(openwave), static=True)
    assert rendered.index('class="plan-hold"') < rendered.index('id="checklist"')
    assert '<a href="structural.html">Review the Structural gates</a>' in rendered
    assert 'data-held="true"' in rendered
    inputs = re.findall(r'<input type="checkbox"[^>]*>', rendered)
    assert inputs and all(" disabled>" in tag for tag in inputs)
    assert any(" checked disabled>" in tag for tag in inputs)
    assert any(" checked " not in tag for tag in inputs)
    assert 'dataset.held !== "false"' in rendered
    assert "Next experiments</h2>" not in rendered
    assert "Start here · photon and electron" not in rendered


def test_structural_shows_review_dependencies_stops_and_evidence():
    rendered = page("structural", {}, {}, static=True)
    assert '<title>Structural · Observer Patch Holography</title>' in rendered
    assert '<link rel="stylesheet" href="atlas-theme.css">' in rendered
    assert planning.OBSERVER_METHOD in rendered
    assert rendered.index('aria-current="page">Structural</a>') < rendered.index('href="index.html">Smart</a>')
    assert "Pass condition" in rendered and "Stop condition" in rendered
    assert '<a href="#construction">Freeze the construction and observer records</a>' in rendered
    assert '<li id="repair">' in rendered and '>Blocked</span>' in rendered
    assert '>Unresolved</span>' in rendered and "Passed review" not in rendered
    assert planning.GITHUB_SOURCE + "AGENTS.md#closing-a-physical-premise" in rendered
    assert '<a href="#gates">Premise checklist</a>' in rendered
    assert update_plan(rendered, rendered, "structural") == rendered


def test_structural_programme_shows_a_scoped_work_sequence_and_variant_controls():
    rendered = page("structural", {}, {}, static=True)
    assert rendered.index('class="structural-intro"') < rendered.index('id="gates"') < rendered.index('id="programme"')
    assert '<a href="#programme">Work programme</a>' in rendered
    programme = rendered[rendered.index('id="programme"'):rendered.index(PLAN_END)]
    assert programme.count('<th scope="row">') == 2
    assert programme.count('<th scope="col">') == 3
    assert programme.count("<td>") == len(planning.VARIANTS) == 4
    for key, _, _, status in planning.VARIANTS:
        assert f'<strong>{escape(key)}</strong><p>{escape(status)}</p>' in programme
    assert "plan-grade" not in programme and "<input" not in programme
    assert not re.search(r">\s*(adopted|completed|passed review)\s*<", programme, re.IGNORECASE)
    assert "Smart and Showy are on hold" in rendered
    assert "oph_approach_audit" not in rendered.lower() and "/Users/" not in rendered
    refreshed = update_plan(rendered, rendered, "structural")
    assert refreshed == rendered


def test_structural_premise_checks_are_scoped_and_read_only():
    rendered = planning.structural_plan()
    assert set(planning.STRUCTURAL_CHECKS) == {gate.key for gate in planning.STRUCTURAL_GATES}
    repository = Path(__file__).resolve().parents[5]
    seen = set()
    for checks in planning.STRUCTURAL_CHECKS.values():
        assert checks
        for check in checks:
            assert check.key not in seen and check.scope and check.reason
            seen.add(check.key)
            assert check.status in planning.PREMISE_STATUSES
            start = rendered.index(f'<li id="premise-{check.key}"')
            block = rendered[start:rendered.index("</li>", start)]
            control = re.search(r'<input type="checkbox"[^>]*>', block)[0]
            assert " disabled" in control
            assert (" checked" in control) == (check.status == "verified")
            assert escape(check.scope) in block and escape(check.reason) in block
            if check.status == "verified":
                assert check.sources
            for label, source in check.sources:
                href = planning.structural_evidence_url(source)
                assert href and f'<a href="{escape(href, quote=True)}">{escape(label)}</a>' in block
                if href.startswith(planning.GITHUB_SOURCE):
                    assert (repository / source.partition("#")[0]).is_file(), source
    assert not re.search(r'id="checklist"', rendered)
    assert "Passed review" not in rendered


def test_structural_packages_have_actions_and_resolvable_predecessors():
    programme = planning.programme_plan()
    gates = {gate.key for gate in planning.STRUCTURAL_GATES}
    repository = Path(__file__).resolve().parents[5]
    seen = set()
    for package in planning.WORK_PACKAGES:
        assert package.key not in seen and set(package.after) <= seen
        assert package.gates and set(package.gates) <= gates
        seen.add(package.key)
        start = programme.index(f'<li id="package-{package.key}"><details')
        end = programme.index('</details></li>', start)
        block = programme[start:end]
        for text in (package.title, package.size, package.method, package.pass_criterion,
                     package.stop_criterion, package.deliverable):
            assert text.strip() and escape(text) in block
        for key in package.after:
            assert f'href="#package-{key}"' in block
        for key in package.gates:
            assert f'href="#{key}"' in block
        for label, source in package.sources:
            url = planning.structural_evidence_url(source)
            assert url and f'<a href="{escape(url, quote=True)}">{escape(label)}</a>' in block
            if url.startswith(planning.GITHUB_SOURCE):
                assert (repository / source.partition("#")[0]).is_file(), source
    assert seen


def test_structural_source_links_allow_arxiv_and_repository_paths():
    assert planning.structural_evidence_url("https://arxiv.org/abs/1711.00515") == "https://arxiv.org/abs/1711.00515"
    assert planning.structural_evidence_url("AGENTS.md#closing-a-physical-premise") == (
        planning.GITHUB_SOURCE + "AGENTS.md#closing-a-physical-premise"
    )
    local = "../reverse-engineering-reality/"
    assert local + "AGENTS.md#closing-a-physical-premise" in page(
        "structural", {}, {}, static=True, evidence_base=local
    )
    for invalid in ("../private-audit.md", "/tmp/private-audit.md", "https://example.com/abs/1711.00515",
                    "http://arxiv.org/abs/1711.00515", "https://arxiv.org@example.com/abs/1711.00515"):
        assert not planning.structural_evidence_url(invalid)


def test_unknown_gate_status_and_unresolved_dependencies_fail_closed(monkeypatch):
    construction, repair, *_ = planning.STRUCTURAL_GATES
    monkeypatch.setattr(planning, "STRUCTURAL_GATES",
                        (replace(construction, status="unknown"), replace(repair, status="passed")))
    rendered = planning.structural_plan()
    assert rendered.count(">Unresolved</span>") == 2
    assert "Passed review" not in rendered
    monkeypatch.setattr(planning, "STRUCTURAL_GATES",
                        (replace(construction, status="passed"), replace(repair, status="passed")))
    assert planning.structural_plan().count(">Passed review</span>") == 2
    assert "Smart and Showy are on hold" in planning.research_hold(static=False, on_structural=True)


def test_scope_review_can_consider_a_blocked_gate(monkeypatch):
    construction, repair, *_, review = planning.STRUCTURAL_GATES
    monkeypatch.setattr(planning, "STRUCTURAL_GATES",
                        (construction, repair, replace(review, after=("construction", "repair"), status="passed")))
    rendered = planning.structural_plan()
    assert ">Blocked</span>" in rendered and ">Passed review</span>" in rendered
    assert "Smart and Showy are on hold" in planning.research_hold(static=False, on_structural=True)


def test_hold_only_updates_controls_without_regenerating_evidence():
    archived_evidence = '<section id="observer-readout"><p>Recorded and independently authored.</p></section>'
    older = f'''<html><head><style>.authored {{ color: blue }}</style></head><body>
<header><nav aria-label="Atlas pages"><a href="showy.html">Showy</a><a href="sphere.html">Sphere</a></nav></header>
<nav aria-label="Page"><a href="#next-experiments">Next experiments</a><a href="#checklist">Checklist</a></nav>
<section id="next-experiments"><h2>Next experiments</h2><p>Run an additional test.</p></section>
<div class="plan-scroll"><svg></svg></div>
<section id="checklist" data-route="showy"><h2>Experiment checklist</h2>
<h3>Start here · photon and electron</h3>
<input type="checkbox" id="pending"><input type="checkbox" id="recorded" checked disabled>
</section>{archived_evidence}
<script>const checklist = document.querySelector("#checklist");</script></body></html>'''
    updated = apply_route_hold(older, "showy")
    assert archived_evidence in updated
    assert ".authored { color: blue }" in updated
    assert '<a href="structural.html">Structural</a><a href="showy.html">Showy</a>' in updated
    assert '<input type="checkbox" id="recorded" checked disabled>' in updated
    assert '<input type="checkbox" id="pending" disabled>' in updated
    assert "Run an additional test." not in updated
    assert updated.count("atlas-planning-script") == 1
    assert "Archived experiment dependencies" in updated
    assert apply_route_hold(updated, "showy") == updated


@pytest.mark.parametrize(("path", "expected_status", "marker"), [
    ("/planning", 200, "Structural research route"),
    ("/planning/", 200, "Structural research route"),
    ("/planning/structural", 200, "Structural research route"),
    ("/planning/smart", 200, "OpenWave research archive"),
    ("/planning/showy", 200, "Particle-spectrum research archive"),
    ("/planning.svg", 200, "Smart dependency graph"),
    ("/planning/structural.svg", 404, ""),
    ("/planning/unknown", 404, ""),
    ("/atlas-theme.css", 200, ".atlas-masthead"),
])
def test_loopback_route_dispatch(path, expected_status, marker):
    statuses = []
    request = SimpleNamespace(path=path, wfile=BytesIO(), send_response=statuses.append,
                              send_error=statuses.append, send_header=lambda *_: None, end_headers=lambda: None)
    AtlasHandler.serve(request, True)
    assert statuses == [expected_status]
    assert marker in request.wfile.getvalue().decode()


def test_submission_evidence_links_resolve_for_local_and_static_routes():
    from model.candidate_laws.mamenas_visser.openwave.observer_atlas.serve import RER, SOURCES

    openwave = Path(__file__).resolve().parent.parent
    grades = read_assessments(openwave)
    local = submission_readiness(grades)
    exported = submission_readiness(grades, static=True)
    for key in ("ow08_fixed_receiver", "repair_fixed_points"):
        path = SOURCES[key][1]
        assert path.is_file()
        assert f'href="/sources/{key}"' in local
        expected = "https://github.com/FloatingPragma/observer-patch-holography/blob/main/" + path.relative_to(RER).as_posix()
        assert f'href="{expected}"' in exported
    assert 'href="/sources/' not in exported
    assert SOURCES["ow08_status"][1] == openwave / "submission_readiness/REVIEW.md"
