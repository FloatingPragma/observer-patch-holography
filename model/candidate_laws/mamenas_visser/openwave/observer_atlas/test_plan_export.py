"""Protect the authored Atlas sections when the two research routes change."""

from pathlib import Path

import pytest

from model.candidate_laws.mamenas_visser.openwave.observer_atlas.export_site import update_plan
from model.candidate_laws.mamenas_visser.openwave.observer_atlas.planning import (
    PLAN_BEGIN, PLAN_END, page, read_assessments, read_row_titles,
)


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
    legacy = legacy.replace('<nav aria-label="Routes">', '<nav aria-label="Atlas pages">')
    legacy = legacy.replace("Experiment checklist</h2>", "Previous checklist</h2>")
    updated = update_plan(legacy, rendered, route)
    assert note in updated
    assert '<nav aria-label="Atlas pages">' in updated
    assert "Previous checklist</h2>" not in updated
    assert updated.count(PLAN_BEGIN) == updated.count(PLAN_END) == 1
    assert update_plan(updated, rendered, route) == updated
