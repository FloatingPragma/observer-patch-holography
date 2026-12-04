"""Replay the published Row 8 readings in the repository's model test suite."""

import pytest

from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_08 import (
    balanced_collision, contact_survey, incoming_collision, native_channel, radiative_readout,
)


@pytest.mark.parametrize(("experiment", "filename"), [
    (balanced_collision, "balanced-collision.json"),
    (contact_survey, "contact-survey.json"),
    (incoming_collision, "incoming-collision.json"),
    (native_channel, "native-channel.json"),
    (radiative_readout, "radiative-readout.json"),
])
def test_deposited_readings(experiment, filename):
    assert matches(contact_survey.HERE / filename, experiment.report())
