"""The stored detector tables follow from the cell geometry and the registered chart words."""

import numpy as np

from . import archive, make_tables


def test_tables_follow_from_the_cell():
    arrays, report = make_tables.build()
    stored = archive.table()
    for name in make_tables.LAYOUT:
        if arrays[name].dtype.kind == "u":
            assert np.array_equal(arrays[name], stored[name]), name
        else:
            np.testing.assert_allclose(arrays[name], stored[name], atol=1e-12, rtol=0)
    contract = archive.contract()
    for name, value in report.items():
        if name != "maximum_absolute_chart_covariance_error":
            assert contract[name] == value, name
