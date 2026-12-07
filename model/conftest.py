"""Collect each law once and keep local scratch checkouts out of its test suite."""

collect_ignore = [
    "candidate_laws/n4_register",
    # Ignored working copies of other repositories include unrelated test suites.
    "candidate_laws/reciprocal_seam/openwave/flux_settling_20261203/temp",
    "experiments/n4_register",
    "experiments/n4_register_defect_catalogue",
    "experiments/mamenas_visser_family_measurements/observer_metrology",
]
