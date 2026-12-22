"""Duet. One local work comparison determines readiness and phase."""

if __name__ == "model.archived_laws.duet":
    # Historical readers import the original path. Relative imports from the
    # archive must construct the very same Opportunity dataclass for equality.
    import sys

    from model.candidate_laws.duet import candidate

    sys.modules[__name__ + ".candidate"] = candidate
