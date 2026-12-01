"""Premise declarations for the archived reciprocal-grant preparation."""

SPEC = "SPEC.md"
REPLAY = "replay/joined_run.cpp"
ARCHIVE = "../../../docs/research/LSS202_DATA.md#joined-law"
AUDIT = "level13_audit.json"

PREMISES = {
    "PR-01": {
        "status": "partial",
        "note": (
            "Both observers must vote for the same gateway before service. Grants in a fixed "
            "round have disjoint owners, so permuting those deliveries preserves the public "
            "records. Each strict repair lowers the sum of squared loads by two. "
            "Joinability of competing repairs across rounds or interleaved transfers remains open."
        ),
        "evidence": [SPEC, REPLAY, ARCHIVE, AUDIT],
    },
    "PR-02": {
        "status": "partial",
        "note": (
            "The two sharp endpoint loads distinguish receipt orientations. Observers recover "
            "the typed outcome by comparing that reading with their earlier completion record "
            "on the same gateway. "
            "The archive checks these local records through the declared cuts. A complete shared "
            "algebra for wider histories and refinements remains open."
        ),
        "evidence": [SPEC, ARCHIVE, AUDIT],
    },
    "PR-44": {
        "status": "partial",
        "note": (
            "Each grant uses two observers and their declared port and seam registers. "
            "Whole-stock swaps carry the enrolled stock and its correlations across the physical "
            "gateway. The cut-by-cut dependence bound uses the supplied bookings and readout menu."
        ),
        "evidence": [SPEC, REPLAY, ARCHIVE],
    },
}

# The joint tests need a common process with additional clock, matter and current evidence.
JOINT = {}
