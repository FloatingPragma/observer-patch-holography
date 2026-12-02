"""Premises for Reciprocal Seam v3 and the coupled observation interface it executes."""

SPEC = "SPEC.md"
FINDINGS = "FINDINGS.md"
REPLAY = "coupled/coupled_run.cpp"

PREMISES = {
    "PR-01": {
        "status": "fulfilled",
        "note": "On a fixed native primary preparation, v3 preserves the enrolled graph and sharp source readings. Every accepted local comparison appends an immutable, port-attributed version or a closure seal. A finite count of remaining versions and seals strictly decreases, concurrent appends commute with identical supplier records, and an unfinished component has an enabled update. Consistency is exactly complete, sealed component knowledge. These witnesses discharge the consensus theorem on the full classical journals from a fixed primary cut.",
        "evidence": [SPEC, "experiments/causal_order/VERSIONED_REPAIR.md", "experiments/causal_order/versioned_peaks_results.json", "v3/engine.py", "v3/runs/manifest.json"],
    },
    "PR-02": {
        "status": "partial",
        "note": "Typed reciprocal receipts, native port addresses and terminal binary effects have operational readbacks. Incompatible destructive detector settings use distinct preparations. A complete local public algebra with natural restrictions on every refined history is a wider premise.",
        "evidence": [SPEC, "coupled/row_schema.json", FINDINGS],
    },
    "PR-11": {
        "status": "fulfilled",
        "note": "The cell classification imports the compact reductive splitting, compact connected exponential map and compact-simple dimension list specified by the gauge paper. On the declared block action there is also a direct identification by trace and dimension.",
        "evidence": ["../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex", "coupled/gauge/atomic-rechart.json", FINDINGS],
    },
    "PR-44": {
        "status": "partial",
        "note": "The paired code or formed stock, its matched reference, and each authorized comparison have explicit finite supports. Cross-end readbacks and protected partner custody were audited. Wider local-operation and refinement menus require further attachment.",
        "evidence": [SPEC, REPLAY, FINDINGS],
    },
}

JOINT = {}
