# Maintainer proposal format validation

Run from RER:

```sh
python3 openwave/mamenas_visser/particle_submission_delivery/validation/verify_models_proposal.py
```

The validator checks the external maintainer-only proposal and updates `../MODELS_FORMAT_CHECK.json` and the verified hash/application fields in `../PIN_LAYOUT_PROPOSAL.json`. It changes no packet evidence or proposed cell prose.

The upstream source is `openwave-labs/openwave` at `88bc21747808ac6acca23d35e8f2c2372a4906e5`. `UPSTREAM_SOURCE.json` binds the exact official `check_models_md.py`, the original `MODELS.md` Git blob `442b165745c1a8d8a147578e53f7ac8a6cd5351f`, and all45 live Markdown inputs scanned by that pinned linter. The source archive contains those inputs, not an invented checkout. The validator verifies their SHA-256 digests and the original MODELS Git blob hash before using them.

In a temporary directory it applies the proposal patch to the exact original file, requires byte equality with the proposed file, and runs the unchanged official linter against all45 live documents. An independent parser then checks model identity, all31 M10 rows, derived matrix icons and counts, the prescribed score/column/section order, other models' unchanged entries and section bytes, and both actual packet CELL prose paragraphs under the official65-word counter.

This is a formatting and custody check. The complete table replacement, derived-table reorder and historical credit reset are a maintainer-only proposal conditional on a new pin decision. They are not an author-submitted change or an upstream award. Source publication, canonical model briefing integration, release checks and evidence acceptance are separate decisions. Other models move position under the documented ranking, while their cell contents and complete per-model sections remain unchanged.
