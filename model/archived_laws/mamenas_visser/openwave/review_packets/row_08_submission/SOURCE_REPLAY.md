# Clean source replay

SOURCE_VERSION.json binds immutable local source90ac4204bdada0145c3ace0bc8599ff4e0d5845b. source.tar.gz contains the170-file executable and internal theorem closure plus the retained n4_register symlink. Extract outside the working tree. Install model/requirements.txt in a Python3.12 environment and run the seven component modules in CLEAN_SOURCE_REPLAY.json with `python -B -m MODULE --check` from the extracted root. Their existing receipts must remain byte-identical. External Lean dependencies use the recorded lake manifest and toolchain.

CLEAN_SOURCE_REPLAY.json records this clean extraction passing all seven checks. CLEAN_SOURCE_EVALUATION.json records `python -m model evaluate --check` from a separate complete clean Git worktree of that exact commit. The final packet headline is a separate standard-library computation of its copied records. The archive is available locally; anonymous public source retrieval is a later release gate.
