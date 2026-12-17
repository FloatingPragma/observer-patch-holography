# OW-30 · Local repository and packet checks

17 December 2026. Repository checks on the ten-assessment revision in [source inputs](SOURCE_INPUTS.json). Packet checks used CPython 3.12.6 in a fresh temporary directory with isolated imports. They apply to this retrospective packet.

```text
$ python -m model evaluate --check
evaluation files are current

$ python tools/check_private_links.py
private links: 0 file(s)

$ python tools/check_docs_policy.py
docs policy OK: 21 files, 0 known violation(s) exempted

$ python -B -m pytest -q -W error -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/openwave
.............................................................            [100%]
61 passed in 30.60s

$ python -I -B headline.py
Two byte-identical runs. Standard output SHA-256 matches RECEIPT.json.
3c277c631d3d985b8694817353fdb5f4bddd3c55d79d84d05da665fdb30c8556

$ python -I -B test_headline.py
.....
----------------------------------------------------------------------
Ran 5 tests in 1.067s

OK
```

Run `python -I -B verify_manifest.py` beside the replay to check the final file set. Recheck the exact outgoing version before filing.
