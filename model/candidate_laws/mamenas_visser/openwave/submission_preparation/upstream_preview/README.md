# Local OpenWave layout preview

The two patches apply, in order, to OpenWave `88bc21747808ac6acca23d35e8f2c2372a4906e5`. They were prepared and applied in isolated local Git checkouts. They allocate no upstream task, propose no pin move and change no matrix cell. The scratch rendering uses **M10.5**, the first available task number on that frozen roadmap, so that the maintainers’ own layout checks can run. The actual upstream roadmap has tasks only through M10.4. A later filing would need an available identifier and a fresh, authorized version.

1. [Local registration preview](01-task.patch) adds a backlog entry and a task containing the already-known results, the inputs and the scope of each reproduction.
2. [Local evidence preview](02-reproductions.patch) adds four short methods, four withheld cell drafts, the standard-library headless scripts with their compact data, and four corresponding reproduction receipts. The script directories keep the authors’ original file names and bytes. Large historical evidence is in the scientific Git bundle.

From a clean local OpenWave checkout at the stated head, use `git apply --check` and then `git apply` on the first patch. Repeat for the second. The four runnable entries are `openwave/xperiments/m10_oph/research/scripts/m10_5_owNN/headline.py`, with NN set to 19, 26, 27 or 28. Use `python3 -B` to run a chosen file. The verification receipt lists the resulting Git trees, both patch digests, official linter results and the independent application check. [Preview receipt](VERIFICATION.json) · [Unsent cover and row PR texts](../COVER.md)

The preview retains local research source paths for evidence absent from the public base. A future outgoing version requires replacing those paths with published immutable sources and repeating the external review on the resulting diff. A local reproduction of a known number cannot serve as public pre-result registration.
