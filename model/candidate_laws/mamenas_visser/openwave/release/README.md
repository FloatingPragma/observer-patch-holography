# Mamenas–Visser OpenWave release preparation

**The owner has selected Mamenas–Visser to replace Interval Echo.** The proposed source is frozen at `2ce7905b302b3aa413e95aabb8b6e3c838082e41` in the local tag `mamenas-visser-openwave-rc-2ce7905b302b`. The upstream draft proposes this pin and registers a new stability experiment. All 31 historical full-credit requests are on **HOLD**. Row 4 is the one locally demonstrated OpenWave criterion. Fifteen rows are partial and fifteen are open. The four demonstrated local patch criteria have their own finite domains. [Pin declaration and ancestry](PIN.md) · [All 31 published tests against the evidence](CLAUSES.md) · [Four independently audited patch closures](PATCH_REVIEW.md)

As of 29 November 2026 the public M10 pin is Interval Echo `09f062f77f7f540f2783f128ae6314c5d8b818ea`. Its row 4 is partial and its other thirty cells are untested. The upstream base used here is `88bc21747808ac6acca23d35e8f2c2372a4906e5`. The owner authorized local preparation. Publication of the source, the PR and a maintainer decision remain pending. [Official M10.4 decision](https://github.com/openwave-labs/openwave/pull/754) · [Platform criteria and marks](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#oph-m10)

## What the stability proof establishes

On every finite shared booking history the prepared port gives a two-copy SWAP-plus probability of **1**. Each other port gives **2/3**. The model allows alternative outcomes. Full endpoint exchange preserves a moving polarization, yet it finished at the launch port in only **3 of 60** recorded orientations in one simulated lab and **5 of 60** in the other. The native receiver recovered the launch port in every orientation. The independently derived bounds and altered-law results establish the finite claim on this apparatus. [Method and controls](row_04/METHOD_NOTE.md) · [Signed independent scientific audit](row_04/INDEPENDENT_REVIEW.md)

The spectroscopy donor was published with an independent purpose. The first public product-endpoint implementation and the original persistence pilot appeared together. The later Choi experiment establishes what that implementation does, while the earlier source record leaves its selection history unresolved. The historical held run also lacks advance public registration. The prepared new observation tests what two port observers read if their booking histories differ. Its development cases are disclosed, and its held seeds remain unopened. [Completed §10 checklist](row_04/CHECKLIST.md) · [Prospective terms](row_04/PREREG.json) · [Independent design review](row_04/HISTORY_DESIGN_REVIEW.md)

## Three additional row experiments

| Row | New result and remaining criterion |
| --- | --- |
| [9 · Neutral decay products](../row_09/recapture/README.md) | On the supplied conserving vertex, either of two new calorimeters can absorb the same emitted gap. On L13 their combined chance is 7.34225% per original launch. After a full-gap capture the second probe cannot take another. Replacing the reservoir by vacuum removes all captures. Individual zero charge and low rest mass remain unresolved. **Partial.** |
| [22 · Confinement](../row_22/gauss_link/README.md) | Conditioned on arrival at each of four separations, the moving tag retains unit colour fidelity with home. The vacated material gives 1/9. Supplying a compensating link reverses those readings. This rules out the tested trail as the source of the required Gauss link. The static linear potential and physical tension remain open. **Open.** |
| [30 · Matter waves](../row_30/retained_cycle/README.md) | A localized pulse reaches neighbouring dimers with probability 1/8 per start. Its native temporal correlation has multiplier cos²(q/2). The two-time interference test rejects an undamped single-frequency interpretation at both nonzero windings tested. The separately translated guide still realizes its conditional finite shell. **Partial.** |

## Release files

| File | Use |
| --- | --- |
| [Three-file upstream diff](upstream.patch) and [draft PR text](PR_BODY.md) | Nominate the exact source and register the new observation under M10.5 on the audited base. The draft includes no cell change or retrospective registration. |
| [Signed outgoing review](OUTGOING_REVIEW.md) and [machine-readable verification](VERIFICATION.json) | Review the bound source, exact diff and wording, primary replays, numerical failures and upstream linters. |
| [Compact historical replay](row04-replay.zip) | Extract the 32-file archive into an empty directory. Its 148,123 bytes include the raw banks, native operators and a standard-library headline. A full historical replay is also available with the documented numerical dependencies. [Reproduction commands](row_04/README.md) |
| [Complete author source bundle](mamenas-visser-source.bundle) | Recover the tagged candidate and its law-specific research in a repository containing the published RER base `6bf94c39e82f255cdcab6e01a8593a3ba70c69d3`. The source bundle stays with the author. The upstream reviewers’ change is the small diff above. |
| [SHA-256 manifest](MANIFEST.sha256) | Check all release files in this directory, including both archives and the signed reviews. The historical input files also have their own [source manifest](row_04/SOURCE.sha256). |

From this release directory, verify the package and inspect the headline with Python's standard library.

~~~sh
LC_ALL=C shasum -a 256 -c MANIFEST.sha256
work=$(mktemp -d)
python3 -m zipfile -e row04-replay.zip "$work"
(cd "$work" && python3 openwave/mamenas_visser/row_04/headline.py)
~~~

On an RER checkout containing the public base, the source bundle exposes the exact local tag and its publication-layout files.

~~~sh
packet="$PWD/model/candidate_laws/mamenas_visser/openwave/release/mamenas-visser-source.bundle"
git bundle verify "$packet"
git fetch "$packet" refs/tags/mamenas-visser-openwave-rc-2ce7905b302b:refs/tags/mamenas-visser-openwave-rc-2ce7905b302b
git show 2ce7905b302b3aa413e95aabb8b6e3c838082e41:openwave/mamenas_visser/row_04/README.md
~~~

The separate local audit tag `mamenas-visser-openwave-handoff-2ce7905b302b` preserves the finished checklist, reviewer reports, release text and distribution files under this directory. The nominated scientific source stays bound to its own tag.

The source snapshot recorded each study on its own instrument. The archive covers the historical stability replay, while the full source carries the other candidate rows. Some independent historical sphere and cosmology acquisitions have external-data requirements described in their respective studies. The outgoing draft links to the nominated commit. Anonymous access to those candidate links belongs to the coordinated source-release step. [Candidate research index](../PREMISES.md) · [Law-local electron results](../ELECTRON_ROWS.md)
