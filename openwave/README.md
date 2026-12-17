# OpenWave submission packages

[OpenWave](https://github.com/openwave-labs/openwave) compares models of matter on 31 tests of what
a model must reproduce. Four results of the reciprocal seam law are packaged here in the form the
benchmark asks for. Each package is a draft pull request with its own data, a replay that needs
only Python and the limits of the result.

**All four are on hold. None has been filed, and the marks below are our own forecasts.** Only the
OpenWave maintainers award marks. Their
[published column for OPH](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#oph-m10)
scores a different repair law.

| Row and draft | What the records show | Still open | Our reading | Forecast |
| --- | --- | --- | --- | --- |
| [4 · Particle stability](4/v5/PR.md) | A shared charge returns the same interference at every second visit, on 352 pairs | Whether it stays together while moving through its surroundings | Demonstrated | ✅ |
| [13 · Three-quark binding](13/v5/PR.md) | Three signals between neighbours last together below the tested cost of splitting them | What the constituents are, and the physical cost of breaking them apart | Partial | ⚠️ |
| [14 · Charge inside a neutral body](14/v5/PR.md) | Seven receivers agree on a positive centre with two negative shells around it | The outer rim is positive, and the order of the masses is not decided | Partial | ⚠️ |
| [30 · Matter waves](30/v5/PR.md) | One receiver resolves how the frequency of a short wave depends on its length | The wave beyond the finite guide it was prepared in | Partial | ⚠️ |

To check a package offline, for example row 14:

```sh
python3 -I -B openwave/14/v5/verify_manifest.py
python3 -I -B openwave/14/v5/test_headline.py
```

The [work on the other rows](../model/candidate_laws/reciprocal_seam_v5/openwave/README.md) lies with
the law, and its [scorecard](../model/candidate_laws/reciprocal_seam_v5/SCORECARD.md) lists where every
row stands. [Submission guidelines](../docs/OPENWAVE_SUBMISSION_GUIDELINES.md)
