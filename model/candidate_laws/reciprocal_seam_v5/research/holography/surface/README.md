# Moving into the bulk from surface records

Each observer keeps its records on a surface and reads a volume from them. These files hold three finite pieces of that reading. Each piece starts from numbers an observer can record and proves what they determine.

| File | Records it starts from | What it proves |
|---|---|---|
| [RailRadial.lean](RailRadial.lean) | The returns measured at one end of a chain of $n$ coupled layers, through order $2n-1$ | `recover`: two chains of the same depth with the same returns have the same diagonal and the same squared coupling at every layer. `readings`: three calibrated angular returns fix two geometric contrasts and predict the quadrupole $w=3v-2u$ |
| [JointTime.lean](JointTime.lean) | Three consecutive marks of two clocks | `chord`, `sign`: the proper-time addition rule of constant curvature, and a positive curvature when the outer interval is longer than the sum of the inner ones. `logSlope`: an inequality on two measured stretch ratios that forces the logarithmic rate to grow. `gain`: a change of gain at every station can hide a change of lapse |
| [NormalTranslation.lean](NormalTranslation.lean) | Two calibrated readings built from the surface field, one even and one odd in depth | `covariance`: their correlations depend only on the difference $z-w$ of two depths. `null`: the momentum read along depth completes the null relation $x^2+y^2+q^2=e^2$ of four dimensions. `rate`: one calibration fixes the return coefficient |

**Numerical check.** [normal_translation.py](normal_translation.py) averages the surface frequencies of two and four independent planar waves at eight separations and compares the result with the translated reading in three dimensions. With 262,144 samples in each branch the largest error is 0.00015. With the even reading alone it stays at 0.346, so the second reading is required. The [receipt](normal_translation.json) holds both independent sample sets.

**Premises that stay open.** The regular limit of a patch, the smearing in spacetime, the mixing rule and the independence of many copies are hypotheses of the translation. The analytic interpolation between marks and the calibration of the clocks are hypotheses of the clock statements. The records of the law have to supply them.

## Replay

From the repository root:

```bash
python -m pytest -q model/candidate_laws/reciprocal_seam_v5/research/holography/surface
d=model/candidate_laws/reciprocal_seam_v5/research/holography/surface
for file in RailRadial JointTime NormalTranslation; do
  (cd Lean && lake env lean -DwarningAsError=true "../$d/$file.lean")
done
```

[Law](../../../SPEC.md) · [What follows from the surface](../README.md) · [Observer coordinates](../receivers/README.md)
