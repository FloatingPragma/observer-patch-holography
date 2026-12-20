# Can two opening readings stay distinct through a turn?

**2a · Observer measurements.** Homes 0 and 319 compare the
first opening differences with the real parts of the triplet
and doublet loop reports. Can each recover two independent
responses, and can a fixed choice of two channels remove all
cross response? The [paper's two readings](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1147-L1314)
motivate the comparison. The final law has not been found.

## 1 · Preparation

Use the unaltered standalone Collider at
`5e1371f8276a9b01989c3dbc855c178da660f31d`. Run Unison Spindle
and Loom to settlement on each Level 2 seed 1890093 through
2273093 in steps of 1000. Require both deliveries, the common
repairs and the same field reports for each pair. The two
hands differ. Count each shared field once. Keep the first
eight active reports. Record every shorter preparation and
omit it from the eight-report comparison. Use only origin
report order, with the first report at lag zero.

The [local clock panel](../registration/LOCAL_TURN.md) informed
the choice of instrument and lags. On that pilot both responses
look strongest at lags zero and one and the relative weights
change over the next six openings. Inspect all measured matrices.

## 2a · Fixed comparisons

For a corner with m incident contacts, take the signed sum of
the m first differences, divided by the square root of 12m.
Use the orientation of the measured circuit. Call it x. Take
the two unit-variance Wick powers

    A = (x² − 1) / √2
    B = (x⁴ − 6x² + 3) / √24.

Subtract each corner's mean across preparations. Stack the two
columns over preparations and corners. Take an orthonormal basis
Q for their span. At each lag t project the two real readings
onto Q and divide by their detector standard deviation √3.
This gives a two by two matrix R(t). Treat a deficient input
rank as unresolved.

* At lags 0, 1 and 5 separately, and for the sum of lags 3
  through 7 divided by √5, test whether the projected mean
  has rank at most one. Use the smaller squared singular value
  against a chi-square upper tail with two degrees of freedom.
* Ask if every projected mean lies in one fixed two-dimensional
  matrix space. Stack the eight flattened matrices as rows.
  Sum the two smallest squared singular values. Use the
  chi-square upper tail with twelve degrees of freedom.
* Check the first matrix against the projections of the actual
  port products from the initial contrasts, including the
  full background. Use the squared residual against four
  chi-square degrees of freedom.
* For a control using different contacts, replace A and B at
  each target by their averages over rings at exactly two
  corner steps. Repeat the rank test for the sum at lags 3–7.
  Also check all four projected coordinates at lag zero
  against the complete first-product prediction with the
  four-degree test. Only the test of the product prediction
  uses the disclosed background.

Use 0.001 per comparison. The eight checks together cost at
most 0.008 under the specified conditional detector laws. A
failed first-product check suspends interpretation of the
corresponding rank tests. The last two tests measure a spatial
association. Overlap between different sources, the later
transfers and shared history could also explain it.

## What survives at fixed charge history?

Keep the signs and every load fixed. Under a response depending
only on the signs, contacts and loads, independently redrawing
all first magnitudes as absolute standard normals is exchangeable
with the actual magnitudes. Use 1,999 redraws with NumPy
default_rng(51973). Draw all contacts in preparation order and
within each in address order. Compare the squared Frobenius norm
of the projected sum at lags 3–7, both locally and at two steps.
Include the original, count ties against detection and require
an upper tail at most 0.001 for each. These controls test for
some information about magnitudes. The two real responses
need not carry the same information. No redraw supplies a
simulated outcome.

## 2b · Scope

This is a finite comparison on the chosen initial settings.
An unknown, constant, invertible change at either instrument
is allowed in the matrix-space test. It concerns a pair of
linear responses to these two inputs. The measured rank alone
does not identify two physical fields. A failure of this fixed
description leaves a different instrument, additional modes,
a different preparation and a long-history limit open. No
ruler or physical time interval is supplied.
