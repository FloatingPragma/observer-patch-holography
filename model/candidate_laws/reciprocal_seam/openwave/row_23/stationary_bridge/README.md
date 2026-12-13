# One charged transition predicts the price of a second visitor

**Two visitors measure a scale-dependent electric interaction across a
stationary contact.** On the 100–103 contact the gain rises from
0.997690 to 0.999575 as the inverse rise time increases from 0.5 to 3
per cycle. The location records of a third charge predict where half
of its effect disappears. Keeping the opening fixed and changing the
cadence moves one held price across that threshold. With the inverse
operation off, the same two visitors measure unit gain at every rate.

[Design](DESIGN.md) · [Price and charge records](records.json) · [Results](comparison.json) · [Derivation and uncertainty](PROOF.md) · [Finite algebra](Clock.lean)

## What is active

Use the complete Level 3 chart of release
`20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256
`3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`.
These are calculated follow-up comparisons. The archive fixes two
strict births which separate two spare leaves from two distinct
outside neighbours. A bridge cannot carry a circulating field. All
face steps continue, so there is no parked-field approximation.
On this bridge the electric reading totals the three owners' charges
on the small side.

| Contact, small side first | Writer → inner seat | Reader → inner seat | Initial stock on small end |
|---|---|---|---|
| 100–103 | 101 → 120 | 102 → 152 | double |
| 726–1049 | 1051 → 727 | 1054 → 732 | vacancy |

A full native birth supplies the charge alternatives and both private
coins. A booked [c1 inverse](../../../SPEC.md#declared-construction)
acts at the same contact every one or twelve local records. This is
the coherent blank-to-strict exchange used in the
[three-pair test](../pair_response/README.md). No location is copied
during the comparison. A three-age mixture makes the **electric**
response stationary. The charge phase and both visitors' prices are
checked again seven cycles later. The controller, retained collar,
c2–c6, stationarity preparation, continuing records and balanced outside
stocks are supplied. Each pulse requires fresh copies. Neither the
schedule nor the probe prices occur in the archive.

The writer exchanges a colour or a negative single with its vacant
inner seat for one record. It restores the seats before the next
echo. The reader independently measures the price of crossing this
same seam. The two visitors use separate access links. Count the
specified bridge exchange only. The clock, staging and return costs
are separate. The direct simultaneous price change sets the unit.
Keeping both writer charges separates the linear response from the
effect of a finite pulse. No varying fractional charge is installed.

## Predicting a change of scale

The probe scale s is the inverse rise time of the incident comparison,
read in cycles. One cycle takes the specified number of local records.
Each of 96 earlier writer visits carries weight exp(−sk) at age k.
The immediate visit retains weight one. These are linear combinations
of independently measured prices. Equivalently one can randomize the
time of a single visit with those weights and normalize by its
immediate probability. The same result follows from the stationary
susceptibility before choosing these weights. No half point enters
the drive.

A different set of copies reads the charge position after one cycle
and after a broad spread of waits. This gives the one-step displacement
speed v and the rms radius R of the active line, in units of the same
endpoint separation. Every other transition is electrically dark
on that contact. The prediction for the scale that retains half the
induced price is **2 asinh(v/(2R))**. The clock difference, rather
than its continuum approximation, matters here. No measured visitor
price is used to set this threshold.

| Inner reader stock at 100–103 | Records per cycle | R in links | Charged line, radians per cycle | Predicted half scale | Fraction retained at s = 1.75 |
|---|---:|---:|---:|---:|---:|
| vacancy | 1 | .433107 | 3.099935 | 1.762440 | .504 |
| vacancy | 12 | .446017 | 2.657453 | 1.721212 | .489724 |
| colour | 12 | .434510 | 2.975506 | 1.757869 | .502791 |
| negative single | 12 | .499584 | 2.097286 | 1.567890 | .433411 |

With the negative single inside, at s = 1.65 the fraction is .469236.
Using the vacant-seat radius predicts .525883. Replacing the native
action 18 by 36 yields .509831 in this changed-law control. The
writer pulse and undriven calibration both change. This latter check
was added after seeing the two native signs. Changing the phase of
the unused apparatus direction by π instead preserves the measured
curve. The electric test cannot resolve those two inverses.

At the second contact the sign of the induced price reverses. Its
magnitude and half point agree for the matched conditions. Combining
the orientations equally would erase the effect. The opening record,
independent of the response, specifies the orientation. Both contacts
and all three returns at both cadences pass all seven held scales.
With both control families included there are 252 comparisons.
The largest error in the retained fraction is below 5 × 10⁻⁹ and
the extra seven cycles change the inferred delay coefficients by
less than 10⁻¹¹. These are numerical checks on expected readings.

## How far this answers OW-23

[The static test](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L127)
reads “coupling varies with scale (onset at the core radius)”.
The [maintainer](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690)
permits another mechanism. [M5](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L189)
holds partial credit for an onset tied to a measured size, with the
coupling identification open. [M4](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L279)
illustrates the problem with prescribing the curve.

Here a real two-visitor price in the model changes through a third
charge. There is an operational dimensionless effective coupling on
this preparation. The direct coefficient stays fixed. The echo and
detuning determine an independent bright line and its radius. The
same charged line and work response give a size-linked onset without
a fitted roll-off. The published sentence requires neither a specific
beta function nor an unbooked vacuum experiment. It also gives no
automatic credit for any dispersive material. A temporal resolution
converted using this contact's charged displacement is the scale
tested here. A spatially resolved core in a force comparison remains
a separate identification. A different material with the same
transition, occupations and electric matrix elements can agree.

The intervention is essential. The supplied cadence sets the time
unit and changes the onset even in cycles. The two active probes
refer to the specified charged contact. The records establish no
universal scale across the [other charged sectors](../charged_sectors/README.md)
or rest mass ordering of the lightest charged bodies. A forecast
requires independent review of the effective interaction and its
physical scale. No row grade follows from this experiment alone.

## Replay

Run from the repository with Python, NetworkX and NumPy. The acquisition
uses the mounted Level 3 manifest. Pass `--archive-only` for just the
sealed chart. The portable reader and tests use the recorded bank.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.stationary_bridge
d=model/candidate_laws/reciprocal_seam/openwave/row_23/stationary_bridge
python3 -B -m "$m.acquire" | diff - "$d/records.json"
python3 -B -m "$m.read" | diff - "$d/comparison.json"
python3 -B -m unittest "$m.test_bridge"
(cd Lean && lake env lean -j 1 -DwarningAsError=true "../$d/Clock.lean")
~~~

| Receipt | SHA-256 |
|---|---|
| records.json | `3c6bf36551349f3942c9fda0b2782d66773346bf27332381dbb46bfffd5d22cd` |
| comparison.json | `ab5a1ab218ce9f09ef32e88ae7b1707750103a09dcdf33268b0fd0ff006c4ee9` |
