# Can the Level 13 and Level 202 receipts measure a static horizon?

Observer 0 on the complete Level 13 sphere received 1,338,637,098 distinct
preparation reports and sealed at version 49,152. The named central Level 202
receiver acquired 91,149,110 distinct reports through version 7,904. It received
23,099 at that last certified version. These are reports from different
origins, each counted once, including the home reading. They supply a
first-receipt aperture. The archive identifies the source and forwarding
step. Proper clock time and proper area are separate measurements. [Release
pins and exact counts](waist-series.json) · [Active release guide](../../RUNS.md)

## A held third waist

Test the proposed reader that assigns a fixed positive proper area to each
known origin and a fixed positive proper time to each version. On a four-dimensional static de Sitter branch a central
round diamond's waist area is $A(T)=A_H\tanh^2(cT/(2R_H))$. An exact theorem
implies $A(2T)=4A(T)/(1+A(T)/A_H)^2$. Consequently the first pair must have
a ratio strictly between one and four for a finite positive horizon.
Either of two individually admissible pairs can give a different horizon.
To test a *single* horizon, infer its area from the first pair and predict
the third waist at $4T$ before comparing the held count. [Finite
implication and inverse](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L270)

| Receiver | Certified doubling pairs | Pairs individually admissible | Triple-duration sets with two individually admissible pairs | Sets matching the held third count |
| --- | ---: | ---: | ---: | ---: |
| Level 13, observer 0 | 24,575 | 15,645 | 3,345 | 0 |
| Level 202 radius 7,904, centre | 3,952 | 5 | 1 | 0 |

On Level 13, the counts at versions 10,000 and 20,000 were 121,608,730 and
478,257,193. Their inferred horizon predicts **1,791,087,693** at 40,000.
The observer recorded **1,234,216,713**, 31.09% below that prediction. The
20,000 and 40,000 counts separately permit a finite horizon under the
proposed reader. The two fits disagree. On Level 202, the counts 4 and 9
at versions one and two predict 11.7551 at version four. The observer
recorded 20. The two pairs also admit finite horizons separately.

The comparisons use exact integer signs. Write $a,b,c$ for the three
counts. The first pair fixes the positive area factor
$x=2\sqrt{a/b}-1$ relative to the horizon. The predicted third count is
$4b/[1+2\sqrt{b/a}-b/a]^2$. To compare exactly, compare
$c[(a-b)^2+4ab]-4ba^2$ with $4c(b-a)\sqrt{ab}$. The right side is
positive. When the left is nonnegative, squaring gives the same
ordering. An independent rational static control uses normalized radii
starting at $1/4$ and applies the tanh doubling rule twice. The held
area matches exactly. Perturbing it by one percent in either direction
gives the expected residual sign. [Replay and control](waist_series.py)

## A constant shift of the clock origin

At equally spaced nonnegative durations, a static waist's radius grows
by strictly decreasing increments. This follows from the tanh addition
law. If inner radius $r$ and duration increment $q$ are expressed in
the corresponding normalized tanh units, the next radius increments by
$q(1-r^2)/(1+qr)$. Increasing $r$ decreases the numerator and
increases the denominator. The result allows any nonnegative starting
duration. The flat limit has equal radius increments. [Lean proof and
both count witnesses](WaistSeries.lean)

Using versions 0, 1,024 and 2,048, the measured square-root counts have
**increasing** increments. On Level 13 their second increment is
1.0025784 times the first. On Level 202 it is 1.0028248 times the first.
Those strict inequalities survive any common positive area calibration
and any constant shift of the duration origin. We found 8,818 and 4,146
convex witnesses, respectively, across all translated 1,024-version
steps in the two windows. These counts characterize the specified
aperture and include overlapping tests.

If version spacing is free, an exact finite ambiguity remains. For **any**
proposed horizon area $A_H$ above the largest proxy area, assign version $k$
the normalized clock duration $\operatorname{artanh}\sqrt{A_k/A_H}$. The
assignment is strictly increasing over productive versions and gives the very
same area count at every one of them. At the Level 13 seal it has to repeat
the last value because the seal adds no origins. Thus a measured positive
proper interval across the seal would also defeat that area reader on the
static branch. [Exact free-clock construction](WaistSeries.lean)

## What would close OW-28 on this construction?

The finite horizon theorem can already carry measured proper area and
clock data to $\Lambda$ and to relative vacuum acceleration. Both series reject
using the receipt count as the area and a constant journal step as the
clock for this implication. A receiver can learn more origins on a
fixed enrolled graph. Measuring the separation of a fixed set of freely falling sources
requires measuring their ranges and clock readings.

One deciding measurement uses the same central proper clock and
independently ranged round sections of one null front. The theorem
bounds the vacuum rate from its measured radial displacement. Another
uses the proper area and proper-clock lapse on the same stationary
round shell. This yields $A_H=A_{\rm shell}/(1-q^2)$. A lapse interval
reaching one leaves an unbounded upper horizon area, so the readout
would have to resolve the deficit or use a separate measured horizon
identification. The whole-screen prediction additionally requires
identifying the inferred horizon with that calibrated screen. Once
those premises and the vacuum Einstein branch hold on the same
observer records, the theorem supplies the acceleration directly.
[Horizon inference and error bounds](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean#L97)
· [Clock-and-area tests on the named beacon](BEACON_READBACK.md)

For planning, the calibrated whole-screen hypothesis gives
$R_H/\ell_P=\sqrt{5P_\star/\pi}\,2^L$. If a separate calibration gives
one Planck time per version, Level 13 at $T=10{,}000$ versions would predict
$A(2T)/A(T)=3.1280$. Level 202 at $T=3{,}952$ versions under the same
assumptions gives a fractional departure from four of about
$7.28\times10^{-116}$. This compares two hypothetical detector settings.
It motivates qualifying a proper clock and waist instrument first on
the smaller sphere. Transfer to Level 202 needs a proof or new measurements
identifying the same observer readout and clock law at that level.

To reproduce, run the following from the RER root. The reader hashes
both manifests, both receiver receipts, the version indexes and the
192 Level 13 index bands. The indexes cite the original journal
digests. Their counts agree at every version with the independently
decoded acquisition in `cosmology/arrivals.json`. The replay reads
only JSON from the mounted archive.

```sh
archive='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations'
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.waist_series "$archive" --verify
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam/openwave/row_28/WaistSeries.lean)
```
