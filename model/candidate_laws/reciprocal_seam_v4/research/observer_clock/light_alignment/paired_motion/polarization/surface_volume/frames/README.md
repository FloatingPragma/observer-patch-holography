# Can a moving probe weigh a charge on a reflecting paired chart?

**Two observers infer a resting addition price between .027734
and .027825 radians per matched count from two local probes that
have zero overlap with the resting modes.** A separate stationary
comparison gives .0277737 to .0277816. On the full 11,778 reports
the measured charge returns agree with a prediction made before
opening the detector. A control retaining only two direction
frames fails that prediction.

This is a finite **changed construction**. An ordered slab with
the same routing loses the previously identified flat wall branch.
A three-dimensional box supports a family of propagating free
lines in a specified refinement. Neither result identifies the
survey excitation as an electron. The connection to observed
particles, a physical clock and the native v4 law remains open.

[Plan](PLAN.md) · [Local meter and work](METER.md) ·
[Mirrors and spatial tests](MIRRORS.md) · [Reserved prediction](PREDICTION.md) ·
[Optical clocks](CLOCKS.md) · [Scalar identities](FrameMeter.lean)

## 2a · What changes at the boundary?

In the [earlier instrument](../WALL.md) every missed move
reversed all three signs. This makes the same rest reading
possible at any fixed tangential pitch on a reflecting slab.
Reversing only depth at every boundary breaks reciprocity
on a finite chart. The new rule retains three binary signs.
A miss can now reverse a single sign where the reverse is
also missing. Every real leg and its price is preserved.
The number of available settings and free modes changes.

On the 299 reports around 5854, four frames lose the X quarter
turn. Eight frames retain the eight tested spatial turns.
The complete hardware has exactly two lowest charged tag modes
on both banks. A [three-dimensional estimate](MIRRORS.md)
bounds the spectral width of a standing wave of nonzero pitch
without imposing periodic motion at the corners. The finite
survey is irregular and its profiles need separate tests.

## 2a · How much does one charge cost?

Use the [balanced fork](../../fixed_fork/README.md), with every
electric term active and the reference arms subtracted. One
added lower on the terminal side changes the outward divergence
by −3 in thirds. A withdrawal reverses it. The charge store
takes the opposite change. The two local probes measure signed
addition and removal amplitudes with the unchanged store.
They separately determine the terminal bias, the trunk imbalance
and any common price per conserved charge. The controller's
work, including unsuccessful attempts, is kept separate.

| Independent measurement | Observer 0 | Home 1597151106 |
| --- | ---: | ---: |
| Local moving probes, addition | .0277360–.0278246 | .0277341–.0278231 |
| Local moving probes, withdrawal | .0277362–.0278247 | .0277335–.0278224 |
| Stationary addition against store | .0277737–.0277806 | .0277748–.0277816 |
| Stationary withdrawal against store | .0277741–.0277810 | .0277751–.0277820 |
| Addition returned after the turn | .0277740–.0277808 | .0277750–.0277818 |

The [stationary detector](../../fixed_fork/DETECTOR.md)
uses seat transfers, one blank and three continuations.
At the resonant source setting −2 both transfers complete
at 32 counts and reverse at 64. Each home measures terminal
gain .05555556 and source loss .05555556 at the first stop.
The reconstructed total work differs from zero by less than
.0000003 at both stops within .00002450. Removing one trunk
link leaves the neutral promotion intact and gives negative
single prices. Its pair test misses the additive prediction
by over .44 beyond allowance. A price of 1/108 per conserved
lower separates addition and withdrawal while preserving the
terminal bias. The local meter detects both changes.

Keep the same resting tag pair for the [angular detector](spin.py).
The two orders of the X and Y half turns interfere with opposite
sign on an added charge and on a hole relative to the filled
array. Each home also uses the [two-charge mixer](../../paid_path/README.md).
The common-output probability on the selected first channel is
zero for matching tags and .125 for orthogonal tags. The
alternative mixer with identical single transfers changes that
answer. The test assumes the occupied ordering and the calibrated
coherent controller. The spinor interpretation requires checking
the frame permutation as well as the positions. A competing
action that changes the frames passes a position-only test.

## 2a · Did the large survey agree?

The [frozen forecast](https://github.com/FloatingPragma/observer-patch-holography/commit/6fe990e8cd897feb1deaff5bf352cd7677c85fa6)
used neutral transport and the local readings. For singular
transfer s the estimated charged phase rate is the inferred
addition price plus √(M²+s²)−M. The measured B weight includes
all misses. Its derivative in M is bounded by 1/(2M).
At 46 counts the quadrature allowance is therefore

    46 × (addition radius + M radius) + M radius/(2 M_low)
      + count and numerical allowances.

The [charge replay](comparison.py) instead uses the original
tag and frame basis and diagonalizes the occupied fork blocks.
The two inputs have the same tangential pitch 1/4 and the same
exponential depth profile with opposite Y tags. The table gives
the real and imaginary returns of the minus launch and the
largest error across both tags and quadratures.

| Home | Observed real | Observed imaginary | Largest error | Allowance |
| --- | ---: | ---: | ---: | ---: |
| 1597151118 | .241757 | −.919757 | .000109 | .002801 |
| 1597151106 | .241757 | −.919757 | .000041 | .002811 |

The measured differences of the two tag returns were below
.0000046 compared with the .00001702 allowance. On two
frames the differences reach .02640. This is a held comparison
of two calculations of the changed process. The exact equality
of tag returns also follows from a frame symmetry. Seeing it
does not by itself establish a bulk particle.

## 2b · What do the two homes agree on?

Use the [paired registration](../README.md) in Level 202
radius 3000, seed 2026120202, run `20261203-electric-seams-v1`,
manifest SHA-256
`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
Observer 0 at 1597151118 reconstructs positions optically.
Home 1597151106 uses signed arrivals. They match the release,
the 0 to 1631 length, report names, requested direction, sign
register and stops. A count is a continuing local comparison
under the supplied clock match. Both reconstructions give the
same real edges, missing directions and frame updates. Where
these arrays agree exactly the replay shares a calculated
outcome distribution and samples each home separately. The
new trials use the actual registrations with a proposed reader.
The archive contains no such detector run.

The [optical test](CLOCKS.md) on Bernhard's two fringe clocks
excludes simply equating field writes and matched counts.
Matching a neutral pilot makes the large-scale readings
converge on the changed electric refinement. At finite pitch a
separate neutral transfer recovers the charge excess directly.
The box, slab and travelling waves are distinct continuations
of the complete neighbourhood. No propagation test here proves
that the sparse registered bank selects one of them. The
paired operations, frame labels, charge store, local phase
controls and coherent many-body preparation still need a
common realization on the underlying observer interface.

## Precision and replay

From the repository root with the [test dependencies](../../../../../../../../../requirements-tests.txt)

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 SYMPY_GROUND_TYPES=python
m=model.candidate_laws.reciprocal_seam_v4.research.observer_clock.light_alignment.paired_motion.polarization.surface_volume.frames
for experiment in forecast comparison work volume standards contact_check
do
  python -B -W error -m "$m.$experiment" || exit 1
done
python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m"
```

All counts are simulated. The seed includes 2026120202 and
the home. The local meter uses stream 23, the turns 24,
the store and pair 25, the full comparison 26, the contact
and optical trials 27 and the translated and neutral trials
28. The returned contacts use stream 29. The work replay
reuses the same local counts.
The meter and optical comparisons use 2⁴⁴ trials per
frequency and Hoeffding risk .000002 each, covering 1,200
and 432 frequencies respectively, plus 32 at the returned
contacts under the same bound. Other trials use 2³⁸
and risk .0001 on at most 350 frequencies together. A union
bound gives risk below .039. For an adaptive calibration
use the bound conditional on the earlier readings. The
bounds concern sampling given the specified clocks and
probability laws.

The [meter](meter.py) uses 1,024 Chebyshev nodes on Q Q†.
It obtains two moments per recurrence step by the cosine
product identity. The [ellipse bound](../README.md#precision-and-replay)
also applies to the two sine settings per sign through 24 counts
and to the 46-count charge comparison. Adding a real offset
does not change the exponential modulus. A 2 × 10⁻⁸ numerical
allowance accompanies the large-array rates. This is checked
by [direct occupation evolution](test_meter.py), a [separate
operator and box calculation](test_frames.py) and [independent
dispersion checks](test_standards.py). It is not a formal
floating-point certificate. Lean checks the linked scalar
identities. Operator arguments and the limiting estimates
are given in the text.
