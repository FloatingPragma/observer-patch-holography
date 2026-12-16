# Move the same aperture between two observers

**There is now a prediction that needs neither an absolute radius nor
a fitted gravitational strength.** For two equal changes in conserved
exchange, move the centre of an enclosing ball from holder 2 to holder 3.
One response should shift half as much as the other on entry 1235.
The shifts should be equal on 1544 and 21352. These are conditional
predictions. The independent area or modular response remains to be measured.

[Calculation](profile_area.py) · [Cases and error bounds](profile_area.json) ·
[Tests](test_profile_area.py) · [Lean](ProfileShift.lean) ·
[Local observations](local_price.md) · [Range comparison](../row_27/guide_scale.md)

## 2a · Match the source to the same holders

Use the [named six-holder lines](offset_inputs.json), Level 202 r13952,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
Each observer starts at its appointment before B. Each continuing record,
including waits, counts once. These are separate simulated follow-ups at
the same names. The stopped field comparisons and the neutral exchanges
do not run together.

Use the [two repeat contrasts](local_price.md) at either 2 or 5 on fresh
copies to read c and b. With the [site action and both balance laws](../row_23/neutral_stress.md)
the steady change at the two appointments is

    Δq = (0, b, b+c, b+c, b, 0),     ΔJ = ΔH = 0.

The calculation checks all four matched directions. Let C=1/2048.
F has c=C,b=0. R has c=0,b=C/2. Each adds 2C in total Q. The
[two-holder bit](crossing_bit.md) reads this total. R spreads half
of it over 2 and 5. A stationary pressure difference of zero on this
guide says nothing by itself about the transverse pressures of a bulk
description.

**An immediate test requiring no centre or enclosure.** For any common
nonnegative linear weighting of the six site changes, the two responses
obey 0 ≤ F ≤ 2R. In fact 2R−F is C times the sum of the two outer weights.
Conversely these two inequalities permit nonnegative weights for the two
contrasts. This includes incomplete coverage and positive spatial smearing.
It assumes the same assignment in both preparations. The
[sign plus exterior registers](offset_balls.md) fail it. Across all 40
settings and appointments and all six apertures, even after the simultaneous
99% count allowances, covering the discrepancies would require at least
0.000104 nats of additional uniform error per contrast. The bound uses
(F lower − 2R upper)/3. This test does not require a compact source in the
middle pair.

## 2b · The four readings to compare

1. Match the spatial section and the blank between observers. Test that the
   [transported contact distances](../row_27/guide_scale.md) give physical
   spatial distances in that section, with a common scale h. The geometric
   hypothesis uses squared separations 1 for adjacent holders, 3 for
   24 and 35, and D for 25, in units h². D is 4, 7 and 7 respectively.
   Transport of the field directions and the conversion to physical length
   are distinct. An equal-step straight line gives different squares.
2. Use the same proper radius r about 2 and 3, large enough to include
   the four changed sites in both balls. For the proposed lengths r>√7 h
   suffices. Match the times by records. A volume inferred from the very
   entropy being tested cannot calibrate this comparison.
3. Measure changes in a **separate** physical observable on F and R for
   each centre. The hypothesis is the vacuum ball modular expectation
   ([Casini, Huerta and Myers, Eq. 2.20](https://arxiv.org/pdf/1102.0440#page=10))
   with the profile above representing the energy change and one positive
   conversion. With independently established fixed-volume stationarity
   and a common positive area coefficient, one can instead use the
   first variation of the area deficit
   ([entropy and area premises](entropy_chords.md),
   [Jacobson](https://arxiv.org/abs/1505.04753)).
   For the latter read the amplitudes as scaled derivatives about a common
   blank. Bound any finite-step, geometric, field and support corrections.
4. Reserve the opposite pair 5 and 4 for a repeat. Under the cyclic
   calibration the result should be unchanged on reversal. Use
   [fresh copies](local_price.md) for geometry. A label inquiry can itself
   change later rates.

For the modular comparison the weight at position x about centre y is
proportional to (r²−|x−y|²)/r inside the ball and zero outside.
Put t=(r/h)² and absorb the common conversion, C and h²/r into a>0.
Subscripts name the centre.

| Preparation | About 2 | About 3 | Change on moving to 3 |
|---|---:|---:|---:|
| F | a(2t−4) | a(2t−1) | 3a |
| R | a(4t−4−D)/2 | a(4t−5)/2 | a(D−1)/2 |

The [ratio theorem](ProfileShift.lean) gives **(D−1)/6**. This is why
the three entries give 1/2, 1 and 1. A detector reading total price alone
gives two zero shifts. For a recorded F shift X and R shift Y, let ε bound
each of the four complete high-minus-low readings, including calibration.
The two tests are |2Y−X|≤6ε and |Y−X|≤4ε. They cannot both pass when
X>14ε. If the radius is too small, the conclusion changes. At r=h
the R shift vanishes in all three controls.

## A shorter test even if observers disagree about angles

Keep the distances as increments in a common vector space. Use **any**
one positive definite quadratic form there for the four centres on a
given guide. Write x for the step from 2 to 3 and z for the step from
4 to 5. Sum the two differences of shifts

    S = (F₃−F₂) − (R₃−R₂) + (F₄−F₅) − (R₄−R₅).

Expanding the enclosing kernel cancels the radius term. Each difference
of shifts pairs the centre displacement with x−z. The displacements
are x and −z. Thus **S is a positive multiple of ‖x−z‖²**. Eight
complete readings with absolute errors ε give error at most 8ε. The
[finite bound](ProfileShift.lean) lets an observed S above 8ε reject
zero. Guaranteed separation from the zero alternative even with errors
on both sides requires a predicted lower bound above 16ε. Knowing that
the inner product is positive definite supplies no such numerical floor.

The [local comparison](../row_27/guide_scale.md) distinguishes unequal
directions on 1235 and equal ones on 1544 and 21352 from the sign or
absence of a single response after identifying the slots. Hence the
conditional prediction is **positive, zero, zero**. This test needs
additive displacements and a common quadratic form for all centres on
one guide. It needs neither a chosen anchor norm nor an angle calibration.
The single-sided fraction 1/2 can change with anisotropy.

**Which detector can see this?** A matched experiment that only reads
neutral letters, with the same preparation and instruments in holder order
and no other inputs, cannot give this split. All three lines have the
same two layers. In the three-upper sector every electric contribution is
constant across words at each visit. Its phase cancels from the outcome
probabilities. The [native checks](test_profile_area.py) verify the
generators in holder order. Starting with matching inputs, apply the
same instrument at each shared history. The next outcome probabilities
and conditioned preparations agree, so induction gives the same history
law at any finite depth. This includes adaptive readings confined to
that sector. Conditioning on the measured field comparison changes the
instrument. Using its sign to assign S would encode the prediction.
There is even a false positive on **independent** copies. Multiply the
selected electric tap by the change in crossing odd rate on F minus R.
The factors are (−1/3,0,0) across the layouts and −C/2 on every guide.
The product gives (C/6,0,0) with no area change. This construction uses
the layout and price readings directly. A discriminator must establish
the physical observable independently. One control is to reverse a tagged
pilot on fresh copies and compare its signed transfer between preparations
without choosing trials by their material outcomes. On the existing
separate linear channel this transfer is independent of the neutral input.

The [full history check](history_shape.md) independently shifts the
same measurement schedule between the two holders. Of all 31 fixed
nonempty subsets of writes 0 through 4, ten give no shift and 21 shift
the two preparations in opposite directions. No schedule makes both
shifts positive. Different schedule lotteries can mimic either ratio
when tuned separately to each layout.

## Check at the midpoint

For a ball centred midway between 3 and 4, the squared distances on sites
2 through 5 are (7,1,1,7) h²/4. For example, the first is half the sum
of squares 23 and 24 minus one quarter of square 34. At r≥√7 h/2
the same hypothesis gives

    R/F = 1 − 3/(4t−1).

At r=2h it predicts 4/5. A straight line predicts 11/15. The total energy
bit predicts 1. Using the four independent crossing panels per preparation
on 1235, a simultaneous 99% interval for the ratio of bit contrasts is
[0.9311,1.0946] rounded outwards. Each mean difference uses n=4·2³⁵
copies per input and the direct Hoeffding allowance √(ln(400)/n) plus
2×10⁻¹². Thus the bit fails the proposed r=2h identification. It gives
no upper bound on a physical radius. A fitted radius or a choice of
[which history to retain](history_shape.md) cannot establish that
identification.

**What remains.** Neither the conserved difference nor the field geometry
identifies the physical ball algebra, the common spacetime stress or the
area coefficient. The ratio cancels the coefficient, so even success
would leave the absolute Newton strength and free-release law to derive.
The clock and bearing comparison needs a responsive metric too.

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.profile_area`.
From `Lean` run `lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/ProfileShift.lean`.
