# Can the sources return at zero field cost and leave a signal?

**Yes.** On six prepared launches every one of the six source transfers leaves the **sum** of its two incident face energies unchanged. After the stocks return, two nearby observers, B and K, detect a pulse. Their entry and exit measurements also decide when the receiving contact balances the conserved field energy. The answer needs the previous electric record.

[Measured comparisons](balanced_signal.json) · [Calculation](balanced_signal.py) · [Independent checks](test_balanced_signal.py) · [Finite identities](BalancedSignal.lean) · [Area variation](face_variation.md) · [Two clocks](../row_27/wake_clock.md)

## 2a · Preparation and signal

Use the [three remote contacts](../row_27/passive_wake.md) on Level 202 r3000, shot 0, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The archive supplies the contacts. These are simulated follow-ups. Start with the same sharp charges and tree, including X and Y. Replace the launch turns by `TURNS`. A row (i,j,a,b,c) adds a+b t+c u turns around the face selected by dart (i,j) in short IDs. These supplied integer circulations solve linear constraints on four contacts. The settings t,u label preparations. Neither is time.

1. Park the faces. Give GA, CD and EH two unobserved visits each, in that order. On a matched control park the sources. Count three continuing field records on each participating clock. At return repeat the same source appointments on the active copies.
2. Compare signed electric readings on the three contacts at launch, after release and at each free write. The active readings go from (−2,2,−2) to (2,−2,2), stay there through all three writes and return to their original values. Each transfer follows from the [equal-price resonance](free_return.md). Charge and the integral exterior sums are checked at every handoff. No visit touches B or K.
3. B (1597177784) and K (1597177787) compare the B→K reading E. At the return it is t on active copies and t+2 on parked ones. On different copies with the faces now parked, read the one-visit probability p of finding the positive at K, or the odd exchange probability o including the electric shift. A separate copy gives the two-visit rate. Keep all outcomes.

| Active t,u | Last two E | p | o | Mean field change | Mean exchange change |
|---|---|---:|---:|---:|---:|
| 0,0 | 0, 0 | .499996 | .497053 | +.004630 | −.004630 |
| 1,0 | 1, 1 | .499996 | .502947 | −.004630 | +.004630 |
| −1,0 | −1, −1 | .499966 | .491159 | +.013888 | −.013888 |
| 2,0 | 2, 2 | .499966 | .508841 | −.013888 | +.013888 |
| 0,−2 | 2, 0 | .499996 | .497053 | −.004630 | −.004630 |
| 0,2 | −2, 0 | .499996 | .497053 | +.013889 | −.004630 |

At 0,0 the parked odd rate is .508841. Errors below .005 per rate separate that pair. The last two active rows agree on every isolated material appointment. Their mean balances differ by .01851838 in the action units. Terminal material readings alone cannot weigh this intervention.

## Predicting the receiver without its final electric answer

Use the [D and L comparison](contact_transfer.md) on separate copies to set g and the material electric coefficient χ. It gives π/4 and 1/108 on the short branch. The field normalization 1/108 is the supplied convention of the [action](rail_work.md). Agreement between the two coefficients uses the same phase unit.

The face holders report the two oriented integrated magnetic readings L,R. Write 3ΔE = aL−bR. Use only the first two free writes at active 0,0 to calibrate a,b. Both electric increments are 1. The magnetic pairs (6,3) and (241/27,160/27) force a=b=1. At active −1,0 the same calibration is singular. The alternative (3/4,1/2) passes the first 0,0 write alone and predicts .502430 for the final odd rate instead of .497053.

On an independent launch copy take the initial BK hop and odd rates. Predict from these and the three raw face pairs alone,

    d₀ = g(½−o₀)/p₀,     d₃ = d₀ − χ Σ(aL−bR)/3,
    ω² = g²+d₃²,         p = (g sin(ω)/ω)²,     o = ½−p d₃/g.

The calculation reproduces the held hop, odd and net changes to 10⁻¹² on all twelve trials. This tolerance concerns calculated probabilities. No shot noise has been measured. A shorter check specific to the active family uses the first pair alone. Integer t,u obey 4t=4L−R−21 and 4u=51−8L−R. Absolute errors below 2/9 per face permit exact rounding. These relations follow from the supplied initial conditions and the linear write. The general predictor uses neither setting.

## Why one more electric record matters

Write z=b/(3A) for integrated magnetic flux b on a face of weight A. On a link the last free electric increment v is the difference of its two incident z readings. For a sharp jump j at fixed faces the [local energy difference](face_balance.md) is

    ΔH = χ j(2E+j−v).

Each source has v=0 at the return, and starts with zero magnetic flux. The two individual faces may exchange energy. Only their sum is fixed. The [incident-link lemma](RailWork.lean) applies at all four contacts. The receipt gives three equally oriented darts on a common face with distinct opposite faces for each. Within incident, homogeneous quadratic energies conserved on every free input with the stated electric square, this fixes the mixed term on these links. All edges needed at a contact see faces within ring one. Two more rings suffice for three free writes. Unchanged terms on the outer sides of the two faces cancel in each subtraction.

At BK the jump is −1. The field gains pΔH in the mean. On a sharp start the exchange energy g(I−S) changes by 2g(o−½). The isolated two-order evolution gives 2g(o−½)=−pχj(2E+j). Thus the sum is **−pχjv**. For a responding charged contact it vanishes exactly when the last two electric readings agree. The active family has v=u. The parked family has v=u+4/27. This identifies a sufficient timing condition for the unmodified contact. It establishes no such timing for a free population.

[Lean](BalancedSignal.lean) checks the local difference, the rate implication and its converse for balance. Within a comparison using the same electric square at a variable argument, the unique argument that would balance a responding jump is the midpoint E−v/2. The last two rows distinguish this prescription from the actual endpoint rule. For example at u=−2 the midpoint predicts .502947. The registered launch gives .497053. We have kept v4 fixed. More generally two diagonal prices paying the same exchange on all responding edges differ by a constant on each connected class. Such a comparison leaves the rest offset between distinct inventories free.

## Where the signal energy comes from

The difference between the active and parked fields has positive energy **24607/59049** on every launch. On each source port let j be its initial jump and let x,y be the electric differences at writes two and three before return. Apply the work formula to the difference field at both jumps. Its energy is χ Σ j(2j−x−y). A second evaluation sums the entire difference wave, counting each edge once. The three-step difference fits in the surveyed chart. The [checks](test_balanced_signal.py) also verify the discrete Euler equation of the [field action](rail_work.md) using the measured jumps and the independent integrated-flux update.

The two full field energies agree after return for each active and parked pair, assuming a common exterior and free continuation outside the survey. In the quadratic expansion the interference with the parked field cancels the difference-wave energy exactly. A detectable wave therefore need not identify a net input of work. The comparison excludes costs of preparation, timing and readout. The detector balance concerns one contact while it is active. It gives no conservation theorem for arbitrary alternation of the two dynamics.

## 2b · Physical scope

The experiment determines two **field coefficients** and an energy change in the chosen units. A physical ruler, the conversion to elapsed proper time and the response of that same ruler to the source are open. [Two post-return references](../row_27/wake_clock.md) test the timing interpretation. Neither the pulse energy nor its interference specifies a gravitational mass or the strength of inverse-square attraction.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.balanced_signal` from the repository root.
