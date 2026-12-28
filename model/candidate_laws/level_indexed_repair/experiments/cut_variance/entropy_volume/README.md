# Which shared fact can a gravity experiment use?

On a bounded Level 202 preparation, observers 26 and 45 compared a message on one payment. By changing how often eight placements of the same four grants were prepared, the experimenter could make the message appear on 0%, 12.5% or 25% of trials. Every individual relocation switch and every pair of switches kept the same odds. All 75 enrolled boundary stations (60 with fresh payments) kept exactly the same untagged payment histories. This is a source contrast with an independently checkable shared record. The response of a proper area to that contrast is a separate, measurable premise. [Preparation](PLAN.md) · [Recorded single-label instrument](one-label.json.gz) · [Decoder](read.py)

## What the two observers can read

**2a · Detector readings and 2b · Shared records.** On opening 1500 four units can each be deposited at one of two sites. The four-bit setting indexes the locations. Time in the experiment is the receipt count of the observer who writes a page. In one preparation observer 188 reads who paid it at credit 1874 and writes one of two distinguishable labels. In a second it writes only for payer 151. In a third it stays silent. We acquired all sixteen single-label clearings on the unchanged settlement law and compared them with the earlier silent and two-label experiments. At every active home the payer or payee, order and original passive labels agree across the three runs at each setting. The new label leaves 188 on ticket 627 at credit 1876 and reaches 235 at that observer's own credit 1862. These numbers use different clock origins. [Native acquisition](acquire.py) · [Earlier two-sided journals](../shared/README.md)

Consider the eight settings with the second switch set. With the two-label detector, ticket 630 on side zero from 26 to 45 carries the distinguishing label only on setting 11. The issue and receipt always occur at local credits 1886 and 1909. The full compact journals pooled on **either** side of the eight-hop boundary distinguish exactly the same two alternatives on these eight settings. Either endpoint can therefore read the entire shared distinction from that ticket. On the silent and single-label preparations all eight give one boundary record class. Pooled access describes the strongest reading possible with the archived format. The ticket supplies a direct two-observer witness.

## A finite capacity test

An independent funded probe on these same eight preparations recovered the event in the absence of the source label. At credits 1933 and 1935, observer 45 reads two payers. Both are 26 only on setting 11. Three other observers receive its answer on ordinary paid tickets. The new detector therefore supplies the same binary-event entropy for every mixture of these eight preparations, including the family below. The numerical classifier loses sensitivity on a second opening. This establishes an operational source reading on its stated domain. [Material response and held opening](material_probe/README.md) · [Local decision and two-clock timing](clock_decision/README.md)

Keep the three moving switches fair and every pair independent. Let χ be +1 for an even number of set bits among those three switches and −1 otherwise. The complete family of admissible exposure probabilities is

    p(m) = (1 + t χ(m))/8,     −1 ≤ t ≤ 1.

Indeed, specifying any two switches fixes the sum of the probabilities of the two remaining completions at 1/4. Departures from uniform exposure must therefore change sign across each edge of the three-switch cube. One number fixes them all. The parameter t controls the laboratory's choice of preparations. Each individual observer still experiences only its own journal.

The probability of the shared event is q = (1+t)/8. Its entropy in nats is h(q) = −q ln q − (1−q) ln(1−q), with h(0)=0. Its slope at t=0 is ln(7)/8. If a same-region first law holds there at fixed proper volume, with area coefficient η, it requires η dA/dt = −ln(7)/8 for this choice of entropy. The sign and magnitude are targets for an independent area measurement.

There is also a test requiring no derivatives. Write a proposed ceiling as S + ηA ≤ C(V) and let s₀ = C(V₀) − S₀ − ηA₀ be the unused capacity at uniform exposure. Between uniform exposure and t=1 the measured entropy increases by

    Δ = h(1/4) − h(1/8) = ln(823543/186624)/8 = 0.1855649834 nats.

It follows that C(V₁) − C(V₀) + η(A₀ − A₁) ≥ Δ − s₀. If area and volume are inferred entirely from the untagged perimeter books through clearance, **both stay exactly fixed** on these eight settings, for any dictionary and any conversion to physical units. Under that restriction the uniform preparation must leave at least Δ unused. This bound is attained by choosing the ceiling at the maximum h(1/4) on this family. Independent endpoint entropy errors of at most ε each reduce the guaranteed difference by at most 2ε. Extra measurements can distinguish geometries that the old books identify. An interior survey or a fresh probe therefore has a concrete calibration target. [Finite inequalities](VolumeRank.lean)

## Can a change of volume rescue all three record entropies?

On the full sixteen settings, each side can recover respectively four, five or six classes under the three reporter policies. The finest set of shared questions recoverable under **every** policy is precisely the silent four-class partition. Erasing the reporter labels recovers that partition on both sides. This gives one candidate for a shared entropy independent of these particular detector choices.

For a stronger test, vary exposure in the three parity directions 7, 11 and 15, using p(m) = [1 + Σ xⱼχⱼ(m)]/16 near uniform. Here χⱼ is the parity sign on the bits selected by j. These variations leave every pair of source switches unchanged in distribution. The gradients of the three complete shared entropies, multiplied by 16, are

| Reporter rule | Gradient at uniform exposure |
|---|---|
| Silent | (a, −a, a) |
| One label | (0, −b, 0) |
| Two labels | (c, −b−c, −c) |

Here a=ln 3, b=ln 4 and c=ln 7. For each class J its contribution along direction j is the negative of ln(class size) times the sum of χⱼ(m) over its members. The measured class sizes and signs give determinant 2abc > 0. If the same two differentiable readings A and V serve all three instruments, first-order balance on every fixed-volume tangent would put all three gradients in the span of dA and dV, even allowing separate area coefficients. The determinant excludes that assignment. For any common zero direction of dA and dV normalized to Σ\|dxⱼ\|=1, at least one entropy slope has magnitude at least 0.02529860 nats per unit displacement. The bound follows by applying the three displayed rows to the direction (u,v,w) and using |u|+|w| = max(|u+w|,|u−w|). [Machine-checked rank implication](VolumeRank.lean) · [Exact class and gradient calculation](read.py)

This last test is exact for ensemble averages of fixed per-setting geometric readings. More generally it needs the admissible constant-volume variations to realize the tangent kernel, for example at a regular level of V. A singular isolated volume level need not admit these variations. The finite eight-setting test above has no such regularity requirement. The physical entropy functional, independent ordinary stress, proper volume and area response, and their connection to orbital and optical readings remain open. [Gravity theorem and outstanding measurements](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean)

## Replay

From this directory run `python3 -I -S -B read.py` to check the archived words, marginal constraints, classes and ratios, and `python3 -I -B acquire.py` to repeat the sixteen single-label clearings with the original engine. From the repository's Lean directory run `lake env lean ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/entropy_volume/VolumeRank.lean`.
