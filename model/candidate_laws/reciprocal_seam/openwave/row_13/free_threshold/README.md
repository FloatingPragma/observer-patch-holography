# Can the three groups separate and keep their local readings?

**[All radiation occupations](../radiation_exchange/PROOF.md)** · On this chart exact isolated work fixes the steady price and every line count. Under the same inventory and operation assumptions the radiation allowance for the prohibited patterns drops to zero. The permitted splits remain.

**A conditional exclusion and a counterexample.** In the two [Level 1 releases](../uniform_source/README.md), every core holder sometimes reports a weak label and sometimes a colour. Suppose an isolated evolution preserves the complete c5 energy distribution on this fixed inventory. At any one terminal appointment, the probability of a disconnected nine retaining **at least 30% of each reading at every site** is at most **0.0000002628 neutral, 0.0000007285 positive**. Resolving the companion address reduces the positive bound to **0.0000002429**. No intermediate interrogation, energy meter or work controller is used.

This tests whether a particular signature can survive separation. Energy alone permits breakup with a changed signature, even into three connected triples with the original signed totals. It also permits rotations among colour labels in place. **Free stability of the full identity against competing motion remains open.**

[Design](DESIGN.md) · [Replay](check.py) · [Exact filter](search.py) · [Results](receipt.json) · [Tests](test_threshold.py)

## What the observers compare

1. On copies of each signalled release the ten holders compare occupancy and outward sums. On material singles +1 denotes colour, 0 upper weak and −3 lower weak, in thirds. Occupancy distinguishes a vacancy from an upper. Set the single companion apart by its prescribed class, upper for neutral and lower for positive. At launch its address is 7 or 9 respectively. Each of the nine reports weak on 27 of 81 equiprobable assignments. Pairs reporting weak together zero times recover exactly the three groups. Cross pairs do so nine times. Two colour and one weak report give a group sum +2 or −1. The neutral launch has one +2 group and the positive has two. [Exchange contrasts](../uniform_source/README.md) independently distinguish these groups from independent fragments.
2. At a later appointment on continuing records, compare the **occupied** nine and their enrolled contacts. A split means the induced graph is disconnected, omitting the companion. No distances or assignment to hidden particles enter. The companion may move. A terminal convention must select one nine per event with the specified inventory. Keep failures in the denominator and never double count alternate attributions. Compare frequencies at a **fixed** nine, optionally also fixing the companion address. Allow arbitrary regroupings between copies.
3. At each of those nine addresses ask for both local fractions on those copies. Weaker than reproducing the source, the exploratory 30% cutoff leaves room below the launch values 1/3 and 2/3. Reported lower confidence limits would have to clear it. This is a necessary check on reproducing those local records, insufficient for recovering the groups or their coherent relations. Loss of either reading can accompany real dissociation.

With only ordinary quiet repairs and free field comparisons all 36 local vacancy/single columns and the divergence rule preserve these reports at every wait. No matter moves. On fresh copies the [booked 11–8 interchange](../unconditional_breakup/README.md) moves a holder into a vacancy and disconnects the nine with every frequency transported intact. Its minimum mean final gradient exceeds the released mean in each case. It is a driven positive control for resolving a split. Quiet repairs also leave a prepared split disconnected.

## Why the bound holds

Use the same [c4 quantization and c5 ledger](../work_record/energy_reference/README.md) above the common vacuum, zero central magnetic component and constant other energies. Write

    H = G(q) + Σ 2ωᵢ Nᵢ,     G(q) = qᵀ A q / (18d).

A/d is the grounded graph Laplacian inverse padded at owner zero. A gradient minimizes the quadratic at fixed outward sums by orthogonality to all closed flows. Every one of the 26 first quanta exceeds 2.1472, while every launch gradient is below 1.029. The [released field bounds](../unconditional_breakup/receipt.json) give residual norm ≤ R on every assignment. Thus the probability outside the 81 launch energies for each preparation is at most μ = R²/(18 × 2.1472), by bounding the mean excess over the gradient. These energies admit only a vacuum transverse field. Exact preservation of the spectral probabilities carries this bound through arbitrary isolated operations. This is an added hypothesis on alternatives. A mean work balance, a driven exchange or coupling to a changing energy source does not imply it.

* **Every charge location.** Enumerate six +1 and two −3 sites anywhere on the 80 owners. The two remaining occupied sites have zero charge. Modulo a checked prime divisor of d, the replay verifies A₁₁ A = f fᵀ with f the column at owner 1 and A₁₁ nonzero. Equal gradients therefore require identical or opposite f·q. [The search](match.cpp) pairs the smallest four positive sites with the remaining two and both lower sites, retaining all hash collisions until checked. Exact repricing of 5,570 candidates leaves 2,168 neutral and 1,714 positive patterns, allowing the entire union of launch energies for each. Distinct gradients differ by at least 1/(18d), about 2 × 10⁻²¹. This arithmetic bound makes no claim of instrumental resolution.
* **Every nine.** For neutral keep all eight charged sites. For positive set either lower aside as companion and keep seven. Completing the nine adds weak uppers only. If every position can show colour, at least two different charged subsets must occur. Their union contains eight or nine sites. Complete an eight by every possible colour site. Discard a term if its companion lies inside the nine. At each candidate collect all compatible six-colour sets. Seeing both reports everywhere requires their union to fill the nine and their intersection to be empty. Three neutral placements and one positive placement pass with a resolved companion, all connected. We pooled neutral companions throughout because their charge is zero.
* **Probability.** For each disconnected placement one required local report is absent throughout the compatible low spectrum. The terminal label and occupancy projectors commute with H. Thus a placement passing the 30% test needs at least 0.30 of its mass outside that spectrum. Sum over disjoint placements to obtain μ/0.30. When pooling positive companions seven disconnected placements escape this argument. For each the receipt lists four sites where at most one can be weak in any compatible term. Even with the full tail at most three can be weak. A mean of at least 4 × 0.30 requires a tail fraction at least 0.10. Summing gives 10μ. This bounds probability at one appointment, without any claim about ever crossing during an unobserved interval.

## Where protection ends

On 59/81 neutral and 68/81 positive assignments there is an equal-gradient endpoint with three internally connected triples and a disconnected core. On **27/81 and 14/81** respectively the three are mutually disconnected. The receipt gives a fully separated example for each, independently repriced using a tree flow and cycle projection. Allowing dissolution, 69/81 and 63/81 assignments admit at least one colour outside the original nine.

For each explicit example an abstract conserving operation exchanges that launch assignment with the exhibited endpoint. Carry the six colours in fixed order, match weak labels and carry the transverse modes identically about the new gradient. The two material subspaces are disjoint because colour addresses change. Swap them in both directions and act identically elsewhere. This involution preserves H and sends 1/81 of the prepared distribution to that changed charge pattern, since the 81 input gradients are distinct within each launch. The construction supplies a nonlocal operation and a companion convention. It establishes no native transport. An ambiguous reassignment of a companion alone would establish no motion.

The cheaper [sharp split](../unconditional_breakup/README.md) and these degeneracies rule out a general positive binding threshold on this test. No active controller is required for the spectral exclusion, but a free matter comparison that can actually move the same prepared groups, together with a separated control, is still needed. The charge table, coherent source (herald 1/108 per class), clock, quantization and restricted energy ledger remain supplied or declared.

## Replay

From the repository root with the project Python environment and a C++17 compiler, run

```sh
M=model.candidate_laws.reciprocal_seam.openwave.row_13.free_threshold
python -B -m "$M.check"
python -B -m unittest "$M.test_threshold"
```

Add `--archive` to compare the enrolled contacts with the mounted release. The [receipt](receipt.json) records manifest SHA-256, source and calibration hashes for `20261203-electric-seams-v1`, Level 1 seed 2026120113. All launches and alternatives here are calculated follow-ups on that enrollment.
