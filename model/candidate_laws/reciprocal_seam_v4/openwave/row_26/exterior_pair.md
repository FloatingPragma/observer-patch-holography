# More than a bit at equal exteriors

**The two observers reconstruct an increase of .92413787 nats while
the complete simultaneous exterior agrees between launches at both
appointments.** A second comparison still exceeds one bit with every
site of the exchange and pressure profiles unchanged. The common
exterior within each pair differs from the uniform reference.

[Local records](exterior_pair.json) · [Calculation](exterior_pair.py) ·
[Exact exterior and interval checks](test_exterior_pair.py)

## 2a · Which entropy is measured?

Use the [steady source reader](shared_source.md) at holders 2 and 3,
1370901768 and 1370899716 on entry 1235, Level 202 r13952,
release `20261203-electric-seams-v1`, seed 2026120202, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
These are simulated follow-ups with supplied repeat preparations.
Each observer uses the 64 local strings at continuing counts 0,1,3,4,5,7
from before B, plus the sign product on A after B on separate copies.
Keep every answer. Infer the full preparation entropy from this panel.
The Shannon entropy of the strings is a different observable.

On unprobed copies compare the complete exterior 1,2,5,6 before B
and separately before A. Hold out the double odd probability on B.
The table gives high minus low. Q denotes conserved exchange.

| Direction | Entropy gain, nats | ΔQ | Double odd change | Common initial 12 equality |
|---|---:|---:|---:|---:|
| F | .92413787 | .01254643 | −.02699944 | .39732632 |
| −V₀ | .71516712 | 0 | −.04169551 | .40296140 |

The uniform 12 equality is .4. The agreements concern each simultaneous
exterior reduction. Histories with earlier interrogation need not agree.
The [hidden direction](regional_null.md) −V₀ preserves every three-site
reduction and thus both profiles. Its double odd contrast survives.

**How soon can holder 2 tell?** On separate copies keep the first
letter before B and ask if it repeats after one or five writes.
Leave the intervening counts unmeasured and retain every trial.
High minus low at one write is +.00627322 for F and zero for −V₀.
At five writes it is **−.05292258 for F and +.01302985 for −V₀**.
The exact repeat effects contracted with D below give 816 and 0,
then −6884 and 25/4. For either starting cut every sharp local label
history of span below five writes misses −V₀, including adaptive
subsets. Every single-time exterior reading misses both changes. Thus even
at the same exterior holder one can distinguish the launches by
correlations across time. The retained first reading disturbs the
trial. These are the shortest spans within this label protocol.

For the complete tensor-product holder algebras, embedding the fixed
inventory in the six binary registers, the same gains equal
ΔS(34 | 1256) = ΔS(123456) − ΔS(1256) at either cut. The exterior
entropy is identical within each pair. This quantum conditional entropy
identity need not hold for a restricted record or a different edge split.

## 1 · Construct the two pairs

Take D to be 816 times the [F direction](offset_inputs.json), or −V₀.
Each is traceless Hermitian, commutes with the neutral sweep, and vanishes
upon tracing out 3,4 at each cut. Write D=D₊−D₋ using its positive
and negative parts. Both parts have trace T. Prepare the mixture

    ρ(t) = (t D₊ + (1−t) D₋) / T.

The spectral preparations and their classical mixing are supplied.
Their difference is proportional to D, so these agreements are exact.
Use t₀=1/4096 and t₁=1/2. Both preparations have full support.
The two summands have orthogonal supports, hence

    S(t₁)−S(t₀) = ln 2 − h(t₀) + (1/2−t₀)[S(D₊/T)−S(D₋/T)],

with binary entropy h. The calculation isolates the spectrum using
the integer characteristic polynomial of the realification and 192-bit
interval arithmetic. The gain above ln 2 exceeds **.230** and **.022**
nats respectively. These are ideal bounds. For example, if two physical
reconstructions each have eigenvalue errors ≤10⁻⁵, the error in the
difference is ≤40·10⁻⁵ ln(10⁵)<.00461 nats by the modulus of −x ln x
on [0,1]. No empirical precision is assumed.

## 2b · Can the control also test stationarity?

A finite change by itself need not violate first-order stationarity. A sharper test uses the **same reference t=1/2** on each line separately and varies only t. Write Δ for S(D₊/T)−S(D₋/T). The spectral formula gives

    S′(t) = ln((1−t)/t) + Δ.

On the −V₀ line the observer reconstruction gives **S′(1/2) between .04861 and .04862 nats per unit t**. The exterior and the full exchange and pressure profiles are constant along that line. Any differentiable compensating term built solely from those readings has zero derivative. Thus if this were a fixed-volume variation, that term could not make the full spectral entropy stationary at this reference. The same conclusion holds for the conditional entropy with complete holder algebras.

This tests a specified reference. Even on this one line a different point, t=1/(1+exp(−Δ)) near .51215, has zero entropy slope. On F the slope at 1/2 is .46676 with a nonzero exchange slope. The two lines have different reference preparations. The result leaves open a physical region or a reference selected independently by the repair.

## 2b · What a one-bit bound would imply

For a separate exterior contribution J, suppose at matched proper volume
the reference deficit and source excess on S+J relative to one ceiling
are bounded above by d₀,d₁. Subtraction gives J₀−J₁ ≥ ΔS−d₀−d₁.
If every area at least A★ allows loss at most ln 2, slack plus measurement
error below the indicated surplus forces the second area below A★.
This is the finite `LapMap.below_contour` implication. If J depends
only on these two exterior marginals, it is unchanged and the slack must
instead cover the **entire** gain. The measured contrast supplies neither
a physical regional entropy identification nor a common capacity ceiling,
volume match or area calibration.

The [finite record test](word_support.md) checks this last possibility even when the exterior reader can add later questions. The [history comparison](history_budget.md) allows the earlier weights to change.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.exterior_pair` from RER.
