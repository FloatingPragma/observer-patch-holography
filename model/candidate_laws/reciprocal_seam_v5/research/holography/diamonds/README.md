# Reading the causal set in the reconstructed scalar field

[Holography](../README.md) · [Surface to journals](../receivers/PREFIX.md) · [Masked reports](masked.json) · [Order certificate](certificate.json) · [Lean proof](Diamonds.lean)

**2b · Shared comparison.** Observer 0 and six other receivers can recover their consultation order even with their direct reports about one another removed. An additional home supplies a test of dimension. The resulting 86,527 events admit a common 3+1D placement. Two spatial dimensions fail within the specified family of clocks and stationary spatial labels.

**2a · Field comparison.** Use the two calibrated surface channels and the free scalar limit already constructed in RER. Under those hypotheses each event can label a collection of field measurements recoverable from one parent surface history. One collection is included in another **exactly when** their events are ordered. The proof below gives a test for a missing inclusion. Identifying those measurements independently in the histories is open. The archive supplies counts, identities, loads and supplier slots.

## The finite comparison with the direct answers withheld

Use [these seven observers in this order](../receivers/README.md#the-records), $C,A_0,A_1,A_2,B,B^-,B^+$. Their local versions start with their own home records. The [manifest](../../../cloud/receipts/level202-r13952/manifest.json) has SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [join](../receivers/stream.py) has SHA-256 `3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387`. The journals hold home readings only. Later material evolution needs its own check.

The [first receipt theorem](../../../../../../Lean/Geometry/ObserverReceiptShells.lean) gives the count $t_i(x)$ of first receipt of home $x$ as shortest distance in attended contacts. With retention and all earlier-version consultations, the [layered order](../../../../../../Lean/Geometry/SourceNetLayeredOrder.lean) gives
$$
(i,m)\preceq(j,n)\quad\Longleftrightarrow\quad m+D_{ij}\le n,\qquad D_{ij}=t_j(i).
$$
This is the full consultation relation. Keeping only the supplier credited with the first copy can erase dependencies. Counts label records throughout.

**Retrospective masking.** The original panels and outcomes were known. This tests recoverability from a smaller input, with no statistical generalization claim. [The decoder](masked.py) removes the seven receiver origins and three other homes from the joined table of 152,773,440 origins. It keeps the complete list of remaining reports that reached some receiver at count one. Seven reports survive. The three other omitted homes are each adjacent to an attended report above count two everywhere, so their removal cannot hide a first neighbour.

1. Neither C nor B has an outside first neighbour on that list. For any retained $x$ read at count two by such a receiver, the intermediate home must be on the panel. Otherwise it too lies in the overlap, since every $t_i(x)+1$ fits its prefix, and would be on the list. A unique panel member with $t_j(x)=1$ identifies that intermediate home. This forces $C$'s three contacts and $B$'s contacts with $B^-,B^+$. For every other pair some retained $x$ has $|t_i(x)-t_j(x)|>1$, excluding another direct contact.
2. Give those five edges length one. For any two receivers also allow a path of length $t_i(x)+t_j(x)$ via each retained $x$. Take shortest paths on these seven vertices. Each candidate path exists. Each resulting bound plus one lies within the corresponding receipt horizon, so every first step outside the panel lies in the common overlap. A shortest real path either stays among receivers or first leaves at some such $x$. The prefix before the exit uses the five edges, and the remaining distance from the last receiver via $x$ is one of the allowed lengths. Thus the bounds are exact.
3. This recovers **42 of 42 directed counts**. The maximum absolute difference alone underestimates six of the 21 unordered distances by two. Removing the only first neighbour report for $A_1$ breaks the proof of a unique contact. Neither the decoder nor the order theorem needs an angular coordinate.

For each further home use its attended neighbours' reports, adding one to their minimum at each receiver. All **21 of 21** hidden readings return. Including a declined contact at home `1451666023` instead makes the three distant counts early by two. For $X=$ `1510014976` just two of its neighbours, `1510735872` and `1510014979`, already force all seven readings. Each pair differs by two. Both are within one of the omitted count, hence [their midpoint is forced](Diamonds.lean#L147). Observer 0 sees 9,280 and 9,278, predicting **9,279**. The full vector is $(9279,9278,9280,9280,7395,7394,7396)$. This establishes a threshold for a home event. A freely moving light signal would need its own identification.

## One chart for the records

Keep the seven chains through their certified stops and **only the home event** of $X$. Apply [RER, common chart and minimum spatial dimension, `prop:shared-patch`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L22414). Use its listed positions, the label 3000 for $X$ and common comoving time labels for the seven receivers. These are choices for a fit. The [integer check](order.py) gives
$$
D-1+1/5000 < \|x_i-x_j\| < D-1/5000
$$
for all 28 distinct pairs of positions, taking $D=t_i(X)-3000$ for the seven involving $X$. Their distances exceed 3000 so no receiver event precedes $X$. For either $\eta(n)=n$ or $\eta(n)=L(1-e^{-n/L})$ with $L\ge10^{12}$ the loss in any positive gap is at most $13952^2/(2L)<1/5000$. Thus the threshold check covers **2,910,676,142 comparable and 832,741,459 incomparable unordered pairs**. The de Sitter metric in this chart is $(1-\eta/L)^{-2}(-d\eta^2+d\mathbf x^2)$. The lower endpoint of this example family is in fitted units. It is no estimate of a physical horizon.

Within spatially flat comoving charts with a common strictly increasing conformal time list and nonincreasing increments, the RER sector bound $1883/3728-2/9278>1/2$ excludes a plane. These restrictions carry the dimension claim. [The four-coordinate code for the full overlap](../receivers/README.md) solves a different distance problem. Its quotient by a direction does not select this Lorentz chart.

**Control on extension.** Replacing $X$ by the two homes `1548243015` and `1451666023` in the same receiver panel [requires](FLAT_CHART.md) $1<243493/250000$ for exact light-cone order in a spatially flat comoving description with nondecreasing scale and equal proper steps at C. The calculation uses their readings. Allowing one extra relation fits the separate control panel. That fit places `1451666023` before $A_2(2938)$, one count too early. It cannot be used as an exact extension.

**Independent angle test.** The [two registered port triads](bearings/README.md) cannot both be read as the same regular icosahedral bearings in this family of charts. The [clock extension](bearings/clocks/README.md) removes the common affine calibration. Keep the measured 3729 threshold between C and B⁺. The chart above permits different angles.

## A two-way correspondence for the scalar sector

**Hypotheses.** Take a faithful causal placement of the finite order in a single conformally flat chart, a signal speed of one and one common calibration of the [two ordered channels](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/RECIPROCAL_SEAM_SURFACE_SKY.tex#L324). In the regular Gaussian limit, write $q^2=E^2-|\mathbf p|^2$ on the timelike spectral support. The surface value $A$ and signed normal derivative $B$ give
$$
\Phi_z=\cos(qz) A+\frac{\sin(qz)}{q}B .
$$
Here $A,B$ are field channels. The same letters in the panel names designate receivers. Access to a whole parent time strip and its filters is a premise. One time slice of the sky lacks the depth information. [RER, `prop:observer-ball`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L23178) expresses the same free field through the spherical history $u\Phi(u,u\mathbf n)$, with two angles $\mathbf n$ and a calibrated front parameter $u$. See also [Brunetti and Moretti, `5.2](https://arxiv.org/pdf/1009.4990#page=21) for the null boundary representation.

**Construction.** Pick any auxiliary cut $\eta_*<\min_e\eta_e$. Each event $e$ is the upper tip of an open diamond with centre on that cut,
$$
r_e=\eta_e-\eta_*,\qquad
D_e=\{(s,x):|s-\eta_*|+\|x-x_e\|<r_e\}.
$$
The cut is a convention for comparing regions. A different admissible cut gives the same inclusion order. No common time zero for observers is required. The two fitted families above lie inside a parent diamond $P$ of radius 14,000 centred at C on the cut $-1$, by checking the last event of each chain and $X$. This bounds the required ideal field region. The archive does not give observer 0 a calibrated strip of that extent.

Use **one** unitary $U$ from the surface to the volume representation in [`prop:seam-fold`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20655). By [`prop:seam-diamond`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20341), $U^*\mathcal A_\Phi(P)U$ is generated by the two channels in the parent strip. Associate to $e$ the surface operators
$$
\mathcal S_e=U^*\mathcal A_\Phi(D_e)U.
$$
They may use the whole strip. This is a retrospective reconstruction. An event label need not be an operator, and a receiver at that event need not have contemporaneous access to that strip.

**Theorem.** Suppose the local operators are nested under inclusion, operators in spacelike separated regions commute, and every open subdiamond contains two noncommuting operators. Then
$$
e\preceq f
\quad\Longleftrightarrow\quad
\|x_e-x_f\|+r_e\le r_f
\quad\Longleftrightarrow\quad
D_e\subseteq D_f
\quad\Longleftrightarrow\quad
\mathcal S_e\subseteq\mathcal S_f .
$$

**Proof.** The first equivalence uses the chart and cancels the auxiliary cut. The triangle inequality gives the forward geometric implication. Nesting gives inclusion of the operators. For the converse, suppose $d+r_e>r_f$ where $d=\|x_e-x_f\|$. Starting at $x_e$, move directly away from $x_f$ by any $k$ strictly between $\max(0,r_f-d)$ and $r_e$. At coincident centres use any direction. On the same cut a diamond of positive radius below both $r_e-k$ and $d+k-r_f$ at this point lies inside $D_e$ and is spacelike to the whole of $D_f$. This disproves geometric inclusion. Choose two noncommuting operators in the little diamond. Inclusion of $\mathcal S_e$ in $\mathcal S_f$ would make the second commute with the first by locality, a contradiction. The same argument works after the common unitary change of representation.

[Lean](Diamonds.lean) verifies the separator, both inclusion equivalences, the implication from a faithful chart, and the direct version using a measured count $D$ and strict clock and distance margins. The field hypotheses remain explicit. For the scalar field the first two are [isotony and Einstein causality](https://arxiv.org/pdf/1904.04051#page=13). For the third, take Weyl operators for compactly supported conjugate Cauchy data in a small ball, with symplectic product $\pi$ by rescaling. They anticommute. If $V$ is the second unitary, $W$ the first and $Y$ belongs to the excluded region, $2=\|[W,V]\|=\|[W,V-Y]\|\le 2\|V-Y\|$. This gives a unit operator-norm separation. Realizing the operators with bounded detectors needs a separate error budget.

## A comparison that distinguishes the two sides

This is a prediction conditional on the fitted frames and the scalar calibration. It uses the first two counts of the named receivers. On the common cut take test diamonds $G_\pm$ of radius $1/10$ at $(0,0,\pm 8/5)$. The [rational distance check](test_order.py) gives the following in both chart families.

| Test | $C(1)$ | $A_1(1)$ | $A_2(1)$ | $A_1(2)$ and $A_2(2)$ |
|---|---|---|---|---|
| $G_+$ | inside | inside | spacelike | inside |
| $G_-$ | inside | spacelike | inside | inside |

Choose the same pair of conjugate smearings in the two reflected balls, with symplectic product $\pi$ within each. The group commutator $W_\sigma V_\tau W_\sigma^* V_\tau^*$ gives $-I$ for equal signs and $+I$ for opposite signs. A controlled phase comparison with a reference can distinguish the two results. Reversing the sign of the normal derivative in one apparatus exchanges the assignments. The common reflection of both is a convention.

To test this on the law, fix the clock marks, gains and spatial frames on separate comparisons. Independently identify the second apparatus with the named receiver's operations and reserve its cross comparison. Building both apparatuses by applying the assumed decoder would only check the algebra. [RER, `prop:seam-cuts`](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/MATERIAL_CARRIER_MOTION.tex#L20800) gives an alternative using a single before-or-after comparison of prepared pulses. Its settings belong to a different experiment. [Paired surface reports](https://github.com/FloatingPragma/observer-patch-holography/blob/archive-2026-12-17/paper/tex_fragments/PAIRED_OBSERVER_SPACE.tex#L35) also give a candidate third coordinate $\sqrt{ab}(y_A-y_B)$ when null labels match and the longitudinal split is adjustable. Testing the identification with the signed scalar depth requires both readings on the same preparations.

## A first delivery need not be light

Take $u_i=A_i(0)$, $c=C(1)$ and $v_j=A_j(2)$ for the three neighbours. The $u$'s are pairwise incomparable, as are the $v$'s, and $u_i\prec c\prec v_j$ for all nine pairs. The six crossings with $i\ne j$ are first reports through C's slot at the recipient.

In a faithful convex conformally Minkowskian patch, null separation of the endpoints forces both legs through $c$ onto one null generator by equality in the triangle inequality. Two incomparable future endpoints cannot lie on the same outgoing generator. The past argument is identical. The null crossings form a matching, so **at least three of the six are timelike**. This bound is sharp for the seven events alone. With $c=(0,0)$, take $u_i=(-1,-n_i)$ and $v_j=(1,n_{j+1\bmod 3})$ for three distinct unit vectors. Scaling all vectors by a common factor strictly between zero and one makes every crossing timelike with the same order.

The [archive check](certificate.json) verifies the crossing reports also at all 53, 205, 845 and 3,557 three-neighbour centres on complete Levels 1–4. The counts are local with multiplicity. The timelike bound is a consequence of a faithful chart. No speed was measured. A broken two-leg null path may itself connect timelike endpoints.

## What this decides

The same surface history can represent the consultation order and the free field **conditional on** the chart and field hypotheses. Pulling field operators back through a chosen chart does not independently select that chart. Under a smooth positive conformal rescaling the order persists, and a conformally coupled scalar with corresponding probe rescaling gives the same local algebras. An independent comparison of matter clock rates, optical ranges or absolute field gains is needed to select the scale. The source-dependent change in proper area at equal reconstructed volume in the [entropy comparison](../entropy/README.md) remains a further premise of gravity.

## Reproduce

From the RER root run the portable checks below. An archive run uses the [joined table](../receivers/stream.py) in `OPH_STAGED_202/v5-matched.bin` and the downloaded campaign's `observations` folder in `OPH_V5_OBSERVATIONS`. The Level 202 script checks 28 rational windows, then counts the pairs by chain lengths. The tests recount them by launch. The small-sphere manifests are in the certificate. Use Python with assertions enabled.

```sh
mod=model.candidate_laws.reciprocal_seam_v5.research.holography
d=model/candidate_laws/reciprocal_seam_v5/research/holography/diamonds
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Diamonds.lean")
```

With the two paths set, regenerate both receipts. If the joined table is absent, create it once with `.venv/bin/python -m "$mod.receivers.stream" "$OPH_STAGED_202/v5-matched.bin" --input "$OPH_V5_OBSERVATIONS/level202-r13952/journals"`.

```sh
.venv/bin/python -B -m "$mod.diamonds.order" "$OPH_STAGED_202" "$OPH_V5_OBSERVATIONS"
.venv/bin/python -B -m "$mod.diamonds.masked" "$OPH_STAGED_202" "$OPH_V5_OBSERVATIONS"
```
