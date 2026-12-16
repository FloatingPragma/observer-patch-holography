# Electric histories from the surface, and the depth a wave would need

[Registered sharp comparisons](../../../SPEC.md) · [Production records](../../../cloud/RESULTS.md) · [Exact counts and digests](results.json) · [Inverse](inverse.py) · [Wave](wave.py) · [Replay](replay.py)

**2a · Observer measurements and effective fields.** Pool the public incoming loads at each angular address in local order and the final loads. Add the change in charge between opening and closure at 1,695 of the 6,800 homes on four whole spheres. These data determine both signed readings on **all 8,976 visits**, including 1,462 nonzero transfers. The inverse uses no individual current, stock colour, private placement, random draw or hidden phase.

**2b · Shared records.** Match the two ends of a visit by gateway and reciprocal slot. Each owner counts its own enrolled comparisons. Aligning the first, second and third such records gives a definite table. Treating its columns as equal wave intervals is an additional hypothesis. Within the local unforced wave class below, 85 comparisons require a third inward layer. The pass itself is a surface process with local sources. The data do not select a physical radial scale, common clock, gravity or a de Sitter geometry.

## 1 · Substrate and angular registration

The evidence is sharp shot 0, one pass, seed 2026120113 of [campaign 20261216-v5-r13952-02](../../../cloud/receipts/campaign.json), SHA-256 `444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b`. Each run's manifest and all bytes read are checked against the [pinned inventory](../../../cloud/receipts/). No new simulation or release follows the primary pass here.

A supplied spherical atlas gives each triangular home two integer barycentric numerators within one of 20 oriented root triangles. The denominator is $3\cdot2^L$ at level $L$. Repeated midpoint subdivision and reversed sides reproduce every stored neighbour and return slot. This is the combinatorial chart of the Collider's angular subdivision. No length or delay enters the matching.

| Level | Homes | Charge differences read | Visits | Nonzero | Other nonzero differences predicted | Paths up to | Complete loops with nonzero circulation / readable |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 80 | 18 | 105 | 12 | 7 | 3 | 8 / 18 |
| 2 | 320 | 76 | 411 | 72 | 49 | 4 | 41 / 68 |
| 3 | 1,280 | 318 | 1,671 | 274 | 179 | 5 | 169 / 281 |
| 4 | 5,120 | 1,283 | 6,789 | 1,104 | 679 | 6 | 781 / 1,246 |

## Recover the signed field

**Proposition.** Fix the measured load history and the v5 charge table in thirds. Whenever the endpoint graph defined below is a forest, one charge difference per edge of that forest suffices to recover the field history. The ends sampled can be chosen from the load reports alone.

**Proof.** The next incoming load at each home gives its outgoing load at the preceding visit. For the last visit use the terminal load. Thus one knows whether an odd pair exchanged, without reading the stored coin. Where the pair was equal the transfer is zero. At a strict visit the charges before are $-3,0$ in known order and the two new single charges are $x,-3-x$ with $x\in\{-3,0\}$. At an opening single give its charge a variable $x\in\{-3,0,1\}$. Vacancies and doubles have fixed charge. Carry each variable forward through the identified exchanges. Independent orders of disjoint events give the same result.

An exchange always pairs one single with a nonsingle. Thus each signed transfer $J$ is either zero or a known offset plus or minus **one** variable. Discard variables absent from the field. Summing these expressions locally gives

$$D_i=q_i^{\rm final}-q_i^{\rm initial}=a_i+\sum_e M_{ie}x_e.$$

Each initial variable travels from one home to a terminal home. Each strict variable contributes opposite signs at its two terminal homes. All intermediate appearances cancel, so $M$ is an oriented incidence matrix. The columns are paths of transport or pairs of paths from a birth, independent of the dimensional interpretation. A home contributes at most one opening and one terminal single. The resulting endpoint graph has degree at most two. A closed transport column or cycle would leave a real circulation invisible. The replay verifies the absence of both on these four releases. It refuses such cases rather than assuming the discrete alphabet resolves them.

Each nontrivial component is therefore a path. Omit its middle home. On either side sum $D_i-a_i$ from the leaf towards the omitted home. Each sum leaves just the next variable, with its known orientation. Substitute back at the original visits. This is triangular elimination with pivots $\pm1$. It uses the rank of $M$ in differences, minimal for the real linear relaxation since distinct variables act on disjoint nonempty visit sets. This does not assert minimum information for every finite alphabet decoder.

The maximum absolute row sum for recovery of each variable or transfer from the selected differences is $\lceil L/2\rceil$ on a path of $L$ edges, at most **three** here. With exact load decisions, absolute error below $1/6$ per difference in charge thirds suffices for exact recovery by rounding the solved variables. The archived columns are integers. Independently rounded endpoint charges each need error below $1/12$ for that sufficient bound.

**Held comparisons and controls.** The query reads only the difference of bytes 6 and 5 of each selected `electric.i8` row. The worker takes these from the two endpoint charges. Replay reserves the signed slots 0–2 at both ends, the 5,105 other charge differences, and each pair of oriented face readings from `footprints.bin`. All agree, including 258 readable footprint incidences. Unenrolled visits stay absent. Of 1,613 fully read angular loops, 999 have nonzero signed sum. A single angular potential whose differences give every transfer would sum to zero around each loop. This control excludes that description of the integrated table.

On each sphere erasing a further selected charge difference allows two legal charge assignments with different currents and identical retained comparisons. For instance on Level 1, removing home 17 leaves an alternative differing in just one visit and changing only the differences at 14 and 17. These alternatives concern the permitted sharp charge assignments given the public loads, not another deterministic replay of the fixed seed. The checks reuse one pass. The two ends and the face aggregates are consistency readings, not independent statistical samples.

## A finite radial inverse, conditional on a wave law

For each owner set its opening change to zero and let $b,c,d$ be its cumulative signed changes after its first, second and third local visits. Hold a closed record constant for a rectangular table. All depth witnesses below require actual visits on the entire part of their cone that enters the test. Dependency rank is used only to sort incident visits.

Start with a restrictive question. Could a closed symmetric operator $A$ on just the three-visit homes propagate the observed screen tape by $y_{t+1}=Ay_t-y_{t-1}$? At the second and third stops this would give $Ab=c$ and $Ac=d+b$. Consequently $b^T(d+b)-c^Tc=0$. The exact values on the four sets of 53, 205, 845 and 3,557 homes are **18, 171, 412, 1,523**. This excludes that isolated symmetric system even without choosing the incoming velocity. Coupling to omitted homes, forcing, unequal time units or further channels can all evade the test.

Now ask which fields on layers $r=0,1,2,3$ reproduce the whole table in the following unforced class. Take the inward coupling $\beta$ equal to $1/2$ or $1/3$, use the three-neighbour angular Laplacian $L$, and put $A=I-L/6$. Supply zero preceding field on every layer, zero opening on the screen and zero outside the stack. The opening interiors $f_r$ are unknown. Use

$$u_{r,t+1}=Au_{r,t}+\beta(u_{r-1,t}+u_{r+1,t})-u_{r,t-1}.$$

**Inverse.** The first possible contribution of $f_r$ to the screen occurs at stop $r$ with coefficient $\beta^r$. Eliminating in that order gives

$$
\begin{aligned}
 f_1&=b/\beta,\\
 f_2&=(c-2Ab)/\beta^2,\\
 f_3&=\{d-3Ac+[3A^2+(2-2\beta^2)I]b\}/\beta^3.
\end{aligned}
$$

These are angular mixtures on increasing neighbourhoods. The transform is invertible, so any three screen columns admit a unique opening under each fixed calibration. The forward propagation verifies all entries in exact integer arithmetic. A fourth layer is invisible through these stops. Since $A$ is a stochastic symmetric matrix with spectrum in $[0,1]$, the full transfer spectrum lies in $[-2\beta\cos(\pi/5),1+2\beta\cos(\pi/5)]\subset(-2,2)$. Each mode has bounded oscillatory evolution. At $\beta=1/2$ the induced maximum row bounds of the three inverse rows are 2, 12 and 68 for errors on the cumulative screen table. This is a finite conditioning statement.

In each angular eigenmode this is the known-coefficient triangular step of [the finite boundary inverse](../../../../../../paper/tex_fragments/OBSERVER_SURFACE_DYNAMICS.tex#L1613), with [v4 implementation](../../../../reciprocal_seam_v4/research/carrier_motion/rail_radial.py). The separate [Jacobi uniqueness proof](../../../../reciprocal_seam_v4/research/carrier_motion/RailRadial.lean#L55) concerns pulse calibration. This v5 archive has no independent unit-pulse return series from which to identify the coefficients.

## Which depth is forced within the class?

**Local lower bound.** Allow different angular matrices $A_r$, supported on each home and its three neighbours, and distinct positive reciprocal links $B_r$ diagonal in angle from $r-1$ to $r$. Keep zero preceding data and no drive. At a home $i$, suppose $b$ vanishes through angular distance two and $c$ vanishes through distance one. Then

$$ d_i=(B_1 B_2 B_3 f_3)_i.$$

Indeed, $b=B_1 f_1$, $c=A_0 b+B_1u_{1,1}$ and $u_{1,1}=A_1 f_1+B_2 f_2$. Hence $f_1$ vanishes through distance two, and $f_2,u_{1,1}$ through distance one. Only the three inward links in reverse order can reach the observed third reading. This test allows signed angular matrices.

**Sign version.** Require entrywise nonnegative angular matrices and $B_1^2+B_2^2\leq 2I$. Multiply all readings by $s=\operatorname{sign}d_i$. Suppose $sb\geq0$ through distance two and $sc\leq0$ through distance one. Then $sf_1\geq0$ on the first region and $su_{1,1},sf_2\leq0$ on the second. At $i$,

$$
s u_{2,1}\le s(B_2 f_1+B_3 f_3),\qquad
s u_{1,2}\le s(B_1 b+B_2u_{2,1}-f_1).
$$

Using $d=A_0 c+B_1u_{1,2}-b$ now gives $0<|d_i|\le s(B_1 B_2 B_3 f_3)_i$. A two-interior-layer model gives the wrong sign or zero. Three interior layers suffice by the inverse. No coefficient fit enters this lower bound.

| Level | Quiet cones | Sign witnesses including quiet | Example owner | Local increments | Third opening for $\beta=1/2$ |
|---|---:|---:|---:|---|---:|
| 1 | 1 | 2 | 51 | 0, 0, −1 | −8 |
| 2 | 0 | 3 | 66 | 0, 0, −3 | −116/3 |
| 3 | 3 | 18 | 669 | 0, 0, +3 | +24 |
| 4 | 13 | 62 | 654 | 0, 0, −3 | −24 |

Each of the 85 listed witnesses was also reconstructed with its **own** charge difference excluded, choosing that home as the omitted root whenever it occurs on a path. The list results from a scan of the complete records. It is an exact finite comparison, not a prospective statistical selection. Dropping the deepest layer of the $1/2$ reconstruction preserves the first two readings but changes 51, 265, 1,002 and 3,983 third entries respectively.

**Limit of the inference.** The archived tests verify the signed screen histories. The wave round trip verifies the inverse. Two couplings reproduce those histories exactly. At Level 1 home 51 the deeper amplitude is −8 or −27. It is an effective coefficient, outside the range of any single charge difference. The fourth screen predictions of these closed three-layer models at home 43 are −1129/108 and −331/27, both outside the sharp cumulative range $[-4,4]$. There is no fourth visit in this pass. Extending either model as a literal continuation of that charge readout would fail its range constraint. A physical wave interpretation needs a calibrated source, matched clock readings, and a further independent response in the same units. An added layer or a drive changes that forecast. The actual ordered v5 exchanges remain a surface explanation of all three records.

## Reproduce

Set `observations` to the campaign observations directory containing `level1/` through `level4/`. Use the research repository root, NumPy and Python 3.11 or later. The replay reads the four manifests, neighbours, reverse slots, primary rows, electric rows and strict footprints. The [download guide](../../../cloud/README.md) gives their provenance.

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.radial
python -B -m "$pkg.replay" "$observations" --check
OPH_V5_OBSERVATIONS="$observations" python -B -m pytest -q -W error \
  -p no:cacheprovider -o consider_namespace_packages=true \
  model/candidate_laws/reciprocal_seam_v5/research/holography/radial
```

Without the mount the tests still exercise every registered two-stock branch, an ordered transport path and its cycle obstruction, and the complete Level 1 screen basis for both radial choices. Only the archive test skips.
