# A source reading predicts how often a second observer can receive a message

A local source meter on Y–Z predicts an independent reading at B, two contacts away along Z–Y–X–B. On the five [Level 10 routes](balance.json), let $W$ be the mean increase in the electric term on Y–Z, in the declared units. Let $a$ be the fraction of trials in which B receives X's scheduled comparison. For all mixtures of the three permitted source loads,

$$
a=1-2W.
$$

A binary message on X has capacity $C=a\log 2$ nats per attempted comparison at the specified electric reader. The recorded load entropy and this capacity obey an exact saturation and first-variation law. Converting the capacity to proper area requires an independent geometric measurement on the same preparations.

[Deposited run manifest](../../../cloud/receipts/level10/manifest.json) · [43-owner excerpt](level10.json) · [Extraction](records.py) · [Branch and detector checks](boundary.py) · [Lean proof](Boundary.lean) · [Tests](test_boundary.py)

## 1 · Substrate and registration

The live v5 job is `20261216-v5-r13952-02`, complete Level 10, seed 2026120113, electric shot 0, one ordered pass. Its manifest SHA-256 is `f08c68dc0f6df2f934486bf2461edbc318283a85d58f12522b5bc876b05e7667`. These five cases were selected by their contact structure. The last was sought to show that the instrument also records a lost appointment. No frequency estimate uses this selection.

| X | Receiver B | Relay Y | Source Z | Partner D | Y's signed change on Y–Z | B's outward minus returned reading |
|---:|---:|---:|---:|---:|---:|---:|
| 1918283 | 1918280 | 1918281 | 1920390 | 1918286 | 0 | +1 |
| 2654613 | 2654615 | 2654646 | 2654647 | 2654652 | 0 | 0 |
| 4509390 | 4509391 | 4509385 | 4509387 | 4509206 | 0 | −1 |
| 14224917 | 14224919 | 14224950 | 14224956 | 14224951 | −3 | 0 |
| 12593414 | 12593415 | 12594697 | 12594699 | 12594702 | −3 | No appointment |

The recorded gate order at Y is D, Z, X. Y and D first meet as a vacancy and a double. Y is Z's first contact and X's last. X and B begin with original singles. The earlier inputs to X and all inputs to B are protected by equal-load comparisons. Following all earlier incident services confirms this from the home loads. The sibling ballots, two pointed charts and enrollment award X the exclusive proposal to B. A lost reference does not transfer this reservation to another sender.

The [checker](boundary.py) reconstructs this order, the two ends of each relevant primary write, the family gate and X's eligibility. It then checks B's independent signed comparison and its copy of X's detector bits. A measured zero at B includes both an assigned slot and a detector copy. The erased case lacks both. The two bottom rows rule out a trial-by-trial rule that a nonzero source change always blocks the appointment.

## 2a · Source, boundary and held-out comparisons

Take fresh sharp copies on a chosen route, retaining all ballots, other inputs and the rest of the sphere. Let $p=(p_0,p_1,p_2)$ describe the load that Z and Y record at their comparison. Use the native [sharp placement law](../../../SPEC.md#primary). For a binary communication trial, independently encode a weak single 4 or 5 at X. Every sharp source label and all five single labels at X are checked. The deposited shot supplies examples of the mechanism. The mixture predictions sum the exact branch law on fresh preparations.

The source bank can be prepared **at fixed total label inventory**. The seven [reserve owners](balance.json) have labels 0 through 6 respectively and no enrolled gateway. On matched copies exchange Z's initial label with the reserve of the desired label 0, 1 or 6, and X's with the distinct reserve for 4 or 5. All 30 assignments preserve the entire label multiset. This is a preparation choice. It can change home reports and preparation work. It does not establish fixed proper volume or a fixed total energy budget.

Y reads the signed electric change $j$ on its Z contact and computes $j^2/18$ against the blank link. B compares the outward and returned fields on its X slot on a booked copy. On B's matched terminal stop record the refusal symbol if that slot received no booking. This uses an agreed stop and local slot accounting. No timeout from elapsed global time is presumed. The primary and booking orders specify the events. Their dependency ranks provide no elapsed times. The source and receiving endpoints are disjoint, and B needs neither Z's label nor a private coin.

**Proof.** Write $\chi=p_0+p_2$. The strict opener gives Y a weak single with charge 0 or −3 equiprobably. Z's single holds with certainty. For a vacancy or double at Z, v5 exchanges with probability $1/2$. In that case the charge changes by three thirds in magnitude with probability $1/2$. The other orientation is electrically silent. Thus

$$
\Pr(|j|=3)=\chi/4,\qquad \mathbb E j=3(p_0-p_2)/4,\qquad W=\mathbb E(j^2/18)=\chi/8.
$$

Only the first exchange can bring a nonsingle to X's final contact. There a fresh, independent fair placement sends the nonsingle to X with probability $1/2$. X loses its reference exactly on that event. Hence $\Pr(\mathrm{loss})=\chi/4=2W$ and $\Pr(|j|=3,\mathrm{loss})=\chi/8$. The source and loss rates coincide while their joint law separates the events. Ordering Y–X before Y–Z instead preserves $W$ and always grants the seat. This order intervention tests the causal inference on a changed schedule.

On a grant the inverse exchange restores the electric link. B measures $q_X-q_B$ by subtraction. The two allowed messages differ by three thirds, independent of $p$. Both have exactly the same grant probability. The resulting channel passes the bit or records an erasure independent of the bit. For a message distribution $m$ its mutual information is $aH(m)$ because an erasure leaves the prior unchanged. The maximum is $a\log 2$ at fair input. Coding with two colour labels gives identical signed returns and zero capacity on this reader even at the same availability. These are capacities for specified alphabets and comparison records. Other detector settings can have different capacities.

The first strict visit costs $1/4$ on average. With equiprobable weak messages the mean Y–X price is $W/2$, so the changing contribution on the two monitored primary contacts is $3W/2$. Holding X at colour 1 instead gives $(p_0+16p_2)/72$ on Y–X with the same availability. The booked outward and inverse steps restore the link on their separate copies. These figures exclude other visits of Z and D, preparation, work supply, readout and reset. No identification with total stress or mass is made.

| Held-out preparation $14p$ | Mean signed $j$ | $W$ | B's availability |
|---|---:|---:|---:|
| $(1,12,1)$ | 0 | $1/56$ | $27/28$ |
| $(3,8,3)$ | 0 | $3/56$ | $25/28$ |
| $(1,10,3)$ | $-3/28$ | $1/28$ | $13/14$ |
| $(3,10,1)$ | $+3/28$ | $1/28$ | $13/14$ |

These are predictions from the two fair services without a fitted coefficient. The actual comparisons on the five routes and the deterministic branch sums are separate evidence. The checker independently eliminates the unobserved homes using [the load and custody calculation](../../../marginals.py). It also reverses the order on every column. No finite-shot precision is inferred. For the coded electric signal an absolute error below $3/2$ thirds in the difference resolves the two messages if the refusal flag is exact. For estimates with absolute tolerances $\epsilon_a,\epsilon_W$, the predicted residual obeys $|\widehat a+2\widehat W-1|\le\epsilon_a+2\epsilon_W$. A source-independent grant fraction cannot fit both symmetric endpoints with errors below $1/28$ each.

## 2b · Which entropy premise closes

Let $S=H(p)$ in nats be the entropy of the **incoming load report at Z**. Use the declared native reference $p_*=(1,5,1)/7$. Its fivefold multiplicity is fixed independently by preparation. The fresh ensemble uses these weights explicitly. The identity $4a=3+p_1$ gives

$$
S+\frac{4\log 5}{\log2} C
=\log7+3\log5-D(p\Vert p_*) \le \log7+3\log5 .
$$

Thus the bound saturates at the reference, including the observed capacity there. The nonnegative divergence gives $S(p)-S(p_*)\le 8\log5\,[W(p)-W(p_*)]$. On every two-sided normalized differentiable source variation through that point,

$$
dS=8\log5\,dW,\qquad da=-2\,dW,\qquad
dS+\frac{4\log5}{\log2}\,dC=0 .
$$

[Lean](Boundary.lean) proves the binary maximum, exact bound including zero weights, saturation, finite inequality, derivative and calibration error implication. The code checks the law-specific branch and booking premises. This is a measured response on the declared boundary register. It does not count unobservable private placements as additional physical area.

To apply the [spacetime stationarity theorem](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) (`thm:record-stationarity`, [Lean](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)), establish the same properly ranged region and a fixed-volume variation. Test the two identifications
$|dS_{\rm region}-dS|\le\epsilon$ and $|\eta\,dA_{\rm proper}-4\log5\,da|\le\delta$
with an independent area survey and ordinary calibration. The generalized entropy residual is then at most $\epsilon+\delta$. In particular, a positive measured $dW$ would require contraction at the rate $\eta\,dA_{\rm proper}=-8\log5\,dW$ in the exact case. A fixed physical rim with a lost material reservation also gives all of the present readings. An independently ranged rim distinguishing those two cases, regional entropy including other records, and a calibrated conserved source are open. No spacetime dimension, gravitational coupling or de Sitter curvature is assumed in the comparison.

## Reproduce

From the repository root run

```sh
pkg=model.candidate_laws.reciprocal_seam_v5.research.holography.entropy
folder=model/candidate_laws/reciprocal_seam_v5/research/holography/entropy
python -B -m "$pkg.boundary"
python -B -m pytest -q -p no:cacheprovider "$folder/test_boundary.py"
(cd Lean && lake env lean -DwarningAsError=true "../$folder/Boundary.lean")
```

Add `--mounted /path/to/observations` to the first command to rehash the six complete Level 10 arrays before extracting and checking the stored 43-owner excerpt. The ordinary replay authenticates the local excerpt and the run manifest. It does not redownload the archive.
