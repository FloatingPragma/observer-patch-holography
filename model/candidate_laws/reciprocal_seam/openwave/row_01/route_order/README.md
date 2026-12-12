# Can both products leave by the dark exit?

**No, on the registered write.** When one conversion sends its two products around the same six contacts, either passage can register the dark exit. In a quarter of the trials the first product takes the dark exit. The second then always takes the other one. Two half charges would take the dark exit together in **3/8** of trials on sharp links.

The observers compare only the two exits. Nobody needs to choose a neutral product, read its partner, measure the field or calibrate a charge unit. A second passage removes an ambiguity in the first. The finite result identifies a whole unit on this instrument. Why the law chooses that electric write remains open.

[Choices and extension](DESIGN.md) · [Circuit](measure.py) · [Predictions and contacts](readings.json) · [Tree implication](RouteOrder.lean) · [Two passages](TwoExits.lean) · [Tests](test_routes.py)

## What the observers compare

On the Level 202 radius-3,000 camera, A (1569405423) carried a double and B (1569405422) was vacant. Their rank-eight comparison is the [same conversion in three nested catalogues](../order_stabilizer/catalogue/README.md). The ordinary recorded comparison with P is quiet. The experiment uses fresh replicas on that wiring. B retains its product and the five other loop stations start empty. The [Collider](../../row_09/sibling_flight/source.mjs) supplies the four signed conversion terms and the full exchanges. Neither B's label nor the private coin is selected. The [source receipt](readings.json) gives both enrollment slots and the two original service bytes for each contact.

| Route | Source | First neighbour | Next | Bright exit |
|---|---|---|---|---|
| A–P–X–D | 1569405423 | 1569405421 | 1569405413 | 1569405415 |
| A–Q–Y–D | 1569405423 | 1569405420 | 1569405414 | 1569405415 |

D and Y (1569405414) read which one is occupied. We call Y dark because an undisturbed zero-current comparison cancels there. The openings on the six links are the same for both routes. Hold free field propagation fixed. The current attached to each whole swap $S$ updates both facing electric copies within the same term. The coherent splitter $(I-iS)/\sqrt2$, phase convention, fresh vacancies, ordering and intermediate occupation measurement are supplied. These are exact simulator probabilities for the commissioned bookings. The archive contains no trials of this programme. Service ranks supply no time unit.

1. Split on AP. Make full exchanges on AQ, PX, QY, XD in that order, including exchanges between two vacancies. Split on DY. Read the two exits.
2. Bring the product back to A along D–X–P–A or Y–Q–A according to that reading. Exchange A and B. The first product now waits at B.
3. Repeat step 1 with the original partner using the same electric records. No one resets the links, reads a route, or discards a first exit.

| Sharp opening and additive responses | DD | DY | YD | YY |
|---|---:|---:|---:|---:|
| Registered, or reverse the two labels | 1/2 | 1/4 | 1/4 | 0 |
| Quarters or thirds | 1/4 | 1/4 | 1/4 | 1/4 |
| Two halves | 3/8 | 1/8 | 1/8 | 3/8 |
| Both zero | 1 | 0 | 0 | 0 |
| Retain a copy of each arm on the registered write | 1/4 | 1/4 | 1/4 | 1/4 |

## What the two exits imply

Let $u,l$ be arbitrary real responses of the two products relative to vacancy. For an incident product of response $q$, the two paths to Y have amplitudes $+1/2$ and $-1/2$. They record the same final material. Their electric displacements differ by $q$ times the oriented loop. This is a comparison of closed circulation, independent of the choice of origins at the endpoints. The loop has zero divergence. Both histories preserve the same change of the cut charge. No absolute balanced opening is needed.

Write $T_q$ for translation by that loop displacement with either consistent orientation. Up to a common translation and phase, the Y amplitude is $(I-T_q)f/2$ on the incoming profile $f$. A sharp profile displaced by any nonzero amount is orthogonal to the original. Thus D has probability 1 for zero charge and ½ otherwise. Averaging the two products gives ¾ exactly when one response vanishes. For weak responses $t,t-1$ after rescaling the contrast, this means $t=0$ or $1$. The product order is left unresolved.

A coherent opening can fool that single comparison. Equal halves of a parent of magnitude 3 on an equal-amplitude superposition of circulation 0 and 3/2 also give a D probability of ¾. Reversing just the last splitter phase on the registered sharp case gives ¼. Copying the arm gives ½.

**The second passage tests the missing premise.** For YY the known return from Y cancels the short path and the AB exchange adds the same translation in both histories of each product ordering. All these translations commute. The two Y amplitudes therefore compose. For a normalized pure profile the probability is

$$
P(YY)=\|(I-T_l)(I-T_u)f\|^2/16.
$$

The two original orders end with distinct products at B, and the private coin remains a separate record. Their probabilities add. The same argument applies to mixtures or to profiles with additional untouched registers. On the two-term opening which fooled the first test the halves give $P(YY)=1/8$.

On a nonperiodic ledger a nonzero translation fixes no nonzero normalizable vector. For a finite support, equality would require translating its largest occupied coordinate in both directions without leaving the support. [TwoExits.lean](TwoExits.lean) checks this argument for arbitrary additive vector coefficients, including the finite support of the first difference. More generally, on the real line with Lebesgue measure or on a sharp ledger with counting measure, a translation-invariant vector would have equal squared norm on every translated strip of one shift width. Finite total norm makes each zero. Thus $I-T_q$ is injective when $q\ne0$. If both responses are nonzero their product of differences cannot annihilate any nonzero profile.

Consequently $P(YY)=0$ and a positive first Y probability force exactly one zero. The second condition excludes an inert pair. With strict conservation $d=u+l$, the responses must be $0,d$ in some order and $d\ne0$. Every sharp sum of these released products is integral in units of $d$. [Closed cuts](../../experiments/return_balance/ClosedCuts.lean) address the additional coloured stocks. The implication concerns actual exit probabilities from the coherent instrument. No finite number of missing YY events certifies an exact zero. On sharp links the two hypotheses in the first paragraph differ by 3/8. On unrestricted broad coherent openings a nonzero displacement can give an arbitrarily small signal. A periodic pointer, unmatched arms, a hidden path copy or an intervening uncontrolled field evolution requires a different calculation.

## Why a tree cannot select the shares

Take *any* two charge assignments on the same material words. Write $r_v(x)$ for their difference at owner $v$ on word $x$ and let $x_0$ be the sharp opening. Compare circuits with the same material amplitudes and with link updates differing by exactly the local changes of $r$. This includes arbitrary additive choices of $u,l,d=u+l$ for strict writes and exchanges. It includes their coherent linear combinations, even when different paths move different loads.

Cut a tree at edge $e$ and keep the side $S_e$ containing its positive endpoint. The change of electric convention at $x$ is

$$
L_e(x)=\sum_{v\in S_e}[r_v(x)-r_v(x_0)] .
$$

Every other edge has both ends on the same side of this cut. Thus summing the differences of the outward changes gives $k_e-j_e=L_e(y)-L_e(x)$ for an allowed transition $x\to y$ with the two shifts $j,k$. [RouteOrder.lean](RouteOrder.lean) checks the isolated-cut identity and the resulting equality
$F+L(x)+k=F+j+L(y)$ edge by edge.

Translation by $L(x)$ conditioned on the material word is a unitary relabeling of the nonperiodic link ledger, identity at the opening. The equality intertwines corresponding operations on every term. It survives linear combinations, inverses where defined, composition and adjoining untouched records. Pointer reads that commute with the relabeling have identical probabilities. Applying the same argument at each recorded outcome covers adaptive bookings, with the same conditional probabilities when defined. This includes any comparison of several separated products implemented by those dressed operations and final occupancy readings. The [amplitude test](test_routes.py) compares every term after each of ten coherent tree exchanges on all eight assignments.

The precise boundary is the change-of-current condition. Under $r=tN$, with $N$ local load, even a bare non-diagonal weak turn preserves it. Under more general changes a bare turn mixing the two products need not. On a single edge start a separate input U beside vacancy, split, apply a supplied local permutation at both ends, then undo the split.

| Middle action | Recorded probability | What breaks the equivalence |
|---|---|---|
| Exchange U and L locally at each end, no link action | Original end occupied with probability 1 if $u=l$, ½ otherwise on a sharp opening | A changed weak gap alters the undressed turn's current deficit. A common charge per load cancels. |
| Exchange U and vacancy at each end, no link action | Other end occupied with probability 1 if $u=0$, ½ otherwise | The local drives change load and supply no compensating current. Even a common offset matters. |
| Use the full dressed exchange instead | Other end occupied with probability 1 on every assignment | Its link shift restores the required current. |

These separate gate tests use a known input. The bare load drive is a comparison intervention outside the registered closed circuit. A phase sensitive to the translated field can also distinguish assignments on a tree. The result does not extend to every conceivable instrument.

For the dressed comparison with occupation alone at least one independent cycle is necessary. On the chosen six contacts each edge is used once in the first passage. Omitting any one contact makes the graph including AB a tree. This is a minimum in that class on that wiring.

## Which premise remains open?

The [gauge theorem](../../../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L694) requires trivial represented loop action for endpoint-only coherent transport after strictification. [HolonomyInterference](../../../../../../Lean/Screen/HolonomyInterference.lean) compares the two paths by the closed loop. Here the untraced loop action is precisely the translation above. A one-product direction that survives it unchanged would have to be neutral. A requirement on an unspecified composite would be weaker. For example a group carrying $n$ weak stocks, $m$ of them lower, would give zero total displacement on a common loop at $t=m/n$.

Agreement on the observers' shared records does not require a one-product direction with trivial loop action. A physical booked path can leave a record of its route. The changed writes give exactly such alternatives without contradicting agreement at the two ends. The experiment resolves the choice made by the [electric rule](../../../SPEC.md#electric-seams). Independent selection of that choice stays open for [OW-01](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/MODELS.md#L101). [Issue 783](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690) allows this observer comparison. The [earlier review](https://github.com/openwave-labs/openwave/blob/97a9d53da034414ddb7b8cc43d15f5793e7b7114/openwave/xperiments/m10_oph/research/findings/m10_2_maintainer_review.md#5-the-three-rows) excludes credit for an assigned unit. Local Partial, expected 🚧, filing on hold.

## Replay

Release 20261203-electric-seams-v1, run manifest SHA-256 dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a. The receipt also binds the camera and Collider files. From RER with a sibling Collider checkout, Node, Python and pytest, run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_01/route_order
python3 -B -I "$p/measure.py"
python3 -B -m pytest -p no:cacheprovider -q "$p"
(cd Lean && for file in RouteOrder TwoExits; do lake env lean -DwarningAsError=true "../$p/$file.lean" || exit 1; done)
~~~

Only the optional write flag replaces the receipt. The circuit uses exact common-denominator sums of small Gaussian integers. The Lean files cover the stated finite implications. They do not independently certify the physical booking or the detector.
