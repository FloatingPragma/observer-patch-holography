# Which extra reading would support an exterior force?

**On 256 completed preparations the three groups already know the same answer.** At contact depths 6, 7 and 8 the observers can identify both the opening and all four funding choices just by pooling the incoming contact lists on their books. Changing the weights of these preparations cannot make their three complete classical record entropies differ. This limits one proposed source of the exterior signal in OW-26 and OW-27.

## What the observers recover

Use all sixteen [bounded Level 202 openings](../../../../parity/fresh/README.md) from 1510 through 1525 and all sixteen grants per opening. Read the original source adjustment between its admission and ordinary clearance. Each observer lists the incoming slots in local order. The group pools these lists by observer identity. The laboratory supplies the enrollment, the two boundaries of the reading and access to the completed books. Empty lists and lengths count. No payload, outgoing contact, seed label or common clock enters the comparison.

| Contact depth from 0 | Observers | Distinct lists of lists out of 256 |
|---|---:|---:|
| 5 | 55 | 254 |
| 6 | 80 | 256 |
| 7 | 110 | 256 |
| 8 | 145 | 256 |

At depth 6, keeping just the number of receipts at each home gives 251 possibilities. At fixed opening there is also a proof independent of these counts. All five possible grant sites are inside. On each completed adjustment, issues minus receipts equals the local grant, since the same resident balance is restored. They therefore recover every switch. The [affirmative funding witness](../../../../../../regional_algebra/INTERIOR.md) explains the local accounting. The pooled receipt test goes further by distinguishing the openings too. [Replay](exterior.py)

Let $J$ label one of the 256 preparations and $X_R$ the original interior record at a given depth. In this archive $X_R$ is a function of $J$ and, at each of the last three depths, conversely. Thus $H(X_R)=H(J)$ for **any** weights, including correlations between openings and grants. The same holds at fixed opening. Extra deterministic processing of the same input cannot lift this equality if those distinctions are retained. At uniform weights the three first derivatives vanish in every normalized direction. This last statement also holds for a fresh uniform distribution at each fixed opening.

## A two-band prediction with no fitted normalization

Ask observers for independent areal radii $0<a<b<c$ and their motion and image comparisons on the same regions. Contact depth supplies no distance. Apply the [weak static spherical shell identity](../../../../../../shell_survey/WINDOWS.md) to first order about its reference. Write $U_{ab}$ for the average of $r^2\delta(2g_{\rm lens}-g_{\rm motion})$ with uniform weight in squared radius. A compact change producing the same inverse-square acceleration for slow motion and deprojected lensing throughout the exterior gives $U_{ab}=U_{bc}=\mu$. This equality is a test of the joint exterior account. A claim about slow motion alone need not satisfy it.

Take a common positive entropy per area $\eta$, and write $x,y,z$ for $\eta B_R$ at the three radii, where $B_R=-\delta A_R+2\delta V_R/R$. If the two means agree and $k=4\pi\eta\mu/c_{\rm light}^2$, the two survey equations give
$$
 by-ax=k(b^2-a^2),\qquad cz-by=k(c^2-b^2).
$$
Eliminating the common slope gives the observable requirement
$$
 k(c-a)= c\,\frac{z-y}{c-b} - a\,\frac{y-x}{b-a}.
$$

**The recorded classical entropy slopes alone give $x=y=z$ and force $\mu=0$.** No choice of the common conversion, source weights or three distinct ordered radii rescues a nonzero common strength. At the uniform reference even separate finite positive conversions give zero in both bands. This result tests identifying $\eta B_R$ with these classical slopes. It makes no assignment of a physical radius to a layer and gives no verdict against the law or against other sources. The [inner comparison at 6](README.md) is on cuts 3–5, where the groups can miss grants.

**How much must be missing?** Suppose $x,y,z$ are each within $\epsilon$ of the same slope $s$. The identity bounds both differences by $2\epsilon$, yielding
$$
 \epsilon\ \ge\ |k|\frac{(b-a)(c-b)}{2b}.
$$
This bound is sharp with free $s$. For $k>0$ set $\epsilon$ to equality and $s=k(a+b)+\epsilon(a+b)/(b-a)$. Then $x=z=s+\epsilon,\ y=s-\epsilon$ satisfy both survey equations. Negate all readings for $k<0$. At the uniform reference $s=0$, adding the survey equations forces the stronger bound $\epsilon\ge |k|(c-a)$. The three values $k(R-ac/R)$ attain it. These are bounds on changes in entropy units per unit exposure. [Lean proof of elimination, zero common strength and general error bound](Exterior.lean)

## The missing comparison

For nested records the two missing differences are the slopes of the extra information supplied by each new group given the inner one. For example, with a richer record $Y_R$ retaining $J$, write $H(Y_R)=H(J)+H(Y_R\mid J)$. The measured mixing term cancels. In a quantum description retaining the same orthogonal records, the counterpart is the average entropy within each sector. That contribution needs its own derivation or measurement.

A positive common strength requires the outer increment per unit width, multiplied by $c$, to exceed the inner one multiplied by $a$. Test this by holding each preparation fixed while measuring which further distinctions the two new groups can record, then comparing their conditional entropy changes under the same source variation. A repeated fixed book gives zero in this test. Any candidate still has to satisfy both survey equations, with independently calibrated radii, motion, light and residuals. The difference alone cannot establish them or determine $G$.

Run `python3 -IBS exterior.py` in this directory. From RER’s `Lean/`, run `lean -DwarningAsError=true ../model/candidate_laws/level_indexed_repair/experiments/cut_variance/nested_sources/annular_balance/regional_algebra/stock/reference/sector/free_arrival/overlap/Exterior.lean` with the pinned toolchain. This proof uses only the Lean standard library.
