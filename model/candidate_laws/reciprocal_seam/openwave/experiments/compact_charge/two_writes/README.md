# Two writes that can keep an oscillation inside

On the Level 202 opening, observers 1459180897 and 1459180908 see no change from two nearby transfers after one field comparison. Suppress either transfer and they see a signed signal. Both transfers together keep a persistent oscillation inside two rims. The two observers can infer its mean energy from their own squared reading, even with a third transfer left unread.

[Exact readings](readings.json) · [Opening and inference](measure.py) · [Collider reader](reader.mjs) · [Finite proofs](TwoWrites.lean) · [Catalogue](../../../../particles/observer_census/free_field/README.md)

## What the neighbours compare

Use release 20261203-electric-seams-v1, run level202-r7904, seed 2026120202, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. Compare the sharp electric changes from a common incoming reference. Orient each reading from the first owner to the second, in thirds of the electric unit. Each peer checks the opposite sign.

| Owners | Local seam | Change |
|---|---:|---:|
| 1459183005 to 1459183007 | 3 | $3u$ |
| 1459183036 to 1459183025 | 9 | $-3v$ |
| 1459183037 to 1459183029 | 45 | $3w$ |

Each strict write gives a fair bit by summing its squared native amplitudes. The writes have disjoint endpoints on the sharp preparation. The ordinary joint distribution is their product. Shot 0 has $(u,v,w)=(1,1,0)$. At the same bookings, sharp draws 50, 9 and 16 give 000, 100 and 010 with all other strict contacts in the patch unchanged. Only shot 0 is deposited. The replay finds every one of the 32 possible five-contact words through draw 118. Those witnesses establish accessibility. The weights come from the writes.

Observers around faces 7798960 and 7798966 take the difference of their circulations, $X=3(u+v)$. Both transfers also enter merged face 7798268 of area 9. Its initial circulation is $3(v-u+w)$. With no further current or initial magnetic difference, one [c2 step](../../../../SPEC.md) gives seam 24 the change $Y=(u-v-w)/27$. Its opposite face has no initial circulation. Seam 12 stays quiet at that comparison in all 32 runs. Both detector pairs lie off the rims. Later readings are simulation predictions under matched c3 records on a completion of the verified patch.

## Why the two signals cancel

Write $a$ for the difference of the two face unit vectors and $C$ for the oriented seam matrix. Both rims have unit area and the same counts of seams toward every exterior face. Consequently $C^TCa=6Aa$ and $a^TAa=2$. For the difference of 110 and 000 let $e$ be the added electric change divided by three. The two entries on the merged face cancel, giving $C^Te=Aa$. At every subsequent comparison the scaled electric change stays in $e+\mathbb R Ca$ and the scaled magnetic change stays in $\mathbb R a$. [Lean](TwoWrites.lean) proves this by induction. The Collider also checks twelve steps. The argument holds on every compatible completion for as long as the free step applies. It concerns a matched difference. Other writes can radiate.

The projected opening electric change is $X Ca/12$. In the [catalogue energy convention](../../../row_26/catalogue_source/), divide the conserved quadratic form by $2\kappa=36$. The compact contribution is $X^2/432$. On 110 the pair contributes $1/2$ in all, with $1/12$ in the oscillation and $5/12$ in a static remainder of zero circulation.

## What changes when the transfers agree more often?

Reweight the accessible words with $P(00)=P(11)=p/2$ and $P(01)=P(10)=(1-p)/2$. Keep $w$ independent and fair. This is a controlled comparison of records. The native opening gives $p=1/2$. Every separate contact keeps its distribution and the mean two-write field cost stays $1/4$. The receiving pair can infer the compact share from raw $Y$ alone or with $Z=Y+w/27$ when the third transfer is reported.

$$
\langle E_{\rm compact}\rangle
=\frac{1+p}{48}
=\frac{5/2-729\langle Y^2\rangle}{48}
=\frac{2-729\langle Z^2\rangle}{48}.
$$

The share is $1/32$ on ordinary openings. It rises to $1/24$ on agreements and falls to $1/48$ on disagreements. If the third bit shares the setting or becomes biased, the raw calibration needs a new check.

At the ordinary weights the Shannon entropy slopes per unit $p$ follow from $-\sum_i P'_i\ln P_i$.

| Retained readings $R$ | Shannon slope $H'(R)$ | Agreement information slope $\chi'_R$ |
|---|---:|---:|
| Either source bit alone | 0 | 0 |
| $X$ | $+\ln 2$ | 0 |
| $27Z$ | $-\ln 2$ | 0 |
| $27Y$ | $-\tfrac12\ln 3$ | $\ln 2-\tfrac12\ln 3$ |
| $(X,27Y)$ | 0 | 0 |

For the agreement bit $D=\mathbf1\{u=v\}$ the information derivative is
$\chi'_R=H'(R)-H(R\mid D=1)+H(R\mid D=0)$.
Either $X$ or $27Z$ already reveals $D$ exactly. The information is then the binary entropy, stationary at $p=1/2$. The raw receiver has two equally likely outcomes on agreement and four on disagreement.

The raw bins $-2,-1,0,1$ have probabilities $(1-p,1+p,1+p,1-p)/4$. Jointly $X$ and $27Y$ distinguish all eight triples, equally likely on ordinary openings. Thus the entropy slope depends on what the observers retain. The positive compact contribution redistributes a fixed mean cost. These are sharp transfer records and exact mean field responses, with no single-copy c5 noise bound. Converting their changes to an active gravitational mass would require the physical regional comparison and its independent geometric calibration.

## Replay

From RER with the [mounted release](../../../../RUNS.md) and sibling Collider checkout run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/experiments/compact_charge/two_writes
python -B -m model.candidate_laws.reciprocal_seam.openwave.experiments.compact_charge.two_writes.measure --verify
python -B -m pytest -q "$d"
src="$PWD/$d/TwoWrites.lean"
(cd Lean && lake env lean -j2 -DwarningAsError=true "$src")
~~~
