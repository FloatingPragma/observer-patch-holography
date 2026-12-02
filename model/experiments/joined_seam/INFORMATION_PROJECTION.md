# Information projection on an accepted joined-seam overlap

After one accepted joined-seam repair, two observers compare a shared fair bit with their own private records. With the declared detector below, each obtains the unique local information projection for a mismatch rate of `1/4`. They obtain the same complete outcome laws after reversing both the repair request arrival order and their local read order. Their coarse pair of marginal records nevertheless leaves joint error probability undetermined. A terminal comparison of the two private records measures that probability. [Exact replay](information_projection.py) · [Record weights](information_projection_records.json)

## Observer protocol

Use the existing guarded repair on ports `(1,0,82)` of the 20-cell carrier. A sharp double at port 1 commits the internal seam `(1,0)` at the first booked service slot. Its accepted collar stores the shared coin $X$. The gateway is quiet in its service slot. The three subsequent blank-collar $\pi$ contacts `(1,82)`, `(0,10)` and `(10,20)` carry the original weak pair to ports 20 and 82 without reopening the accepted collar. The two patches contain cells `(0,1)` and `(0,6)`, with the accepted collar in their common cell. They both read its same diagonal coin record. [Guarded repair and blank-collar exchange](SAME_SOURCE_EPOCH.md)

Each private cell has a fresh double and a vacant port on a separate internal seam, `(12,13)` or `(72,73)`. A local strict write to each supplies a private fair coin $F_i$. The private preparations are independent and their contacts are disjoint from the delivered rails. The observers read their weak basis and record $Y_i=X\mathbin{\mathrm{xor}}(Z_i\land F_i)$. In the aligned arm, observer 1 labels the up reading by $Z_1=1$ and observer 2 labels the down reading by $Z_2=1$. The weak pair then gives equal $Z_i$. The reversed arm relabels observer 2's up reading as $Z_2=1$, so the two $Z_i$ are opposite. Both arms keep the same sharp preparation, signed accepted collar, flights, raw weak basis measurement, separate auxiliary writes and shared coin. The change is a declared local decoder setting. Mismatch probability follows from the actual write and detector weights given this protocol. The choice of decoder supplies the target mismatch for this fixture.

The primary accepted column has four diagonal outcomes, each with weight `1/4`. Each auxiliary write has four diagonal outcomes, also with weight `1/4`. The replay retains all 64 elementary detector leaves, including the private coin and auxiliary stock readouts in the branch labels. Their weights and public outcomes agree branch by branch for both repair request arrival orders and both local read orders in each arm. The detector copies only the common classical bit and the local measurements commute. The omitted arrival tape is separate, as in the guarded repair replay.

## Local minimizer and joint comparison

Take the optimizer variable to be the joint classical **transition-outcome distribution** $P(X,Y_1,Y_2)$ of the displayed records. The coarse cover exposes only the public marginal laws of $(X,Y_1)$ and $(X,Y_2)$. The raw weak outcomes, private auxiliary coins and stocks, detector setting and three-bit joint comparison are outside this cover. The local reference is the restriction of the uniform law on all eight triples and the weights of the two patches are both $1/2$. The proposed feasible family $\mathcal K$ fixes only $P(X=0)=1/2$ and $P(Y_i\ne X)=1/4$ for each $i$. These are the same coarse constraints in both decoder arms.

Write $E_i=Y_i\mathbin{\mathrm{xor}}X$. Relative entropy to the uniform local reference is $\log 4-H(X,Y_i)$. Since $H(X,Y_i)=H(X)+H(E_i\mid X)$, the unique local minimizer has $E_i$ independent of $X$. The fixed mismatch then gives the table $(3/8,1/8,1/8,3/8)$ in the order $00,01,10,11$. Each arm attains this table for both patches. This proves minimization on the local record family for the declared reference and weights.

For every $q$ in $[0,1/4]$, a joint distribution in $\mathcal K$ can take $X$ fair and set

\[
 P(E_1,E_2\mid X=x)=(1/2+q,\ 1/4-q,\ 1/4-q,\ q)
\]

for both $x$. All choices give the same optimal local records. Thus restriction to the coarse cover fails injectivity on this explicitly reduced family, and the sum of local relative entropies cannot distinguish the extensions. If one instead minimizes the full three-bit relative entropy to the uniform reference under the same constraints, conditional entropy gives independent errors and $q=1/16$. This is a distinct inference about a different objective.

The terminal comparison on the aligned detector yields $q=1/8$ and $P(Y_1=Y_2)=3/4$. With the declared reversed decoder it yields $q=0$ and $P(Y_1=Y_2)=1/2$. This controls what the coarse constraints omit using the same underlying stock and raw read protocol. Including the setting or raw private detectors would change the cover and the feasible family. The counterexample applies to the displayed coarse cover.

The joined overlap therefore supplies the bounded observable content of FT-PROJECTION with a declared detector. Full finite A3 still requires the source-generated observer grammar and factorization theorem, the complete constraints and exact reference and weights derived on that domain, and an injective cover there. The run does not establish optimizer selection by the unaugmented joined law. [FT-PROJECTION](../../evaluation/EVIDENCE.md#ft-projection) · [Finite A3 premise](../../../paper/tex_fragments/PREMISE_BASIS.tex)

Replay from the RER root.

```sh
python3 -B -m model.experiments.joined_seam.information_projection --check
```
