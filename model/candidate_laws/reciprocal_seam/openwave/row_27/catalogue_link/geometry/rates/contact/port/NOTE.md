# A prediction at both stations without knowing the source dynamics

If the first changed reading at **1360241374** is $(\eta,0,-\eta)$, **1360241312** sees that same triple. One comparison later their middle slots read **$\eta/12$ and $\eta/18$**. The source can already have changed again. The prediction survives because only one face carries the outgoing difference.

[Replay](read.py) · [Station readings](readings.json) · [Controls](test_port.py) · [Finite theorem](Port.lean) · [Three encounters](../NOTE.md)

## What to measure

Use the [15 owners](../../../../../../row_26/catalogue_source/stress/total/retained/ledger/NOTE.md) and [exterior supply](../../../../../../row_26/catalogue_source/stress/total/retained/ledger/pump/NOTE.md) on release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. These are computed follow-ups. Each exterior observer reads the three oriented electric means on fresh copies at consecutive local c6 counts. Use c3 to match their records.

Compare two arms with identical initial exterior electric readings and magnetic differences zero initially, including the shared face. Keep the exterior under the same free c2 update after launch, including unobserved contacts. Differences here are **mean** differences, without selecting outcomes. A signed source-minus-blank comparison as in the [contact test](../NOTE.md) qualifies. Subtract the direct signal separately for each launch. An exterior receiver that drives the field during flight would need a separate accounting.

## A test at every count

Choose any two such contrasts A and B. For any two fixed exterior slots $i,j$, observers can compute a number from the four histories up to count $n$. It must vanish at **every** $n$.

$$
 \sum_{k=0}^n \big[Y_i^A(k)Y_j^B(n-k)-Y_j^A(k)Y_i^B(n-k)\big]=0.
$$

The products are of means on separate preparations. This is a convolution. A pointwise determinant can be nonzero. Fixed linear convolution filters on either station preserve the equality if used on both contrasts. Even if the filter is unknown, no division or onset fit is needed. With absolute measurement errors at most $e$ and true slot magnitudes bounded by $M$, the residual is at most $(n+1)(4Me+2e^2)$.

### Why this works

Of 17 internal contacts, one has no face incidence. The other 16 touch only faces 0, 1, 2, 3. The enrolled bridge to the exterior has zero oriented face incidence. Only face 2 (77339, weight 19) also touches exterior contacts. Call its internal and external columns $g,c$. They have 14 and 48 nonzero entries respectively. The exact cross block of $K=CA^{-1}C^T$ is $K_{OI}=c g^T/19$. Further exterior faces cannot change it.

Write $S_n$ for the internal mean electric difference immediately before the free advance and $Y_n$ for its exterior counterpart. Eliminating the staggered magnetic increment gives
$$
 Y_{n+1}=2Y_n-Y_{n-1}-K_{OO}Y_n/9+c u_n,
 \qquad u_n=-g^TS_n/171,\qquad Y_{-1}=Y_0=0 .
$$
This uses linearity **outside**. $S_n$ can include new internal writes, feedback from flight, or means of a nonlinear coherent experiment. The unit of comparison and the external field step stay fixed. The conclusion concerns these electrical readouts.

Use any finite horizon $N$. Represent histories by polynomials modulo $z^N$, where $z$ delays by one record. Then $Y=U c+zTY$, with $U=z\sum u_nz^n$ and $T=(2-z)I-K_{OO}/9$. Iterating $H_0=0$, $H_{k+1}=c+zTH_k$ gives $Y=U H_N$ since the remaining term has factor $z^N$. [Lean](Port.lean) proves the staggered elimination identity, this factorization and the two-reader identity over a commutative ring with a nilpotent delay. The incidence checks and the representation as histories enter separately. Each history has its own scalar $U$ and **the same** exterior response $H_N$. The first nonzero vector has the form $\eta c$. At the next count an arbitrary additional multiple of $c$ cannot change either middle slot. There the signed entries of $-K_{OO}c/9$ are $1/12,1/18$ respectively.

For the [three encounters](../NOTE.md) this predicts the two middle readings at count four from the **observed** count-three first slot, $\eta=\Delta J/171$. For the [two equal-price messages](../paired/NOTE.md) the corresponding first slot lies between $3.71$ and $3.74$ times $10^{-10}$. Both codes therefore predict middle slots between $3.09$ and $3.12$ times $10^{-11}$ at 1374 and between $2.06$ and $2.08$ times $10^{-11}$ at 1312. No exchange model is needed once that first slot is read. A bound $e$ per contrast costs at most $13e$ or $19e$ when comparing the scaled middle readings to that first slot.

## Two different interior launches

On separate copies use either stock-restoring positive circuit below against silence. Keep the exterior at rest relative to that blank at launch. Each entry is a mean difference.

| Circuit | Either first slot at one | Middle of 1374 at two | Middle of 1312 at two |
|---|---:|---:|---:|
| 77348 | 5/171 | 5/2052 | 5/3078 |
| 77352 | 4/171 | 1/513 | 2/1539 |

At counts zero and one the electric differences vanish at every edge with an unobserved far face. Thus the second field is determined on the extracted edges and the third reading is determined at each of the six fully covered slots. After removing the common initial zero, all 45 convolution checks through relative count two pass. Three individually nonzero terms cancel in the last check on the first two slots of 1374. Their pointwise determinant at count three equals $-3345991/29161230552$.

Delay the second station one count on the second history alone and the first-slot residual at absolute count two becomes $-20/29241$. Add the exterior 77347 circuit to that history instead and obtain $5/1539$. The tests also check two computational continuations with a nonlinear internal drive through twelve waits. These longer numerical histories are diagnostics. The theorem applies to every fixed free exterior completion. An altered second shared channel can break the identity, or escape the first test when neither station sees it yet.

The null constrains relative waveforms. Agreement alone cannot certify a unique channel, fix elapsed proper time or turn an electrical response into a physical bearing. In particular, a common source-dependent delay of every exterior slot is invisible to the convolution test.

Run from RER with the adjacent Collider.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_27.catalogue_link.geometry.rates.contact.port
d=$(printf %s "$m" | tr . /)
PYTHONPATH="../large-defect-collider:$PWD" python3 -B -W error -m "$m.read" --verify --full
python3 -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Port.lean")
~~~
