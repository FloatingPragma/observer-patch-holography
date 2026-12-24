# Can the opposite home hear a source?

[Hinge](../README.md) · [Plan and corrections](PROPAGATION_PLAN.md) · [Literal releases](propagation.py) · [Reversal proof checks](antipodes.py) · [Results](propagation.json)

**On Levels 1 and 2, the first nonzero change in the opposite home's average separates Hinge and its flat control for every tested source.** We tried every home as the source. Literal Hinge reached all 400 opposite homes. The flat control reached none by that average, even though 300 of the 320 Level 2 listeners saw changes on individual lanes. The flat cancellation of the mean holds at every refinement and every arrival. The proof does not force literal Hinge to reach every home above Level 2.

This is a calibrated comparison of repeated preparations on complete settled screens. The final law remains open. A home is a triangle of the screen. The opposite home is its image under the antipodal symmetry of the contact network. Neither their distance in space nor a global time enters the calculation.

## 2a · A single input from two legal releases

The controller fixes a tree, opening, vote rule and home h. Run the law. Repeat after reversing the three opening signs incident to h, in both directions. Each ring sees zero or two sign changes. All corner decisions and write counts remain the same. The change to the final link signs multiplies both directions on link $ij$ by $d_i d_j$ with $d_h=-1$ and all other $d_i=1$. The controller supplies this correspondence and the listeners compare words by address and local arrival count.

Let $T$ be one raw packet step, $E$ the operation that copies a count to all three lanes, and $D$ multiplication of all words at home $i$ by $d_i$. The new step is $DTD$ since the local reflection commutes with $D$. Denote the two sets of received words by $x_t,y_t$. Then

$$
\frac{x_t-Dy_t}{2q_h}
=\frac{T^t E q-T^t D E q}{2q_h}
=T^t E e_h.
$$

The receiver uses the left side only. A neighbour reads $3q_h$ in absolute value at first delivery. Using that magnitude directly as the count gave a response too small by three. We corrected the conversion and checked every first delivery against the three neighbour reports. The right side independently forecasts all returns. The single unit input is a consequence of differencing two legal releases. Neither run starts with an artificial impulse.

## What a changed preparation can affect

At a fixed vote on the sphere any two settled sign tables differ by home signs. Their quotient is unoriented and its product around every face of the contact graph is one. Those face boundaries generate the cycle space, so the product along a path from a fixed home gives a well-defined sign at the endpoint. Thus changing the preparation multiplies the calibrated response from h to i by just $d_h d_i$. Every lane at i has the same factor at every arrival.

**OPH-12 and OPH-17.** This rules out a change of the magnitude or first nonzero arrival of this single-input response under any change of the opening or tree at fixed size and votes. The rule already fixes the answer before fitting a metric. A mechanism which needs the background to change that response requires another coupling. Multiple inputs can interfere, a threshold can depend on gain, and the same packet count need not take the same physical time. This result excludes neither gravity in another comparison nor a source that changes the dynamics.

In the [reserved tests](PROPAGATION_PLAN.md), a single tree reversal adds 42 to three times the sum of squared launch counts, measured using neighbours alone. The comparison covers all 20 sources at Level 0 and homes 0, 1, 7 and the last home on each of the four refined settings. All 1,244,160 comparisons of individual words with the blank agree in absolute value after calibration. Omitting the count normalization changes the first amplitude in 50 of the 108 comparisons of settings and sources. Reversing only two incident links spoils all 36 forecasts in the blank control. These are exact checks on correlated histories.

## 2b · Why the opposite mean disappears

Use the signed incoming matrix $A$ read from the neighbours' first signs. Then $A^T=-A$. Write $p$ for the antipode. The antipode reverses the orientation of the sphere. The product of

$$
r_{ij}=-A_{ij}A_{p(i)p(j)}
$$

around any face of length $k$ equals one. The two opposite votes agree, and reversing the order of the second ring contributes $(-1)^k$ which cancels the $k$ explicit minus signs. As before write $r_{ij}=s_i s_j$. The signed permutation $P e_i=s_i e_{p(i)}$ satisfies $PA=-AP$ and $P^2=\epsilon I$. Indeed $s_i s_{p(i)}$ is constant along every edge.

Take a shortest path among all paths from a home to its antipode, with length $m$. Its antipodal image meets it only at the ends. An interior meeting would give a shorter antipodal pair. The two paths bound two disks exchanged by the antipode, which preserves the direction around their common boundary and reverses the sphere. Each disk therefore contains one of every pair of faces. Multiplying $r$ along the first path gives $(-1)^m$ times the signed product around the boundary. If the sphere has $B$ links, one disk contains $B/2-m$ interior links. Multiplying its face votes counts each such link twice in opposite directions. Thus

$$
\epsilon=(-1)^{B/2}\prod_{\text{one face per pair}} V_f.
$$

Here $B=30\cdot4^L$. At Level 0 the square is negative. At every higher level the sign is positive for literal Hinge. The flat control has $5(4^L-1)$ opposite pairs of negative sixfold votes, an odd number. Its square is negative.

Now $(PA^j)^T=\epsilon PA^j$. With negative square every diagonal entry vanishes. This sets $(A^j)_{p(h),h}=0$ at every order $j$. By the [mean recurrence](../WAVE_READOUT.md) the response of the mean is a polynomial in $A$, proving the cancellation. A positive square removes this obstruction but does not itself prove a nonzero reading.

**Independent check.** Each polynomial at order $j$ has degree $j$ with nonzero leading term. A mean vanishes throughout exactly when all the corresponding matrix powers vanish. Testing powers zero through the number of homes minus one suffices by Cayley–Hamilton. Where the mean stays zero, all lanes stay zero exactly when all neighbour means also vanish, by the two-step lane identity. On the 20-home screen the polynomial $(A^2+I)(A^2+6I)=0$ leaves powers only through degree three. Thus the mean vanishes beyond three links and every lane vanishes beyond four. The [exact check](antipodes.py) verifies the full sets of silent receivers for the selected sources.

## Comparing the opposite reports

Each entry gives the first nonzero triplet number followed by the number of sources. A dash means silent throughout the stated run. The signed reversal is checked from first words independently of the response test. On Levels 3 and 4 we tested the reversal only.

| Level and rule | Triplets retained | Opposite mean | Any opposite lane |
|---|---:|---|---|
| 0, common | 16 | — (20) | — (20) |
| 1, literal | 22 | 12 (80) | 11 (60), 12 (20) |
| 1, flat | 22 | — (80) | — (80) |
| 2, literal | 46 | 21 (120), 24 (200) | 21 (180), 23 (120), 24 (20) |
| 2, flat | 46 | — (320) | 21 (240), 24 (60), — (20) |

Each digest for a setting concatenates compact JSON arrays of raw integers in delivery, home and lane order. The first release supplies the blank signs. The selected runs then follow the four settings in the plan, original first, source changes in the stated order, with the two-link control after each source on the blank. The opposite-home survey uses the blank followed by the source changes in increasing home order. The two larger levels record one triplet from the independent opening.

~~~sh
python -B -m model.candidate_laws.hinge.packet_clock.propagation
~~~
