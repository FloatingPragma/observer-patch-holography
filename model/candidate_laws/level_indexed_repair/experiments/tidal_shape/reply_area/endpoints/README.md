# Can both ends exchange entropy for area?

**2a and 2b · One aperture, two equal-volume cuts.** On the [four-reader books](../four/README.md) write the path in order U–B–W–D. When D touches C, U is A and W is C. When D touches A these roles reverse. Compare both ends **on the same tour**, at each entrance from P on A’s receipt clock.

The measured tour supplies a reference. Selecting a subset of it cannot change the shape at its measured work volume. A continuous variation of the exterior frequencies can do so mathematically. For the class below it has a sharp consequence. Both observers’ three-door entropies change in the same direction and their two sections change area in opposite directions. A positive gain cannot give stationarity at both ends. **The runs supply no such continuous variation.**

## Which readings can vary?

Use the [work ruler](../README.md) with auxiliary ground O. Name the selected exits at U,B,W by $u,b,w$, using P at A and the lowest numbered collector outlet at the other two. Name the UB and BW bonds $l,r$. A bond means either end last paid the other. Write $p_{bw}$ for the joint frequency of $b,w$ and similarly for other combinations. The three-exit frequency $\Delta=p_{ubw}=3/55$ is the squared work parallelepiped volume. Isolate each endpoint by the three edge midpoints of tetrahedron O,U,B,W. Each part contains one eighth of the same volume. Its squared section area is $p_{bw}/64$ at U and $p_{ub}/64$ at W.

The exterior comparisons are U’s spare exit, the WD bond and D’s two numbered exits. Let $X$ say U used its spare, and $Z$ say WD and a D exit are both present. The latter means W last paid D. In all 24 measured tours, at Level 2 and bounded Level 202, the records have this same support.

| $XZ$ | Exterior patterns | Visible completions per pattern | Triples of selected exits per pattern |
|---|---:|---:|---:|
| 00 | 3 | 8 | 1 |
| 10 | 3 | 5 | 0 |
| 01 | 2 | 5 | 0 |
| 11 | 2 | 3 | 0 |

Each of the 55 records occurs once. A yes/no selection on these 55 retaining $3/55$ must keep all of them by coprimality. Even allowing another common positive volume, the [replay](read.py) exhausts all 1,024 selections by the ten exterior patterns. Of these 128 lack a positive triple reading, including the empty selection. Another 688 fail the Gram determinant below. The other 208 give 13 volumes, **one shape per volume** up to exchanging U and W.

## Fixed-volume derivative

Allow a multiplier per exterior pattern, keeping all its visible completions equally frequent. This is the variation being tested. Write $m_{ij}$ for the sum of multipliers in class $ij$. At the measured reference these are the pattern counts. The total weight is $T=8m_{00}+5(m_{10}+m_{01})+3m_{11}$, with $\Delta=m_{00}/T$. Two observable ratios give the parameters,

$$
a=\frac{p_{bw}}{\Delta}=2+\frac{m_{10}}{m_{00}},\qquad
c=\frac{p_{ub}}{\Delta}=2+\frac{m_{01}}{m_{00}}.
$$

Require the five monitored bonds to retain one Gram interpretation. Squared areas divided by squared volume are the quadratic form of $G^{-1}$ on the corresponding cross products in the coordinate basis. Counting the completions gives $(p_{uw},p_{wl},p_{ur},p_{lr})/\Delta=(3,a+1,c+1,a+c-1)$. These six pair counts fix all entries,

$$
G^{-1}=\begin{pmatrix}a&-1&0\\-1&3&-1\\0&-1&c\end{pmatrix},\qquad
1/\Delta=3ac-a-c.
$$

Substitution forces $m_{00}m_{11}=m_{10}m_{01}$. Holding $\Delta=3/55$ gives $(3a-1)(3c-1)=56$. At $(a,c)=(3,8/3)$ the derivative per unit of the **measured ratio** $a$ is $c'=-7/8$. The sum of all six squared tetrahedron edges is $\Delta(3ac+7a+7c-8)$. Its derivative is $\Delta$, so relabelling cannot account for this change.

The endpoint counts follow by summing the same completions. U pays B with probability $(2c-1)\Delta$ and its selected exit with $(3c-1)\Delta$. At W replace $c$ by $a$. The spare takes the remainder. In the order B, spare, selected exit these give

| Reader | Frequencies × 55 | Derivatives × 440 | Entropy derivative in nats | Section area derivative |
|---|---|---|---:|---:|
| U | 13, 21, 21 | −42, 105, −63 | −0.04578 | +0.00843 |
| W | 15, 16, 24 | 48, −120, 72 | −0.05931 | −0.00782 |

Here $H'=-\sum p_i'\ln p_i$. At W the sign follows from $6\ln(16/15)<9\ln(24/16)$. Reversing the change reverses every sign. The obstruction to $H'+\eta A'=0$ at both ends holds even with separate positive gains. It concerns these specific door entropies and midpoint sections.

## What if D shares its last door?

At the measured reference D has two equally frequent choices when W points to D and three otherwise. The replay checks all eight joint outcomes on every tour. Each conditional entropy is therefore stationary on its support. Only the share of visits in the two-choice group contributes to the first change of conditional entropy. Its derivative is $-15/55$, giving

$$
H'(W,D)=H'(W)-\frac{15}{55}\ln(2/3)=\frac{6}{55}\ln(8/5)>0.
$$

**Suppose** those extra records belong inside W’s original section with its area and volume unchanged by the sharing. The signs now allow positive gains, but the required gains are about 6.56 at W and 5.43 at U. The difference is strict. The pooled entropy slope exceeds $|H'(U)|$ since $(8/5)^8>(21/13)^7$, while $(A'_W/A'_U)^2=441/512<1$. Whether D’s records belong to this section remains open.

**Control and scope.** A mathematical example multiplies each trip by $(a-2)^X[3(c-2)/2]^Z$ and normalizes. The reader checks $a=3\pm1/8$ at fixed volume and computes each derivative as the measured covariance with $X-21Z/16$. These weights test consistency and supply no native rate change. More generally the same conclusion applies whenever the displayed pair, volume and endpoint identities hold to first order on this support. A decisive comparison would vary $p_{bw}$ in a physical preparation, independently check all those identities including fixed volume, then compare the two endpoint entropies. An altered aperture, extra records or a separate proper-area reading could break the implication. No source strength or motion and light prediction follows here.

Run `python3 -IBS read.py` here using the [archived books](../four/books.json.gz). Each tour repeats the same support. No independent random draws enter.
