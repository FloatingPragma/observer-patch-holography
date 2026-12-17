# Changing the measured radius at fixed exchange price

**2a · Test.** D and B send their two active alternatives on the [three-alternative reader](ECHO.md), with the blank as a check. Compare a centre program with either of two opposite displacements. Every program uses the same number of visits **on each edge**, the same mean exchange cost on each of the three inputs and the same two-exposure price operator. The question is whether signed readings still distinguish the settings. Reserve independent odd and signed-odd readings at AC. Pool opposite programs as a control.

**2b · Scope.** The radius is the length of the three measured sign means. Both active labels agree, even if the receiver loses the D/B distinction. The displaced radius $1/\sqrt2$ lies inside the test cut $R=3/4$ in this calibration. This experiment does not determine proper distance or show that the controller moves between physical regions.

Use the [World opening and registered edges](README.md#which-records-are-compared) on the v5 Level 202 fork 204, job `20261216-v5-r13952-02`, shot 0. The [receipt](radii.json) includes the manifest and extract SHA-256 digests. All counts are simulated follow-ups. [Code](radii.py) · [Independent dyadic check](test_radii.py).

## Three native words

The four columns of the odd code are the normalized differences on DB, AC, XZ and UT. Let $M_{ij}$ be a paired exchange turn on two columns. Write $F$ for two turns inside each of XZ and UT, reversing the sign of both high coordinates. Use the following time order.

| Program | Logical sequence | [Round codes](shells.py) | Signed means for D or B |
|---|---|---|---|
| centre | $F,M_{01},M_{03},M_{12}$ | 1286, 0, 2, 3 | $(0,0,0)$ |
| plus | $F,M_{03},M_{12},M_{01}$ | 1286, 2, 3, 0 | $(1/2,1/2,0)$ |
| minus | $M_{03},M_{12},M_{01},F$ | 2, 3, 0, 1286 | $(-1/2,-1/2,0)$ |

Put $t=(1-i)/2$, $s=\bar t$. In each mixed pair the diagonal coefficient is $t$ and the exchange coefficient is $s$. At the centre the amplitudes are $(t\alpha,t\beta,s\beta,s\alpha)$ with $(\alpha,\beta)$ either $(t,s)$ or $(s,t)$. The high and low halves have equal norm and zero inner product. At plus the D column is $(t^2,ts,0,s)$. The B column reverses both halves internally. The inner product of the low half against the high half is $(1+i)/4$ in both cases. The last $F$ at minus negates this product. Twice its real and imaginary parts and the squared norm difference are exactly the three signs of [the angular analyzer](path.py).

**Why choose an oblique displacement?** A pure odd four-column input prepared at a pole stays in the Gaussian dyadic numbers under these completed words. Reshape the four coordinates into a two-by-two matrix $V$. The signed radius satisfies $1-r^2=4|\det V|^2$. A dyadic radius $m/2^a$ strictly between zero and one, with $m$ odd, would make $4^a-m^2$ the sum of two dyadic squares. An integer of this type is a sum of two ordinary integer squares, since divisibility by four forces both numerators even. Here the integer is 3 modulo 4, impossible. This rules out exact radius $1/2$ and every strictly interior single-axis output in the stated pure-word class. Mixtures and other preparations need their own check.

## What the cost control fixes

Use `radii.BALANCED[name]` for the actual program. `WORDS[name]` is the 50-visit direct compilation of `CODES[name]`. Its routing costs vary. The balanced words choose different locations for the exposed turn along a path, undo the complete transpositions used for access, and include four visits on CX giving the identity up to a common phase. Each full eight-seat unitary agrees with the short one up to this phase. In DB, BA, AC, CX, XZ, CU, UT order all three have counts $(5,13,10,9,6,5,6)$.

On the three sharp transmitted alternatives, the sum of the pulled-back excess generators for the 54 visits has diagonal $(17,17,5)k$ with $k=\pi/4$. The [two complementary exposures](echo.py) then contribute exactly $2k\,\mathrm{diag}(1,1,0)$ on the transmitted algebra. Thus transport plus interval costs $(19,19,5)k$ on the three inputs, with common electric offset $56(2/108)$. This comparison excludes preparation and readout. Transport off-diagonals differ, for example DB has entries $(1+i,1,1+2i)k$ across the programs. Equal mean transport cost applies to every diagonal mixture. The interval itself has a common operator for coherent comparisons as well. Counts of visits specify a schedule, with no elapsed proper time assigned.

## Independent readings

Each bank has $N=2^{23}$ completed inputs, with stock and launch retries recorded separately. The price bank chooses a uniform pair and asks the remaining homes for vacancy before local X analysis. The odd probability is $1/4$ for active labels and zero for blank. Each sign bank uses a grouped sharp question after its angular analyzer. On fresh copies the predicted joint probability of odd and positive sign is the product of these two measured frequencies. The held experiment places the odd reader **after** the analyzer. Its arrays give elsewhere, even, odd with positive sign and odd with negative sign in that order. All trials count.

| Program | D radius | B radius | D price in $k$ | B price in $k$ |
|---|---:|---:|---:|---:|
| centre | .000447 | .000305 | 1.99886 | 1.99948 |
| plus | .706604 | .706922 | 2.00036 | 2.00074 |
| minus | .707374 | .707378 | 1.99817 | 2.00029 |

Blank gave zero odd answers. Pooling equal plus and minus banks without the program tag reduced every signed component below .00037. With $\epsilon=\sqrt{\ln(200/10^{-6})/(2N)}$, simultaneous Hoeffding errors over fewer than 100 proportions are at most $\epsilon$ except with probability $10^{-6}$. Allow $2\sqrt3\epsilon$ for each radius, $8\epsilon$ for price in $k$ and $3\epsilon$ for the joint prediction against the held frequency. Every comparison passed.

From the repository root, run

```sh
m=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.scatter
.venv/bin/python -B -W error -m "$m.radii"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_radii"
```
