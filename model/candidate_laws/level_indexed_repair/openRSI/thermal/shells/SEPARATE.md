# How much can observers disagree about their clocks?

**2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Give each of four observers a separate, strictly increasing function of its receipt count for squared duration. Allow independent gains and one common scale per purchase. The stationary comparison leaves **exactly two offsets** on the [1,330 complete purchases](CROSSED.md). Three purchases already exclude every positive conversion of observer 3's count as a fifth clock.

[Exact checks](separate.py) · [Signed books](crossed.json.gz) · [Local reports](crossed_reports.json.gz) · [Additional purchases](crossed_extra.json.gz) · [A quantum test](SIX_FRINGES.md)

## A test with three purchases

Use command, shift and route zero, thresholds 113 and 118. Grant once after first clearance, clear and compare books. Each row starts afresh. Keep the priorities separate. These examples were selected from the archive.

| Grants at 3, 10, 8, 23 | L at 19 | R at 40 | Receipts at 3 | Receipts at 3 plus net issues at 23 |
|---|---:|---:|---:|---:|
| 106, 274, 26, 634 | 105 | 405 | 386 | 1020 |
| 70, 70, 203, 697 | 177 | 405 | 386 | 1083 |
| 40, 320, 11, 669 | 90 | 426 | 386 | 1055 |

Require rank at most two for squared durations on matched exposures, one row per station. In a static spherical vacuum band at fixed radii and fixed cosmological term, this follows from $F_i^2=1-\lambda r_i^2-2M/r_i$ times a common scale per exposure. Fixed station gains preserve rank. Varying placement or different interval matching can invalidate the premise.

After removing the common scales, write $U(L),V(R)$ for the rows of 19 and 40. A positive function of 3's count gives $(h,h,h)$. Subtract the first column from the others. The determinant is

```math
h[U(177)-U(105)][V(426)-V(405)].
```

If the endpoints distinguish those counts, **3 must use information beyond its total** or abandon this joint calibration. The [last column](CROSSED.md#a-fifth-observer-can-reject-the-proposal) equals $(21L+55R)/24$, so 3 can recover it locally from its delivered reports at the cut. With $U=L,V=R$ this passes the rank test throughout.

**Reserve one comparison without a count assumption at 3.** Measure squared ratios $a,b,c$ of 19's duration to 40's and $u,v,w$ of 3's to 40's, in purchase order. Divide each column by 40's reading. For $b\ne a$ the rank bound gives

```math
w=u+(v-u)\frac{c-a}{b-a}.
```

Increasing endpoint responses give $b\gt a\gt c$. Thus the two changes from u have opposite signs or both vanish. Converting 386 alone gives $v=u$ but $w\lt u$. In the band use repeated stationary light pulses or squared [bearing sine ratios](TWO_SIGHTS.md) on the links **from 40**. The constant factors per link cancel. Require accessible paths, propagation checks and a resolved change $b-a$. Enclose w over all inputs allowed by joint uncertainties. No optical measurements entered the calculation.

## Why just two offsets remain on four stations

Use 19, 40, 21 and 38. The last two count $C=(9L+3R)/8$ and $D=(3L+9R)/8$. Write $U,V,W,Z$ for the four separate positive tables. For the linear reduction it suffices that U and V each distinguish 192 from 264.

The four pairs using 192 and 264 make the endpoint rows independent. Thus $W(C)=aU(L)+bV(R)$ and $Z(D)=cU(L)+dV(R)$. For each $j=5,\ldots,11$ the pairs $(24j,264),(24(j+1),192)$ agree at 21. Hence

```math
a[U(24(j+1))-U(24j)]=b[V(264)-V(192)].
```

If a vanishes so must b, contradicting positivity. If b vanishes then U agrees at 192 and 264. Reflect the pairs and use equal D counts to obtain the same result for V. Call the two nonzero step sizes s and t. Thus $as=3bt$ and $dt=3cs$. Divide U and V by s and t, W and Z by $8bt/3$ and $8cs/3$. Using the same letters for the normalized tables gives

```math
8W(C)=9U(L)+3V(R),\qquad 8Z(D)=3U(L)+9V(R).
```

These changes of variables can be signed. For strictly increasing tables all divisors are positive, by varying one endpoint at a time.

| Purchases included | Separate values | Rational rank | Parameters before fixing the step |
|---|---:|---:|---:|
| 1,327 at total 1040 | 420 | 415 | 5 |
| Also (72,240) and (240,72) | 422 | 419 | 3 |
| Also (480,288) | 422 | 419 | 3 |

The [reader](separate.py) eliminates over the rationals with separate columns for each station and verifies a basis. The original panel alone has two extra freedoms. Add 1 at U(72), −3 at V(552) and −3 at Z(648), or reflect this change between stations. Each smaller purchase removes one freedom.

The remaining directions are a common linear slope and two offsets. The step fixes the slope at $1/24$. Restoring units, each response is proportional to its entry below.

```math
L+x,\quad R+y,\quad C+(9x+3y)/8,\quad D+(3x+9y)/8 .
```

For strictly increasing tables $x,y\gt -72$ are necessary and sufficient. Both endpoints reach 72. The other two entries are positive combinations of them. [Three clock comparisons](CROSSED.md#a-test-of-the-common-zero) then determine the offsets and a gain ratio. Their measured values remain open.

Run **python3 -IBS separate.py** here.
