# A noisy four-reading test of a frequency at 40

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Between receipts 4 and 6 at 40 the [mark of 19 remains at 123](LOCAL_PAST.md). Yet four different signed answers at 23 fit inside that very interval. A stationary reference line at 23 covering 99.9% of the occupied spectral probability must give **more than 2.158 received cycles** if a fixed autonomous instrument answers with error at most one in ten thousand. The spacing of the four stops is unknown. The remaining spectral weight may be at arbitrarily high energy.

## Two descriptions of the experiment

Use the [28 purchases and controls](LOCAL_PAST.md#what-is-inside-the-comparison) from first clearance of command one, zero shift and route, thresholds 113 and 118. These use equal grants of 40 or 60 at 21 and 38, the original purchase and the specified one-unit variations, with both receipt priorities. Test each preparation separately. On identical copies at completed ends 21, 22, 23 and 24 at 23, ask for the last two signed entries. No extra bit is required.

* **Microscopic measurement.** Use one time-independent generator including all power, control and memory, one fixed passive detector and reproducible stops with no date or index supplied. Take $e$ as an upper bound on the error probability at **each** stop. In units conjugate to 23's proper time let $B>0$ be the width of an independently certified interval containing spectral probability at least $1-\eta$ on the preparation. The unbounded remainder is allowed. A single visible line cannot certify the interval.
* **Macroscopic measurement.** Use the [stationary signal test](SOURCE_LINE.md#count-cycles-before-either-release) with a pilot of frequency $\nu$ at 23 satisfying $h_{\rm P}\nu\ge B$, $h_{\rm P}=2\pi\hbar$. Let $V$ be 40's elapsed duration between receipts 4 and 6, and $T$ the span of the four stops at 23. Require stationary placement and matched causal transmissions. With fixed propagation and handling delay, 40 counts $n=\nu_{40}V\ge\nu T$ phase turns including fractional endpoints. Allow for errors on both sides.

| Maximum $e$ | Maximum $\eta$ | Required cycles at 40 |
|---:|---:|---:|
| 0 | 0 | at least 2.25 |
| $10^{-4}$ | $10^{-3}$ | more than 2.158 |
| $10^{-6}$ | $10^{-4}$ | more than 2.243 |
| $10^{-8}$ | $10^{-5}$ | more than 2.249 |

An upper confidence limit of 2.15 cycles, for example, excludes all four joint calibrations. No time or energy has been assigned to a payment. The reference line, interval certification, errors and geometry are additional measurements. This is a finite measurement test of a proposed quantum description and stationary transfer. It does not by itself identify a field theory.

## Why the unknown spacings are constrained

Center the certified interval and measure energy in half-widths. On that interval the variable $Y$ lies in $[-1,1]$. Take expectations below conditional on this interval. Write $a,b,c$ for the three time gaps multiplied by $B/(2\hbar)$, and $L=a+b+c=BT/(2\hbar)$. For every consecutive sum $v$ of the gaps,

```math
 |\langle\cos(vY)\rangle|\le\delta=
 \frac{2\sqrt{e(1-e)}+\eta}{1-\eta}.
```

Indeed, purify the preparation with an idle reference. On two dates use the effect of the first correct label and its complement. Cauchy–Schwarz bounds the absolute overlap by $\sqrt{pq}+\sqrt{(1-p)(1-q)}$ for probabilities $p\ge1-e$ and $q\le e$. Its maximum here is $2\sqrt{e(1-e)}$. Centering energy rotates only the phase. Removing the tail changes the unnormalized complex moment by at most $\eta$.

Suppose $L\le9\pi/4$, since larger values already suffice. In the table $\delta<0.022$. Every gap exceeds 1.54 because $\cos(1.54)>0.022$. Thus each adjacent sum is less than $2\pi$. For the first two gaps put $x=(a+b)Y/2$ and $\beta=|a-b|/(a+b)$. On $|x|\le\pi$, concavity of sine on the positive half gives $\sin x\sin(\beta x)\ge\beta\sin^2 x$. The cosine differences at $a,b$ bound the average left side by $\delta$. The sum frequency gives $\langle\sin^2 x\rangle\ge(1-\delta)/2$. The same argument applies at $b,c$. Hence both adjacent differences are bounded by

```math
 D=\frac{2\delta}{1-\delta}(9\pi/4-1.54).
```

From their mean $L/3$, the outer gaps differ by at most $D$ and the middle gap by $J=2D/3$. For $z=LY/3$ average the three single-gap cosines, expanding at $z$. The first-order terms cancel. For the two double-gap cosines expand at $2z$. Their average first-order displacement has magnitude at most $J/2$. With the second derivatives bounded by one this gives

```math
 |\langle\cos z\rangle|\le d_1=\delta+(2D^2+J^2)/6,\qquad
 |\langle\cos 2z\rangle|\le d_2=\delta+J/2+D^2/2 .
```

## The final comparison

Set $u=1/\sqrt2$. Use

```math
 \cos 3z+\cos z-\sqrt2\cos 2z
 =4(\cos z+u)(\cos z-u)^2 .
```

Since $\cos z\ge\cos(L/3)\ge-u$ and $\langle(\cos z-u)^2\rangle\ge1-\sqrt2 d_1-d_2/2>0$, averaging proves

```math
 \cos(L/3)\le -u+
 \frac{\delta+d_1+\sqrt2 d_2}{4(1-\sqrt2 d_1-d_2/2)} .
```

The [rational check](four_cycles.py) compares this with cosine at the tabulated limits using $n\ge L/\pi$. At zero error all three gaps agree and $L\ge9\pi/4$. A four-level Fourier clock with energies $0,1/4,1/2,3/4$ in units $h_{\rm P}=1$, equal weights and unit steps attains the spectral limit. Counting only the interval from 0 through $1/2$ misses a quarter of the weight. It gives only 1.5 cycles over the same three steps. This control shows why the tail measurement matters.

**Gravity comparison.** Hold back the phase count and both releases. Independently inventory the [same stationary source in pilot units](SOURCE_LINE.md#a-local-inventory-in-units-of-the-same-line). Under those source and spherical balance premises the second row implies $MV/(G F_{40}\pi\hbar)>4.316q$ for a certified inventory $q>0$. With $q\ge1/2$ this exceeds 2.158. Use this floor in [the release prediction](TWO_FALLS.md#the-prediction) after the independent station survey. This is a bound on the source as a whole. A small tail in probability need not be small in energy, and the bound does not assert coverage of the detector's entire mean excitation.

Run `python3 -IBS four_cycles.py` here.
