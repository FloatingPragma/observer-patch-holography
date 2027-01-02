# What would a shorter return cost at 19?

**2a and 2b · OW-27 clock comparison and OW-26 source calibration · bounded Level 202 opening 1486.** Observer 40 times the gaps from receipt 4 to 7 and from 7 to 10. On the balanced purchase at 3 and 10, repeatable transmission delays imply that the difference $\delta$ is exactly the time at 19 from receipt 8 to 9 in matched units. A single three-answer test at 19 would then require mean excitation $E$ satisfying

```math
 E\delta/\hbar > 4\pi/3 .
```

This strict bound uses five readings. A clock can attain equality on the middle three alone. The two additional readings exclude it at **every** delay. A measured energy ceiling would give 40 a minimum difference between its two gaps even if it had no clock reading from the relay at 23.

## The records and the clock assumption

Use [the balanced purchases](WARNING.md) after clearance, command 1, both receipt priorities separately. Count receipts and signed postings locally from one. At 19 read a trit, a report with three possible values. An issue gives I. On a receipt compare the carried 40 mark with the previous receipt. An increase gives F for fresh and equality gives U for unchanged.

| Equal grants at | Receipt 5 | Receipt 8 | Next issue | Receipt 9 | Receipt 11 |
|---|---|---|---|---|---|
| 3 and 10 | F | U | I | F | F |
| 3 and 38 | U | F | I | U | U |
| 21 and 10 | U | U | I | F | F |
| 21 and 38 | F | F | I | U | F |

These are postings 9, 15, 16, 17 and 21. Posting 16 pays 8. The [replay](trit.py) checks the [archive](warning.json.gz) at 40, 60 and 80 units per donor under both priorities. The [balanced recurrence](WARNING.md#equal-purchases-and-the-sharp-unequal-bound) gives the same five letters at every equal grant $20m$ for integers $m\ge2$. This is a retrospective comparison.

Use the first row. After subtracting the opening marks, 19 reads 4, 4, 7, 10 on the four indicated receipts. The fresh arrivals of 4, 7, 10 are at 5, 9, 11. Observer 40 first receives 19 marks 2, 5, 8 on receipts 4, 7, 10 respectively. Let $A_i,B_j$ be the receipt dates at 19 and 40 expressed in **40's units**, with a fixed positive affine conversion from 19 in this trial. Suppose each fresh mark takes time $U$ from 19 to 40 and $V$ the other way, including handling. These times need only be constant within direction. Then

```math
 A_5=B_4+V,\quad A_9=B_7+V,\quad A_{11}=B_{10}+V,\qquad
 B_7=A_5+U,\quad B_{10}=A_8+U.
```

Put $D=U+V=B_7-B_4$, $\delta=D-(B_{10}-B_7)=A_9-A_8$, $h=\delta/2$ and $t=D/h>2$. The five dates relative to $A_5$, in units of $h$, must be

```math
 \begin{array}{c|ccccc} \text{answer}&F&U&I&F&F\\ \hline \text{date}&0&t-2&t-2+s&t&2t-2 \end{array}
 \qquad 0<s<2 .
```

Here U in the table denotes the unchanged reading. The issue's position $s$ is unknown. At 21 and 38 both returns are early, so both gaps must equal $D$ and receipt 8 gives F. The positive difference test does not apply on that control.

## The physical test

Use one fixed passive detector on independently stopped copies of one undisturbed autonomous evolution. Require the five answers with certainty at reproducible dates in posting order. The detector receives no stop index, date or outside copy of the answer. Include all power, control, timing, signals and memory used to produce the answers in the generator $H$ bounded below by $E_0$. Write $E=\langle H-E_0\rangle$ in the units conjugate to 40's time. If a local duration at 19 is multiplied by a gain to express it in 40's units, divide the local energy by that gain. The product is unchanged.

Put $X=(H-E_0)h/\hbar$, $\mu=\langle X\rangle$ and $\phi(v)=\langle e^{ivX}\rangle$. Thus $E\delta/\hbar=2\mu$. Different certain answers have orthogonal supports, so $\phi$ vanishes at each difference in dates between different letters. One can purify a mixed preparation with an inert reference. No assumption of a return of the full preparation follows from two identical answers.

The [two distinct zeros bound](../../phase_marks/QUARTERS.md#two-distinct-zeros) on $s,2-s$ gives $2\mu>16/3$ unless $s=1$. Thus a budget $E\delta/\hbar\le16/3$ **predicts the issue at the midpoint**. In that case the full set of required positive zeros is

```math
 1,\quad 2,\quad t-2,\quad t-1,\quad t .
```

The last three come from the first F to U, from the first F to I and from U to the last F. Independently of $s$, the first F and U alone require $E\delta/\hbar\ge\pi/(t-2)$ by the single orthogonal transition bound.

### Three sharp comparisons

If $t$ is 3, 4 or 5, the zeros in the midpoint case cover every integer from 1 through $t$. The [finite clock bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) gives $\mu\ge\pi t/(t+1)$. The unequal split costs more in every case, since $5\pi/3<16/3$. The minima for the five specified readings are therefore

| $D/\delta$ | $3/2$ | $2$ | $5/2$ |
|---|---:|---:|---:|
| Minimum $E\delta/\hbar$ | $3\pi/2$ | $8\pi/5$ | $5\pi/3$ |

To attain each, set $s=1$. Prepare a uniform superposition of $t+1$ energy eigenvectors at excitation energies $2\pi\hbar j/((t+1)h)$ for $0\le j\le t$. At integer steps of $h$ the translates form a cyclic Fourier basis. Assign the required letter to each sampled residue modulo $t+1$. No two different letters share a residue. Measure in this basis with those labels, filling unused residues arbitrarily. For example at $t=3$ the five consecutive samples are F, U, I, F, F in a four-step cycle.

### A positive margin at any finite ratio

At $\mu=2\pi/3$ the zeros at 1 and 2 alone force a uniform spectral law on $0,2\pi/3,4\pi/3$ by the same clock bound. This fits U, I, F at three consecutive steps. It cannot have three further zeros at $t-2,t-1,t$, since the three Fourier columns on that support span the whole space. The following quantitative version also covers nonintegral ratios.

```math
 \boxed{\displaystyle E\delta/\hbar\ \ge\ 4\pi/3+\frac{1}{10(t+1)^2}.}
```

It suffices to handle $s=1$ since the displayed bound is below $16/3$. Let $d(x)$ be distance to the three nodes above, capped at one. For the degree-two clock minorant $P$ of $x$ we have

```math
 x-P(x)\ge d(x)^2/40 \qquad (x\ge0).
```

Here $P(x)=2\pi/3+\sum_{j=1}^2(a_j\cos jx+b_j\sin jx)$ with

```math
 (a_1,b_1)=(-4\pi/9,-2/3-4\pi/(9\sqrt3)),\qquad
 (a_2,b_2)=(-2\pi/9,-2/3+2\pi/(9\sqrt3)).
```

Indeed $R(x)=x-P(x)$ vanishes at all three nodes. Its derivative there is respectively 3, 0, 0. The second derivatives at the last two are $\sqrt3$ and $4\pi/3-\sqrt3$. The coefficient pair lengths are below $2.1,0.8$, so $|R''|<6$ and $|R'''|<9$. Within $1/4$ of any node Taylor's theorem gives $R\ge(2/5)d^2$. Between successive nodes the derivative has an interior zero by Rolle's theorem. These two zeros and the last two nodes exhaust its four possible zeros per period. The two interior zeros are maxima of R and R increases after the last node up to $2\pi$. Outside the three neighbourhoods on this period the boundary values therefore give $R\ge1/40$. Further periods add $2\pi$ each.

Interpolate $f(x)=e^{i(t-1)x}$ on the three nodes by $p(x)=\sum_{j=-1}^1 c_j e^{ijx}$. Discrete Fourier orthogonality gives $\sum |c_j|^2=1$. The zeros at 1 and 2 give $\langle|p|^2\rangle=1$ in the actual spectral law. The other three zeros give $\langle\overline p f\rangle=0$. Hence

```math
 2=\langle|f-p|^2\rangle\le (t+1)^2\langle d^2\rangle.
```

Within unit distance of a node use $|f'-p'|\le t-1+\sqrt2$. Elsewhere use $|f-p|\le1+\sqrt3<t+1$. Taking the mean of the minorant gives $\mu\ge2\pi/3+\langle d^2\rangle/40$, proving the bound.

**Why the ratio matters.** At integer $t\ge6$ let $q$ be the unique multiple of three among $t-2,t-1,t$. Tensor the three-level clock with an independent equal superposition on two levels separated by $\pi\hbar/(qh)$, adding their nonnegative generators. The first clock gives zero overlap at all required lags except q, and the second gives zero there. Project onto the spans of the sampled translates carrying each letter. These spans are mutually orthogonal, and any unused subspace can receive a fixed label. This six-level instrument has $E\delta/\hbar=4\pi/3+\pi/q$. Thus the infimum over unrestricted ratios is exactly $4\pi/3$, never attained.

## An allowance for imperfect readings

For this paragraph supply an independent bound $|s-1|\le a$ on the midpoint error, and $|t-m|\le b$ for some $m=3,4,5$. Keep the repeatable-delay equations. Suppose each of the five detector readings has error probability at most $e$. Two different labels then give overlap at most $2\sqrt e$ in modulus by splitting the inner product with the effect for one label and its complement. Also $|\phi(v)-\phi(w)|\le\mu|v-w|$. Use the lags $s,2$ and, according as $m=3,4,5$, the lag $t,t-2+s,t-2$. These give

```math
 |\phi(1)|\le2\sqrt e+a\mu,\quad |\phi(2)|\le2\sqrt e,\quad
 |\phi(3)|\le2\sqrt e+(a+b)\mu .
```

The degree-three [clock minorant](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) has constant $3\pi/4$ and cosine and sine pairs

```math
 (-3\pi/8,-1/2-3\pi/8),\quad(-\pi/4,-1/2),\quad(-\pi/8,-1/2+\pi/8).
```

Their lengths are below $2.1,1,0.5$. Averaging yields

```math
 E\delta/\hbar\ \ge\ \frac{3\pi/2-14.4\sqrt e}{1+2.6a+b/2}.
```

For $e=10^{-6}$, $a=0.01$ and $b=0.05$ the bound exceeds 4.46. Exact midpoint forcing from two distinct zeros cannot be carried over to noisy readings.

## Controls and scope

Run `python3 -IBS trit.py` here. In addition to the observations, the replay checks example dates on the 3 and 10 books for $t=3,4,5,8,10,16$. It uses $U=V=D/2$, every late reduction equal to $\delta$, and strictly increasing dates. It checks every advance, all older carried marks and all ordered pairs of assigned dates linked by local postings or matched payments. The remaining events can be placed in the open intervals in causal order. A sufficiently long Fourier clock on the common rational grid can even label every posting at 19. The smaller sharp costs concern only the five-stop task.

The controls are possible instruments and date assignments. They do not establish a quantum realization of the payment network. An external controller, a missed posting, variable handling or a change of clock conversion can invalidate the test. The trial supplies no independent excitation scale, elapsed duration or proof that the [weighed source covers the clock](../../../experiments/tidal_shape/registration/sky/MASS.md#what-the-gravity-implication-needs). There is no inference of a light path or gravitational acceleration from the trit alone.
