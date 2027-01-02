# Twelve readings at 23 that both other clocks can bound

**2a and 2b · OW-26 and OW-27 · bounded Level 202 opening 1486.** Can 19 and 40 still test a cost at 23 if they cannot tell which purchase they saw? **Yes, with two elapsed intervals on either clock.** Across 28 archived trials the same question at 23 gives twelve different answers, followed by a thirteenth. Even when [all six delays can be constant](TEN_DELAYS.md), the two intervals bound the energy needed by one autonomous detector. The books establish the comparisons. Timing and building that detector are further premises.

[Original and delayed grants](external.json.gz) · [Simultaneous grants](extra_ten.json.gz) · [Reader](common_window.py) · [Sharp clock theorem](../../phase_marks/TWELVE.md)

**Follow-up.** With just these thirteen samples there is a [stronger bound for long waits](LINEAR_WAIT.md). Asking at all completed updates in the enclosing interval gives a [one-station test](INTERVAL_ACTION.md) with a larger bound. An [external drive](DRIVEN_SIGN.md) explains why the energy accounting matters.

## One question in every preparation

Use command one at first clearance, zero shift and route, thresholds 113 and 118. Give $N$ units each to 21 and 38, with $N=40$ or $60$. Count the following seven trials in each receipt priority at each amount.

* **O** uses this purchase alone.
* **E, M, L** give one additional unit to 40 between its postings 12 and 13 at [five different cuts](EXTERNAL.md#what-the-laboratory-varied). The cuts are 25 or 26, 27 or 28, and 29 respectively.
* **X** gives [one extra unit to 10](EXTRA_TEN.md) simultaneously with the original purchase.

Count [completed updates](COMMITTED.md#which-stops-are-local) at 23 starting at one after the purchase. Each is the end of a maximal run of entries of one sign. At each end read the previous and current signed entries and **one bit**, the parity of the count of receipts from 40 since the purchase. A receipt names its payer with a positive sign, an issue its payee with a negative sign.

**Ends 25 through 36 give twelve distinct answers in every trial.** Dropping the bit always creates a repeat in this window. The twelve-answer sets take eight different values. O and L agree at each priority. Either ends 27 and 29 or ends 28 and 29 distinguish all eight sets. These are the only pairs of fixed stops within the window that suffice. No single stop works.

| Purchase | Signed positions at ends 25, 36, 39 | First subsequent answer outside the set, ordinary / reversed |
|---|---|---|
| O | 33, 48, 53 | 37 / 37 |
| E | 33, 48, 54 | 38 / 38 |
| M | 33, 48, 54 | 37 / 38 |
| L | 33, 48, 54 | 37 / 37 |
| X | 34, 50, 53 | 39 / 39 |

The [replay](common_window.py) checks each complete book and both streams of carried marks against the native trials. It reconstructs update ends and the comparisons below through 48 half-services. Both donors pay three on every sending visit through this prefix, with peak net expenditures 38 at 21 and 39 at 38. Increasing either initial grant above 40 preserves the prefix by induction. All payments remain the same with the additional surplus still at the donor. This extension concerns the prefix alone.

## Two intervals on either clock

Use the [matched payments](EIGHT_DATES.md#two-enclosures) and fixed positive affine translations into 19's units. Require that direct and indirect translations agree and preserve the matched order. Count **receipts** at the endpoints. Each start has already reached 23 by end 25. Each finish has received a report at least as recent as the indicated end, in the sense of causal order reconstructed from the books.

| Observer | Start receipt | Finish through end 36 | Finish through end 39 |
|---|---:|---:|---:|
| 19 | 5 | 10 | 11 |
| 40 | 4 | 9 | 10 |

Call the shorter of the two converted durations through end 36 $V$, and the shorter through end 39 $U$. The span $T$ from end 25 to end 36 satisfies $0<T<V\le U$. The span through the new answer is less than $U$. Either observer alone can use its own two durations for a potentially weaker test. The enclosing events work without a lower bound on any receipt gap.

## A quantitative prediction

Use **one fixed passive measurement** per preparation on identical independently stopped copies. Require reproducible sample dates and certain answers. A live stop needs access to update completion. The detector receives no stop index, date or timing signal. Include all required memory, power, control and timing in the autonomous generator $H$ with lower bound $E_0$ and finite mean excitation $E$ in 19's units. The archive gives the target answers, without demonstrating such an apparatus.

Write $A=121/12$. Then

```math
 \frac{ET}{\pi\hbar}\ge A+
 \min\left(10^{-4},\frac{8}{429\pi^2}\frac{T^2}{U^2}\right).
```

For $U\le4T$ the cost is **strictly above** $A+10^{-4}$. Even without measuring $T$ one has

```math
 \frac{E}{\pi\hbar}\ge J=
 \frac{A+\min(10^{-4},8V^2/(429\pi^2 U^2))}{V}.
```

For the second inequality divide the first by $T$. Both branches decrease on $0<T\le U$, so substituting $V$ is conservative.

**Proof of the first inequality.** It suffices to consider costs at most $A+10^{-4}$. By [the arbitrary-date theorem](../../phase_marks/TWELVE.md) the eleven gaps then equal $\Delta=T/11$. Put $X=(H-E_0 I)\Delta/\hbar$. Let $d(X)$ be the distance to the nearest of the twelve nodes $2\pi j/12$ for $0\le j<12$, capped at $\pi/12$. The first eleven Fourier moments vanish. The [clock remainder](NOISY_PAIRS.md#a-lower-bound-on-the-clock-remainder) gives

```math
 E\Delta/\hbar-11\pi/12\ge 2\langle d(X)^2\rangle/(3\pi).
```

As in the [ten-answer test](REVISIT.md), use the twelve translates and the first new answer. These thirteen vectors are orthonormal, using a common purification if needed. Center their dates within a span $U$ by a common unitary and round the generator to the nearest of the twelve nodes in these units. The rounded translates span at most twelve dimensions, so the sum of squared vector changes is at least one by orthogonal projection. Each phase changes in absolute complex distance by at most $K d(X)$ with $K=\max(U/(2\Delta),24/\pi)$, using the bound two in the capped region. Thus $13K^2\langle d(X)^2\rangle\ge1$. The excess over $A$ is at least

```math
 \frac{22}{39\pi^2 K^2}=
 \min\left(\frac{22}{39\cdot24^2},\frac{8}{429\pi^2}\frac{T^2}{U^2}\right).
```

The first branch exceeds $10^{-4}$, as does the second for $U\le4T$. In particular no finite wait for the new answer attains the twelve-answer minimum.

## What 19 could predict for 40

If the [source and geometry premises](TWO_FALLS.md#which-gravity-hypothesis-is-tested) hold on **this same preparation**, use $L=G\pi\hbar J h_1$ in the [two-release prediction](TWO_FALLS.md#the-prediction). This replaces the earlier instrument bound and needs no division by a delay width. Any additional grant and its controller must be accounted for in the covered energy. The survey, rate comparison, physical clock conversion, source coverage and undisturbed releases require independent checks. No physical duration, field energy or acceleration is inferred from an entry count.

Run `python3 -IBS common_window.py` and `python3 -IBS ../../phase_marks/twelve.py` here.
