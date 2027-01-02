# Can one measured mode predict another at the same cost?

**2a · OW-03 and OW-30 calibration.** Only with a restriction on the allowed changes of preparation. Two comparisons keep exactly **5/6** of the first harmonic. Worker 1 measures **1/2** of the second in one experiment and **5/6** in the other. Both obey stationarity, reversal and reflection positivity on the relative preparation index. This is a test of inference from paid correlations.

[Local records](books.json.gz) · [Native run](acquire.py) · [Receipt check](read.py) · [Exact mode check](modes.py) · [Two-source census](../README.md)

## A reading on one clock

Use the same whole Level 0 opening 5007 and grants A at 0 and B at 1. Each grant clears before the next. For $j=0,\ldots,5$ fund $6-j$ at A then $j$ at B. Add a block of four grants, $4-m$ at A then $m$ at B. Finally use A 324 times. The ten preparation grants and the readout are laboratory inputs. No elapsed time is assigned to a grant.

Worker 1 records the next **294** payers on its own receipt clock. The second half repeats the first. In each half it hears 2, 4 and 10 exactly **49 times each**. Count the occasions when the next payer is the same one. Use 147 comparisons including the actual 148th receipt. All 30 schedules gave the following counts on both priorities and both traversal orders. These are deterministic tests.

| Initial $j$ | $m=0$ | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| 0 | 19 | 0 | 5 | 6 | 0 |
| 1 | 0 | 5 | 6 | 0 | 20 |
| 2 | 5 | 6 | 0 | 20 | 19 |
| 3 | 6 | 0 | 20 | 19 | 0 |
| 4 | 0 | 20 | 19 | 0 | 5 |
| 5 | 20 | 19 | 0 | 5 | 6 |

Why six? The independent census partitions its 972 responses into six A cycles of length 162. A stays on a cycle and B advances one cycle. A full turn from a different starting position rotates the payer word. All 30 new words match the corresponding rotation class $j+m$ modulo six. Even if the origin of the word is lost, **41 consecutive receipts** always identify the class. All six sets of windows are disjoint. Forty fail because 13 repetitions of (10,4,2) followed by 10 occur in both classes 1 and 4. Class 1 has period three in receipts, the others 147. Both 1 and 4 have zero repeats.

## A forecast with a matched control

Use $m=2$ as reference. Average the other copies with the supplied multiplicities below. Each comparison costs the same 18 blocks, with 36 A and 36 B deposits across those blocks. Repeated schedules implement weights. The individual deposit positions need not have equal donor marginals. We fixed the predicted totals after the census calculation and before running these longer schedules. The shorter window bound above is retrospective.

| Choice | Multiplicities in order $m=0$ through 4 | Predicted and recorded sums in order $j=0$ through 5 |
|---|---|---|
| One class either way | 0, 3, 12, 3, 0 | 78, 87, 78, 297, 288, 72 |
| Two classes either way | 1, 0, 16, 0, 1 | 99, 116, 24, 326, 309, 26 |

Each kernel shifts a uniform relative class by $m-2$. With independent repeats this preserves the uniform law and has equal forward and reverse path weights. On harmonic $n$ write $q=2\pi n/6$. A symmetric change of size one with total probability $r$ gives $\lambda_n=1-r+r\cos q$. Measure $\lambda_1$ alone by dividing the first Fourier component of the weighted reading by that of the balanced reference. The model requires

$$
\lambda_2=3\lambda_1-2.
$$

The second harmonic was excluded from that calibration. The first row gives $1/2$ as predicted. The second row has $\lambda_n=8/9+\cos(2q)/9$ and fails the prediction. Both the real and imaginary parts were checked exactly. The two spectra on harmonics zero through three are $(1,5/6,1/2,1/3)$ and $(1,5/6,5/6,1)$. Higher harmonics are the conjugates. All eigenvalues are nonnegative, which gives reflection positivity across a step. Subtracting the mean $50/6$ and averaging over the six preparations gives a repeat variance of $608/9$ and one-step covariances of $134/3$ and $3041/54$ respectively.

**Scope.** Even positivity and agreement on the first decay do not identify the second decay. This comparison distinguishes two diffusions. The class index counts changes in preparation. It gives neither distance nor a freely propagating wave. Taking negative logarithms would give rates per chosen block. No independent work measurement makes those rates rest energies. A separate [clock and work experiment](../../../../openwave/anchor_test/full_opening/SCAN_PLAN.md) asks which purchase can instead be predicted on the same records.

Run `python3 -IBS modes.py` here for the full standard-library replay. `python3 -IB acquire.py` with the native dependencies repeats all four panels.
