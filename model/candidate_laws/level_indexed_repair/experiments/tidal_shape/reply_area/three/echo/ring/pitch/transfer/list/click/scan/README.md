# Reading forty phases on one observer’s clock

**2a and 2b · Level-indexed repair v0.1 · bounded Level 202, seed 1486.** Observer 8 sees one click in forty pairs of intakes. Its position gives a phase. A single payment at 23 advances it by one place. The same shift predicts how two harmonics fade when the payments vary. Using those decay rates as frequencies fails even if the observer misses whole turns.

A [purchase at 19](work/README.md) distinguishes opposite readings. [Three observers](../passive/README.md) forecast a shared payment without a scan.

[Replay](https://ldc.floatingpragma.ai/?view=openwave&experiment=phase-scan) · [All seven books](books.json.gz) · [Acquisition](acquire.py) · [Independent reader](check.py)

## How 8 reads the dial

Use the [return detector](../README.md) at the original opening. Every intake includes a receipt from 19. Observer 8 scores a click if 3 also paid it and its next issue goes to 3. For forty pairs the laboratory alternates a grant to 23 and a skip. Score only the **even** intake of each pair. The appointment supplies the start and length. The observer needs no opening doors or list of grants between scans.

In **2,122 scans** exactly one pair clicks each time. Number it $j=1,\ldots,40$ and read $D=-19(j-1)\pmod{40}$. The [finite count](../README.md#why-this-click-works) explains why. For initial phase $\phi$ and target $h$, that pair tests $\phi+30+59(j-1)=h$ modulo 40. Since 19 is coprime to 40, every position is tested. The reading equals $\phi+30-h$. The scan adds $40\cdot59$, so the phase returns. The receipts and work remain in the books.

Over a gap of $n$ intakes with $m$ grants at 23, predict an advance of **$29n+m$ modulo 40**. Fund 19 with $3L+3$ for $L$ marks. The first scan follows 64 warm-up marks in the long runs. Here are the first readings on both priorities.

| Gap since previous scan | 8 reads |
|---|---:|
| First scan | 13 |
| 29 intakes with no grant to 23 | 14 |
| Immediate repeat | 14 |
| 11 intakes with no grant to 23 | 13 |
| 80 intakes with no grant to 23 | 13 |
| 80 with one at the start | 14 |
| 11 without | 13 |
| 80 with one at the end | 14 |

Each of the seven changes repeats from **every** initial position on one continuous run per priority. Each run also matches under reversed traversal. At each position in this sequence the individual histogram is uniform. Comparing successive answers reveals the shift with certainty. This is a classical phase comparison.

## One payment reaches 8

On 40 further starts with 64 through 103 warm-up marks compare an 80-mark blank, a grant at the first opportunity and a grant at the last. Each arm includes the next scan. In a follow-up check the opening dial and declared intervention give all 160 subsequent bits per arm. Update $D$ by $29+g$ after each decision $g$. A click at the next mark requires $g=1$ and the updated $D=30$.

For example after 87 warm-up marks and a scan, granting at the first opportunity changes the click at intake **169**. The entry numbers count signed payments from the start of each local release. The last column counts only receipts.

| Payment | Issue entry | Receipt entry | Receiver credit |
|---|---:|---:|---:|
| 23 to 10 | 117 | 117 | 59 |
| 10 to 3 | 118 | 193 | 97 |
| 3 to 8 | 194 | 465 | 233 |

The first changed entry at each worker begins its part of this path. Before entry 117, 23 had spent 78 units against 38 receipts and 40 grants. The extra unit enables this issue. Match the directed payments by ordinal. At 8 the next issue goes back to 3. [Observer 3’s own reader](../PEER.md) agrees with 8 on all 150,114 shared payments in the new books, including 3,437 clicks.

Across starts, the first changed click occurs 1 to 121 marks after an early grant or 1 to 42 after a late one. These response delays include local handling. Travel alone remains unresolved.

## A prediction for movement and decay

Call the measured advance after 29 intakes without grants to 23 $U$. Now give 23 an independent fair chance on each of 80 intakes between scans. The net displacement is the grant count modulo 40. Subtracting its mean of 40 has no effect. Pairing the decisions gives the same [positive transfer](../README.md#a-transfer-for-every-binary-word) as the passive click experiment,

$$T=((2I+U+U^{-1})/4)^{40}.$$

This time 8 reads the position itself. With the uniform warm-up choice the position is stationary. The symmetric positive semidefinite transfer gives time reversal and both reflection tests at these cuts. Each interval now includes 80 scan intakes in addition to the 80 random ones. The two experiments agree on phase changes. Equal elapsed times have not been assumed.

Measure the mean cosine of $2\pi k\,\Delta D/40$ over 40 fresh lists of 32 gaps. The forecast is $\lambda_k=\cos^{80}(\pi k/40)$. Errors use the variation of the list means.

| Harmonic | Turn under $U$ | Forecast | Measured | $-\log\lambda_k$ |
|---|---:|---:|---:|---:|
| 1 | 1/40 | 0.78115 | 0.77906 ± 0.00746 | 0.24699 |
| 2 | 2/40 | 0.37119 | 0.35826 ± 0.01748 | 0.99105 |

The discrete walk explains both harmonics of this one dial. To test a proposed energy reading, restrict to these oriented harmonics and suppose one constant converts $-\log T$ to their phase advance under $U$. On the shortest positive turn the required ratio is 2. The logarithms give **4.01243**.

Even allowing missed turns would require a rational ratio $(2+40b)/(1+40a)$ for integers $a,b$. This is impossible for the exact transfer. A rational ratio would give $\lambda_1^m=\lambda_2^n$ for positive integers. Write both cosines using a primitive 80th root $\zeta=e^{2\pi i/80}$. The cyclotomic automorphism $\zeta\mapsto\zeta^{19}$ fixes $\lambda_2$ since the cosine changes only in sign. It sends $\lambda_1$ to the strictly smaller $\cos^{80}(19\pi/40)$, contradicting equality. This argument gives no uniform error margin over unbounded turn counts.

This excludes a single conversion for the specified generator and zero reference. The grants and clock appointments are supplied. An independent physical energy remains open. Run `python3 -IBS check.py` for local readings and complete payment reconstruction or `python3 -IB acquire.py` to regenerate all 162 releases.
