# What 186 can learn from one other observer

**2a and 2b · level-indexed repair v0.1 · bounded Level 202 · q97 · seed 1477.** At each receipt, 186 can read one other observer’s latest delivered credit number. Which peer should it choose? For five preparations, peer 5 and one memory with three distinguishable values suffice to assign all thirteen dates. No fixed peer permits two memory values. On [198 further purchases](MENU.md) even unrestricted memory of **two** fixed reports fails. These are bounds on a specified clock instrument.

[Two returns at 131](ECHO.md) · [Six-reader comparison](six/README.md) · [Counting handoffs instead of peer marks](../chain/README.md) · [New registrations](records.json.gz)

## The clock question

Use [A, +0, +5, +14 and B](../../../CLOCK.md#what-was-measured) after 18’s lifetime receipt 57. Take both priorities at 27. Each observer uses its own lifetime credit number to identify events. At 186 the signed record of who paid whom is identical in all five, including the opening. Each of its receipts 3 through 15 closes an intake.

Write $[i,j]_u$ for an interval between intake closes. Require the dates to admit a joint assignment on the [162 residents](../../../README.md#which-comparisons-are-available) with strictly ordered closes and positive delays $d_{uv}$ that repeat on each directed contact within a purchase. Allow constant positive unit conversions and arbitrary origins. No delay has to transfer across purchases. Let $r_{uv}=d_{uv}+d_{vu}$ and $R=r_{0,5}$. The earlier [comparison](../README.md) gives $[7,8]_{186}=R$. Ask 186 for its dates relative to receipt 7 in this unit.

The input at receipt $i$ is its credit number, the local signed entries so far and one live mark $M_u(i)$. This is the latest receipt number of the fixed peer $u$ in the payment past, zero before any delivery. Only the additional memory can retain information from past marks, decisions or outputs. No preparation label, clock register holding the old date or outside reader is available. An update can depend on the current input. The peer must be on the opposite lane.

## Why three values are necessary

Set $z=r_{110,83}/R-1$ and $s=(r_{1,4}+r_{2,11})/R-2$. Eliminate the unknown contact delays by following matched payments from an origin in each connected component. Every extra payment gives an equation on the resulting sums. The [exact replay](check.py) checks these consequences for both priorities.

| Purchase | $[7,15]_{186}/R$ | Allowed bound | $M_5(10)$ | Memory at 10 | $M_5(15)$ | Memory at 15 |
|---|---:|---:|---:|---:|---:|---:|
| A | $115+z$ | $(114,118)$ | 240 | 0 | 260 | 0 |
| +0 | $75+z$ | $(74,78)$ | 246 | 2 | 257 | 0 |
| +5 | 81 | 81 | 240 | 1 | 260 | 1 |
| +14 | 82 | 82 | 244 | 0 | 260 | 2 |
| B | $110+z+s$ | $(107,114)$ | 240 | 2 | 259 | 2 |

On A, +0 and B, $[35,36]_{56}+[21,22]_{83}=(3-z)R$. Both intervals are positive, giving $-1<z<3$ together with positive delays. On +5 and +14 the equations fix $z=0$. On B, $[161,162]_3=(1-s)R$ and $[25,26]_1+[32,33]_2=(2+s)R$, so $-2<s<1$. The five bounds are disjoint. Exact distinctions matter near their endpoints.

For each candidate source count how often its most common terminal mark occurs. Among the 92 odd sources heard across the books, five give multiplicity three, nine give four and 78 give five. Unheard sources always give zero. Thus at least three trials require mutually different answers at the same live input. This argument needs no monotonicity. Even a supplied quantum memory of dimension $d$ with no further side information could identify three such cases with certainty only if $d\ge3$. For the common input, sum the probabilities of assigning the correct disjoint band. Each is at most the trace of its measurement effect, so their sum is at most $d$. This dimension observation assumes the quantum measurement rule.

## An attaining rule

Register 5. Initialize $a=0$ before the first lifetime receipt, and on **every** receipt, including the two before the new purchase, replace $a$ by

$$
\begin{cases}
2-a & M_5(i)\equiv0\pmod3,\\
(a+1)\bmod 3 & \text{otherwise}.
\end{cases}
$$

Each update permutes the three memory values when its controlling mark is known. Inverting that update would recover an earlier memory value. The signed observation and copies already delivered to others remain in their histories.

At each credit from 10 to 15 the live mark and updated memory distinguish the five trials. Return the corresponding [equal-delay date](../README.md#the-complete-set-of-13-dates) relative to 7. The earlier dates agree anyway. The [handoff replay](../chain/README.md) verifies the full assignment with the same signed records. This is an existence construction with a fitted table. A second code retains the sum of the marks at 8 and 10 modulo three from 10 onward. It suffices for these dates even though it merges A and B at 10.

For comparison, the [single registration of 131](../../../../../../../experiments/retained_clock_186/README.md) needs four values. The live mark 67 at credit 13 occurs on +5, +14, B and A with required $[5,13]_{186}/R$ respectively $58,61,(65,68),70$. Changing the peer changes the memory needed. The [earlier window result](../README.md) restricts how the reader can combine consecutive reports. A running permutation uses a different instrument.

## Reproduce the result

From this directory run `python3 -IBS check.py`, `python3 -IBS stress.py`, `python3 -IBS early.py` and `python3 -IBS six/check.py`. Use Python 3.10 or newer. The signed panel digests, opening books, matched causal pasts and both directions of every registration are checked against [the archive](records.json.gz). The five purchases use the pairs 186–5, 186–27, 10–131 and 170–131 separately. The 198 further purchases use 186–5. The other marks are reconstructed. To repeat the native measurements with NumPy and the reference build tools run `python3 -IB acquire.py`. It checks both service traversals and compares the complete payload. The optional `--record` creates a missing archive only.
