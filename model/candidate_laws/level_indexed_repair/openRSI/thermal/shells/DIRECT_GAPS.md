# Can each direct payment take the same time as its repeat?

**2a and 2b · timing test for OW-27.** Observer 1592 counts one tick between receipts four and five. If every receipt gap up to that point lasts one tick at each of three neighbours of 1723, a stationary comparison of their direct payments predicts **11½ ticks** for that last gap. Changing each observer's unit leaves the discrepancy intact. This is a retrospective test of a proposed timing rule.

## Shared records

Use either [single pulse at 1723](ONE_PAYMENT.md) on the bounded Level 202 patch, opening 1477, placement zero. The laboratory supplies the [265 loads and reduced purchase](WORK_LOAD.md), a grant at 1469 or 1352, clearance and the launch at 1723. Number each observer's incoming receipts from one within the pulse. The launch grant is excluded.

| Observer | Positions in the payment chain after 1469 | After 1352 |
|---|---|---|
| A · 1723 | 2, 4, 8, 16, 32, 42 | 2, 4, 8, 24, 32, 42 |
| B · 1596 | 3, 17, 29, 31 | 3, 25, 29, 31 |
| C · 1856 | 5, 7, 33, 35, 41 | 5, 7, 33, 35, 41 |
| F · 1592 | 1, 9, 11, 15, 43 | 1, 9, 11, 23, 43 |

The positions give causal order. Both copies have the same six pairs of direct transfers. For example, A's first and fourth receipts trigger payments that become B's first and second receipts.

| Trigger → receipt | Repeat | Trigger → receipt | Repeat |
|---|---|---|---|
| A1 → B1 | A4 → B2 | B1 → A2 | B4 → A5 |
| A2 → C1 | A5 → C3 | C2 → A3 | C5 → A6 |
| A3 → F2 | A6 → F5 | F1 → A1 | F4 → A4 |

## A prediction without reading A's clock

**Hypotheses under test.** For one pulse, allow a positive constant scale and an offset at each observer to compare their proposed clock readings. The resulting labels must strictly preserve the causal order. Assume equal delays within each pair above, from the triggering receipt through service to the next receipt. Opposite directions may differ. All other delays are free. Each copy can use its own comparison.

Write B12 for B's duration between receipts one and two, and likewise elsewhere. Subtracting repeated delays gives, in comparison units,

$$
A14=B12=F14,\qquad A25=B14=C13,\qquad A36=C25=F25.
$$

Eliminating A gives a test in **each observer's own units**.

$$
F45=F14\,\frac{B14}{B12}\frac{C25}{C13}-F24.
$$

The uniform receipt clock gives $3\cdot3\cdot(3/2)-2=23/2$ on the right and 1 on the left. The same contradiction holds if A can assign arbitrary positive durations to its own gaps. This prediction tests a necessary identity. Even the earlier uniform gaps fail strict ordering. Setting B12 to one gives C12 equal to $3/2$ and F12 equal to $1/3$, although F12 encloses C12.

## How much must the gaps vary?

At each observer take the longest gap between consecutive receipts divided by the shortest. Let $k$ bound that ratio at B, C and F. **Then $k>1+\sqrt7$** (about 3.646). If the bound also applies at A, **$k$ must exceed the root above 4 of $k^3-3k^2-6k+4=0$** (about 4.201). Both bounds are sharp.

**Proof.** In comparison units set B12 to one. Let $e=B24$, $u=C12$, $v=F12$, and $a=A12$. F1 precedes A1, A2 precedes C1 and C2 precedes F2, so $v>u+a$. The three equalities above give $C23=1+e-u$ and $F45=e+C35+v-u$. Bounding individual gaps gives

$$
e\ge 2/k,\quad u\ge(1+e)/(k+1),\quad
C35\ge 2(1+e-u)/k,\quad F45\le k(1-v)/2.
$$

For example, C35 contains two gaps each at least C23 divided by $k$. Substituting into the formula for F45 and using strict nesting gives

$$
(k-2)(1-u)>2e+k a .
$$

Since $u<v<1$, this forces $k>2$. With $a>0$ the bounds on $e,u$ give $k^2-2k-6>0$. Including A gives $A45=a+e\le k a$, so $a\ge 2/[k(k-1)]$. Substitution gives the stated cubic strictly positive.

**Sharpness.** Choose $r$ equal to the relevant threshold. Put $e=2/r$, $u=(1+e)/(r+1)$ and $b=1-3u$. Then $b=0$ for the first threshold and $b=e/(r-1)$ for the second. For small $\delta>0$ the following comparison labels work on both copies.

| Observer | First label | Subsequent gaps |
|---|---:|---|
| A | 0 | $b+\delta/4,\ u+\delta/4,\ 2u-\delta/2,\ b+e+\delta/4,\ 2u+\delta/4$ |
| B | $\delta/8$ | $1,\ e/2,\ e/2$ |
| C | $b+3\delta/8$ | $u,\ ru,\ u,\ u$ |
| F | $-\delta/4$ | $u+b+\delta,\ u-\delta/2,\ u-\delta/2,\ ru+\delta$ |

Adding the gaps gives the strict order in the first table and equal delays for each repeated pair. All omitted receipts fit strictly between or after the listed ones. As $\delta$ decreases to zero, B and C have ratio $r$, F approaches $r$, and in the second case A approaches $r$ too. Thus every larger bound admits a comparison.

**Scope.** These labels illustrate feasibility with freely chosen durations. The signed books establish the transfers and ordering. They supply no independent timer during service. Variable waiting times or an exposure where a separate clock keeps recording between receipts need their own test. Using these payments to infer gravitational delay or bending would also require identifying light, measuring bearings and separating routing from a source response.

Run **python3 -IBS direct_gaps.py** here. The [check](direct_gaps.py) replays the [signed archive](one_payment.json.gz), independently decodes the transfers at both intake priorities, checks the polynomial identities and tests strict examples with rational bounds approaching both roots.
