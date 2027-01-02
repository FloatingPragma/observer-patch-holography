# How much can eight preparations share in one detector?

**2a · OW-26 and OW-27 calibration · bounded Level 202 opening 1486.** Give 23 one detector for the last two signed entries at each of [17 completed updates](COMMITTED.md#the-ten-answers-and-their-continuation). The first 16 answers in every trial fit in 96 dimensions. The last raises the necessary dimension to **at least 100**. Reaching the lowest mean excitation on every preparation takes **136**.

[The recorded answers](COMMITTED.md) · [Free dates](REVISIT.md) · [Equal-step check](sharing.py)

## What 23 can test

Use command one, the joint grants at 21 and 38 and the four preparations O, E, M and L under both priorities in [the comparison](COMMITTED.md#which-stops-are-local). Ask for the pair alone, without the parity bit, at local ends 23 through 39. Use fresh copies. Require certain answers, one fixed measurement and one time-independent Hamiltonian with common lower bound. Include every timing choice and power source in the preparation. The detector gets no subsequent input selecting an answer. In particular the timing of the [extra grant](EXTERNAL.md) must be prepared in advance.

Assume **one positive interval** $\Delta$ on 23's clock between consecutive ends throughout all eight trials. The books supply their order. Equal elapsed times are an additional calibration. Let $e$ be the largest mean excitation above the lower bound among the eight preparations, in units $\pi\hbar/\Delta$.

| Available dimension | Least possible $e$ |
|---|---:|
| Below 100 | Impossible |
| 100–117 | $24/25$ |
| 118–135 | $404/425$ |
| 136 or more | $16/17$ |

**Withhold end 39.** A detector below the table's requirements that gives all 16 earlier answers and continues with certainty must either return A, the pair $(-38,38)$, in at least one trial or give O and L the same answer at one priority. The archived continuation violates both. No trial returns A and O gives E while L gives I under each priority. This is a retrospective test. Six independent cycles of length 16 fit the six distinct earlier words with $e=15/16$ and would all repeat A.

## Why only nine positions can overlap

A mixed preparation can be replaced for the lower bound by a pure component of no greater mean excitation. Every positive-weight component gives the certain answers. Let $U$ advance by one interval. If two sampled vectors have nonzero inner product, every pair of answers at matching relative offsets in the two windows must agree. A common shift preserves the inner product and different certain outcomes force orthogonality.

Compare all suffixes against prefixes of equal length in the first 16 answers. The [check](sharing.py) finds only one possible positive shift, eight, from Early or Middle into Original or Late at the same priority. Adding a last answer can remove such matches. The only new shift, 16, needs a last A. At shift zero the only different trials still matching through the first 16 stops are O and L at each priority. Thus the two end-39 comparisons above suffice for the lower bounds.

Work at one priority. Write $X$ for the two columns of initial vectors E and M, and $Y$ for O and L. Number samples from zero at end 23. The 34 sampled vectors in each family are orthonormal. Between the families the only possible nonzero blocks are

```math
 (U^{8+j}X)^* U^j Y = C,\qquad 0\le j\le8.
```

The matrix $C$ is independent of $j$ by unitarity. Let $k$ count its singular values equal to one. This contraction gives nine disjoint Gram blocks with diagonal $I,I$ and off-diagonal $C,C^*$. Their eigenvalues are $1\pm\sigma$ for each singular value $\sigma$. All remaining vectors contribute an identity. Thus the sampled span has dimension $68-9k$. The two priorities have orthogonal sampled spans.

The spans of $U^8X$ and $Y$ intersect in dimension $k$. Their common vectors are precisely those in the first span that lose no norm under projection onto the second. Rotate both column bases to align these directions. Each aligned column of $X$ has **25 orthogonal translates**. Its translates 17 through 24 are translates 9 through 16 of its partner in $Y$, orthogonal to all first 17. Every other column has at least 17 orthogonal translates.

The [zero moment bound](../../phase_marks/PERIOD.md#a-finite-word-fixes-three-minima) for $p$ orthogonal translates gives mean at least $1-1/p$ in the stated units. The sum of the two means in $X$ is invariant under the basis rotation. Consequently

```math
 e\ge \frac{k(24/25)+(2-k)(16/17)}{2}.
```

Below dimension 136 at least one priority needs $k\ge1$. Below 118 at least one needs $k=2$. Even two such priorities require dimension 100.

## Three detectors attaining the bounds

Use independent blocks per priority. A cycle of length $p$ has energies $2j/p$ in the stated units for $0\le j<p$. Start in their uniform superposition. Its translates form an orthonormal Fourier basis, with mean $1-1/p$.

* **136 dimensions.** Use four independent length-17 cycles per priority.
* **100 dimensions.** Use two length-25 cycles per priority. Start O eight steps after E and L eight steps after M. In each overlap all nine answers agree.
* **118 dimensions.** Take cycles of lengths 25, 17 and 17 per priority with respective initial vectors $a,b,c$. Start E and M in $(a\pm b)/\sqrt2$ and O and L in $(U^8 a\pm c)/\sqrt2$. The signs make the two arms in each family orthogonal at equal stops. The only nonzero cross-family inner products are $1/2$ in the nine matching positions. Each arm has mean $404/425$.

Thus spans for distinct labels are mutually orthogonal. One projective measurement onto the spans, completed arbitrarily on any unused space, works in each construction. The common clock interval and a conversion from grants to energy remain open calibration questions.

Run `python3 -IBS sharing.py`. The reader checks the native answers, all shifts, the exact sample Gram entries, label compatibility, ranks and Fourier costs for the three constructions. It verifies the dimension thresholds for every pair of possible intersection dimensions.
