# Can observers measure the changing response without its absolute size?

[Hinge Votes](README.md) · [Plan and revisions](BALANCE_PLAN.md) · [Two measurements](balance.py) · [Releases](balance_trial.py) · [Counts and digests](balance.json) · [Tests](test_balance.py)

**On three ordinary spheres every home can read its own changing reflection in two ways.** One calculation balances incoming and outgoing squares. The second uses the incoming sums and the relative sizes and signs of three numbers read with the neighbours. With 96 fractional bits the two agree at nine successive positions in all 420 homes. With 48 bits the original second reader finishes at only 112 homes. The final law remains open.

The measured quantity $s$ is dimensionless. It changes how a home sends a signal on and how much it keeps. Neither a unit of physical energy nor an elapsed proper time follows from this comparison. The [surface propagation](RAYS.md) and [ambiguity in the duration of a return](CONTACT.md) remain.

## 1 and 2a · A field that the homes can report

Use one home and the three homes receiving from it. Supply the contact correspondence, launch convention, reader scale and which complete groups correspond across a contact. The [earlier timing test](RELAY.md) derived some such correspondences from content under a special preparation. Here the apparatus supplies them, including on the random openings. Group numbers label matched records.

Write $X_n$ for the three columns of incoming words and $Y_n$ for the words received by the three neighbours from this home at group $n$. Undo the sign seen in their first group and the reversal of slots. Then each column of $Y_1$ is the launch $q$. Each column of the following sum is the same three-component field $Z_n$.

$$
X_n+Y_{n+1}=Z_n\mathbf 1^T .
$$

Indeed the local reflection subtracts each individual input from the same weighted sum. This gives a repetition code even during a disturbance. If one of the three recipients gives a false column after delivery, take the median in each row. Each honest sum is within twice the single-word error, so the median is too. Two false columns can move it arbitrarily. This assumes honest incoming readings and a sound first calibration. It cannot correct a wrong word that the law itself has already propagated.

The first observer counts the squares of all external words. The [reflection](README.md) preserves the local square and the retained pair only turns. With $P_0=5q^Tq$, the ratio at $n$ therefore obeys

$$
s_n=1+\frac{1}{P_0}\sum_{k=1}^n\big(\|X_k\|_F^2-\|Y_k\|_F^2\big).
$$

The second observer will receive much less information. To derive its calculation let $A_n=X_n\mathbf 1$, $B_n$ be the sum of the two retained columns and $K$ take the previous corner minus the next. Set $d_n=3/2+s_n^2$. The repair gives

$$
Q_n=d_n Z_n=A_n+s_n B_n,\qquad
T_n=s_n Z_n,\qquad C_n=2T_n-B_n,\qquad
B_{n+1}=K T_n+C_{n-1}.
$$

For the last identity, let $J$ route a retained pair and let $E$ duplicate a column onto that pair. The retained input $H$ satisfies $H_{n+1}=J(E T_n-H_n)$. Use $J^2=-I$, $E^TJE=K$ and $E^TE=2I$ to eliminate $JH_n$, then sum. Initially $B_1=Kq$ and $C_0=2q$. These identities concern the unrounded law. No observer gets $H$.

## 2a · Which part of the wave changes?

For $j\ge2$ write $-$ and $+$ for $j-1$ and $j+1$. From records through $j+1$ form

$$
U=Q_-+A_++A_--3Z_-,\qquad V=KZ_j,\qquad
C=C_-=2s_- Z_--(Q_--A_-)/s_- .
$$

This formula for $C$ requires $s_->0$. Since $U=A_++s_-C$, the identity above gives an exact prediction

$$
Q_+=U+s_+s_j V+(s_+-s_-)C.
$$

There is also a spatial reading of $U$. Let $LZ_j$ sum the three signed, slot-matched neighbouring columns at $j$. Reversing a contact twice contributes a minus sign. Substituting the previous reply into the next incoming group gives $A_++A_-=LZ_j+3Z_-$. Thus $U=Q_-+LZ_j$. When all ratios are one, the same equation reduces to the [two-phase recurrence](PHASES.md) for a steady patch. Away from it, even freely varying the coefficients of $U$ and $V$ can miss a third direction.

Predict all nine words of $Y_{j+2}$ by dividing $Q_+$ by $d_+$ and subtracting the individual inputs $X_+$. After scoring, give a separate reader only a positive multiple $D$ of the corrected $Z_+$ for the latest comparison. The reader needs the older $s_-$ and the columns in $U,V,C$. It needs neither of the last two balance increments. Taking determinants gives

$$
s_+-s_-=-\frac{\det(D,V,U)}{\det(D,V,C)}.
$$

A denominator consistent with zero leaves this reader undecided. A numerator separated from zero excludes every response in the span of $U,V$. That excludes a specific explanation by changing two coefficients. Other response laws and other choices of clock remain possible.

## 2a and 2b · Withhold the entire history of squares

Give the second observer $q$, the successive sums $A_n$ and the directions $D_n=Z_n/\sum_i|Z_{n,i}|$. A neighbour group forms these directions after correcting one whole recipient at each comparison. The detector first adds the two readings in common units. The unknown gain applies to the combined column. Arbitrarily rescaling the two inputs separately would spoil the addition.

If $D_n$ and $B_n$ have a nonzero two-row minor, take the component of the cross product with the largest certified denominator and compute

$$
s_n=-\frac{(D_n\times A_n)_i}{(D_n\times B_n)_i}.
$$

Now recover $T_n=s_n(A_n+s_nB_n)/d_n$ and advance $B,C$. The two-row equation and induction give uniqueness on this domain. If the columns are parallel the equation alone cannot select a ratio. The reader stops on loss of rank or excessive uncertainty. It never uses the first reader to restart.

The original reader had one exception. At the first group $\sum_i B_{1,i}=0$. If needed, use the measured sum of $Z_1$ to compute $s_1$ as the positive square root of $\sum_i A_{1,i}/\sum_i Z_{1,i}-3/2$. This extra reading was needed at 99 homes.

**Removing even that exception.** Omit $Z_1$ entirely. Two incoming words at corner $i$ have magnitude $q_i$ because they come through sides containing that corner. Write $a$ for the sum of incoming signs. Then $A_{1,i}-a q_i$ is zero or has magnitude one. Distinct odd multiples of $q_i$ differ by at least four, so the first sums select at most one $a$. A nonzero residual means the opposite magnitude is $5-q_i$. If $I$ lists these corners, the six retained words preserve their launch square and

$$
s_1=1+\frac{\sum_{i\in I}\big((5-q_i)^2-q_i^2\big)}{5q^Tq}.
$$

Use this one launch identity and continue from $D_2$. The [tests](test_balance.py) exhaust all 512 choices of the three launch magnitudes, three opposite magnitudes and three signs. The second method still uses the launch alphabet and the same law. It provides a separate reconstruction of the changing coefficient from common records. These are correlated measurements.

## What the releases show

For Levels 0 through 2 use root zero, seeds 14130419 through 14130421 respectively and every home. For Level 3 use the [disk preparation](PHASES.md) at 63, radius ten, turn zero, colour one, pilot seed 14130422. Switch 7 and 72 separately. Use the complete repair and ten groups on each sphere. Each forecast uses a fresh prefix of the same book, so the rows count comparisons rather than independent trials.

| Sphere or switch | Forecasts | Increase | Decrease | Unresolved sign | Outside the two directions |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 0 | 140 | 68 | 72 | 0 | 140 |
| Level 1 | 560 | 249 | 311 | 0 | 560 |
| Level 2 | 2,240 | 984 | 1,256 | 0 | 2,240 |
| Level 3 quiet | 7 | 0 | 0 | 7 | 0 |
| Level 3 switch 7 | 7 | 1 | 5 | 1 | 6 |
| Level 3 switch 72 | 7 | 1 | 3 | 3 | 4 |

For $j=2$ through $8$ all 26,649 predicted words agreed with the 48-bit detector within the errors. The intervals for the inferred changes overlap the corresponding balance intervals. Each sign requires separation from zero by more than $10^{-6}$. The quiet control is compatible with a steady coefficient, as the phase calculation requires. The exact test on Level 0 also checks the spatial sum using each neighbouring response and compares the two readings to the local square in an unrounded audit. The latter check alone uses internal words.

| Sphere | Homes | Extra first readings in original reader | Finished at 48 bits | Finished at 96 bits | Finished at 96 bits without $Z_1$ |
| --- | ---: | ---: | ---: | ---: | ---: |
| Level 0 | 20 | 6 | 6 | 20 | 20 |
| Level 1 | 80 | 28 | 17 | 80 | 80 |
| Level 2 | 320 | 65 | 89 | 320 | 320 |
| Each Level 3 release | 1 | 0 | 0 | 1 | 1 |

A finish means agreement through all nine ratios, each with a certified half width below $10^{-6}$. At 48 bits every early stop was due to interval width. At Level 3 this happened after six readings in each release. The [counts](balance.json) keep all stopping lengths. The 96-bit follow-up reuses the same preparations. This measures the cost of the chosen procedure. It gives no minimum resolution for other readers.

## A case where one more bit is necessary and sufficient

[Reserved comparison](BALANCE_PLAN.md) · [Enumeration](parity.py) · [Two openings and digests](parity.json)

The completed histories above do not extend to every preparation. Set every initial vote positive so $q=(2,2,2)$ throughout. Use home zero on Level 0. Keep $q$, the first two incoming sums and the first two response directions with their signs. The following two preparations have *exactly the same data* for this reader. The switch addresses refer to the settled signs reconstructed from the first reports of pilot 14130423.

| Homes switched | One incoming row at group two | Both successive sums | Signs of the two uniform responses | $s_2$ |
| --- | --- | --- | --- | ---: |
| 1 | $(6,6,6)/5$ | $6,18/5$ | $+,+$ | $149/125$ |
| 1, 6, 7 | $(-2,14,6)/5$ | $6,18/5$ | $+,+$ | $181/125$ |

Even exact directions cannot identify the second ratio here. **One extra bit suffices for the entire unmarked sector at group two.** Ask whether an odd number of the three incoming words in one row are negative.

To prove this, write $b_k$ for the three incoming signs, $a=\sum b_k$ and $a_k$ for the sign sum at neighbour $k$. The first ratio is one, $Kq=0$, and $Z_1$ has every entry $4a/5$. The second incoming words in each row are $2+4b_k a_k/5$. The return sign contributes $-1$ to $b_k a_k$. Thus the three possible words are $-2/5,6/5,14/5$.

Let $l,h$ count the lowest and highest words. The second row sum is $(18+8(h-l))/5$. Given $h-l$, changing $l$ by two would change $h+l$ by four, impossible in three places. The parity therefore fixes both counts. The first sum gives $2a$. With $I$ the sum of squares of the three recovered incoming words, the outgoing square per row is $\sum_k(4a/5-2b_k)^2=12-32a^2/25$. Hence

$
s_2=1+\big(I-12+32a^2/25\big)/20 .
$

This proves sufficiency without checking a later response. The two openings prove the worst-case lower bound for this particular choice of retained readings. The full incoming records already contain the bit. There is no claim of correction of a false parity bit, or of sufficiency for later groups.

The [enumeration](parity.py) switches subsets of the three neighbours and six distinct next neighbours, preserving every corner vote. It settles the complete sphere for each pattern and compares three deliveries with an unrounded replay. The nine sign choices occur in all 512 combinations. They yield 28 distinct records for the reduced reader, of which 12 admit two balances. None remain ambiguous with the bit. At 48 fractional bits the signs agree, and each sum rounds uniquely to the known grid of fifths. The [digest](parity.json) covers the newline-terminated hexadecimal execution digests in binary subset order with the listed addresses, starting with the empty subset. The example rows in that file are in fifths.

## Error control and replay

An earlier check of the history used exponentiation to square intervals. In the tested arithmetic an interval straddling zero can then produce an undefined value that passes an overlap check. This invalidated 227 comparisons at 48 bits and 344 at 96 bits in each fine history test. The [corrected check](balance_trial.py) multiplies the intervals and requires both sides to be finite before testing overlap. Repeating every comparison with this check gives the counts above.

Use the [execution bound](../hinge_ratio/PATCH.md) and require the detector bin to agree at both ends of each enclosure. The [second implementation](kernel.py) checks every routed word. Use 112 fractional bits in the execution for the 48-bit detector and 176 for the 96-bit detector. Require the finer execution to reproduce every 48-bit word. Use exact launch integers and enclose each later word by half a detector bin. Propagate intervals with Arb. Each predicted word must have radius below $10^{-9}$ and overlap the measured interval.

For the determinant test add $(17,-4,9)$ at a recipient after delivery. Rotate the address across homes and positions, and try all three addresses on the disk. Use gains $5/4,6/4,7/4$ respectively on the corrected column. Two false reports move the median in every test. In the history test rotate the fault on successive columns. The balance comparison uses the unaltered book. A separate [rank test](test_balance.py) gives uniform directions and verifies that the reader stops.

~~~sh
python -m model.candidate_laws.hinge_votes.balance_trial
python -m model.candidate_laws.hinge_votes.parity
python -m pytest -q model/candidate_laws/hinge_votes/test_balance.py model/candidate_laws/hinge_votes/test_parity.py
~~~
