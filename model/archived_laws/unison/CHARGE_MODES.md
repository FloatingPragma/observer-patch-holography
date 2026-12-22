# Can the moving load supply a clock?

**At the first write completing a full turn, every oscillating
exponential in a fixed load detector has lost over half its amplitude.**
This holds on every finite trivalent screen with the Unison Arc or
Unison Loom transfer rule and fixed partner order. It includes a
preparation that loses pairs. A [changed comparison](round_screen/spectra/identification/CHARGE_ORBIT.md)
gives Arc home 10 a mode that survives five turns by this criterion.
Spindle is the reference law. The final law has not been found.

Count complete active writes in the agreed journal. This is a test of
a candidate signal before attaching an elapsed time to it. A moving
hand, an electric reading and a phase accumulated by an apparatus can
all contain information that the loads lack. In particular the
[Loom seal reader](../../candidate_laws/unison_loom/SEAL.md) uses additional readings.
With the transfers hidden, observers can [recover the signed
charge map](CHARGE_IDENTITY.md) and forecast the next one.

[Contact counts](charge_modes.py) · [Independent checks](test_charge_modes.py)
· [Arc reader](round_screen/spectra/identification/charge_choice.py)
· [Loom reader](../../candidate_laws/unison_loom/charge_choice.py) · [Other endpoint](../../candidate_laws/unison_loom/test_charge_choice.py)

## 1 · What is random at one contact?

Freeze the partners and their order. Write x and y for the loads at
the lower and higher address just before they compare. In both
[Arc](candidate.py) and [Loom](../../candidate_laws/unison_loom/law.py), the same
field reading enters both opening meters. Its value drops out of
their difference. The two fresh independent Gaussian errors have
the same variance. Their difference has fair sign even given their
average, the preceding records and the outcomes at other contacts
already used in this write. A tie has probability zero. The statement
is about the specified probability law. Check the actual finite
arithmetic and the two words separately on every delivery.

* Equal loads stay equal. A vacancy and a double become two singles.
* For an odd sum, one sign swaps the loads and the other holds them.
  Each has probability one half. Neither an earlier electric kick
  nor a previous hand sign selects the winner.

The numbers of doubles and vacancies decrease together. Write J for
their minimum and Q for their difference. Stop after the first write
with J zero, including the initial check. There is no active observation
thereafter. Even with any fixed symmetric swap probabilities strictly
between zero and one the stop occurs almost surely on a finite connected
screen. Take a shortest path from a vacancy to a double. Its interior
is single. Prescribe one move along this path per write and hold at
the other odd contacts. Any earlier loss is already progress. This
gives a positive probability of reducing J within a bounded number
of writes from each active assignment. Take the minimum over the
finite set and iterate.

## 2a · What the receivers count

Use all active contacts once, including the last write. For Arc use
the twenty unforced complete spheres at levels 0 through 4 in
[the matched release](round_screen/spectra/identification/archive.py).
For Loom use the eight complete settlements at levels 1 and 2 in
[its own manifest](../../candidate_laws/unison_loom/manifest.json). Receivers 0 and
the last home compare the same active commitment on each sphere.
The second address is 19, 79, 319, 1279 or 5119 according to level.
The readers report each booking, addresses, digest and counts.

| Release | SHA-256 of manifest |
| --- | --- |
| Arc unforced | b993374aed660ec108de2ee7f9c03019fa8fc00ec03f03fe010230543b11d621 |
| Arc matching release | a16924a79d171568b4d6d84876bbc6272068f22a7ab90d16cfe354e6851d75c8 |
| Loom | e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902 |

Counts are swaps out of eligible odd contacts. A lone sign occurs
once on the sphere at the opening of that write. For the last four
rows multiply the meter by \(y-x\), the change that a swap would
give the lower home. Use the opening average or the previous close
at that contact, dropping zero products and missing previous readings.

| Selection | Arc | Loom |
| --- | ---: | ---: |
| All | 391294 / 782258 | 6307 / 12527 |
| Vacancy | 171489 / 342416 | 3179 / 6337 |
| Double | 219805 / 439842 | 3128 / 6190 |
| Lone sign | 2388 / 4863 | 374 / 707 |
| Opening, negative product | 198882 / 397777 | 3391 / 6803 |
| Opening, positive product | 192412 / 384481 | 2916 / 5724 |
| Previous close, negative product | 195354 / 390177 | 3157 / 6291 |
| Previous close, positive product | 188290 / 376906 | 2690 / 5319 |

For a proposed constant conditional probability p, retain p when
\(2^{-N}/[p^K(1-p)^{N-K}]\le1000\) for K swaps in N opportunities.
Under that proposal the next eligible multiplier has expectation
one, conditional on selection and past records. It is one on skipped
contacts. The nonnegative product has expectation at most one at
the stop by truncation and Fatou's lemma. Each fixed test thus risks
at most 0.001 false rejection. For the listed 16 tests the union
bound is 0.016 under their respective hypotheses. This retrospective
comparison makes no allowance for other searches.

The pooled intervals rounded outwards are [0.49809, 0.50233] on Arc
and [0.48651, 0.52043] on Loom. For one fixed probability per odd
total throughout a release the separate intervals are

| Odd contact | Arc | Loom |
| --- | --- | --- |
| Vacancy | [0.49754, 0.50411] | [0.47826, 0.52505] |
| Double | [0.49692, 0.50256] | [0.48112, 0.52953] |

Every retained choice of these two probabilities lies in the range
of the perturbation bound below. A heterogeneous history-dependent
rule could give the same fractions. Fairness in the native proof
follows from the declared meter law.

From the repository root, use the directory containing the matched
Arc manifest and its unforced subdirectory.

~~~sh
python -B -m model.candidate_laws.unison.round_screen.spectra.identification.charge_choice ARCHIVE
python -B -m model.candidate_laws.unison_loom.charge_choice
~~~

## 2a · Loss per turn

Use probability columns on active load assignments just before a
write. Dropping stopped outcomes gives a finite transition matrix T.
A fixed detector and preparation give \(v^*T^n u\) at lag n. A fixed
finite window of contact words can be averaged into v. This includes
a common starting report followed by a test at a stated home. Give
absent outcomes zero weight. A mode means a pole of
\(v^*(zI-T)^{-1}u\), so its location is an eigenvalue of T. An
absorbing final report can add a constant mode.

At fixed Q the matrix is triangular by J. Each diagonal block K multiplies the contact operators in order, discarding a loss as
soon as it occurs. There is no way back to that J. On counting measure each contact operator \(P_i\) is an orthogonal projection.
It preserves equal pairs, averages each two-element swap orbit
and vanishes on the opposite pairs. Operators on disjoint contacts
commute, including their loss tests.

Take \(f_i=P_i f_{i-1}\), \(d_i=f_{i-1}-f_i\), and \(Q_i=I-P_i\).
Write m for the number of contacts and \(i\sim j\) for contacts
sharing an endpoint. Orthogonality gives
\(E=\sum_i\|d_i\|^2=\|f_0\|^2-\|f_m\|^2\).
Immediately after i, \(Q_i f_i=0\). A disjoint later update
cannot increase this residual. An overlapping update j can
increase it by at most \(\|d_j\|\). Since \(Q_i d_i=d_i\),

\[
 |\langle f_m,f_0-f_m\rangle|
 \le\sum_i\|Q_i f_m\|\,\|d_i\|
 \le\sum_{i<j,\ i\sim j}\|d_i\|\,\|d_j\|\le 2E.
\]

For the last inequality bound each product by half the sum of
squares. At most four other contacts touch either endpoint.
For a unit eigenvector with \(K f_0=z f_0\) and \(r=|z|\), this gives

\[
 r|1-z|\le 2(1-r^2).
\]

Suppose \(n|\arg z|\ge2\pi\) in the principal branch and
\(r^n\ge1/2\) for an integer n. Then \(n\ge2\) and \(r\ge1/\sqrt2\).
Concavity of sine and the arithmetic-geometric mean inequality give

\[
 |1-z|\ge 2\sqrt r\sin(\pi/n)\ge 4\sqrt r/n,\qquad
 n(1-r^2)\le r(r^{-n}-r^n)\le 3r/2.
\]

The second inequality uses \(\sum_{j=0}^{n-1}r^{2j}\ge n r^{n-1}\).
Together these require \(4\sqrt r\le3\), impossible. Every block
obeys the same bound, proving the claim even with losses.

### How sensitive is this to the comparator?

Permit a fixed probability of exchange in either direction at each
contact for each odd total, between \(1-h\) and h, with
\(1/2\le h<1\). Put \(A=h/(1-h)\). The local eigenvalues are
1, 0 and \(1-2p\) on the constant, killed and antisymmetric parts.
Now let \(Q_i\) project off the fixed space. Write \(e_i^2\) for
the drop in squared norm. On each component directly,

\[
 \|d_i\|\le\sqrt A e_i,\qquad
 \|Q_i f_i\|\le (A-1)e_i/(2\sqrt A).
\]

Indeed the antisymmetric ratios are \(\sqrt{p/(1-p)}\) and
\(|1-2p|/(2\sqrt{p(1-p)})\). Disjoint maps still commute with
\(Q_i\). Including the immediate residual in the same sum replaces
2 by \(B=2A+(A-1)/2\). At \(h=0.53\), \(B=109/47\).

* If n is two, the eigenvalue must be negative real. Cancelling
  \(1+r\) gives \(r\le B/(1+B)=109/156<0.7\), impossible.
* For \(n\ge3\), concavity on \([0,\pi/3]\) gives
  \(2n\sin(\pi/n)\ge3\sqrt3\). A surviving turn would require
  \(3\sqrt3\sqrt r\le 3B/2\), impossible since \(\sqrt r>0.8\).

Thus a static change of the two odds within their separate intervals
cannot rescue the mode on either law. The bound also covers fixed
contact-specific probabilities throughout [0.47, 0.53]. The pooled
records do not establish this restriction separately at every contact.

### How fast can an arbitrary signal change?

Within one block, \(\|K^n(I-K)\|_2\le4/n\) for \(n\ge1\).
Here the norm is the operator norm on square summable columns.
For \(0\le t<n\) put \(x=K^t u\), \(y=(K^*)^{n-1-t}v\).
Then \(\langle K^*y,(I-K)x\rangle=\langle v,K^n(I-K)u\rangle\).
Use the forward differences from x and reverse differences from
y. The residual at i in the reverse sweep is bounded by the sum of
reverse differences at earlier overlapping contacts. Cauchy-Schwarz
on those adjacent pairs bounds the absolute value by
\(4\sqrt{(\|x\|^2-\|Kx\|^2)(\|y\|^2-\|K^*y\|^2)}\).
Sum over t and apply Cauchy-Schwarz again. Both sums of losses
telescope, giving \(n|\langle v,K^n(I-K)u\rangle|\le4\|u\|\|v\|\).

## 2b · What remains open?

This last estimate uses the native fair rule and a single block.
The pole bound alone allows transient peaks, including sums of many
modes. Neither argument covers normalization by survival, a detector
with its own memory, a different schedule each write, or conditioning
on a future stopping date. The two receivers can agree on each
active opening while assigning different durations between them.
Using a hand phase as a clock still requires a comparison with an
independently calibrated interval on the same journey. The load
test gives no charge mass or proper time.
