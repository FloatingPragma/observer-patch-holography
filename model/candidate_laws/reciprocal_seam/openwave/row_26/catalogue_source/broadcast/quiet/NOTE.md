# Can a finite word draw its pulse from the confined oscillation?

**A finite extension of this gate that leaves the whole c5 blank quiet also leaves the occupied oscillation confined.** This holds even if the partners rotate their material hands, insert free field comparisons between writes, reset auxiliary stocks or read and reuse finite classical outcomes. It applies to the operation class below. A quiet blank is a test of this proposed way to power a pulse. It is no extra requirement on a gravity comparison.

There is also a quantitative result for the actual two-path instrument. **The current split already maximizes the increase of common work per unit of common work on a blank**, at fixed paths and pulse. The ratios are 0.243% and 0.362%. A new splitter angle cannot remove the background price at fixed signal.

[Lean check](Quiet.lean) · [Replay](check.py) · [Predictions](readings.json) · [Full field balance](../ledger/NOTE.md) · [Pulse records](../NOTE.md)

## The comparison

Use the [partners and helper](../STOCK.md) at each pair. Compare fresh matched copies with the odd displacement present and absent. Keep every terminal outcome, including failures. At the end the partners and cooperating field readers compare the mean change of the **whole** transverse quadratic above its c5 ground, with the charge reference restored. A disjoint receiver can also compare the second moment of its seam on the next c3 record of its own c6 clock. The latter is the [assisted readout](../NOTE.md#can-the-source-also-change-the-outgoing-work). Silence there alone cannot certify the whole blank.

Assume a fixed finite chart, positive-frequency radiative modes, the same central sector at the endpoints and a common initial apparatus independent of the field preparation. Under additive endpoint energy conservation, if all other accounts return with unchanged mean energy on a blank, the field gain is zero. Since every radiative quantum costs a strictly positive amount, zero gain on that ground forces vacuum return with probability one. This is where a proposed cyclic power supply enters the comparison. The implication below also works when full vacuum return is stipulated directly.

## Exact finite implication

Use the [c2–c5 field conventions](../../../../../SPEC.md#declared-construction), [displaced charge returns](../../../../row_02/dressed_charge/ECHO.md) and the [pair eigenmode certificate](../../README.md#can-that-energy-pull-an-exterior-observer). On a fixed chart each free advance $U$ rotates the normal modes. It preserves the vacuum up to phase and leaves the odd mode separate. Each definite current writes a displacement. The other allowed operations act on the finite material or record space, including coherent sums of dressed swaps, and have field-independent coefficients. A reset can retain a discarded label in an unread auxiliary record. There is no erasure or replacement of field modes in this argument.

Include all discarded labels in the final record index $r$. Coherent paths contributing to the **same** record have the same free advance count $t_r$. Early and late bookings on a common clock meet this condition, including the parked gate. Different classical records can have different counts. Push all free rotations to the right using $U D(a) U^\dagger=D(Ra)$, with $R$ the mode rotation. Products of displacements combine into a displacement times a scalar phase. Absorb all such phases into the amplitudes and group identical resulting displacements. The map on the field for this record has the form

$$
 K_r=\left(c_{r0}I+\sum_{j=1}^{m_r} c_{rj}D(a_{rj})\right) U^{t_r}.
$$

The $a_{rj}$ are distinct and nonzero. The grouping must precede any independence argument. If several paths give the same displacement their interference only changes the grouped coefficient.

On a blank, the total probability outside the vacuum is a sum of squared norms over $r$. If it vanishes, each $K_r|0\rangle$ lies on the vacuum line. For one record omit $r$ and take a unit mode $w$ for which $z_j=\langle w,a_j\rangle$ are distinct and nonzero. Such a choice avoids finitely many proper hyperplanes. Concretely one may normalize $(1,s,\ldots,s^{d-1})$ at a real $s$ outside the finitely many polynomial roots of the projected vectors and differences. Testing $k$ quanta along $w$ with all orthogonal modes empty gives, after multiplying by $\sqrt{k!}$,

$$
 0=\sum_{j=1}^m c_j g_j z_j^k,\qquad
 g_j=\exp(-\|a_j\|^2/2),\qquad k=1,\ldots,m .
$$

These are the first $m$ positive coefficients of the coherent-state expansion. The matrix is Vandermonde times a diagonal with entries $g_j z_j\ne0$. Thus every $c_j=0$. [Lean](Quiet.lean) proves this elimination over the complex numbers and the reduction of **every** resulting matrix element, including unread exits, given these finite squared tests. The coherent expansion and clock hypotheses are the physical inputs to the lemma. The elimination follows the [consecutive-moment proof](../../../../row_27/phase_source/stationary/radiation/optical_mass/gateway/active/mixed/Transfer.lean).

Consequently $K_r=c_{r0}U^{t_r}$ for **all** inputs. The terminal probabilities $|c_{r0}|^2$ are independent of the oscillation. The isolated odd displacement remains in its mode at every count. There is no additional power in the other modes and no excess at the disjoint receiver. This result uses neither a number cutoff nor an identification of a material stock with rest mass.

### Finite resolution

For any fixed finite word the argument gives a bound. Let $q$ be the blank probability outside the vacuum. For each nonempty record family take the Gram matrix of $(I-|0\rangle\langle0|)D(a_j)|0\rangle$. Its entries are

$$
 G_{ij}=g_i g_j\big(\exp\langle a_i,a_j\rangle-1\big).
$$

The finite tests prove strict positivity. Let $\gamma$ be the smallest such eigenvalue across records and $M=\max_r m_r$. Then $q\ge\gamma\sum_{r,j>0}|c_{rj}|^2$. On any input confined to the odd mode the probability of finding a quantum outside that mode is at most $Mq/\gamma$. Indeed a projection onto such events kills the idle term. Apply Cauchy–Schwarz to the remaining at most $M$ unit-norm paths per record and sum. A blank work upper bound $B$ also gives $q\le B/\Omega_{\min}$ with the chart's least positive energy spacing. The bound concerns probabilities. It does not bound an unbounded energy from a small probability alone. Nearly coincident displacements can make $\gamma$ arbitrarily small.

## A sharp limit using the recorded arrivals

Keep the two odd paths of the assisted gate, separated by $2a$, and the fixed common pulse on arrival. Let the complex amplitudes reaching an arrived exit be $x,y$. On the [stationary preparation](../../README.md#a-second-instrument-using-only-stock-arrivals) the two path overlaps are real, $V$ on a blank and $T=VJ_0(4\sqrt{LH}/\Omega)$ when occupied. Here $V=e^{-2L/\Omega}$, $L$ is odd work in one loop and $H$ the initial excess. Arrival rates take the form $p(t)=A+Bt$, where $A=|x|^2+|y|^2$ and $B=2\operatorname{Re}(\bar x y)$. Sum over any arrived records with these same paths and overlap. The identity $A+B=|x+y|^2\ge0$ persists after summing. Since $T\le V<1$,

$$
 (1-V)[p(T)-p(V)]\le (V-T)p(V).
$$

The right side minus the left equals $(V-T)(A+B)$. The assisted amplitudes have $x=-y$ and attain equality. Multiply both rates by the same pulse work $W$ or the same squared exterior response $\beta_j^2$. The bound applies to either reading. Reversing the relative sign gives negative contrast. A stored path copy sets $B=0$ and erases the contrast.

| Pair | Blank common work | Extra common work | Maximum extra divided by blank | Blank probability of any field excitation, lower bound |
|---|---:|---:|---:|---:|
| [38077–38078](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/38077-38078/0) | 1.184433 | 0.00287486 | 0.00242721 | 0.62553 |
| [77348–77458](https://ldc.floatingpragma.ai/catalogue.html#pairs/live/77348-77458/0) | 1.397492 | 0.00506168 | 0.00362197 | 0.63483 |

For the last column the two vacuum-return probabilities add to $[(1+V)^2+e^{-\|b\|^2}(1-V)^2]/4$ with $b$ the common displacement in oscillator units. Since every c2 spacing satisfies $\Omega_j=\sqrt{\lambda_j(1-\lambda_j/36)}\le3$, the common cost $W=\sum_j\Omega_j|b_j|^2$ gives $\|b\|^2\ge W/3$. These are predicted probabilities. No field number detector was operated.

**A control that fools one test.** After the ordinary return add a single forward odd loop. The home amplitude is now $(D(a)+D(-a))/2$. Its one-quantum test vanishes exactly. The joint probability of home and two odd quanta on a blank is $e^{-L/\Omega}(L/\Omega)^2/2$, giving 0.24877 and 0.23527. This illustrates why the proof tests enough lines and retains all exits.

## Scope

A coherent switch of the total field advance would break the common rotation step. For instance $I-U$ kills the vacuum after its phase is removed and can act on an excited level. The registered early and late bookings instead advance the whole field at each shared comparison. A rotation mixing the confined mode and an equal-frequency exterior mode could also preserve the vacuum and transfer work. The fixed c2 rotation has no such mixing. Nonlinear field-dependent gates, separate field reservoirs, a changed chart, infinite limits and postselected claims about one branch are outside the implication. It addresses one proposed source of pulse work. A more general coupling to a gravitational clock remains a separate question.

## Replay

Release **20261203-electric-seams-v1**, run **level202-r7904**, manifest SHA-256 **c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac**. The opening and local material records are archived. The comparisons above are commissioned calculations on the same preparations as the [ledger](../ledger/NOTE.md). Run from the repository root.

~~~sh
p=model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.broadcast.quiet
python3 -B -W error -m "$p.check" --archive
d=$(printf %s "$p" | tr . /)
file="$PWD/$d/Quiet.lean"
(cd Lean && lake env lean -DwarningAsError=true "$file")
~~~

Omit `--archive` to check the committed inputs offline. The full check also verifies the run manifest and the [bounded stock sample](../STOCK.md#replay).
