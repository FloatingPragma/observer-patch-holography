# A two-frequency check on a single Hinge triplet

[Hinge](README.md) · [Reader](phase_readout.py) · [Tests](test_phase_and_instrument.py) · [Results](records/phase_readout.json)

**2a and 2b · OPH-09, local packet clock only.** On the public 20-home archive, homes 6, 10, 11 and 18 pass in **both** openings. After the two frequencies have been identified, each can use its own incoming triplets 2 and 4 to calibrate a reader, then test triplet 6 and triplet 8 separately. Under the common random-time model below, each of these later triplets fixes its appointment exactly in units of two packet steps. Hinge is a candidate. The final law has not been found. No external elapsed time or synchronization between homes follows.

The [two reference openings](records/reference_20.json) replay [word for word](test_hinge.py). Use the cell numbers in that archive. The reader takes only the directed words. It predicts all 240 withheld lane values in the 40 local books. Seven books in 321 and six in 881 give the stronger positive-weight test. All 26 deficits vanish. Mixing each held reading equally with its preceding even reading yields 26 strictly positive deficits. These are arithmetic sensitivity controls on two existing runs.

## What sets the two frequencies

Write $E$ for the operation that copies a home value to all three lanes, $R=E^T/3$ for the mean, and $S$ for signed transfer to the other end of each side. Divide each raw word at triplet $t$ by $3^t$ for this analysis. The normalized step is $U=S(2ER-I)$, with $S^2=-I$. Let $A=3RSE$. Positive launch counts make the signs of the first arriving words sufficient to recover $A$. On each opening the code checks $(A^2+I)(A^2+6I)=0$ exactly. Only this frequency check needs all homes. The receiver counts complete triplets locally from launch. Matching a given triplet across cells uses the archive’s sender and receiver labels.

Since $(U-U^{-1})E=2EA/3$, one has $(U^2+U^{-2})E=2E(I+2A^2/9)$. Also $RU^2E=I+2A^2/9$. Thus in either band of the equal-lane launch, the even triplets satisfy the second-order cosine recurrence with zero initial sine coefficient in the mean. The two one-step cosines for this paired clock are $x=\cos\alpha=7/9$ and $y=\cos\beta=-1/3$. In principal branches $\alpha=2\beta-\pi$. If $\beta/\pi$ were rational then $2\cos\beta=-2/3$ would be a rational algebraic integer, impossible. Therefore $\beta/\alpha$ is irrational.

## What one home can check

Write $v_k$ for the normalized triple at triplet $2k$. For this home, two scalars $a,b$ and two zero-sum triples $p,q$ give

$$
v_k=\mathbf{1}(a\cos k\alpha+b\cos k\beta)
+p\,\frac{\sin k\alpha}{\sin\alpha}
+q\,\frac{\sin k\beta}{\sin\beta}.
$$

The means at $k=1,2$ determine $a,b$ from the rows $(x,y)$ and $(2x^2-1,2y^2-1)$. The residual triples determine $p,q$ from $(1,1)$ and $(2x,2y)$. This fixes the reader before the later triplets. For example, home 0 on 321 gets $a=24/5$, $b=-9/5$. Its later means are $-899/243$ and $-10399/2187$.

**Conditional test.** Suppose the arriving triple at the appointment $k$ is the mean of the displayed response for a common random time $T$ in place of $k$, with the same coefficients. When $p,q$ are independent, subtract the observed mean $m$ and solve in that basis for $r=E[\sin(\alpha T)]/\sin\alpha$ and $z=E[\sin(\beta T)]/\sin\beta$. Here $E[\ ]$ denotes expectation. If $a\cos(k\alpha)$ and $b\cos(k\beta)$ have the same nonzero sign $s$, set $w=sa/\cos(k\alpha)$ and $u=sb/\cos(k\beta)$. Both are positive. One triple now measures

$$
D = w(1-r\sin\alpha\sin(k\alpha))+u(1-z\sin\beta\sin(k\beta))-s\,m
= w E[1-\cos(\alpha(T-k))]+u E[1-\cos(\beta(T-k))].
$$

Both integrands are nonnegative and bounded. Thus $D=0$ gives both zero means needed for [the common random time theorem](../../../Lean/ObserverPatchHolography/EinsteinBranch/TwoFrequencyClock.lean#L63). This forces $T=k$ almost surely within this model. At a half-and-half mix of $k$ and $k-1$, $D=[w(1-x)+u(1-y)]/2>0$. The other 27 books receive no such conclusion from this test.

**Limits.** The law supplies integer receipts. The extension to a real parameter, the response to averaging over it, and a common time for both frequencies are assumptions. Separate times differing by each band's own period fit unchanged. Adding $2\pi$ to either frequency also preserves all observed integer steps and changes fractional predictions. For bounded $T\in[0,4]$ the principal branch has $\alpha |T-k|<\pi$ and $E[(T-k)^2]\le \pi^2 D/(2w\alpha^2)$. This bound uses $1-\cos z\ge 2z^2/\pi^2$ for $|z|\le\pi$. No exclusion at finite precision follows for unbounded times. Independent return timing and separation of local delay remain open.

From the repository root run

```sh
python -m model.candidate_laws.hinge.phase_readout
python -m pytest -q model/candidate_laws/hinge/test_phase_and_instrument.py::test_two_frequency_forecasts_and_blur model/candidate_laws/hinge/test_hinge.py::test_reference_run_word_for_word
```
