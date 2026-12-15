# One extra contact changes the rim comparison

**2a · Observer measurements.** Take the second of the [five neutral launches](rim_shift.py) on the same nine Level 202 holders. Put the phase questions at cut 6. C reads one copy at 11 and D reads an independent copy after the CD exchange at 12. For the initial GH odd fraction \(p\), changing just D's incoming colour treatment gives these predicted self comparisons.

| \(p\) | Randomize phases at D | Replace D with quiet colour 0 |
|---|---:|---:|
| Quiet G and H instead | 0 within 3 × 10⁻¹² | 0 within 3 × 10⁻¹² |
| 1/6 | −0.065047 | 0.077690 |
| 1/2 | 0.089365 | 0.077690 |

The sign reversal in the first column can arise from an ordinary colour comparison at D. The supplied reset removes it. It leaves a nonzero offset, so neither mixed preparation passes the zero self-comparison test for this point at both receivers with the reset.

## What is measured

Use the [registered launch settings](rim_shift.json) and the [uniform GH mixtures](source_sign.md). On each attempt choose a common uniform index \(j\) among A,B,C,D,F. On the C copy, flip the signal colour 1 at site \(i\) with probability \(D^2_{ij}/16\) from the calibrated station squares. On the D copy, leave site \(j\) alone and independently flip each other site's signal with probability one half. The aperture includes all nine sites. Count the product of the final signs, using independent fair replacements for misses. Average over masks and indices to get \(M\). With idle mean signs \(c,d\) on separate copies, retaining the prescribed D treatment but no aperture, the comparison is
\[
 Q=8\left(1-\frac{5M}{cd}\right).
\]
Copies of the GH mixture are independent even conditioned on \(j\). The [calculation](rim_receivers.py) sums all relevant sign patterns. At 1, E and I carry only colour 0. At 6, H and I lie outside the backward support of both receivers. The chosen launches, instruments, shared index and cut alignment are supplied. [Results](rim_receivers.json) are simulated expectations.

### Why the C response adds

At cut 6 the backward support of C11 is exactly ABCDF. Its only earlier encounter with GH is DG at 3. H lies outside that support, and the entering G colour is maximally mixed for every \(p\). Tracing out G at that encounter gives half the identity channel plus half a local replacement of D by the uniform colour. D waits until cut 6. In the first branch there is at most one nonquiet colour. In the replacement branch D is independently diagonal, so a phase on D has no effect, and there is at most one nonquiet colour elsewhere. Thus no product of two different site signs enters C's mean. Reversing every signal sign reverses the terminal contrast because the exchanges commute with the common reversal. The response has no constant term. The same argument applies to the initial phase questions at 1, where a flip on G or H leaves G's marginal unchanged.

At either cut C's mean therefore has the form \(c\sum_i w_i \sigma_i\), with \(\sum_i w_i=1\) and signs \(\sigma_i\). All five launches agree with this rule within 10⁻¹³. This is specific to C11. Without disturbing D, let C wait until 12. At cut 6 in launch four, \(p=1/6\), the contrast for flipping both C and D minus the two single-flip contrasts plus idle is 0.015786. Errors below 0.003 per contrast still exclude additivity.

### Why random phases at D are insufficient

Before the exchange at 11, D independently reverses each of the two circular polarizations with probability one half. This removes coherences between incoming D colours and retains the correlation with C. Write \(X=|1\rangle\langle2|+|2\rangle\langle1|\) for the signed detector. Given incoming colour \(d_0\) at D, pulling \(X_D\) back through \((I+i\,\mathrm{Swap})/(1+i)\) gives the C matrix element
\[
 \langle 1,d_0|U^\dagger X_D U|2,d_0\rangle
   =\tfrac12[1+i(\mathbf1_{d_0=1}-\mathbf1_{d_0=2})].
\]
The conjugate element completes the observable. The imaginary term can retain source information. At 11 D can already have been influenced by the second DG contact at 8 after GH at 4. Resetting D to a fresh quiet colour before the exchange gives exactly half of C's mean at 11 for each aperture. Then \(Q=w^T D^2 w\), agreeing with the comparison using two C records. This intervention erases D's earlier colour correlations. It is an instrument control, with no claim that free exchange performs the reset.

The [tests](test_rim_receivers.py) directly propagate all four phase choices and each discarded D colour in the reset. For the four mixed entries in the table, absolute errors at most \(\epsilon=10^{-6}\) in each of \(M,c,d\) change \(Q\) by less than .01. The bound is
\[
 \frac{8\epsilon\,[5+|1-Q/8|(|c|+|d|+\epsilon)]}
 {(|c|-\epsilon)(|d|-\epsilon)}.
\]
This is a resolution requirement. No finite sample accuracy is asserted.

**2b · Scope.** A negative comparison here is a signed contrast. It provides no squared spatial length. Interpreting a change as a physical area response would require the same calibrated point and transfer on the source preparations.
