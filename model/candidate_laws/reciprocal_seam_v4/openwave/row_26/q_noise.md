# What two noisy arrays can establish

**2a · One signed number per array suffices on the balanced family if
the error correlation with the word is controlled.** Even independent
array noise in the pooled data can hide both entropy slopes.

Use the [Q and BK letters](q_joint.md) on the same sharp DE closure.
At [field visit eleven](q_snapshot.md) the disjoint receiver teams
combine 29 calibrated electric readings each, pair by launch ID and
keep every outcome. Assume the linear reconstruction recovers
the following letters in the absence of residual error. The tests here
start after that reconstruction. They concern additional errors outside
the removed displacement directions.

| Closure | AD | AC | BD | BC |
|---|---:|---:|---:|---:|
| Probability | (1−p)/2 | p/2 | p/2 | (1−p)/2 |
| X | 0 | 1 | −1 | 0 |
| Y | 1 | 0 | 0 | −1 |
| Panel 0, F = 3X+Y | 1 | 3 | −3 | −1 |
| Panel 1, G = 3X−Y | −1 | 3 | −3 | 1 |

The means vanish. The variances of X and Y are p and 1−p.
For a trit with outer probability r the entropy is the binary entropy
of r plus r ln 2. Thus the derivatives in p at ½ are +ln 2 and −ln 2.
This infers the entropies of the original letters on the specified
family. A biased sign distribution needs another comparison.

## One product, no individual noise variances

For one array reading X+a, subtracting a matched blank second moment
recovers p if the blank gives ⟨a²⟩ and ⟨Xa⟩ vanishes. Similarly for Y.
Taking one X and one Y across arrays gives a useless product XY = 0.
The [optimized reports](q_snapshot.json) obey F² = G² = 1+8X² and
FG = 9X²−Y² = 10X²−1. With reports A = F+a and B = G+b, use

    p̂ = (⟨AB⟩ − c + 1)/10.

The exact correction c needed is ⟨ab + Fb + Ga⟩. It suffices to
verify zero mean error on each sharp word and use the actual paired
noise moment ⟨ab⟩ for c. Conditionally uncorrelated errors then give
c = 0 even if each spread depends on the word. Calibrate against the
four known closures at the same settings and check that the calibration
transfers. Pairing independent launches instead gives zero for the
ideal product. Squaring or multiplying pooled means also fails.

If absolute conditional mean errors are at most u and v, the paired
noise moment differs from c by at most δ and the product mean has
error at most ε, then |p̂−p| ≤ (ε+δ+3u+3v)/10. For example, apply
the receipt's 10⁻⁵ electric mean tolerance to each sharp word and
the reference. Then u ≤ .001693335 and v ≤ .013918286. With zero
conditional covariance, c = 0 and δ = uv suffice, giving error below
.004686 plus ε/10. A mean tolerance alone supplies neither the covariance
bound nor the precision on the product.

## Two exact controls

* Add noise −½ times the active letter on its axis and an independent
  fair ±½ on the other. Both the noise and the observed pair are
  uniform on {±½}² for every p. Even the whole marginal noise law
  misses this dependence.
* For ¼ ≤ p ≤ ¾ give both teams errors of ±1 on both axes. If the
  active letter has sign s and its axis has probability r, give each
  four-sign error pattern probability
  `[1 + s(½−r)(e₁+e₂)/(2r)]/16` conditional on the word, with e₁,e₂
  the two errors on that axis. These probabilities are nonnegative.
  Averaging over s gives four independent fair errors. But each
  active error has conditional mean s(½−r)/(2r). Thus each corrected
  axis moment is r+(½−r)=½. The mixed-axis terms vanish, so the
  paired product averages to 4 and the corrected single squares to 5.
  All three estimates agree on ½ while both inferred slopes disappear.

These are [exact detector controls](test_q_noise.py), with no claim
that either error model occurs in the registered field. They test a
source of ambiguity in observer comparisons. They supply no physical
area or clock identification.
