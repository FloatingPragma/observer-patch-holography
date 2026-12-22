# Joint uncertainty of work less terminal electric energy

The [separate bounds](end.json) leave zero residual in the
interval. On the same recorded histories use the same combined
terminal readings. Compute the joint uncertainty of the
difference as a single Gaussian linear plus quadratic statistic.
This is a follow-up with a separate error budget.

Use $x$ for all 32 terminal cycle estimates, $e$ for their
means and $v$ for the common variance. Use $S$ for the diagonal
of signs, positive for the arm with more transfers. Set
$b=1/(12\cdot16)$. The signed quadratic has zero trace.
For each joint work contrast $\hat w$ determine
$c=\operatorname{Cov}(x,\hat w)/v$ directly from the detector
weights, with residual variance $s^2=\operatorname{Var}(\hat w)-v\|c\|^2$.
Compute the same covariance from the two independent meter
channels. Keep shared first loop errors in the work variance.

For each price, spend 0.0025 on an upper noncentral chi-square
limit on $\|c-2bSe\|^2$ from $\|c-2bSx\|^2/(4b^2v)$.
Spend 0.0025 on the upper tail of the error of
$\hat w-bx^TSx$ via the Gaussian moment generating function.
Test for a positive lower bound on the residual at both
prices. Keep the same arms, signs, final cuts and pooled
comparison. Retain the original interval as well. No claim
about the other electric components or the total field
energy follows from this comparison alone.
