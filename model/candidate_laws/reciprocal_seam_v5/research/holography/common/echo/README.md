# Signed field from first detections

**2a · Comparison.** On two 15-site trees 1104 launches a tag and the other fourteen homes each answer once on fresh copies. Two charge settings determine all signed links, including the overlapping ones. The [boundary inverse](../boundary/README.md) subsequently removes the need for these interior answers.

[Plan](PLAN.md) · [Initial reports](train.json) · [Reader](solve.py) · [Propagation](forward.py) · [Seal before later cohorts](seal.json) · [Held reports](held.json) · [Results](result.json) · [Independent replay](check.py)

The [central catalogue](../../../../cloud/receipts/level202-r13952/catalogue/central.json) is pinned to the v5 Level 202 manifest `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. Only the enrolled order, sites and matched link preparation come from the archive. These are fresh all-single trials, including reversed and random synthetic field controls. Suffixes add 1597150000. Greedy increasing and decreasing selection from the ordered links gives two spanning trees, both released in increasing order. The [registered law](../../../../SPEC.md#release-and-detection) supplies the exchange angle and electric coefficient.

## Inverse

Take a single distinguished tag among identical background singles. Put $j=Q_{\rm background}-Q_{\rm tag}$ in charge thirds. Each move changes the electric level by $j$ in the direction of motion. On a tree the path to $x$ is unique and backtracking cancels. Relative to launch the diagonal potential is
$$
 V(x)=\sum_{e\in[s,x]}j(2E_e^\to+j)/108.
$$
For a parent and child the active block has diagonals $g+V_p,g+V_c$ and off-diagonal $-g$, $g=\pi/4$. Removing the mean and squaring the remainder gives $z^2 I$. Hence the transfer probability is
$$
 p_j(E)=g^2(\sin z/z)^2,\qquad z^2=g^2+[j(2E+j)/216]^2 .
$$
On the admitted levels $-4\le E\le4$ and contrasts the argument is in $(0,\pi)$ where sinc decreases strictly. For $j=3,4$ invert it to give $L_j=(216/j)^2(z_j^2-g^2)=(2E+j)^2$. Thus $E=(L_4-L_3-7)/4$ in the outward orientation. An individual probe can confuse $E$ with $-j-E$.

At a vertex $x$ order the child contacts cyclically after its first arrival. Before those contacts recur there can be no return from a previously visited branch, and no second contribution through its parent. Therefore the first probability at child $y$ is $(A_x-\sum_{z\ {\rm earlier}}A_z)p_j(E_{xy})$, starting at $A_s=1$. Apply this recursively. The instrument supplies stops and contact order.

## Return proof and checks

For a leaf sender and word of period $m$ layers, each pair of successive path edges takes a slot gap $d$ on the way out and $m-d$ back. The turnaround takes $m$. The earliest joint return via a marker $k$ edges away occurs $k$ additional local visits after the first sender contact. The compulsory path traverses every path edge twice. Each incident side branch is offered once during the complementary waiting intervals and the tag must stay. Thus the joint probability is $\prod_{\rm path}p^2\prod_{\rm side}(1-p)$. A marginal contrast can cancel by [interference](../gravity/README.md). The formula also reproduces all 678 [isolated blank-link paths](../../../../openwave/echo/survey.json), including the 264 shortest paths, on their separate registration.

The [sealed prediction](forecast.json) preceded the simulated held samples. Each profile has 168 prior zeros, 168 joint probabilities, 336 marked and unmarked probabilities, and 900 later terminal frequencies. **4,716 of 4,716** pass. Maximum absolute error is $2.055\times10^{-7}$ or less. Reversing inferred signs misses every one of the 2,250 later charged comparisons and leaves the 450 equal-charge ones unchanged. Erasing phase after each layer misses all 2,700. The matched and reversed fields have the same total electric term $22/9$ in the registered units. Total material stress is a separate measurement.

For $N=2^{46}$ simulated independent Bernoulli trials per setting and $t=26$, use $|\hat p-p|\le\sqrt{2t\hat p/N}+8t/(3N)+10^{-11}$. It follows from the standard two-sided Bernstein bound using variance at most $p$ and solving the quadratic for the upper endpoint. The additional allowance covers numerical error in the implementation. A union bound for 100,000 proportions is $2\cdot10^5e^{-26}$. The nominal risk assumes the supplied apparatus and sampling model. [Tests](test_echo.py) replay the retained cohorts without overwriting them.
