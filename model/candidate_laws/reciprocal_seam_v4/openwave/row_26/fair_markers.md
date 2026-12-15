# Two front hits with a source-independent acceptance rate

**Holder 13 can mark two successive sends without biasing which original preparation qualifies.** Independent fair choices give an exact acceptance probability \(1/(4\cdot4^d)\) at holder \(13+d\). A lottery of three pairs raises it to \(1/(3\cdot4^d)\) on the specified code. The instructions change the intervening material readings, even when acceptance is perfectly uniform.

[All answer frequencies](fair_markers.json) · [Replay](fair_markers.py) · [Independent checks](test_fair_markers.py) · [Earlier two-colour experiment](shell_events.md)

## 2a · Two local questions

Use the [prepared guide](../row_28/guide_current.md) with 24 holders, fixed compensating exterior, zero internal flux and equal-charge colours 1,2,3. This simulated follow-up starts with any superposition or mixture of blank (all 1) and one 2 on taps 10…13. Include the E, D and sign-aligned D pilots. Use A on 01,23,… then B on 12,34,… repeatedly. Each holder counts its own continuing writes including waits, matched from release.

* After writes 1 and 3, holder 13 independently chooses 1 or 2 fairly and interchanges that name with 3. This is a supplied local operation.
* On a separate trial series for each \(d=1,\ldots,5\), holder \(13+d\) asks for 3 at writes \(1+d\) and \(3+d\) on the same copy. A miss retains coherence among all other names. On a first hit immediately interchange 3 and 1 at the receiver. At \(d=2\) the two operations at write 3 commute.
* Keep all four answer counts and both random choices. Score only two hits as a marked interval. Pool over choices before comparing preparations.

Write \(a=(1-i)/2,\ b=(1+i)/2\). Each [native turn](../../SPEC.md) is \(aI+b\,\mathrm{Swap}\). To reach the first check a 3 must move one site to the right on **every** intervening turn. No later injection can catch it. Projecting on its next leading position takes only the swap term, of squared amplitude \(1/2\), preserving inner products apart from that scale. This is a calculation of the terminal hit. No intermediate path is measured.

On that front the first 3 has reached 15 at write 3 if \(d\ge2\), or was removed at 14 at write 2 if \(d=1\). Thus the sender cannot hold 3 there. While both fronts are travelling, their required turns are disjoint. After the first hit the removal leaves no old 3 to fake the second. The same leading-path argument applies to the second marker. At either injection, averaging the two preimages of 3 gives \((P_1+P_2)/2=I/2\) on a site free of 3. Hence the first hit effect is \(pI\) with \(p=2^{-(d+1)}\), and the double hit effect is \(p^2 I\). This fair version also works with arbitrary other 1 and 2 names along the path.

## The smallest lottery in a specified class

Write \(c_i\) for the amplitudes of the single 2 just after A at write 1 on a normalized pure input. Put \(u=c_{13}\) and \(v=(i c_{11}+c_{12})/2\). For a fixed ordered pair of names, multiply the joint probability by \(4^d\).

| Names | 11 | 12 | 21 | 22 |
|---|---:|---:|---:|---:|
| Rescaled double hit | \(1-\lvert u\rvert^2-\lvert v\rvert^2\) | \(\lvert v\rvert^2\) | \(\lvert u\rvert^2\) | 0 |

Indeed, a first launch on 2 consumes the only 2. On a first launch on 1 the advancing tag replaces the sender by the former name at 14, which is 1. The remaining 2 can reach 13 at write 3 with amplitude \(b(bc_{11}+ac_{12})=v\), after taking out the first front factors. The table follows by orthogonality. So choose 11,12,21 with equal weights on this code. It costs 3072 attempts per double hit on average at \(d=5\), against 4096 with independent choices. With two 2s initially at 12 and 13 the three-pair rate falls to the fair rate. The code restriction matters.

**Optimality.** Allow any source-independent lottery of pairs of single-holder three-colour unitaries, no extra memory or feedback, same two tests and reset. For each setting write \((A,B)\) and \((C,D)\) for the complex amplitudes to send names 1,2 respectively to 3 in the two operations. Restrict to three orthonormal launch vectors, the blank, the vector with \(u=1\), and the vector with \(v=1/\sqrt2\). Such vectors exist because the two rows are orthogonal with norms 1 and \(1/\sqrt2\).

After removing the front factors the accepted Gram matrix is
\[
 z^\dagger z+\operatorname{diag}(0,0,|AC|^2/2),\qquad
 z=(AC,BC,AD/\sqrt2).
\]
The last vector has a second alternative of probability one half in which the 2 stays behind, orthogonal to the common output. If the mean Gram matrix is \(rI\), the three means of \(|AC|^2,|BC|^2,|AD|^2\) must all equal r. Their sum cannot exceed \((|A|^2+|B|^2)(|C|^2+|D|^2)\le1\) in expectation. Hence \(r\le1/3\). For \(r>0\) the mean of \(z^\dagger z\) has rank three, requiring at least three settings. With independent choices the means factor, forcing equal mean efficiencies for 1 and 2 at each launch and \(r\le1/4\).

## 2b · Selection, identification and disturbance

The [tests](test_fair_markers.py) check all five input columns and their cross terms on the whole guide, keeping stalled paths and misses. A second replay uses all \(3^8\) and \(3^{10}\) words of the backward cones for \(d=1,2\). Controls include complex rotations and the following distinctions.

* Without the reset the fair double-hit rate is \(p^2+p/4\) in the replay. Even omitting the second injection leaves \(p/4\), since a surviving 3 can stay at the receiver twice. With reset and no second injection the joint count vanishes.
* A second hit following a **miss** can be a late first marker. At 15 its all-trial frequency changes from \(61/512\) on D to \(67/512\) on aligned D. The accepted rate remains \(1/64\). The full transcript need not be source independent.
* On D without interventions, 14 sees 2 at write 3 with probability \(1/32\). On the two-hit branch at 14 the intervening reading of 2 is impossible. The first 3 was reset to 1 and no other 2 can get there in time.

Thus the scalar effect protects a prior record or untouched spectator correlated with the input, including a quantum spectator. Inverse-probability weighting recovers its mean. For a bounded earlier score in \([0,1]\) the weighted single-trial second moment is at most the reciprocal acceptance probability. An event recorded **during** the protocol needs its own conditional inclusion and disturbance controls. Each accepted interval contains one intervening write. This supplies neither proper elapsed time nor an independent density of events per proper four-volume. No geometric identification with the compact pulse is made.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.fair_markers"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_fair_markers"
~~~
