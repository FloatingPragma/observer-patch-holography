# Can the opening order predict a silent transfer?

**Four signs suffice on the calibrated detector.** On the Level 1
[catalogue preparation](../../row_04/local_copies/README.md), each of
1–3 and 10–11 reports two averages, X and Y, on fresh copies. Their
answers predict the two signs at 25–66 to within $8\times10^{-14}$.
They also identify which weak order has zero transfer to the precision of
the simulation. The producer had already set one transfer to zero.

[Design](DESIGN.md) · [Reproduction](test_substrate.py) ·
[Collider receipt](https://ldc.floatingpragma.ai/LSS/data/observer-readings/free-tests.json)
under `inputs.localCopies`. The receipt labels these signs as follow-ups.
Release `20261203-electric-seams-v1`, seed 2026120113, Level 1 manifest
SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`.

## What the readers need

At each double facing a vacancy label the pair lower–upper by 0 and
upper–lower by 1. Both coins give equal weights and opposite amplitudes
in the [material write](../../../../../experiments/joined_seam/replay.py#L57-L72).
Absorb the minus in the first address. These labels exist before assigning
numbers to electric transfers. Use the [corrected source pointers](../../row_04/capture/PROOF.md#all-locally-corrected-flags)
after one free comparison on matched c3 records. Keep every flag.
The inference reads six of the 64 [source signs](../../row_04/local_copies/result.json).
It leaves the later electric meters unread.

Let $u,v$ be the two outward writes in bit order, $d=u+v$, $x=v-u$,
$\lambda=h/(2\kappa)>0$. Let $e$ be the stationary minimum for a parent
of magnitude one at each opening, balanced by nine equal compensators
at the recorded sites. This fixes geometry and relative inventories.
The [oscillator calculation](../../row_04/capture/PROOF.md#calculating-the-comparison-twice)
gives

$$ z_i=\langle X_i\rangle+i\langle Y_i\rangle
 =g\exp[-\lambda x^2 B_i-i\lambda xd A_i],\qquad A_i=1+2e_i. $$

Here $g$ is one common nonzero complex readout factor. At one comparison
the phase matrix is the identity, so the other two bits drop out. Subtract
the quadratic prices of $v$ and $u$ to get $xd A_i$. The vacuum overlap
depends on their difference alone. For $M=C\,\mathrm{area}^{-1/2}$ and
positive eigenpairs $(k,V_k)$ of $M^TM$,
$B_i=\sum_k (MV_k)_i^2/(6\sqrt{k(1-k/36)})$.

| Contact | $A_i$ | $B_i$ | X | Y |
| --- | ---: | ---: | ---: | ---: |
| 1–3 | −0.836663 | 0.059184 | 0.992663 | 0.069323 |
| 10–11 | −0.580767 | 0.097761 | 0.990725 | 0.047986 |
| 25–66 | 0.518545 | 0.111822 | 0.989800 | −0.042798 |

The real and imaginary parts of $-\log(z_2/z_1)$ divided by the
corresponding differences in $B,A$ give $U=\lambda x^2$ and
$V=\lambda xd$. Both are about $1/12$. Their ratio gives
$x/d=1.000000000002$ and the transfer fractions are $(1\mp x/d)/2$.
Exactly $U=|V|>0$ forces one silent order since $d^2-x^2=4uv$.
Equal halves give $U=V=0$. A nontrivial zero total gives $U>0,V=0$.
This comparison assumes an unwrapped phase difference of magnitude below
$\pi$. For complex errors at most $10^{-9}$ on each of the first two signs
and exact chart coefficients, the log error is at most
$2\times10^{-9}/(0.98-10^{-9})$, giving ratio error below $8\times10^{-7}$.
Finite accuracy alone cannot prove an exact zero.

## Can the stationary reference be removed?

Yes, using the [earlier blank returns](../../row_23/released_onset/records.json)
at waits 0, 1 and 2. Set $z=2p_0-1+i(p_{-i}-p_{+i})$ from the three
blank probabilities. Take the second phase difference at contact $i$
conditional on the other contact $j$ reporting $s$. The [phase matrices](../../row_23/released_onset/PROOF.md)
are $0,I,2I-P$ with $P=MM^T/9$ restricted to the three contacts.
Thus any site phase linear in wait drops out. Since the 25–66 contact
shares no face with either other contact, both its orders give

$$D_s=\arg(z(2)z(0)\overline{z(1)}^2)
 =\lambda x[dP_{ii}+2P_{ij}j_s],\qquad (j_0,j_1)=(u,v).$$

On the same small-phase branch, the difference divided by $2P_{ij}$
gives $U$. The sum divided by $2(P_{ii}+P_{ij})$ gives $V$.
Both denominators are nonzero in each direction. The two ratios agree
with one within $4\times10^{-10}$. A reader at 25–66 has no such contrast.

## Where the zero entered

* The [source producer](../../row_04/local_copies/read.py#L124-L147)
  uses three times the address bits and explicitly sets the initial
  charges. The [older apparatus](../../row_23/pair_response/measure.py#L78-L91)
  assigns its bit using a nonzero change. It agrees with the material
  order on these three openings. The controls keep that order for all
  writes, including two nonzero ones.
* On the separate archived shot, the [sharp reader](../../../coupled/electric_run.cpp#L101-L140)
  accepts only a neutral upper and a lower equal to the double. Its shot
  key gives order 0 in all three cases, with opposite endpoint readings
  both zero. The completed [load receipts](../../../coupled/coupled_run.cpp#L141-L146)
  alone do not choose that order. The shot key is a replay check.
* With the same apparatus the test distinguishes quarters, thirds, halves,
  reversed and overshooting orders. A different calibration can hide
  quarters. Replace the write vector $J=d b$ by $J'=d\mathbf1/4+J/2$
  and multiply $\lambda$ by four. All displacement differences in
  oscillator units stay the same. Expanding the changed quadratic phase
  leaves a common phase and a linear term in the three bits $b$.
  Adding $\lambda d^2 b^T(F_n\mathbf1+2ne)$ to the phase cancels that
  term, where $F_n$ is the phase matrix above. These local offsets,
  derived after exploring the ambiguity, reproduce all 64 source signs
  at printed precision and both preparations through wait two. They are
  outside the fixed calibration. Drift linear in wait cannot supply
  this correction because $P\mathbf1\ne0$.

The comparison recovers the response of a declared writer. It leaves open
an independent requirement for that response under the [review standard](https://github.com/openwave-labs/openwave/issues/783#issuecomment-7554634690).
Run from the research root. Omit `--archive` to use the pinned copy.

~~~sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam.openwave.row_01.substrate_catalogue.test_substrate --archive
~~~
