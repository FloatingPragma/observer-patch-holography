# Five listeners recover twenty prices with fewer launches

Homes 0 through 4 shared only counts of positive returns to the emitter.
In three fresh detector runs of **archived Duet Cycle, Level 0**, they
recovered all 60 prices with 80,609,280 neutral launches. The
[historical survey](../../model/archived_laws/duet/experiments/duet_cycle/face/README.md)
used 1,165,885,440. The saving is a factor of **14.4634**. Each listener
used six stops instead of four. The graph, price rule, stops, detector,
randomness and interventions are supplied. The final law remains open.

[Uniform separation and optimal allocation on the fixed grid](UNIFORM.md)

[Half-budget follow-up with exact binomial counts](HALF.md)

[Plan](PLAN.md) · [Integer checks](exact.json) · [Separation](separation.json) ·
[Sealed forecasts](sealed.json) · [Measurements](measurement.json)

## 2a · What the listeners can infer

The [return identity](../../model/archived_laws/duet/experiments/duet_cycle/READINGS.md)
gives the positive probability as the square of the diagonal amplitude
of $T_n(R)$, where $R=I+(A/3-I)X$, $A$ is contact adjacency and
$X=\mathrm{diag}(x)$. Conjugating by $\sqrt X$ gives the symmetric
operator and preserves diagonal moments. The ready fraction is $\sqrt{x_i}$.
Shared edges of the oriented triangles reproduce all 30 labelled contacts.

### Why the four late stops fail on the continuous box

At stops 6, 9, 10, 11, order rows by stop then home, columns by address.
Write $t=10000x$, $L=30000$, $C=LI+(A-3I)\mathrm{diag}(t)$.
[The verifier](exact.py) differentiates $U_0=I$, $U_1=C$,
$U_{n+1}=2CU_n-L^2U_{n-1}$ with respect to each $t_j$.
This scales amplitude rows by $L^n$ and probability rows by $L^{2n}$.
All changes of scale are positive. Fraction-free elimination on Python
integers gives the signs below. Independently, FLINT evolves rows,
interpolates each squared return on 23 consecutive integers (degree at
most 22), and checks every derivative and the determinant.

| Interior t | Amplitude at home 0, stop 10 | Amplitude determinant sign | Probability determinant sign |
|---|---:|---:|---:|
| All 9240 | −0.117942494398 | −1 | +1 |
| 9539 at 8, 9, 10, 11, 13, 17, 19 and 8941 elsewhere | +0.000380046103 | −1 | −1 |

Suppose the probability map were injective on the open box
$(0.894,0.954)^{20}$. Choose a smaller open box containing the segment
between witnesses, with closure inside the first box. Its closure is
compact. As the target moves along the image of the segment, injectivity
keeps it off the boundary image. The Brouwer degree stays constant.
Each endpoint has just one preimage and it is regular, so its degree
equals the determinant sign. The table contradicts this. See Benevieri,
Furi, Pera and Spadini, [Theorems 3.15 and 3.17](https://arxiv.org/pdf/2304.06463).
This proves noninjectivity on the continuous box. It gives no collision
on the three-price alphabet.

### Why six stops retain the continuous inverse

At stops 1, 2, 4, 6 the archived integer polynomial certificate bounds
each amplitude by the constant term plus or minus the sum of absolute
nonconstant coefficients for $x=(924+30u)/1000$, $|u|\le1$.
The five enclosures per stop give signs $+,-,-,+$ throughout the box.
The first amplitude is $1-x_i$. The successive groups by contact distance
are 5–9, 15–19, 10–14. At stop $2r$ only the leading power can visit
group $r$ and return. Every such walk pairs two shortest paths. For
each reachable pair the path is unique, so after subtracting the value
with that group zeroed, the coefficient of $x_j$ is $2^{2r-1}$ times
the squared outward path weight with $x_j=1$. The successive crossings
are a matching, an alternating ten-cycle and a matching. Thus up to
permutations and positive row and column factors from earlier groups,
the three systems have matrices $I,I+C_5,I+C_5$ for a cyclic shift
$C_5$. Alternation around five sites forces any null vector to vanish.
Projection onto these four stops proves injectivity for the six.
The reader compares probabilities at 9 and 11 directly.

### Local sensitivity and cost

At $x_i=0.924$ each amplitude derivative row gets weight
$2\,\mathrm{sign}(a)\sqrt{N}/\sqrt{1-a^2}$ for $0<|a|<1$.
The sign leaves singular values unchanged. No regular information claim
is made at zero. Complex-step derivatives of symmetric matrix polynomials
check the calculation at two interior profiles.

| Stops | Smallest singular value, one draw split equally per home | One per setting | Allocated | Launches | Exchanges |
|---|---:|---:|---:|---:|---:|
| 1,2,4,6 historical | 0.002405 | 0.004809 | 6.275 | 1,165,885,440 | 6,607,994,880 |
| 6,9,10,11 | 0.143167 | 0.286334 | — | — | — |
| 1,2,4,6,9,11 | 0.150657 | 0.369033 | 179.474 | 80,609,280 | 505,282,560 |
| 1,2,4,6 same budget | 0.002405 | 0.004809 | 1.650 | 80,609,280 | 456,876,570 |

The last row is analytical. Largest remainders give 9,062, 144,997,
579,988 and 4,639,905 launches per home. The four-stop ratio 59.53626
is local. It establishes neither the measured saving nor optimality.
The neutral survey uses 30 distinct home/stop settings per preparation
(90 total), up from 20 (60 total). Exchanges count each launch at
its requested stop, including those reusing the same deterministic flight.

### Finite alphabet and counting error

For price $a=0,1,2$ use $x=\exp((\sqrt5-3)/16-a/32)$.
The 285 closed Clopper–Pearson intervals use one tail $\alpha=1/57000$.
If a fraction $r$ retains $p$ and $q$, both binomial tails toward the
observation are at least $\alpha$. Chernoff gives $N D(r\Vert p)$ and
$N D(r\Vert q)$ at most $T=\log(57000)=10.950807$ (rounded).
Their average is the divergence times $N$ from the normalized geometric
mean of the Bernoulli laws plus

$$E=-N\log(\sqrt{pq}+\sqrt{(1-p)(1-q)}).$$

Nonnegativity gives $E\le T$, with endpoint cases by limits.
Thus one channel above threshold suffices. Failure of this test leaves
joint retention open. At stop 1 all three distinct price pairs give
$E\ge53.4150$. At stop 2 the unique exterior neighbours in listener order
are 6, 5, 9, 8, 7. The probability is
$[2((1-x)^2+x(u+v+w)/9)-1]^2$. All 81 comparisons conditional on the
three known prices give $E\ge20.3320$. These steps fix a unique prefix
whenever the truth survives.

[The verifier](separate.py) checks consecutive base-three indices of all
59,049 suffixes on homes 10–19 for each prefix. It selects a channel
among the remaining 20 by floating point, then bounds its exponent with
Arb. The certified lower bounds against all 59,048 rivals are **16.581,
16.831, 19.007** for the three archived targets. No unresolved rival
remains. This guarantees uniqueness conditional on target retention
for these targets. It does not cover every pair among $3^{20}$ profiles.

| Exploratory suffix minimum of maximum E | Full | Half last four allocations |
|---|---:|---:|
| All zero | 23.452 | 11.726 |
| All one | 16.471 | 8.236 |
| All two | 20.035 | 10.018 |
| Mixed, NumPy seed 1399 | 21.115 | 10.557 |

These binary64 pilot comparisons include synthetic profiles whose
preparability is unknown. The last three half-budget values fall below
threshold. The [exact count comparison](HALF.md) resolves these cases
and tests a reallocation at half the total budget.

### Numerical safeguards

[The batch calculation](bounds.py) uses the row-stochastic transpose of
$R$. Arb checks each binary64 coefficient against the transcendental
rule within $2^{-52}$. Exact iterates have entries bounded by one by
similarity to the symmetric contraction for diagonal entries, and by
the similarity factor $\sqrt{0.954/0.894}<1.04$ for other entries.
Indeed the symmetric matrix lies between $I-2X$ and $I$.
For ordinary round-to-nearest binary64 operations and computed entries
below two, the local update error is below $2^{-44}$. Four nonzero
coefficients contribute at most $8\cdot2^{-52}$ input error per dot
product. The absolute product sum is below 3. Even 20 products and
19 additions cost at most $3\gamma_{40}$ with
$\gamma_k=k2^{-53}/(1-k2^{-53})$, before doubling and subtracting the
previous entry (absolute rounding below $2^{-49}$). Hence
$e_0=0,e_1\le2^{-52}, e_{n+1}\le2e_n+e_{n-1}+2^{-44}$ closes the
bound of two by induction. Through stop 11 even after squaring,
$2^{-25}$ encloses the probability error. Targets and close decisions
use direct symmetric Arb recurrence.

[The reader](reader.py) widens each approximate beta quantile, rounds
out to a dyadic and verifies the outer endpoint by a directed binomial
tail in Arb. The batch filter also widens by $2^{-25}$. It can only
discard incompatible profiles. Direct tail checks on survivors use
regularized incomplete beta functions, with separate zero and all-hit
cases. Indeterminate comparisons remain flagged. Under independent
Bernoulli sampling within each channel at the specified probabilities,
the union bound gives at least 99% simultaneous retention of the true
fractions. Dependence between channels is allowed. This is a coverage
statement under the sampling model. Native floating-point agreement
is a separate numerical check.

## 2b · Predictions from the shared record

The [native run](native.py) matched all three historical opening records
before sampling. It used the archived detector and full 100-slot
evolution. Zero debit preserves prices and account state. Fresh
individual outcomes used the same deterministic distribution at each
setting. All misses count. The only variable input to each separate
reader process was one table of 30 counts. The [plan](PLAN.md) fixes
the streams and exposures. The [audit](audit.py) checks stream hashes,
account transfers, exact tails and agreement with the sealed forecasts.
The preparations were known benchmarks. Blinding applies to the reader.

| Preparation | Compatible profiles | Correct prices | Ready misses / 20 | Paid misses / 45 | Control misses / 45 | Log likelihood gain |
|---|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 20 | 0 | 0 | 10 | 423.69 |
| 1 | 1 | 20 | 0 | 0 | 10 | 243.16 |
| 2 | 1 | 20 | 0 | 0 | 10 | 321.72 |

No preparation failed. No true fraction was excluded and no numerical
decision remained open. The smallest observed neutral one-sided tail
was about 0.000779. The three forecasts were sealed together before
any confirmation. Their canonical JSON SHA-256 is
`1cf0690d08adbb70bd1746c043e2e110d30e76045fbbfae281ae6db53db2e54d`.

Each of 12 faces received 512 questions per preparation (18,432 in
total). Each home reads its first incident face. Transferring the spare
from 5 to a paid emitter and debiting it removes one unit at 5 during
flight. Returns at 17, 43 and 123 used 135 series, 69,120 collections
and refunds, and 4,216,320 additional exchanges. The matched-total
control preserves the five interior prices and spreads the post-debit
exterior sum evenly. Its 30 misses and the log likelihood gains are
descriptive. The control lies outside the 285-interval family.

The experiment recovers coefficients on supplied contacts. Equal prices
from other histories remain tied. It gives no physical ranges, spacetime
reconstruction, OpenWave eligibility or inference for Spindle or Loom.
Exactly four readings preserve the smaller setting count in the original
inverse. Whether four can attain this launch budget remains open.

## Offline replay

From the repository root at this branch, use CPython 3.12 and the
[pinned environment](../../requirements.txt). The archived imports use
the repository compatibility path. The first group takes no detector
samples. Compare JSON by parsed values with tolerance for floating-point
diagnostics. The second group creates a fresh external directory and
replays the fixed streams. Keep raw data outside Git.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
OUT=$(mktemp -d)
D=research/duet_face_inverse
M=research.duet_face_inverse
python -B -m pytest -q -W error -o consider_namespace_packages=true "$D" model/archived_laws/duet/experiments/duet_cycle
python -B -m model.candidate_laws.duet.experiments.duet_cycle.face.certify
python -B -m "$M.exact" > "$OUT/exact.json"
python -B -m "$M.separate" > "$OUT/separation.json"
```

```sh
python -B -m "$M.native" "$OUT/run"
python -B -m "$M.audit" "$OUT/run" > "$OUT/measurement.json"
```

The public receipts preserve all 40 counts and the draw-order SHA-256
per detector setting, plus the 32-category ready masks by face.
Paid predictions are in home-major order, then increasing stop.
The hash of the sealed file uses sorted keys and compact separators.
The stored copy has additional whitespace for reading.
