# How much memory does the observed angular response require?

**Two coordinates per angular mode are insufficient on one L3
history.** Receiver 0 on L3-717002 finds that a constant affine
model driven only by the recorded currents needs at least eight
real coordinates for the first three modes together and at least
18 for the first eight. The shorter history leaves both tests
open. With identical scalar dynamics for modes 4–8, both histories
exclude two coordinates per component.

[Plan](ORDER_PLAN.md) · [Reader](order.py) · [All bounds and inputs](order.json)
· [Independent verification](audit_order.py) · [Controls](test_order.py)

## 1 · One delivery at a time

Use the two [complete Shuttle settlements](../circulation/L3.md).
At its own seal, home 0 can compare origin labels 32 through
4,388 on the first survey and 32 through 514 on the second.
Each origin counts $\pi/(6\log 3)$ per active write. Alignment
by label and the choice of angular modes are supplied. Receiver
1279 checks the same active history. It contributes no additional
samples. This follow-up uses records already examined for
[propagation](PLAN.md).

## 2a · Which models are tested?

Use the projected opening electric readings $Y_t$, magnetic
kicks $H_t$ and signed transfers $J_t$ of the
[angular reader](read.py). For each length $L$ start at label
32 and take disjoint blocks, dropping only an incomplete last
block. Let one row contain the two output sequences of one block.
A deterministic affine model with constant coefficients and
$d$ real coordinates at block start gives a noiseless table

$$
O=XA+ZB,\qquad \mathrm{rank}(ZB)\le d .
$$

The rows of $Z$ are arbitrary starts. The same matrix $B$ takes
each start to its output sequence. $X$ contains offsets and all
the block's input columns. $A$ allows even a dependence on later
inputs in the same block. This enlarges the class beyond causal
affine evolution. The tests require no other drives or fresh
random innovations besides the calibrated detector errors.

* **Coupled.** All $r$ retained modes enter each block together.
  $X$ has one offset and $Lr$ inputs. The bound is on the total
  number of coordinates.
* **Shared scalar.** Stack one row per component and block in a
  single eigenspace of the graph Laplacian. Allow one offset
  column per component and $L$ inputs from that component.
  The input and initial response maps are common across components.
  This stronger restriction tests the number of coordinates
  **per component**. Components can start differently.

| Model and mode numbers | 717002 by length | Lower bound | 818010 by length | Lower bound |
|---|---|---:|---|---:|
| Coupled 1–3 | 7, 8, 7, 5, – | 8 | 2, 1, –, –, – | 2 |
| Coupled 1–8 | 18, 16, 11, –, – | 18 | 5, –, –, –, – | 5 |
| Coupled 1–15 | 27, 22, 11, –, – | 27 | 4, –, –, –, – | 4 |
| Shared scalar 1–3 | 3, 5, 6, 6, 4 | 6 | 2, 2, 2, 0, – | 2 |
| Shared scalar 4–8 | 4, 6, 9, 11, 10 | 11 | 2, 2, 3, 2, – | 3 |
| Shared scalar 9–11 | 4, 5, 7, 7, 6 | 7 | 2, 2, 2, 0, – | 2 |
| Shared scalar 12–15 | 4, 6, 8, 10, 8 | 10 | 2, 1, 2, 1, – | 2 |

Read each sequence at $L=4,8,16,32,64$. A dash means the block
count did not exceed the number of input and offset columns.
A zero means the test ran and left zero order possible. The
maximum over lengths is a lower bound. No model attaining it has
been constructed. On the first 15 coupled modes, 27 leaves a
30-coordinate description open. Comparisons with different
mode sets also change which currents can be used as inputs.

### How the detector errors enter

Condition on the preparation, opening contrasts and nonterminal
closing errors, which fix transfers and stopping under
[Shuttle feedback](../circulation/SOURCES.md). The opening means
retain independent Gaussian errors with variance 3 in orthonormal
mode coordinates. Imaginary loop errors are independent of
them. The [calibrated loop variance](../cycles/METHOD.md) is
$39/25$ before applying the spatial force projection. Whiten the
forces using their full projected covariance. Stacking scalar
channels requires that covariance to be proportional to the
identity on the band, checked separately. Different tests may
reuse readings.

Project off $X$ across rows. If $n$ row directions remain, work
in orthonormal coordinates on that complement. Within a block,
ideal consecutive openings satisfy

$$
Y_{t+1}-Y_t=J_t+H_t .
$$

After removing inputs, the first opening and the $L$ kicks
therefore determine all $2L$ readings per channel. Project
the whitened output onto this subspace. Its dimension $m$ is
$(L+1)r$ for coupled blocks and $L+1$ for the shared scalar test.
The omitted directions check the balance itself. The remaining
$n\times m$ detector errors are independent standard Gaussians
because both projections use fixed orthonormal coordinates.
The signal rank is at most $d$ after these operations.

### Why the bound covers the true order

Let $s=\min(n,m)$ and $b=\max(n,m)$. For a proposed $d<s$, sum
the squared singular values after the largest $d$. This minimizes
residual energy over all rank-$d$ fits. Under the model a fixed
$d$-dimensional subspace of the shorter axis contains the true
signal on that axis. Projecting away this subspace leaves pure
noise with squared norm distributed as $\chi^2_{(s-d)b}$. The
minimum residual cannot exceed that result. The corresponding
upper tail is a conservative test, even though the fitted directions
were chosen from the data.

Report the first order whose tail reaches $0.01/70$, or $s$ if
all smaller orders fail. Overstating the true order requires
rejecting that order itself. A union bound over two histories,
seven models and five lengths covers the stated comparisons
with failure probability at most 0.01 under the instrument model.
It does not account for the wider search across earlier studies.
The report retains all 50 usable panels and 20 skips. Of 350 tail
calculations, 43 underflow to zero in floating point.

For example, on 717002 at length eight the coupled triplet has
544 blocks, 25 columns removed and 27 output directions. Order
seven gives 11,040.49 on $(27-7)(544-25)=10,380$ degrees of
freedom, with upper tail $3.48\times10^{-6}$. Order eight
survives. On 818010 the shared scalar modes 4–8 at length 16
give 2,199.49 on 1,935 degrees of freedom for order two,
with upper tail $2.23\times10^{-5}$.

## 2b · What this says about depth

Internal transport, unresolved angular modes, radial propagation
and a changing medium could all increase the observed order.
The [changing directional response](PROFILE.md) is one reason to
test time-dependent coefficients. The order bounds alone give
no spatial dimension, number of radial layers or particle species.
They concern a prediction model for recorded outputs. They leave
the physical scale, gravity and quantum memory of the law open.

## Verification

[Receiver 1279](audit.py) rebuilds currents from the opposite
endpoint. The [order audit](audit_order.py) rotates the force
covariance to its eigenbasis and removes the whitened balance
violations directly. It verifies full input rank on every usable
panel, then checks all reported residuals, degrees of freedom and
tail decisions from the residual Gram matrix. The
[algebraic controls](test_order.py) include known initial dimensions,
unrelated input, basis rotations, changes confined to omitted
directions and rank-deficient inputs. These controls contribute
no simulation evidence.

From the repository root run each command with the two archived
survey roots in order.

~~~sh
p=model.candidate_laws.unison_shuttle.propagation
python -B -m "$p.order" ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -B -m "$p.audit_order" ../runs/shuttle-L3-717002 ../runs/shuttle-L3-818010
python -B -m pytest -q -o consider_namespace_packages=true \
  model/candidate_laws/unison_shuttle/propagation/test_order.py
~~~
