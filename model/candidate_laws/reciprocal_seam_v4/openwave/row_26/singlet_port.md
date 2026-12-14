# A single receiver can test the three-colour singlet

**One local question separates the singlet from every orthogonal colour preparation.** On repeated releases holder 179 asks whether it has the lower stock at count four. The singlet gives .324988. Any orthogonal preparation gives at least .421183. The same detector works on both [quiet stock matches](quiet_stars.md) with their own contact orders. Recording the answer one visit early erases the distinction.

[Transfer protocol](transfer.md) · [Independent interval and native checks](test_singlet_port.py)

## What to compare

Use Level 4 seed 2026120113 of `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Seats 0 through 5 start with a lower, three positive colours and two vacancies. Keep the exterior zero, internal readings (−1,0,−1,−1,0) on oriented edges (02,14,01,03,15), faces parked and all electric waits. Apply no intermediate pulse. Count each holder's continuing records including waits. These are simulated follow-ups. The archive supplies the orders and, for the quiet examples, the stock arrangements. The balanced fields, isolation and colour preparation are supplied.

The receiver is seat 2. It counts the lower, equivalently E₀₂ = 3, just after its second contact with 0. All attempts count. The reading is unchanged until that link acts again. In the last column the receiver also takes the same binary reading **one count before** the specified stop. It retains both branches and ignores the earlier answer.

| Seats in order | Stop | Singlet s | Orthogonal floor b | Symmetric | With earlier mark |
|---|---:|---:|---:|---:|---:|
| 177,154,**179**,188,157,155 | 4 | .324988418525 | .42118335 | .421183358827 | .312550723397 |
| 4182,4188,**4313**,4183,4177,4191 | 5 | .310384304164 | .42074778 | .433151011640 | .312554680853 |
| 4655,4653,**4654**,4652,4650,4645 | 5 | .350614121581 | .40817266 | .452117835900 | .312546292402 |

Start each sweep with 02 and 14 together. Then use 01 followed by 03 and 15 together on the first row. On the quiet rows use 03,01,15 and 15,01,03 respectively, one per count. The singlet and symmetric controls are normalized sums of all six permutations of three distinct names, weighted by permutation sign or by +1. Every individual colour marginal agrees. At the first junction the [arrival event](transfer.md) itself has the same rate on both inputs. The local lower reading tests a different outcome, incompatible with that arrival at count six.

## How the bit bounds fidelity

For each final charge layout v with a lower at seat 2, collect the amplitudes for the different orderings of the three original colours. The map on the input triple is Mᵥ = Σ aₚ Pₚ, with Pₚ the corresponding permutation into positive output order. The effect E for the bit is Σ Mᵥ† Mᵥ. Permutations preserve the one-dimensional alternating ray and its orthogonal complement. No assumption of independent or distinct input colours is needed.

The test expands the four or five visits directly. On an active link with electric readings f before and h after exchange put d = (f²−h²)/216, g = π/4 and ω² = g²+d². The stay and exchange amplitudes are cos ω − i d sin(ω)/ω and i g sin(ω)/ω, both times exp[−i(g+(f²+h²)/216)]. Include each idle electric phase. When the earlier bit is copied, sum probabilities separately across its answers. With no mark the alternatives can interfere.

On all 27 input words the interval check proves E − bI + .12 Π positive definite by successive positive pivots, where Π projects onto the alternating ray. The singlet and symmetric rates are enclosed to 10⁻¹². The marked effect differs entrywise by less than 10⁻¹² from the tabulated scalar times I. The first junction is also checked using the native generator on the six distinct-name inputs.

For observed frequency p with total absolute error ε, including calibration and sampling, the singlet weight is at least

    max(0, (b − p − ε)/(b − s + 10⁻¹²)).

Indeed the two sectors contribute incoherently and the orthogonal rate exceeds b. A measured rate at the listed singlet value with ε = .001 certifies weight above .982 on all three preparations. This presumes the specified unmarked dynamics. The earlier mark can even lower the reading below the singlet value. A calibration inconsistency calls for rejecting that preparation model. These local frequencies neither prepare the singlet nor establish its gravitational coupling.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_singlet_port"
~~~
