# Does a signed work bank close the pressure test?

**2a · Yes for the exchange ledger.** Moving one tagged C to A borrows a mean $k=\pi/4$ on switch-on and returns $k$ on switch-off. The signed net is exactly zero in both directions. Leaving a BA load coupled at the endpoints changes the forward work to $+k$ and the reverse work to $-k$. B independently distinguishes these controls.

**2b · Conditional pressure.** At the declared clock calibration the closed switches realize the constant central energy required by $P=-\rho$ on the whole translated interval. This gives that pressure **if** the same coarse cell undergoes the corresponding adiabatic mechanical strain. Zero switch work alone cannot identify that strain. A bounded controller model shows that even an exact return of the work bank fails to certify the motion unless it also preserves the exchange phase.

[Calculation](bank.py) · [Receipt and archive pins](bank.json) · [Tests](test_bank.py) · [Cell identity](TRANSPORT.md) · [Pressure implication](PRESSURE.md)

## Which debit is measurable?

Use the [same six registered homes](../sky/sky.py) of v5 Level 202 fork 204. Keep the signed field on HJ. The tagged preparations, switching, readout and nested selection are controlled follow-ups. Use the [v5 release](../../../../../SPEC.md#release-and-detection) and its [inherited switching convention](../../../../../../reciprocal_seam_v4/SPEC.md#switching-contacts). Divide `Sector.work` by six to express the account in phase units. The field part is always $1/108$ on this neutral sector. At the same switching event compare the two available matchings on separate copies. Positive work goes into the active contact.

$$
 W_{M\to M'}=\langle H_{M'}-H_M\rangle,\qquad
 H_M=1/108+k\sum_{e\in M}(I-S_e).
$$

A controlled visit conserves its own generator. A full transfer takes two such visits. Their accumulated action $2k$ differs from the signed switch work. On C launches and after one, two, three and four AC visits the four-seat X analyzer gives equal exchange-sign probabilities, so each AC mean is $k$. B and A are both empty at the C endpoint. At the A endpoint the BA analyzer gives equal signs. The [reader](bank.py) checks these records on fresh copies independently of the generator calculation.

| Boundary matching on tagged trials | Forward switches in $k$ | Reverse switches in $k$ | B hit on one extra boundary visit after the forward switch |
|---|---|---|---|
| Parked | $+1,-1$ | $+1,-1$ | 0 |
| BA live | $+1,0$ | $0,-1$ | $1/2$ |

The comparison changes the accessible outlet while keeping the incoming tagged word, its initial energy and the AC transfer fixed. Both BA seats are vacant when C carries the single. After the transfer B is vacant beside A's single. The return uses the A endpoint before the extra probe, on a matched copy. The BA load is a separate registered control. No physical work-storage device is inferred from this generator comparison.

## Same carriers, held source

Let $p=\Pr(BD)$, $q=1-p$. Use an ordered list of the [frozen tagged copies](TRANSPORT.md) occupying $q/16$ of all trials. Move a prefix $s$ of the list, with the other copies parked. The choice of prefix is independent of the unknown displacement inside the cell and the source setting. No controller flag is erased. Keep the BD availability calibration on matched copies. At the cell centre
$$
 r(s)=3/4+s/8,\quad
 W_{\rm on}=kqs/16,\qquad W_{\rm off}=-kqs/16
$$
for parked boundaries. The opposite signs hold in the aggregate as well as on each tagged trial in expectation. At every prefix the measured central source increment $\partial_p(kp+W_{\rm net})$ is exactly $k$. For the loaded control it is $k(1-s/16)$, predicted also by the extra B probability $qs/32$. At the end the source slopes differ by $1/16$ even though the two incoming calibrations agree. The replay tests 33 prefixes. Fractions refer to exact mixtures or finite lists of compatible sizes, with no elapsed time assigned to the prefix.

## Bounded controller and a phase control

Here is one **supplied** implementation of the signed account. It uses a conserved launch bit, an off/on bit and a store with levels $0,2k$. There is no claim that v5 supplies this battery. The conditional switch acts on the AC exchange eigenspaces $+$ and $-$ with Hamiltonian
$$
 H=2k\big(B+\Pi_-\,O\big).
$$
Here $B$ projects onto a full store, $O$ onto an active contact. Omit the constant field and take the retained flag as degenerate. In the $+$ sector interchange (off,full) with (on,full). In the $-$ sector interchange (off,full) with (on,empty). Fix all other inputs. The switch is an energy-preserving involution. A C launch lends zero or $2k$ in equal proportions. Use the registered AC step $\exp(-2ik\Pi_- O)$ twice, then undo the switch. These gates commute with $H$. The controller returns full, off and disentangled, while the AC operation is precisely the swap. The reverse returns it as well. No intermediate loan record is needed on a transmitted copy.

The end-of-trial store is full in each of the following controls.

| Controller operation | A probability given a moved flag | Final radius |
|---|---|---|
| Preserve phase and apply two AC gates | 1 | $7/8$ |
| Retain an intermediate loan record | $1/2$ | $13/16$ |
| Wait under the full $H$ for two phase units | 0 | $3/4$ |

A loan record distinguishes the two exchange signs and removes their interference. Autonomous waiting gives only a common phase because both joint alternatives have energy $2k$. Thus externally selected native pulses and autonomous waiting are experimentally distinguishable. Neither the choice of those pulses nor a cost for preparing the controller follows from its returned balance.

## What this fixes about pressure

Freeze the reference metric and take the source derivative at the fair point. Use the [separate proper time and energy calibration](README.md). Factor out one common allocation to the chosen cell. For the closed switches the central energy increment is $E'_\infty=k/\tau$ for all prefixes. Under the coarse metric and lapse hypotheses the inferred local energy increment and proper volume both grow by $\sqrt{28/15}$ between the two ends because $N^2$ changes from $7/16$ to $15/64$ and $NV$ is constant. For a material cell with no heat, particle flow or omitted controller work, radial virtual work gives
$$
 dE'_\infty = \rho V\,dN-NP_r\,dV
            = V(\rho+P_r)\,dN.
$$
Here $\rho,P_r$ are source derivatives. Thus $P_r=-\rho$ wherever this differential law holds along the family. The finite [work implication](Ward.lean) needs only a nonzero lapse change in the tangent and nonzero cell volume. A single finite end comparison under the same assumptions gives the corresponding volume-averaged pressure. Local isotropy remains a separate premise.

The tests establish the **signed matching contribution** and return of the ideal supplied store. They do not prove that exchanging successive tagged subensembles constitutes an adiabatic strain on the same material element. In particular the flag-resolved Fisher volume is unchanged. A mechanical strain or force comparison must choose between that volume and the receiving team's coarse volume, and independently account for any control or preparation costs outside the measured switches.

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress.bank
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skystress
```
