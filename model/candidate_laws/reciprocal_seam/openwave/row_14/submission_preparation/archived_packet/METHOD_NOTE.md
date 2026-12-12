# Signed charge profile of the neutral three-tag candidate: method note (gate G5)

**Scope**: static sharp charge readings of one supplied preparation, the neutral three-tag colour singlet of the row 13 records, at registered home 48006002 and, after 58 booked full exchanges, at receiving owner 48006004, on the Reciprocal Seam law, in port ranges 0 to 3 of one twelve-port cell. The claim covers the sign of the expected inner charge for aperture weights x^r with 0 < x < 1 and the signed second moment, about the load centres (tied centres weighted equally) and the contact-energy centre. It covers no physical length, no identification as a neutron and no rest-energy ordering. Retrospective; exact rational arithmetic. Local grade Partial, filing on HOLD.

## Equations

**Local update.** A booked full exchange on the seam (a, b) swaps the two stock labels and writes the signed charge current on that seam. With the declared charge dictionary q in thirds of e (vacancy 0, colour stock +1, lower weak stock −3),

$$
(s_a, s_b) \mapsto (s_b, s_a), \qquad j_{ab} = q(s_b) - q(s_a).
$$

**The observers' instrument.** An observer reads the outward sum of the seam currents on a closed cut S of its ports,

$$
c(S) = \sum_{(a,b)} j_{ab} \left( [a \in S] - [b \in S] \right),
$$

where the field before the first booking is a balanced opening on a spanning tree, so that each one-port cut reads its tag charge, $c(\lbrace i \rbrace) = q(s_i)$. A booking adds $j_{ab}$ at port a and removes it at port b, so $c(\lbrace i \rbrace) = q(s_i)$ after every booking and $c(S) = \sum_{i \in S} q(s_i)$ on every closed cut.

The range $d(i, p)$ is the shortest arrival count from port i to port p on the twelve-port cell: a neutral upper stock crossing vacant ports takes one booking per crossed seam. On this cell $d \le 3$.

The load observer takes the centres

$$
C_{\rm load} = \arg\min_i \sum_{p \ {\rm occupied}} d(i,p)^2 ,
$$

and the contact observer takes $C_{\rm contact} = \arg\min_i \sum_p w_p d(i,p)^2$ with $w_p = \sum_{e \ni p} h_e / 2$ over the seams e touching p, gateways included, and

$$
h_{ab} = 8 (n_a - n_b)^2 + \tfrac{1}{2} \left( 1 - \langle S^E_{ab} \rangle \right),
$$

the mean contact energy on the 48 signed colour words of the singlet, with $\langle S^E_{ab} \rangle$ the overlap of the swapped word with the source on swaps that leave the electric record unchanged. Tied centres are weighted equally.

**The observable.** About a centre i the shell charges, in thirds of e, are

$$
s_r(i) = \sum_{p : d(i,p) = r} c(\lbrace p \rbrace), \qquad \bar s_r = \frac{1}{|C|} \sum_{i \in C} s_r(i).
$$

A nested aperture reaches range r with weight $x^r$. Its expected inner charge and the signed second moment are

$$
Q_{\rm in}(x) = \sum_{r=0}^{3} x^r \bar s_r , \qquad M = \frac{1}{3} \sum_{r=0}^{3} r^2 \bar s_r \quad (e \times {\rm range}^2).
$$

Since the total charge is zero, the complementary aperture reads $-Q_{\rm in}(x)$.

## Results beside their gates

| Gate | Result | Source |
| --- | --- | --- |
| Centres | $C_{\rm load} = \lbrace 0, 5 \rbrace$ (recomputed), $C_{\rm contact} = \lbrace 6 \rbrace$ (read back) at both stations | [result](data/tagged-profiles-result.json) |
| Mean shells, thirds of e | load 1, −1, 0, 0; contact 0, 2, −3, 1 | same |
| Inner charge | load $1 - x$; contact $x(1-x)(2-x)$; both positive on $0 < x < 1$ | [Profile.lean](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/Profile.lean), `both_apertures_positive` |
| Second moment | −1/3 e times squared port range on both rules at both stations | [result](data/tagged-profiles-result.json) |
| Transfer | 58 bookings; occupied-vacant counts and the 23 nonzero net seam currents equal the row 13 receipt; receiver cuts equal the source tag charges | [transfer receipt](data/transfer-barrier.json) |
| Control | 28 placements of the two lower weak stocks on the same ports: 14 negative, 14 positive moments | [result](data/tagged-profiles-result.json) |

The headline check recomputes every entry except the contact centre, which it reads back from the stored summary. Its derivation needs the 48 signed colour words and the native swap amplitudes; the research check computes it.

## Terms and code

| Term | Research code | Package replay |
| --- | --- | --- |
| Charge dictionary q | [electric.py](../../model/candidate_laws/reciprocal_seam/electric.py), `CHARGE_THIRDS`, line 15 | [headline.py](headline.py), `CHARGE` |
| Booked exchange and current write | electric.py, `swap_term`, line 57; [check.py](../../model/candidate_laws/reciprocal_seam/openwave/experiments/tagged_profiles/check.py), lines 96 to 100 | headline.py, `replay` |
| Twelve-port cell seams | [carrier.py](../../model/executable_model/carrier.py), `CELL_SEAMS`, line 22 | read from `data/separation-work.json`, `edges` |
| Preparation | [tagged_composites.py](../../model/candidate_laws/reciprocal_seam/openwave/row_13/tagged_composites.py), `PAIRS` and `WEAK_C, WEAK_B`, lines 25 and 26; `source_words`, line 154 | read from `data/tagged-composites.json` |
| Balanced opening and cut $c(S)$ | check.py, `charge_profiles`, lines 34 to 47 | headline.py, `replay` (one-port cuts) |
| Contact energy $h_{ab}$ and weights $w_p$ | check.py, `read`, lines 49 to 66 | not recomputed |
| Centres | check.py, lines 68 to 75 | headline.py, `load_centres` |
| Shells, mean, moment | check.py, lines 76 to 81 | headline.py, `shells`, `mean_shells`, `moment` |
| Inner charge $Q_{\rm in}(x)$ | Profile.lean, `both_apertures_positive`, line 7 | headline.py, `inner` |
| Transfer of 58 bookings | check.py, lines 92 to 102 | headline.py, `replay` |
| 28-placement control | check.py, lines 104 to 113 | headline.py, control block |

## Not computed

- The contact-energy centre in the package replay (read back from the receipt).
- A changed-law control on the same preparation and readers ([CONTROLS.md](CONTROLS.md)).
- Centres other than the two rules, and aperture families other than $x^r$ beyond the sharp cuts reported in CONTROLS.md.
- A physical length for the port ranges, the identification of the candidate as a neutron, and the rest-energy ordering of the charged and neutral candidates.
- The Lean proof was not rechecked for this package. The command is in [README.md](README.md).
