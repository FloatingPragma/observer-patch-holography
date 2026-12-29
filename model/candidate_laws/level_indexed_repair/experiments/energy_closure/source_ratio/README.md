# Can one source measure a two-to-one work ratio before the detectors fire?

**Yes for the work delivered to the two incident ports.** One driver put one grant on each port at the low setting and two on each at the high setting. The two ports priced their holdings independently of the later catchers. Removing one of the four grants raised the price at just one port and reduced the final recovered work to three. These are the same two physical input stations used for one rotation of the [charged-pair angular scan](../../particle_identification/families/production/angular_scan/RING.md).

## What the incident observers buy

On the bounded Level 202 ring the driver is 32670721 (station 0). Its two incident observers are 33358336 (station 1) and 32674305 (station 4), three contacts apart on the six-station ring. Probe the funded driver on a matched copy before it pays any job. Its local task is to pay six contacts. Each incident observer’s task is to pay all three neighbours once. These two observers have no mutual contact: they can price both tasks together without funding one another. A bid starts at zero and increases by one upon a recorded refusal. Successful jobs have both a payer’s entry and the named recipient’s receipt.

| Before science release | Blank | Low | High | One grant missing |
| --- | ---: | ---: | ---: | ---: |
| New funding required for the driver's six payments | 6 | 4 | 2 | 3 |
| New funding for station 1's three payments | 3 | 2 | 1 | 1 |
| New funding for station 4's three payments | 3 | 2 | 1 | 2 |
| Work independently available at the two ports | 0 + 0 | 1 + 1 | 2 + 2 | 2 + 1 |
| Later detector work, with the relay payments already credited | 0 | 2 | 4 | 3 |

Each complete source cycle uses two science grants and **two separately supplied relay grants**. Relay 32676864 (station 5) first pays the driver and its own exterior cashier. Its next job to port 4 refuses. The driver now completes a turn, paying port 1, its own exterior cashier and the relay. With this new receipt the relay can pay port 4. Both workers recover their opening balances and ready doors. Together the two cashiers receive two grants and immediately save two grants on their next jointly priced jobs. This balances the relay supply at each setting. Holding the ports during preparation and supplying the relay are parts of the apparatus.

Withhold one driver grant at the high setting. The third driver job to 5 refuses, followed by the relay’s refusal at 4. At this cut port 1 has its full two units and port 4 has only one. Replacing the missing grant buys exactly the two outstanding payments and restores the high-setting price. The downstream flight then reproduces every high-setting science word. The claims about the upstream work come from those paid tasks before the science release. They do not require a later count or a common clock across stations.

## Can the later readers identify one higher-energy collision?

Release the two port inventories, letting the six ring workers pay until all refuse. The exterior receivers hold their deposits. Together the six exterior stations price a basket of 36 outgoing jobs before and after that release. The high setting lowers the bid from 38 to 34, giving four units of downstream work after crediting the earlier cashier deposits. The one-short control changes 38 to 35. The low setting changes 40 to 38. Two guide openings send the first low pair either straight out or via two intermediate stations. On each opening its entire science book matches the corresponding original angular-scan exposure. The native acquisitions agree on physical collars of widths four and six.

Repeat the genuine low source cycle twice, allowing the first two grants to clear before beginning the second cycle. The two lower-work arrivals reproduce the high-setting **ordered science words at every station** when the two science intervals are concatenated. Every final working balance and ready door also agrees. The complete funding and relay books distinguish the two preparations. Thus the later readers can recover the increased total work while still admitting two lower-work exposures. Both are funded preparations of already-available inputs. [Earlier source-work measurement](../../../openwave/annihilation/radiation_work/late_report/source_work/README.md)

## Which energy ratio does the six-yield experiment need?

The [six-yield mass comparison](../../particle_identification/families/production/angular_scan/README.md) uses the invariant energy of **one** event in the same independently normalized timelike current. Even if one event’s laboratory energy is proportional to the measured incident work, the invariant-energy ratio is
$$
\frac{W_H}{W_L}=2\sqrt{\frac{1-\beta_H^2}{1-\beta_L^2}},\qquad
\beta_i=\frac{|\mathbf P_i|c}{E_i}.
$$
Equal drift fractions give a ratio of two. A low event at rest and a high event with squared drift fraction 3/4 give a ratio of one. The incident work prices alone distinguish neither these drift choices nor an increased number of launches at fixed event energy.

A weaker experimental calibration suffices for **counting** the species open at a given working energy. If the ratio of the check energy to the working energy is at least $r>1$, every species already open contributes at least
$$
c(r)=\left(1+\frac{1}{2r^2}\right)\sqrt{1-\frac{1}{r^2}}
$$
to the normalized check yield. This follows by inserting the largest allowed mass, half the working energy, in the decreasing mass-response function. Keep the published lower test on the working yield and use the upper test $Y_{\rm check}<(j+1)c(r)$ to certify $j$ open species. For the six **illustrative** targets with ±0.010 errors, the largest required value of $c(r)$ is 2.994/4 = 0.7485. A measured lower bound $r\ge5/4$ would suffice at all three windows, since $c(5/4)=99/125=0.792$. The cutoff for this sufficient test lies between 1.203 and 1.204. For a single event with calibrated lab-energy ratio two, an independent bound $\beta_H^2\le39/64$ would already imply $r\ge5/4$. The three working energies still need a common relative calibration to obtain their mass ratios. [Threshold arithmetic](read.py)

**OW-11.** The source closes a scalar work-accounting premise with a one-unit loss control on a named incident port. Establishing that this work belongs to one event with known invariant energy, the vector-current identity and normalization, and the inclusive yields remains open.

Run `python3 -IBS read.py` for the independent [notebook](books.json.gz) audit and the [replay](replay.json). With the candidate’s NumPy environment, `python3 -IB acquire.py` reacquires both physical collars.
