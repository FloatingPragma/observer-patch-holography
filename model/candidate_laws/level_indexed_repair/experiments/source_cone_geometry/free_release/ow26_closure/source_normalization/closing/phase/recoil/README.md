# Donor 2 and rim donor 48 can buy the same terminal jobs

**2a and 2b · bounded Level 202 · OW-26 source calibration.** A new grant at 2 and one at 48 each enable one witnessed job in the same detector. With a second call at V the two donors can be compared on **two** output channels. The comparison cancels unknown additive guide reactions based on compact records over regions up to fourteen contacts across. A new clock registration gives V a way to defeat that cancellation.

[Preparation](../README.md) · [Single calls](../MENU.md) · [Paired records and work probes](books.json.gz) · [Reader and acquisition](check.py) · [Earlier four-flight method on a separate guide](../../../../../../../particle_identification/energy/guide_balance/reactions/contrasts/README.md)

[The report comparison](IMPULSE.md) tests the timing at both outputs and identifies exactly which new clock readings can spoil cancellation at a single station.

## Which grant enabled which payment?

Start from each clearance in the [402/405 comparison](../README.md), with the same earlier history for all four trials **within** an arm. Grant one unit to either 2 or 48. Also fund V (…576131) once, jointly or after the first grant clears. The serial prefix reproduces the donor's [single-call record](../menu.json.gz). Count ordinary signed payments until clearance. The two monitors are U and V as in the [earlier registration](../native.py). At V the first two reports of U are 94 and 97. V's third is 103 on the paid arm and 102 on the blank, independent of both choices. U gets no new receipt.

| Caller | Funding at V | Payments enabled by caller | Payments enabled by V | Total |
|---|---|---:|---:|---:|
| 2 | Joint | 101 to R | 1 to L | 102 |
| 2 | After clearance | 100 to L | 2 to R | 102 |
| 48 | Joint | 107 to R | 1 to L | 108 |
| 48 | After clearance | 106 to L | 2 to R | 108 |

L is …576134 and R is …152167. V pays L directly and reaches R via …152164. In order, V records

* joint — grant, issue 1, receipt on inlet 1, issue 2
* serial — receipt on inlet 1, issue 1, grant, issue 2.

Numbers on issues are door slots starting at zero. At each station the reader inserts its own grants at the native local record cuts. Every new payment has exactly one immediately preceding trigger there, either a grant or a receipt. Each receipt matches a payment by direction and ordinal. The resulting two chains use every payment once, ending at the two unspent receipts. This assigns the newly enabled jobs uniquely. Tracking an individual material carrier through previously funded stations would require a further premise.

**Test each output independently.** On a separate copy give the named terminal one extra grant and wait for its first payment or clearance. The table counts witnessed jobs under that challenge.

| Bank at the challenge | L pays V | R pays …152162 |
|---|---:|---:|
| Before either release | 0 | 0 |
| After either donor alone | 1 | 0 |
| After either complete pair | 1 | 1 |

Each successful test pays through door 0 into inlet 0. These probes measure transferable work in this apparatus. They run on separate continuations after capture and contribute no impulse to the comparison below. The native checks repeat on widths 14 and 18, both traversals and both arms.

## A conditional price comparison

Take joint minus serial for 2, then subtract joint minus serial for 48. Changing schedule changes only V's compact record, including local grant positions. Changing donor changes the records at the same thirteen stations on either schedule. The closest of these to V is 2, fifteen contacts away even after joining the two lanes of each home. The reader checks adjacency using the Level 202 contact recurrence. This distance counts contacts without assigning a physical length.

Consider any sum of responses, each an arbitrary fixed function of the complete ordered compact records in a chosen group, the registered U and V reports there and the local preparation. If a group omits V, its schedule difference vanishes. If it omits the thirteen, its schedule difference repeats across donors. Thus **every group of diameter at most fourteen cancels**, as do larger groups meeting at most one changing set. A term equal to one when 2 received a new grant and V was funded first in its local book, zero otherwise, has contrast one. This gives the sharp diameter for this class.

Suppose the measured output is additive over the two assigned chains, with a contribution $p_i(X)$ for caller $i$ ending at $X$. Suppose that output equals the input plus the guide contribution in the same units. Assume the input has zero four-trial contrast and the guide has the cancellation just proved. In particular, launch electronics, clock reading and delayed funding must either obey those restrictions or have their impulses separately accounted for. The table gives

$$
0 = [p_2(R)-p_2(L)]-[p_{48}(R)-p_{48}(L)].
$$

The two V terms cancel. This constrains a **difference** of prices. For momentum, if $p_i(X)=m_i u_X$ with a common calibrated component of proper velocity per output and $u_R\ne u_L$, it forces $m_2=m_{48}$. With total contrast error bounded by $b$ and resolved separation at least $d>0$, the coefficient difference is at most $b/d$. The signed last payments fix the incident contacts. They supply neither proper velocities in a common frame nor elapsed times. The job tests also leave those quantities open.

## A local clock can break the inference

Replace U by observer 120 in the native registration. All compact payment and funding records repeat. On both arms, V now reads 39 and 42 followed by **45 for donor 2 or 46 for donor 48**. A single local rule at V returns one if its own grant preceded this receipt and the report is 45, zero otherwise. Its contrast is one. For example, take $u_L=0$, $u_R=1$, $m_2=2$, $m_{48}=m_V=1$. Every output equals one plus this local rule. This is an explicit alternative balance with the extra clock information, without any measurement of actual guide recoil. It motivates measuring the reaction during passage, including the response of any apparatus that receives those reports.

The comparison concerns one fresh grant **after** the matched purchases. Applying it to the three earlier formation grants requires showing that their prices transfer across histories and successive admissions. Converting the work or inertia into the [source energy](../../../README.md) and establishing its gravitational coupling remain separate premises.

Run `python3 -IBS check.py` here for the independent reading. Use `python3 -IB check.py --acquire` in the reference environment to reacquire both registrations.
