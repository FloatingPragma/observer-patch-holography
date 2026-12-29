# A phase measured at one receiver on the two signed outputs

**Observer P records one payment from Z in every 144 closing receipts.** One deposit at Y advances this payment by one slot. One at Z advances it by 55. Positive, negative and neutral donors produce exactly the same receiver book when their payment enters at the same end. The funded detector therefore resolves where a deposit entered. Its period and apparent opposite signs alone cannot identify the electron or establish electromagnetic conversion of the incident pulse. [Raw optical records](phase.json.gz) · [Crossed source and optical replacement records](phase_controls.json.gz)

### What P measures (2a, 2b)

Use the ordinary unmarked Level 202 optical guide, with V first at M. Release once at 1940, allow settlement and supply three grants at A, five at N, or both. On separate copies, start the probe at each output’s first and second receipt before it pays, and again at settlement. At the two-receipt cut, Y and Z have opposite changes on the earlier modulo-three meter. P has its own independent comparison. [Preparation](PHASE_PLAN.md) · [Earlier signs and clocks](DATES.md)

The probe joins Y–V–M–C–Z, five working stations. P = 32674317 neighbours Z. Supply a single priming grant to each worker, drain them to the held exterior, then supply one grant at Y per exposure. After each drainage, three funded payments at separate worker 32674318 provide one closing receipt at P. All other exterior workers are held from issuing, including P. In P’s unmarked book the word 5 is a hit from Z and 3 is a closure. After 21 closures the same 144-slot word occurs twice. The matched baseline has its hit in slot 11, counting from one. Every shift below is how many slots earlier the hit arrives, modulo 144. These are local receipt counts. Physical duration and distance require separate calibration.

| Preparation on matched copies | At first receipt | At second receipt |
| --- | ---: | ---: |
| 1940 flight, A pump only, read Y | 1 | 2 |
| 1940 flight, N pump only, read Z | 55 | 110 |
| 1940 flight, both pumps, read Z | 56 | 112 |
| Dark, both pumps, read Z | 56 | 111 |

With both pumps the pair of readings **(Z’s second receipt, settlement)** is (112,112) for 1940, (111,112) for the dark run, and (112,133) for a local launch at B. Each number comes from its own probe copy. Both circulation senses and physical collars three and four agree. Separate task-price assays and ingress tickets predict all 68 readings. [Acquisition](phase.py) · [Independent reader](phase_read.py)

### Why the phase is exact

Give the five stations respective weights (1,3,8,21,55) and the exterior weight zero. Three times each weight equals the sum of its neighbours’ weights modulo 144. Define a local account as weight times the priced holding, plus an offset depending on the next door. Passing a door to pay neighbour v adds the payer's weight minus v's weight to that offset. The three increments sum to zero modulo 144. An internal or outgoing payment preserves the total account. An incoming payment or direct grant at u adds its weight. The priming grants are common to all exposures.

After priming and clearance every worker has one resident. A Y grant raises the account by one. There are only 243 possible settings of the five ready doors, so every cycle has length divisible by 144 and there is precisely one cycle, of length 144. The independent reader exhausts the 243 settings and finds a maximum of 21 grants to reach it. On the cycle each worker uses its three doors equally often. Stock balance for a full period gives per-door counts (55,21,8,3,1) from Y to Z. P receives once, and that unique hit resolves every phase. Grants at each of the five entry points and repeated doses at both ends agree with the prediction. [Finite check and 19 standards](phase_read.py)

### Which sign can it identify?

Send one grant from each of T, D and B, whose source coefficients on the earlier ternary meter are +1, −1 and 0. Route each in turn to Y and to Z. The six matched source-off controls have one common P book. Every donor yields the same full P book at Y, and another at Z. Both routes from the neutral donor use three paid contacts. The two charged donors also exchange which route they take. Stock and door assays account for the compensating signs left along the leads. As a second check, 55 grants at Y and one at Z give identical complete P books even though their total admitted ternary charges differ. [Crossed experiment](cross_phase.py) · [Verified comparisons](phase_controls_read.py)

For the two deposits, the apparent signed-quarter test is particularly instructive. Every additive phase from this counter has the form k times the measured shift divided by 144, in turns modulo one. Exactly k = 18 and 90 send shifts 2 and 110 to +¼ and −¼ turn respectively. Four times either reading gives zero on both outputs. Six times gives half a turn on both. This reproduces the [quarter, full and three-halves exposure pattern](DATES.md) for opposite unit charges just by choosing how to display a detector reading. The multiples here are calculated from the same book. An independent change of the physical exposure is still needed.

There is a sharp held comparison. Suppose an independent reference sets the exposure so a unit of either sign gives ±1/16 turn. For the two-deposit outputs **every** additive reading of P’s phase misses at least one sign by **at least 1/16 turn**, in circular distance. Checking all 144 characters gives the sharp bound, including a fresh choice of character at this exposure. With a certified combined error below the bound, a successful signed-sixteenth observation would require an electric reading beyond this counter. A field-sensitive probe of the same moving deposit and its matched idle arm is the unresolved comparison. [Exact bound](phase_controls_read.py)

### How far can the optical source move?

One neutral grant released at any of **5,160** distinct stations on the first optical route, or **5,162** on the reverse circulation, gives the same downstream payment words as the original launch on the three pump programmes and the same P phases. Both counts start at 1940 and end at 32676991. Within the common guide, 5,144 successive origins qualify. This gives a source-independent terminal response for a propagating pulse over that domain.

The proof uses the recorded single-surplus flight. Starting later on its simple prefix leaves one resident at each skipped payer and leaves its next door unused. All subsequent route doors, the final holding at N and the terminal payer are shared. Among all later pump payers, readout workers and pilot, the first site on either route is 32676991. With the skipped prefix before that site, both continuations therefore agree at every station the drive can call to pay. Induction on the ordinary half-services gives identical suffix words, including receipt order. All marks are empty. Both launches finish on the same lane. The readout uses the same paid contacts. Earlier science journals at the skipped sites still distinguish the origins. [Native service](../../../../../service.c) · [Checked route and payer intersection](phase_controls_read.py)

Fourteen direct substitute runs checked the far guide entrance, both sides of the boundary and the last four guide sites. One site closer, 32676988, changes the final phase to 133. Two even closer origins give the original pair of phases despite different drive books. Thus the particular phase comparison distinguishes an enrolled distant launch from B, while allowing many indistinguishable origins. For photon identification the remaining question is which independently calibrated electromagnetic field couples to this source-independent excitation. For charged-lepton masses the records here give neither a dispersion relation nor a rest-energy ratio. [Fourteen replays](phase_origins.py) · [Current joint identification criteria](../../../README.md)
