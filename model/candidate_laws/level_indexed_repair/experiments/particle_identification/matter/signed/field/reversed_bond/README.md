# Reverse a current across one bond, then release one unit of work

**Reversing a single witnessed payment sent the same incident release into opposite sides of the same meter.** The total funding, the two endpoint holdings, the release ticket and the work task stayed fixed. With a release incident from the other side, reversing the current switched the exit in the *same* direction. [Registered comparison](PLAN.md) · [Native payment books](books.json.gz) · [Clocked readings](readings.json)

### What was reversed?

Call 33358346 left and 33358363 right. They start empty, facing one another. Giving two local grants to the left makes it pay the right exactly once. Giving the same two grants to the right reverses this payment on the same physical bond. Either preparation leaves one unit on each side. The zero-current reference achieves the same holdings with one local grant to each side. Each end can tell which case occurred from its own issue or receipt.

Now give one grant at the fixed left injector 33358437. Its first ticket pays the left endpoint in both field settings. As a separate control, repeat from the right injector 33358366. Each injector starts with one resident. All subsequent flight payments go by ordinary service without another grant, through a side witness and into the same initially empty meter, 33358435. Its incident payers name the two exit sides.

| Current prepared before release | Meter's payer for left incidence | Meter's payer for right incidence | Extra grants for meter to pay 33358438 |
| --- | --- | --- | --- |
| One left → right payment | 33358438 | 33358438 | 1 |
| One right → left payment | 33358456 | 33358456 | 1 |
| Zero current | 33358438 | 33358456 | 1 |

The meter reads the arrival at entry 1, receipt credit 1, and pays its calibrated task at entry 2, still credit 1. With the injector silent it needs two grants for that task. A marked release delivered its mark on every link. Removing it reproduced every ordinary contact word. Both receiving priorities and five- and nine-contact collars reproduced the comparison.

### Which physical reading changed?

The field payer has already spent its door pointing across the bond. The recipient still faces it. A beam arriving on the payer's side immediately takes that side's exit. A beam arriving on the recipient's side crosses the bond once and takes the same exit. With zero prepared current the beam crosses and returns before exiting on its incident side. Both ends witnessed those intermediate payments.

This gives two sharp detector tests. First, assign any fixed readings *a* and *b* to the two meter payers. Switching the field from left → right to right → left changes the reading by *b − a* for **both** incident directions, and for either carried mark. Opposite nonzero responses require another distinction on the excitation. Second, the meter's complete local words through its first funded task are identical for the two incidences at fixed nonzero current and mark. Guessing the incident side from that record alone succeeds at most half the time for equally likely sides. With zero current, its first payer distinguishes the sides exactly.

### What could imitate steering?

Two controls matter for identifying a moving source. First, preset the payer's ready door one step ahead and fill both ends locally. With **no earlier payment across the bond**, this reproduces every scientific and task word of the corresponding signed exposure. The apparatus remembers an outgoing direction. Second, release the scientific grant *before* providing the field funding. The original flight now stops after one ticket at its empty incident endpoint. Only the later funding sends work to the meter. It records the same payer, tag and task history. The incident endpoint resolves this ambiguity: on an early real current its first entry concerns the other endpoint, while on a late current its first entry is the receipt from the injector. The two-phase histories also have equal total directed counts when tags are suppressed.

This establishes **2a**, one observer's signed directional response at matched work, and **2b**, the shared tickets showing which input preceded the freely continuing flight. The earlier test varied lateral contacts at an occupied fork. This one reverses the very same paid bond. It supplies a controlled field-like response for OW-20. An electric charge selector, an independently calibrated radius and the Coulomb strength remain open. [Earlier lateral input](../README.md) · [Common work measurement during transport](../../../../../collective_current/signed_source/two_turns/recovery/moving_price/README.md)

Run `python3 -IB acquire.py` to reacquire the two collars. Run `python3 -IBS check.py` to match both copies of each ticket, follow the unassisted release and verify all 40 prompt preparations and their 40 delayed controls.
