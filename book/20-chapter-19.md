# 19. Why Can't You Ask Everything At Once?

You can see where a baseball is and how fast it is traveling at the same moment. Aroldis Chapman put the instruments at Petco Park in San Diego to work on September 24, 2010. His fastball for the Cincinnati Reds came off the mound at 105.1 miles an hour, or 169.1 kilometers an hour.

Two instruments were pointed at that ball. A radar gun read its speed off the shift in a returned microwave pulse. A camera read its position off the light coming back from it. Both worked, at the same moment, on the same object, and neither one spoiled the other's answer. Run the radar first and the camera second, or the camera first and the radar second, and the pair of numbers comes out the same. Nobody at the ballpark has to decide which instrument goes first, because the ball has a position and a speed and both can be read off.

That is two questions about one object, answered together, in either order, with neither answer costing the other anything. Every measurement made anywhere before 1925 was assumed to work that way.

The world does not extend that to every pair of questions. Which pairs it allows, and what asking anyway costs the answer already in hand, are settled before any instrument is switched on.

## Socks then shoes

Put on your socks, then your shoes. Then try it the other way.

The two orders are not the same operation. The difference is visible from across the room. Other pairs are indifferent: left sock then right sock, or right sock then left sock, and you finish in the same state either way. Dressing contains both kinds of pair.

So take the operations themselves as the objects worth studying, rather than the states they act on. You can do one operation and then another, which composes them. You can scale an operation, or add two of them, in any setting where addition means something. A collection of operations that admits all three of those moves is an **algebra**. The word carries no more than that. When every pair in an algebra composes the same way in both orders, the algebra is **commutative**. When some pair does not, the algebra is non-commutative. Adding up a shopping list is commutative. Getting dressed is not.

Ordinary numbers are the commutative case. Add them, scale them, multiply them in whichever order suits you, and the product comes out the same. Relax that one clause, leave every other rule of the arithmetic where it was, and you have crossed the whole distance between the physics of the nineteenth century and the physics of an atom.

The failure has a size. The size is what you get by doing both orders and comparing. Write A and B for two operations, write AB for doing B and then A, and the difference is the **commutator**:

$$[A,B] = AB - BA$$

That expression is zero exactly when the two operations can be swapped freely. Its size when it is not zero says how much difference the swap makes. Socks and shoes have a large one. Left sock and right sock have zero.

Chapter nine had a version of this with money in it: two edits landing on one account, each of them correct arithmetic, and the balance depending on which one was written first. Order mattering is a property that operations can have in a world with no quantum mechanics anywhere near it. The questions you can put to a physical system are operations of exactly this kind, most pairs of them fail to commute, and the failure belongs to the pair of questions rather than to anybody's equipment.

The radar gun and the camera commute. **Two questions can be answered together exactly when their commutator is zero.** A pair whose commutator is something other than zero is a pair you have to choose between.

## Ten days on Helgoland

In June 1925 Werner Heisenberg was twenty-three and his hay fever had swollen his face badly enough that he left Göttingen for Helgoland, a red sandstone island in the North Sea with almost nothing growing on it and therefore almost no pollen. He spent about ten days there.

The problem he took with him was the hydrogen spectrum. Heat hydrogen and it emits light at a set of sharp wavelengths, the same set every time, cataloged since Johann Balmer fitted a formula to four of them in 1885. The standard picture had electrons on orbits, which reproduced those wavelengths and collapsed for every atom with two electrons in it.

What Heisenberg did was to throw out the orbits. Nobody had ever seen one. What a laboratory actually produces is a table: for each pair of atomic states, how bright the transition between them is and at what frequency. So he built his scheme out of the tables, with one entry for each pair of states, and no statement anywhere about where an electron is.

Then he had to multiply two tables together, because the energy of a system involves the square of a quantity, and squares need multiplication. The rule he was forced into combines a row of one table with a column of the other. It produced an answer. It also produced a different answer when he did the two tables in the other order.

He sent the work to Max Born, who read the multiplication rule and recognized it, recalling it from student days as the way you multiply matrices. Heisenberg's paper reached the *Zeitschrift für Physik* on July 29, 1925. Born and Pascual Jordan submitted the sequel that rewrote the whole thing in matrix language on September 27. The usual story of a lone twenty-three-year-old on an island leaves out that the theory arrived through three people over four months.

Position and momentum came out of that scheme as tables that fail to commute. Measure a particle's position, then its momentum, and you have performed a different physical operation from measuring its momentum and then its position, and the difference is a fixed quantity with Planck's constant in it. It does not go to zero as the apparatus improves, because there is no apparatus in the statement.

The uncertainty relation is that fixed quantity, read as a floor. The spread in position multiplied by the spread in momentum cannot go below it, and where the floor sits is set by the size of the commutator of the two questions. Confine an electron to a region the size of an atom, about a tenth of a nanometer across, and the spread in its speed cannot be smaller than roughly six hundred kilometers a second, against the two thousand two hundred kilometers a second at which the electron in a ground-state hydrogen atom actually travels. The electron is not being jostled by the measurement into a speed it would otherwise not have had. There is no state of the electron with a sharp position and a sharp speed for the measurement to disturb.

## Three magnets in a row

On the night of February 7, 1922, in the building of the Physikalischer Verein in Frankfurt, Otto Stern and Walther Gerlach sent a beam of silver atoms from an oven through a magnetic field arranged to be much stronger at one edge of the gap than at the other, and let the beam land on a glass plate.

A magnet in an uneven field gets pushed toward the strong side or the weak side depending on which way it points. Silver atoms come out of an oven pointing every which way, so the deposit should have been a smear.

It was two spots.

The deposit was too thin to see at all until Stern leaned over the plate to look, and the sulfur in his cheap cigars turned the silver into black silver sulfide, which developed the trace like a photograph. Two spots, nothing in between, and the beam had been split into precisely two by a question that could have been asked along any direction they chose to point the magnet.

That is what **spin** is, operationally. Point a magnet along a direction and you get a two-outcome measurement: the atom goes one way or the other, and the only thing you get to choose is the direction. There is no third outcome and no continuous dial. Nothing rotates, either. The name arrived in 1925, when two graduate students in Leiden, George Uhlenbeck and Samuel Goudsmit, proposed that the electron was a small spinning ball of charge, and the word outlived the picture by a century.

Chain three of these and the arrangement stops behaving like a set of properties being read off.

Send the beam through a magnet pointing up, and keep only the atoms that went up. Send those through a second magnet pointing sideways. They split fifty-fifty. Every atom in that beam had been certified up a moment earlier. Keep the ones that went sideways-left. Send those through a third magnet pointing up again, and ask the question whose answer is on record.

Half of them go down.

The atoms were up. The sideways question was asked. Half the certified-up atoms come out down. Skip the middle magnet and every atom comes out up, every time, so the middle magnet is doing it.

The temptation is to say that the sideways magnet knocked the atoms about, and that a gentler magnet would knock them about less. Gentleness has been tried, at every scale anybody can build. The answer never improves. What is going on is that the up-down question and the sideways question do not commute. The second answer overwrote the first because the two of them were never jointly available to be written.

Where the beam sits between the second magnet and the third is a **superposition**: the sideways-left beam, described in up-down terms, carries two numbers, one for up and one for down. Those numbers are **amplitudes** rather than probabilities. Probabilities are their squares. The difference is that amplitudes can cancel and probabilities cannot. The dark bands in the prologue's three-month photograph are places where two amplitudes of opposite sign met and left nothing. A beam that was secretly half up atoms and half down atoms, with nobody having looked, produces no cancellation anywhere, and a laboratory tells the two situations apart by bringing the split paths back together and seeing whether the original beam comes back.

## Four multiplications

Heisenberg's tables carry one entry for each pair of states, and a two-outcome question has two states, so its table is four numbers in a square, which is a size a person can multiply on the back of an envelope.

Write U for the up-down question and S for the sideways one, both laid out in up-down terms, with the physical scale stripped off so the entries come out as plain numbers.

$$U = \begin{pmatrix} 1 & 0 \\ 0 & -1 \end{pmatrix} \qquad S = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$$

U is diagonal because up and down are the answers it sorts into, plus one for the atoms that go up and minus one for the ones that go down, with zeros in the corners that would mix them. S has its entries in exactly those corners, since it exchanges up with down.

The rule is the one Heisenberg was forced into. For the entry in a given row and column of the product, run along that row of the left table and down that column of the right one, multiply the pairs and add.

Do US, which is the sideways question asked first, and then do SU. Both products have zeros down the diagonal. US comes out with a one in the top right and a minus one in the bottom left, and SU arrives with those two entries carrying the other sign. Subtract, and nothing cancels: a two in the top right, a minus two in the bottom left. The two orders are exact opposites, entry for entry.

Those four numbers are the middle magnet. Half of the atoms certified up came out down because a subtraction anybody can do in a minute refuses to vanish.

Try a pair that behaves. Keep U, and write a second table with any two numbers you like down the diagonal, five in the top left and two in the bottom right, zeros in the other corners. Multiply it both ways round with U. Both products have five in the top left, minus two in the bottom right and zeros in the corners, so the difference is zero in all four places, whichever two numbers you picked. Tables that sort the atom into the same two answers commute, always, and the radar gun and the camera are a pair of that kind, which is why nobody at Petco Park had to decide which went first.

## A question that squares to itself

Take the smallest well-behaved kind of question: one that admits yes or no and nothing else. Ask it, get an answer, and ask it again straight away. The second answer agrees with the first. Whatever operation the asking performs, doing it twice does what doing it once does.

An operation with that property is a **projector**. It has a name from geometry, because the operation that flattens an arrow onto a plane has the same property: flatten a flat thing again and it does not get flatter. Every yes-or-no question about a physical system is one of these, and every projector is a question. Its opposite is what is left of the identity operation when you remove it, so a question and its opposite add up to certainty.

A complete list of mutually exclusive alternatives is a set of projectors that never overlap and that add to the operation that does nothing at all. The three magnets gave two such lists on the same atom, one for up-down and one for sideways, and neither list is a refinement of the other. The list a question is asked inside of is its **context**. In richer systems than a single atom the same question sits inside many different complete lists.

To turn questions into odds you need one more instrument, and it is arithmetic. Add up the diagonal entries of a square array of numbers. That sum is the **trace**, and has the one property that makes it usable: rewriting the array in a different set of directions leaves the trace alone. The trace of a projector counts how many independent directions the question says yes to.

A **state** is the thing that assigns odds. It is a rule that hands every question a number between zero and one, hands the question with the certain answer a one, and adds up correctly across a complete list of exclusive alternatives. Probability enters this world as an additive weight on yes-or-no questions rather than as a count of how often something happened in a long run of trials. Every such rule can be written as an array of its own, called a **density matrix**, paired with the question through the trace:

$$p = \mathrm{Tr}(\rho P)$$

Here P is the question written as a projector, the Greek letter rho is the density matrix holding the state of whatever you are asking about, and p is the probability of the answer yes.

Run it on the beam between the second magnet and the third. In up-down terms that beam is the array with a half in all four places. Asking whether the atom went down is the array with a one in the bottom right and zeros elsewhere. Multiply the two, add the diagonal entries of the product, and out comes one half, which is the number the third magnet reported. Then set the two corner halves to zero, which turns the beam into one that really is half up atoms and half down atoms, and run the same multiplication. One half again. Every up-down question hands the two arrays the same number. The corners are the only place their difference lives.

The arrows those arrays act on, with lengths and angles supplied by the state, form a **Hilbert space**. Physics courses usually start there, with the space as the given object and the algebra of questions built afterward out of operations on it. The order runs the other way. What an observer has is a bounded list of questions with a composition rule, and the space is a way of writing that list down: pick a state, and the algebra plus the state manufacture a space of arrows on which the questions act as operations. Different observers with different question lists manufacture different spaces. They agree wherever their lists overlap, which is the only sense in which the wave function is a public object.

The manufacturing takes a few steps. None of them begins with a space. The algebra acts on itself, so that every question is both an operation and a thing operated on. The state supplies the geometry: it hands a number to every question, so it hands one to each pair of them, and a rule that gives a number to each pair of things is what lengths and angles are made of. Throw away whatever comes out with zero length, and what is left is a collection of arrows carrying the algebra as operations on it.

Two questions can be answered together exactly when a single complete list of alternatives is fine enough to answer both. That condition is chapter five's, wearing different clothes: compatible measurements are measurements that leave the same thing alone.

## Averaging over what you do not hold

An observer holds a patch. The questions it can put are the ones on its side of the seam. The full description of the world involves everything past it.

So the state it holds is manufactured by averaging: take the description of the whole thing, and for every question you can actually ask, work out the odds and throw away everything that only a question from the far side could have detected. The operation is called the **partial trace**. Its output is a density matrix, which is why density matrices exist at all. A density matrix is what a description looks like after somebody has been cut out of the picture.

The averaging cannot be run backward. Two different worldwide descriptions can average to the same patch-level density matrix, and once you hold the density matrix there is nothing on your side of the seam that distinguishes them. It is a shadow. No cleverness turns it back into the object, because the object had features the averaging was built to delete.

A courtroom artist settles the same question every working day, with a few minutes, a partial view, and a drawing to hand in. The drawing has to be consistent with what was seen, and it must not commit to a detail nobody saw, because a detail that happens to be wrong is worse than a vague one. Edwin Jaynes wrote the rule down for physics in the *Physical Review* in 1957: among all the descriptions consistent with what has actually been measured, take the one with the largest entropy, which is the one that adds nothing else. The averaged description a patch holds is exactly that: the maximum-entropy state consistent with the questions it can put and the answers it has recorded, and every feature it lacks is a feature nothing on its side could have established.

## Sorting the mail

Imagine two routes a parcel could have taken before reaching your door. A tracking receipt tells you which route was actually taken. Whenever an observer writes a record that distinguishes two alternatives, the questions it can ask while keeping that record have a similar structure. Watch what the writing does to the collection of questions.

Take a complete list of exclusive alternatives, and take any question at all. Cut the question into the pieces that live inside each alternative, keep those, and delete every piece that straddles two of them. That operation is called **pinching**, a mail room: letters keep their contents, they go into labeled bins, and what is destroyed is every comparison that only made sense between two bins.

Pinching is what writing a record does. The usual name in physics for the process is decoherence. The name describes the deletion rather than explaining it. What comes out of the mail room is an algebra with a property the original did not have: every surviving question commutes with every alternative on the list. The record cannot be disturbed by anything else the observer can ask, which is the whole of what makes it a record. You can read it without changing it, it reads the same the second time, and a neighbor who reads it gets your answer.

The mail room has a second picture, and it is a theorem of the event-algebra paper, checked in Lean under the name "A coin for every answer." Take one fair coin for each possible answer of the question. Whenever an answer's coin comes up tails, flip the sign of that answer's part of the state. Average over all the coins, and what is left is exactly the pinched state. A single coin that flips every part at once changes nothing at all; the coins have to be separate. So an answer that was written down somewhere you cannot read leaves your description as if a hidden hand had kicked it at random, and nobody who holds only the state can tell the two apart.

The set of things in an algebra that commute with everything in it is the **center**. Something is in there whatever the algebra is. Take the table with ones down the diagonal and zeros in the corners, the operation that does nothing, multiply either magnet by it in either order, and the magnet comes back with its four entries where they were. Doing nothing commutes with everything. Records live in the center.

Everything in the center commutes with everything else in it, so the center is a commutative algebra. A commutative algebra of this kind has one shape available to it. Strip a table of its off-diagonal entries and what is left is a list of numbers, one for each alternative: a value attached to each way things could have turned out, which is a function on a set of outcomes. A classical description has that in it and nothing else. The reason the public world wears that shape is a theorem about multiplication rather than a story about what a measurement does to a particle.

Look at what an observer finds when it looks at its own center. Questions with definite answers. Answers that survive being read. Answers that survive being copied to a neighbor, and that come back the same. Order that never matters, because everything in the center commutes with everything. Which is a complete description of the world of tables and chairs and pointer readings, arriving as the commuting part of a structure that is not commuting, rather than as a separate reality sitting underneath.

The center is also the invariant part. Chapter five defined a symmetry as a change that leaves a named quantity alone, and said that a symmetry is the claim that part of your description was never physical. Chapter eleven built the record map, which takes the state of a network and returns the part that survives comparison. The center of an observer's algebra is what every internal change leaves alone. Symmetry, the record map, and the classicality of anything anybody can write down are one structure looked at three ways.

The relation between records and operators is sharper than a metaphor about shadows, and runs one way only. Upward, the records sit inside the operators perfectly: there is a map from records into questions that is faithful, that preserves sums and products and opposites, that lands region by region exactly inside each region's own algebra, and that gives every record the expectation value it had. Records are questions that commute with everything the observer can ask.

Downward there is no such map at all. A map that respected products would have to hand a single number to a whole block of questions that do not commute with each other, and no single number does that job, because the block contains pairs whose two orders of composition differ and a number multiplied by a number does not care about order. The best available downward map is an average. It preserves positivity and totals, it leaves records alone, and it fails to respect multiplication: there is an explicit projector in the block whose average of its square differs from the square of its average.

So the classical description is a subalgebra plus an average, the embedding is exact, and the average loses multiplication. There is no projection of the world onto the world of records. The reason is arithmetic rather than epistemology.

Condition on a record after it is written, which is the operation that makes records usable at all. The state you hold afterward is the one that gives that question probability one and keeps every compatible question's odds unchanged, which is the update rule Gerhart Lüders wrote down in 1951. Apply it twice and the second application does nothing. The operation is a retraction onto certainty: one step takes you into the set of states that agree with the reading, and further reading leaves you where you are. That is why a committed record is a stable classical fact inside a structure whose questions mostly refuse to commute. The consensus paper proves it for the records of an observer, checked in Lean, under the name "Records are read again with certainty."

Lüders's rule is also the only update of its kind. Picture a measuring device as several small machines working side by side, and ask the device for one thing: a state certain of the answer must come out exactly as it went in. Hand the machines such a state. Together they must return it whole, and since nothing they do can cancel, each must return it up to a factor, which leaves them nothing to do but cut away what was not certain. The [event-algebra paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/extra/machine_checked_finite_event_algebras.pdf) proves it, checked in Lean, under the name "Only one update leaves certain states alone." Three questions about light show the rule at work. Light polarized at 60 degrees answers plus to the question at 30 degrees three times in four. Ask the question at 0 degrees first, keep both of its answers, and the plus rate at 30 degrees falls to three in eight, with joint counts 3, 1, 3 and 9 in 16, the numbers Lüders's rule gives.

Whose state is it, then? The consensus paper answers with a proposition, proved, called "Expectations belong to observers, records to all." An observer's state is its bookkeeping of which records to expect next, built from the records it holds. An observer that keeps a finer record holds a finer state, and the coarser state is the average of the finer ones, each weighted by its odds. Two observers whose states agree on an algebra of questions they share are related by one unitary, a change of names that carries one description onto the other. Which record says what is shared by everybody who can compare. What each one expects next is its own. So nothing physical collapses when an expectation is updated. A clerk who reads a fresh page changes the forecast in its own ledger, and the page reads the same for everybody.

When Ada, the observer of chapter ten, reads a click, two forecasts change: hers at once, and her neighbor Bea's when the record of the click reaches Bea, carried by payments one contact per exchange. Nothing else has to change. Physicists call this the collapse of the wave function, and on the screen it is a forecast brought up to date. A forecast belongs to whoever holds the records behind it. In the sketch, on rings of six homes, Ada's own count of incoming payments discloses her next bit in 26 cases of 26, so a statement of odds has to name who holds which records when the forecast is made. Odds of records are also all that two descriptions of a world can differ in. If two descriptions give the same odds to every next record, given the records held and the settings chosen, they give the same odds to every outcome of every experiment, a proposition checked in Lean under the name "Records decide every experiment," and chapter thirty-six builds on it.

Which inverts the usual complaint about quantum mechanics. **Non-commutativity is what creates constraint.** If every question could be answered alongside every other, every observer's answers would be one row of an enormous spreadsheet, any two rows could be filled in independently, and nothing would connect what one observer holds to what another one holds. A world of that kind has no seams in it, nothing to reverse engineer, and no structure to find. The limits are the content.

## The observer, upgraded

Chapter three gave three items, arrived at by asking what the job requires and finding the cheapest object that does it: a bounded view, somewhere to write, and a reading that makes a difference. The third unpacks into three of its own, since a reading that makes a difference needs a way to update, a way to compare, and enough persistence to still be there at the next comparison. Those five become four objects. First, a local algebra of questions, which is the bounded view, bounded because the interface is. Second, a record algebra sitting in the center of that one, which is the somewhere to write, and centrality is what makes the writing stay put. Third, an interface that reads and updates the same way each time, so that comparison gives the same verdict on Tuesday as it gave on Monday. Fourth, enough checkpoint data to fix the odds on every question the observer can put next. The thermostat on the wall has all four: a question list one item long, a record of the setting, a comparison it performs identically every time, and a state that says what it will do next. The five-item version tells you what to look for on a bench. The four-object version can be handed to somebody else, because each of the four is a mathematical object with a name, and two observers can be asked whether they have the same one.

## An observer on a laptop

A definition can be checked by building the thing it defines and switching it on. Do that with the smallest world in the book, a teaching example with a rule of its own.

Take chapter nine's twelve observers, five seams each, and put two units of load among them. There are seventy-eight ways to place two units on twelve ports, and sixty-six of them have at most one unit on any port. The algebra of questions is everything that can be asked about those seventy-eight arrangements, questions about superpositions of them included. The record algebra is the six letters a repair writes: the coin, and whether a unit crossed forward, crossed back or stayed. The interface is chapter nine's repair, identical at every event. The checkpoint is the state together with the letters written so far. That is a complete observer, and it fits in a program a few hundred lines long.

Give it a job. It repairs the seam between ports zero and one and writes down what the repair did. Then it reads its own letter and chooses where to act next. If a unit left port zero for port one, it repairs the seam between ports zero and five. Otherwise it repairs the first seam again. Then it stops. It never looks at the loads. Everything it knows about its world is the letter it wrote at the first event.

Start it from each of the sixty-six arrangements with equal odds and its whole life fits on a page. Two coins at each of two events over sixty-six starts make 264 histories, and every one of them has probability exactly 1/264. The first letter reports no crossing with probability fourteen thirty-thirds for each coin, and a crossing with probability five sixty-sixths in each direction. Given the letter, the observer can forecast whether its second repair will send a unit forward, and the exact odds are zero, five fifty-sixths, zero and one half for the four letters. Scored by the average squared miss, that forecast comes in at 395/7392, against 140/2013 for the best forecast that knows only which seam was chosen. A record is worth what it lets you predict, and that difference is what this one is worth.

Then the part that matters. With the letter wired to the choice of seam, the average load left at port zero is 35/264. Cut the wire, or replace the choice by a coin with the same odds of picking each seam, and the average is one sixth, which is what a uniform world holds at any port. The difference is three eighty-eighths of a unit. Nothing produced it except an observer reading a letter it wrote itself and acting on it. Every number in this paragraph and the last is a fraction a reader can check by hand, by listing the sixty-six starts.

That observer is finished after two events. A continuing one carries on, and the **memory law** says what it keeps. It holds its most recent letters in a small working buffer, between one and eight of them. Each time the buffer is full, the oldest letter is handed out into the world as a durable trace, the way a page is torn off a notebook and filed. The filed pages and the buffer together are the whole history. The next seam is chosen from what the buffer holds, with a floor that keeps every one of the thirty seams in play: at least one choice in sixteen is spread evenly over all of them. Some attempts are holds, and a hold is written down as a crossing of zero, so an idle moment enters the record like any other.

Ask what the world settles into with this observer living in it. A uniform start does not stay uniform: after a couple of attempts some arrangements have gained odds and others lost them, because the observer acts on what it wrote. The world and the observer's latest letter settle together into one joint state, and that state, with the observer's full record attached, comes back unchanged after one more step of the whole observer. The settled world includes what the observer remembers about it.

That is a **static rule**: a rule for moving units, a rule for what each move writes, and a rule for what is kept and what is filed. None of them changes, ever. The repair law, which every native observer runs, has the same three parts: a payment, the debit and credit it writes, and the journal each observer keeps. Everything else in this book, space, clocks, fields, particles and the observers who read about them, is read off the records a static rule of that kind keeps.

## One generator

Chapter eighteen's screwdriver turned an eighth at a time and drove a screw the whole way into the wood, one small move repeated being what a smooth change is made of. Do the same to an algebra. A change that is reversible and that preserves the structure, meaning it respects sums, products and opposites, is the algebraic version of a rigid motion, and a continuous family of them, starting from the change that does nothing, is a flow: for every real number t, one such change, with the change at t plus s equal to doing the one at t and then the one at s.

On a full block of non-commuting questions, every flow of that kind is generated by a single time-independent quantity: one operator, fixed once at the start, whose repeated infinitesimal application produces every member of the family. Marshall Stone proved the correspondence in the *Annals of Mathematics* in 1932. The generator is what physics calls the Hamiltonian. Chapter eighteen's energy is that generator. A world with continuous reversible change in it has a Hamiltonian.

Ask how the family changes over a single instant rather than over a stretch and what comes back is the equation of motion: applied to the state it is the **Schrödinger equation**, applied to the questions it is Heisenberg's, the same statement written from opposite ends. That is the second of chapter one's three axioms, arriving here as a consequence of continuity and reversibility.

The flow fixes its generator to within one real number. Add a fixed amount to the Hamiltonian everywhere at once, which is to say add a multiple of the operation that does nothing, and that piece commutes with every question in the block and moves none of them, so the family of changes comes back exactly as it was. Two generators producing the same flow differ by that one amount and by nothing else. The gaps between the energies, the ratios of the gaps, the whole spectrum up to a rigid shift, all of it is pinned by the motion. Which is why a laboratory reads differences in energy. Balmer's four wavelengths are differences. The one number the flow does not fix cancels out of every one of them.

The mirror statement is stranger and it is about the records. Every change of a record algebra that preserves the structure is a permutation of the finitely many labels the records can take. There are finitely many such permutations. A continuous family of them that starts at the identity has nowhere to go, since it would have to jump, so it sits at the identity forever. A purely classical public record cannot flow continuously and reversibly at all.

Put those two together. The world of pointer readings has no continuous reversible dynamics of its own, in the exact sense that its only structure-preserving motions are discrete relabelings. Whatever flows is flowing in the part that refuses to commute. The records change by relabeling or they change not at all.

## A rule that fits every count

Max Born wrote the odds rule down in 1926, in a paper on collisions, putting it in the body of the text as the amplitude and correcting it to the square of the amplitude in a footnote. That footnote is the **Born rule**, one of the three axioms chapter one said quantum mechanics arrived with. Textbooks teach the squaring as a postulate.

Andrew Gleason derived it in 1957, in the *Journal of Mathematics and Mechanics*, from almost nothing: any assignment of numbers to yes-or-no questions that lands in the unit interval, gives the certain question one, and adds up across every complete list of exclusive alternatives is the trace against exactly one density matrix. The argument assumes no continuity anywhere and no shape whatever for the rule. There was one hole. Gleason's argument needs three dimensions or more, it fails at two, and two is where a spin lives. Paul Busch closed it in *Physical Review Letters* in 2003 by widening the questions to include blunt ones, which answer yes with a weight instead of sorting the world cleanly in two. The wider version covers every finite dimension including two. Cut a blunt answer into ten equal parts and each part carries a tenth of its weight, so a rule that adds also scales. A rule that adds and scales is linear, and a linear rule is one table of numbers. That table is the density matrix. In this theory Busch's step is checked in Lean for finite algebras, in the [paper on finite event algebras](https://github.com/FloatingPragma/observer-patch-holography/blob/main/extra/machine_checked_finite_event_algebras.pdf), and so is the rule that a flow on one block of questions has a single generator.

In the computer model of the repair law the odds of a click are set by hand: a detector mounted on a home writes each arrival as its click, and in the sketch the square rule is built into every detector. The runs check that instrument against the argument above. Slanted light meets a filter for horizontal and vertical, and the first click comes out horizontal with odds 9/25 and vertical with 16/25, which an argument of Busch's kind gives from the filter's calibration. A repeat of the same filter agrees every time. Ask "slanted?" after the horizontal-or-vertical question and the answer is yes only part of the time, where a card carried by the light and merely read by the filters would say yes every time ([Universes site](https://universes.floatingpragma.ai/#qubit-reader)). That is the middle magnet of Stern and Gerlach again.

The step from counts to the rule is a theorem as well, called "Weights from records alone" and checked in Lean in the same paper. A laboratory never sees a density matrix. It sees lamps that light, and it counts how often. Put two conditions on those counts. First, the same answer gets the same weight in every experiment it turns up in, whatever else that experiment asks. Second, any two answers that fit together can be read in one experiment, on two different lamps, so the experiments have a common refinement. Then there is exactly one state, and every frequency in every experiment is the trace of that state against the answer. The trace comes out of the counts. The same paper shows the second condition failing where you might least expect it. If every answer on the list is diagonal in one basis, which is what a pile of written records is, some answers that fit together are read in no experiment, and the records give a table of chances and nothing more. Records in one basis are not enough: the trace rule needs experiments whose answers do not all commute.

A theorem that short, reaching that far, invites doubt, since it appears to produce the whole of quantum probability from bookkeeping.

Consider a constructed table with eight settings, a pair of exclusive answers at each, and an expected frequency for each answer. The entries are chosen to fit a specified state; no instrument was run to produce them. Then go looking for another odds rule that fits the same table, with the trace formula given no privileges in the search.

One exists, and it is explicit. It reproduces every prescribed frequency exactly, as an identity between whole-number ratios rather than as a fit. Every question it scores lands between zero and one. The question with the certain answer gets one. A question and its opposite get numbers that add to one. And on every sum of exclusive questions that the table contains, it adds up correctly.

As a rule over all weighted questions, it belongs to no state. No density matrix reproduces all its assigned weights; matching the finite table does not fix the weights outside it.

Where it breaks is a pair of questions outside the table. Take the question this rule scores at 143/512, blunt enough that two copies of it side by side are again a legal question. Adding up demands that the pair score twice 143/512, so double it: 143/256. The rule scores the pair 35/64, which over the same denominator is 140/256. The gap is exactly three parts in two hundred and fifty-six. That single pair is enough to prove the rule belongs to nobody's state.

That locates the boundary. Additivity restricted to the sums in the table amounts to nothing more than the numbers in each setting adding to one. A demand that weak leaves the fake alive. The work is done by requiring the adding-up to hold for every compatible sum of weighted questions, including those outside the table. Impose that, and the same prescribed frequencies leave exactly one state standing, without a continuity assumption and without any appeal to long runs.

So a finite table of counts never selects the probability rule by itself. What selects it is the demand behind the theorem: a question carries the same weight whichever setting it is asked in, and compatible alternatives add, every one of them, inside the table or outside it. For an observer that demand is the overlap rule applied to questions, two procedures that ask the same question owing it the same answer. A finite list of experiments realizes only finitely many answers, so it lies outside the second condition of "Weights from records alone," and the fake rule shows what can live there. Every run of a computer is a finite list of that kind, so a run can test the rule's numbers, and only the theorem selects the rule.

## Constraint

The commutator says how badly two questions refuse to be asked together, and the uncertainty relation prices that refusal in meters and kilograms and seconds. Questions that refuse nothing collect in the center. What collects there is the world of tables and pointer readings. Once the refusals hold across every context at once, the odds have one form available to them. It is the trace formula.

An observer holding an algebra of questions and a state has, in that pair, everything there is to have. Constraint is the part of the pair a commuting world could not supply, and constraint is what makes an undocumented machine readable from a seat inside it.

Constraint has a size. Put two observers far enough apart that no signal can cross between them while they work, hand each of them a pair of questions that do not commute, and compare the two sets of answers afterward. The agreement runs past anything a sealed envelope of instructions could have produced, and then it stops. Where it stops is one fixed number, 2.8284. No apparatus anybody has built has ever gone past it.
