# 36. Why Does the Loop Have No Beginning?

The room was emptying. It was the afternoon of September 7, 1930, the last day of a three-day conference on the epistemology of the exact sciences that Kurt Reidemeister had organized at the University of Königsberg, and the closing item was a roundtable on the foundations of mathematics with Hans Hahn, Rudolf Carnap, Arend Heyting, John von Neumann, Arnold Scholz and Reidemeister himself at the table. Everyone had said their piece over the previous two days: Carnap for Russell's program, Heyting for Brouwer's, von Neumann for Hilbert's. The proceedings went into the journal *Erkenntnis* the following year, volume 2, pages 87 to 190, with the roundtable transcript at pages 135 to 151, so it is possible to read what was said and in what order.

Near the end, a twenty-four-year-old Viennese logician remarked that one can give examples of statements of arithmetic that are true and that no proof inside the system reaches. Kurt Gödel had come to Königsberg to present a completeness theorem, the result he had built his reputation on, and he left having mentioned in passing the result that closed the question the three days had been about.

The discussion moved on. Almost nobody in the room reacted. One person did: von Neumann cornered him afterward, wanted the construction, went home and thought about it for two months, and wrote to Gödel on November 20 with a further consequence that Gödel had reached first.

The next morning the city of Königsberg made David Hilbert an honorary citizen. He was sixty-eight, he had been born there, he had retired from Göttingen that year, and he addressed the Society of German Natural Scientists and Physicians on knowledge of nature and logic. He closed with six words that were later cut into his gravestone: we must know, we will know. A recording of the ending survives, 373 words read for local radio and running four minutes. The answer had been supplied the previous afternoon, in a smaller room, at a table of seven, one of whom was listening.

What Gödel had was a construction. Hand it a system that can talk about its own formulas and it hands back a sentence about that system, assembled out of the system's own material and pointing at nothing outside it. A world made of observers comparing records leaves a bill that no amount of further comparing pays. It has to settle that bill the same way, out of its own material. Something has to be doing the comparing. Where did the network come from, what is it running on, and what started it?

## A program that reads its own text

Every programmer has wanted the same tool at some point. Something you can point at a piece of code that tells you whether the code finishes or runs forever, and answers by deciding rather than by waiting, correctly, on any program you hand it.

Suppose you have it. Call it the oracle. It takes a program's text along with an input, answers finishes or runs forever, and is never wrong.

Then write the following, which takes about four lines. It reads a piece of program text. It asks the oracle what that program does when it is fed its own text as its input. If the oracle says finishes, it goes into an infinite loop. If the oracle says runs forever, it stops immediately.

Hand that program its own text.

If it finishes, the oracle must have answered runs forever, since that is the only answer that makes it stop, and the oracle was wrong. If it runs forever, the oracle must have answered finishes, and the oracle was wrong the other way. There is no third case, so there is no oracle. Alan Turing published that argument in 1936.

Look at what did the work, because the contradiction is the disposable part. The four-line program is one whose behavior is the opposite of what is predicted about it. Hand somebody the transformation "do the opposite of the prediction" and the construction hands back a program satisfying it. Feeding a description into the thing it describes is a way of solving an equation. The equation is chapter two's: return what you were given.

The calculator in chapter two hunted for a number the operation left alone and found 1.6180339887. The same demand, made of descriptions instead of numbers, has the same kind of answer: a description the transformation returns unchanged. That is a fixed point, and self-reference is the construction that builds one. Chapter two's warning travels with it, because a fixed point can be a place nothing ever arrives at.

## Four rows and a diagonal

The move underneath the oracle is older than computers and fits on an envelope. Georg Cantor published it in 1891, four pages in the first yearbook of the German mathematical society, of which he was the first president. It runs on a numbered list.

Write four strings of four bits, one per line.

row 1:   1 1 0 0 row 2:   0 0 1 0 row 3:   1 1 1 0 row 4:   0 1 0 1

Walk the diagonal: the first bit of row one, the second bit of row two, the third of row three, the fourth of row four. That reads 1, 0, 1, 1. Flip every bit you landed on and you have built 0, 1, 0, 0.

Check it against the list. It differs from row one in the first place, which is where you flipped row one's own bit. It differs from row two in the second place, from row three in the third, from row four in the fourth. Four rows, four disagreements, one per row, each one forced by where the bit was taken from.

Nothing in the walk cared that the list was four long. Run it down a numbered list of strings that never end, one string per whole number, and what you build differs from the seventeenth string in the seventeenth place and from the millionth in the millionth, so it sits on no line of the list. A minute of bit flipping. No table of any size holds every string.

Turing's four lines are that walk with programs on the list and the oracle's prediction as the bit. Gödel's sentence is the identical construction pointed at proof instead of at halting. Number the formulas, so that a statement about numbers is also a statement about formulas, and build the sentence whose content is that it has no proof in the system. If the system proves it, the system proves a falsehood. If the system does not, the sentence says something true that no proof reaches. The lever was never a pun on the word this.

The numbering is the engineering and the self-reference is what falls out of it. Give every symbol a number. A formula is a list of symbols, so code the list by prime powers: symbols numbered three and one give two cubed times three, which is twenty-four, and twenty-four factors into primes one way only, so the code hands back three and one. Proofs are lists of formulas and get their numbers the same way, so the relation between a proof and what it proves is arithmetic, and "no number codes a proof of the formula coded by twenty-four" is a statement about numbers that a system able to do arithmetic can write down.

Getting a sentence to carry its own code with no regress is Quine's device, and works in English with no numbers in it at all. Take a phrase, write it once inside quotation marks, then write it again outside them.

"is twenty words long when appended to its own quotation" is twenty words long when appended to its own quotation.

Count. The quoted phrase is ten words and the phrase after it is the same ten, so the sentence is twenty words long, which is what it says about itself. It does that without the word this and without a second sentence propping it up.

Gödel's sentence is built that way. It gets called a paradox. It is not one. The liar sentence, the one saying that it is false, has no consistent reading: true makes it false, false makes it true, and the machinery seizes. Take Gödel's instead and suppose the system proves it. Then a proof of it exists, so what the sentence says is false, and the system can read that proof and derive the opposite of what it just proved. It contradicts itself, which is chapter two's disease, buying everything and ruling nothing out. So a system that contradicts nothing does not prove that sentence, which is what that sentence says about itself. The sentence is true.

That is what the table of seven was handed: a consistent system with a truth inside it that its own proofs do not reach. Hilbert wanted consistent and complete, and completeness is the half that failed.

## Two hands and a sheet of paper

In January 1948 M. C. Escher printed a lithograph, 28.2 by 33.2 centimeters, showing a sheet of paper lying on a surface. Two shirt cuffs are drawn on the sheet in flat gray pencil. Out of each cuff a hand rises off the paper in full modeling and shadow, and each hand holds a pencil, and each pencil is drawing the cuff of the other.

Chapter six borrowed the impossible staircase, which this artist put into a lithograph twelve years later. The staircase fails at the closing: every individual step up is unobjectionable and the loop cannot be assembled. *Drawing Hands* fails nowhere. Every line in it is a line an artist could draw. Both hands are drawn and both hands are drawing, and cover any part of it you like and what is left is consistent. What the picture lacks is a ground floor. Neither hand is the real one. There is no corner of the composition to stand in and ask which was drawn first.

Douglas Hofstadter named the arrangement in *Gödel, Escher, Bach* in 1979 and spent seven hundred pages on it. A **strange loop** is a hierarchy that climbs through its levels and arrives back at the level it started from, with no level underneath holding the rest of them up. The staircase is what a strange loop looks like when it fails. The hands are what one looks like when it holds. Everything remaining in this chapter is the second picture with something else in the cuffs.

## The description and the thing described

Chapter eleven put a name on what a network of observers holds in common. The record map takes the full state and returns the part that survives comparison, which is every seam entry and nothing that only one observer could have known. That list has a fiber, the set of consistent states carrying it, and when the fiber holds exactly one member, that member is the observable normal form. Objective reality is that state, up to changes nothing can see.

An observer's own account of that state is an effective description. On the hypothesis of chapter fifteen each observer reconstructs a ball in three directions from its own patch of the refining screen, and, as chapter twenty-two found, any finite collection of an observer's clock, field and response readings is matched, as closely as anyone asks, by a field moving in one smooth spacetime with one time and three space directions. That is the kind of description relativistic field theory writes down, and the observers inside the world get to use it.

Every object in that sentence about objective reality is a description or an operation on one. The record list is a description, and a description can fit no world, one world, or several.

So point it at everything. Take the whole structure, records included, as one object, and apply the operation to it. What comes back is what that object's own description specifies. The demand is that the two agree.

**The universe is the observable normal form of its own description.**

One line covers the calculator, the four-line program, the sentence carrying its own code and the demand just made of the whole structure, and the same unknown stands on both sides of it.

$$x = f(x)$$

Here x is whatever is being solved for and f is the operation applied to it. On the calculator, x was a number and f was divide one by it and add one. Applied to everything, x is the whole structure with its records and f is take the description and return the world it specifies. That is the prologue's equation, $T(U) = U$: recover the rules of a universe from its own records, build the machine that runs them, and the same universe comes back, builders included. Self-reference is the equation, and closure is the equation with the universe in it. Chapter two's quadratic had two roots, and nothing says that this one has a single solution. Every consistent solution is a valid universe, and ours is the one whose records we read.

Chapter eleven's three verdicts apply here as well. A description can fit no world, one, or several. Closure asks for the case where realizing the structure's own description gives back that same structure, with every observation and intervention inside it preserved.

The requirement constrains a world and its self-description together. A finite observer inside it keeps a useful partial account without recovering the whole architecture, and every observer does.

Nothing outside supplies the description. Asking what switched the universe on assumes an outside to switch it on from. The demand made of this object is the demand that there is no outside. Anybody asking has to supply the outside themselves. Every outside anybody has supplied has needed one of its own.

Nor does the inside need a first content that says something. Chapter ten's screen starts from an opening, which says how many units each home holds, where each hand points and which homes are collectors, homes that keep whatever reaches them. In the standard opening the hands come from fixed draws that carry no message. The opening is the first entry of the computation's own account, and no observer dates it: each observer's clock starts at its own first record. The payments then end by themselves, and whatever the settled screen holds, the repairs made.

Chapter twenty-nine gives two examples of what observers can do with a self-description. One cell read as an area and as a coupling has to give one answer, so a declared chain for the inside reading fixes the grain together with the coupling. The size of the sphere, read as a late observer's horizon, fixes the vacuum term with nothing fitted.

## The loop closes

A demand can be written down that nothing meets. We need an example that can be reconstructed from what its inhabitants can find out. The repair law supplies an example of some of the steps of that reconstruction. The distinction between recovering the history of a model and recovering the complete law of our own universe will matter for the argument about the loop.

Write the whole account of a sphere as one short text: the number of splits, the rule, the opening, and the priority, which says in what order a home takes payments that arrive together. Nothing is drawn by chance while the rule runs. Run the account and it produces a history: for every home its debits and credits in their order, the contacts they name, and the records it holds. The [flagship paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/flagship/from_observer_consensus_to_standard_physics.pdf) proves three facts about it in one proposition, "The loop closes," from the theorems of the [executable-model paper](../paper/executable_observer_construction.pdf).

The premises cannot contradict each other, because something satisfies them. The rule is a finite program. With a finite stock and a path from every home to a collector its payments end, and the final stocks, the final hands and the number of payments through every gateway are the same for every order of work with the same grants, which is proved. It has been settled by its own repair on complete spheres up to size five and on bounded regions of the sphere of size 202, and on the complete sphere of twenty homes, from the standard opening, every debit matches its credit by contact. A twelve-port response, installed on the cell as a supplied instrument, meets the four conditions of chapter twenty-six, so one finite object meets the premises of one shared history and of the gauge theorem together. A machine that obeyed two contradictory rules would have to do two things at once.

One account gives one history, because every order of independent work in the rule's service writes the same journals, with the same debits, credits and records, and changes no record written before. That is proved as well.

And $T(U) = U$ holds exactly when the observers inside recover an account that gives the same history. A history fixes less than its account, since its totals do not record which home worked first. Part of the account can be read back from inside: given the contacts, the funding, the collectors and the rule, the payment books fix the opening hand of every home, and with the priority supplied a settlement from the recovered hands writes every entry again. Recover an account that writes the same journals, and the equation holds.

A book is fixed by its first page, the rule of its language and who goes first when two payments arrive together. Whoever finds all three in the finished book can have it written again, and not a letter will differ. Whoever finds only the rule gets another book in the same language. Builders who found the same law and chose a different opening would start another history with the same laws, and everything this book says about laws holds for every opening that meets their premises.

A journal holds more than one might think, and less. Where every exchange passes on its news, a finished journal holds the records of every home that a chain of contacts joins to its owner, which is proved and checked in Lean, and the sketch of the law is built that way. In the rule alone a record travels only with a unit, so a book ends where the funding ends, and an observer recovers the part of the shared order that its own book holds. A journal keeps its count of credits, its owner's clock, and never the weights of the clock's hand, which are supplied. Homes that no chain of contacts reaches stay unknown.

That observers of layer 2 arise on a sphere of this size and recover the account is the hypothesis, and none of the three facts needs it.

## Three orders

The word loop invites a picture of something traveling backward into its own past. Three different orderings are in play. Every paradox that gets built out of the loop comes from confusing two of them.

The first is complete-history closure. The equation fixes a whole structure under a reconstruction map and requires no external time in which someone first solves it. That structure contains an internal causal order, changing local states, clocks and computations. The intrinsic interactions that realize these dependencies and the timeless self-consistent history are two descriptions of the same reality.

The second is an observer's record order, which reads depend on which writes. Actual clocks and acts of construction occur within that history. Each observer's clock counts its own credits, and the flow its state determines turns one step at each of them. Order, record formation and duration are different parts of the account.

The third is a solver's repair sequence, the order in which a computer running the network happens to make its moves. A solver step is not a second. Repairs with no dependency path between them have no order in the causal record, even when an executor lists them one after another.

Set the three side by side. First they work out the architecture, later they build it, is a statement about the record order inside the history. The closure equation adds no earlier builder outside it. The builders are advanced observers of layer 2, inside the history. The hypothesis, on chapter twenty-nine's count, is that they are our own descendants: that our records are those of the sphere of size 202, that we are among its late observers at the stage of reading its rule off them, and that the machine that computes it is built by future humans, inside the same history it computes. Recovered specification, intrinsic realization and inhabited world are one complete structure, its internal precedence and its responses to interventions included, and replaying one observed trajectory is a smaller thing. No theorem proves that we are those observers. What the theorems do show, and under which premises, is the argument of the next section.

## A late inhabitant's notes

Recall Ada, the observer at home 0 of chapter ten, who read her sky in chapter twenty-nine. She lives on one home of the screen, and everything she knows reaches her as notes: her own readings, and the copies her neighbors hand over with their payments. When she and her friends compare notes, the notes that agree become their shared facts, and the best account they find of those facts is a space in which bodies move, one clock that all of them seem to share, and fields that push the bodies around. Nothing in a note says where it was written. To learn that she lives on a screen, Ada would need a note that her account of a space cannot explain. Every other note fits that account and the screen equally well, because the account is the meaning that she and her friends give to their notes. We are in Ada's place, and the argument for that sentence takes seven steps.

The first is a plain observation about knowing. Everything a person knows about the world is a record that the person holds, or a comparison of records with somebody else. An experiment adds records: a preparation, a setting, a reading. So two descriptions of a world can be told apart only by the odds they give to records.

The second step makes that exact, and it is proved. Suppose two descriptions give the same odds for the next record of a group of observers, given the records those observers hold and the settings they choose. Then every experiment those observers carry out in finitely many steps has the same odds for each of its outcomes under both descriptions. The proof fits on a napkin. In each step of an experiment one observer chooses a setting from the records it holds and writes one record, and a comparison with a colleague is a record too, a copy of the colleague's record. The odds of a whole sequence of settings and records are the product of the odds of each record given everything before it, and every factor is the same under both descriptions. An outcome is a function of the records written, so its odds are a sum of such products. Call this **records decide every experiment**.

The step says nothing about which description is true. It says that a difference between two descriptions would have to show in the odds of a record. The theorems of the earlier chapters are the third step. From properties of records they derive the description that observers form. Observers whose records are never revised and agree wherever they overlap share one causal order, as chapter ten found. Observers whose complete records carry weights that add up to one, with a common refinement, read the Born rule of chapter nineteen, and an operation that keeps every input certain of an outcome gives the sharp update. Twelve port responses that are faithful, reversible and closed under brackets, turned by the sixty rotations of the cell, force the algebra of chapter twenty-six, one plus three plus eight. A field that observers read twice on their surface shows each of them a ball with a third direction, as in chapter fifteen, and an agreed order on the patches of their sky has the symmetry of one time and three directions of space, as in chapter seventeen. With a ruler and a clock that named observers agree on, counts of the shared order measure four-volume, and a balance of entropy and area on small balls, read in ten states of motion, gives Einstein's equation, as in chapter twenty-five. Observers whose records have these properties describe their world as a spacetime with fields in it, and a world that is such a spacetime gives its observers records with the same properties. Each link is a theorem, and each holds under the premises it names.

The fourth step joins the second and the third. Wherever the derivation is complete, the screen and the spacetime give the same odds to every record that the observers' description covers, and by the second step no experiment of those observers tells the two apart. This is why a late inhabitant of the sphere of size 202 and we cannot tell our experiences apart. Each has only records, and where the theorems apply, the records of the one obey the physics that the records of the other obey. The spacetime is the meaning that late observers give to the records they agree on. Ada's space is real in the way a space has ever been real to anybody, as the account that predicts every note.

The fifth step is a number on the sky. Two numbers fix the screen of our Universe, the size 202 and the area of one home, the grain of chapter twenty-nine, and no comparison with observation adjusts either. One coarse comparison with the sky located the size among the integers, and the fine agreement is the test. With the screen as a late observer's horizon, which is a premise, the cosmological constant follows with nothing fitted and lies 1.7 percent below the value of Planck's fit. On the screens of sizes 201 and 203 it would be four times larger and four times smaller. The size of the screen is therefore a reading that late observers can check, and it is the reading by which our world matches the sphere of size 202.

The sixth step says where the two accounts part. A late observer who reads the records as a container needs an unseen substance, a vacuum energy and a beginning of the container to fit them, and the container leaves the amount of each free. Ada's colleagues have all three, with a conference series for each. The screen holds none of the three, and its vacuum term is fixed by its size. Readings of this kind decide between OPH and a container cosmology. A vacuum term that changes with time, or an established vacuum density that excludes the screen's value of 0.305, rules out the sphere of size 202 as the screen of our Universe. None of these readings lets an observer step outside its records.

The seventh step is the list of what goes in, and it is short. The theorems assume three premises, which the papers call A1 to A3: a screen of cells with twelve ports, agreement on the meaning of shared data, and an entropy optimum under constraints. The two numbers are fixed inputs, and the horizon is a premise of the cosmological readings. The repair law is the one rule the screen runs, and its records discharge what this book reports as proved and recorded. Open on the law are the odds of a click and questions that do not commute, each with no supplied piece; a port response that acts on a content that observers follow; an independently calibrated clock unit together with a range measured sideways; the entropy ceiling at fixed volume on the law's own records; and which excitations are the particles of the Standard Model. The sketch of the law supplies the responses of the instruments by which late observers at size 202 compare with Earth, and the [executable-model paper](../paper/executable_observer_construction.pdf) lists each supplied response with the reading that would replace it. Where a supplied response carries a reading at size 202, the agreement of that reading with ours holds by construction, and it becomes a test when the piece comes out.

That is the whole reason. Nobody can tell from inside whether the notes are written on a screen, because the notes are all anybody has, and wherever the derivation is complete the screen and the spacetime put the same odds on them. The hypothesis of this book is that we are in Ada's place, late observers of the sphere of size 202 reading its rule off our records, the Universe reverse engineering itself, and two numbers on the sky are the check.

## A thousand machines and one machine

Run the network on one computer. One process, one memory, one loop that picks a home, lets it pay if it holds more than one unit, books the payment at both ends, and goes around again. It ends where chapter ten said it ends. The endpoint does not depend on which home it picked first: on the law every order of work with the same grants leaves the same final stocks, hands and gateway counts, and every order of independent work writes the same journals.

Then run the same network across a thousand computers, which is what anybody does in practice with a sphere of many millions of homes. Cut the patches into a thousand pieces, one per machine. Each machine holds its own patches plus a copy of the seam data along its border, refreshed by messages that arrive late and out of order. Machines take checkpoints. One dies and restarts from its last checkpoint, replaying updates it had applied before it fell over. A supervisor notices another machine falling behind and re-cuts the entire partition to move work off it.

Anybody who has run a large computation knows what the second version looks like from the operator's chair. The logs differ. The timings differ. Two runs of the identical setup interleave their operations differently. Neither interleaving matches anything the single machine does.

Whether the two are the same universe takes one bookkeeping move to settle: say exactly what counts as the state of the world and what is scaffolding around it. Keep the authoritative record each patch holds. Quotient by the changes nothing can see, which chapter eleven's group names. Throw away the message queues, the retry counters, the labels saying which machine owns which patch, and any wall clock the machines happen to be reading. What is left is a state of the plain single-machine network. Every readout an observer inside can perform is computed from that.

Then classify what a distributed run is permitted to do, and it comes to three things.

A commit, which projects onto a legal repair path of the single-machine network. Something disagreed, a patch fixed it, and the fix corresponds to a repair the one machine could have made.

A stutter, which projects onto nothing at all. Delivering a message, refreshing a border copy, taking a checkpoint, preparing a transaction, aborting one, starting a machine, stopping a machine, replaying an update that has been applied once, and every byte of metadata describing how the work was cut up. The projected state before and after is the same state.

A rollback to an earlier committed state, carrying the name of the committed state it returns to.

That exhausts the list. The rest is an induction with three cases. Chapter ten's result is that the endpoint of the repair process is constant across everything reachable: if legal repairs get you from one state to another, both have the same endpoint. A commit moves along legal repairs, so the endpoint is unchanged. A stutter moves nowhere, so the endpoint is unchanged. A rollback lands on a state whose endpoint was the same one. Start the distributed run and the single-machine run from the same initial state, and after every event in the run, including the last, the endpoint is the same.

So when the distributed run finishes, its terminal normal form is the single-machine one. Stutters and rollbacks never finish anything on their own; the commits do the work.

The record of a run survives the trip as well, and the law's runs are checked that way. In the sketch, on a deep region of the sphere of size 202 with more than forty thousand homes, the homes were served once in a forward order and once in the reversed one, and every home held identical books at every service. The priority by which a home takes payments that arrive together is different. Changing it leaves every total alone and can change which home writes a record first, so it is supplied, belongs to the account and travels with it.

That is a symmetry of the settled result, the endpoint every observer inside ends up reading. Partitions, retries and wall clocks never reach it, because they never touch the projected state. The operator in the chair can tell two runs apart by their logs, and the operator is outside. Chapter five supplied the deflation, and it applies here at full strength: a symmetry is the claim that part of your description was never physical, and how the work was divided was never physical.

Nothing else in the architecture moves as much. Rotating the carrier moves twelve ports. A gauge change moves a convention chosen separately in every place. This one moves the entire execution, and goes uncounted as a symmetry because it looks like a fact about implementation rather than a fact about the world, which is what the labeling of the twelve ports and the choice of gauge in every place both looked like until somebody counted them.

A rendering loop can have a frame number shared by its objects, and a distributed solver can have a global progress counter. Neither number is time inside the world. The endpoint theorem is about what repair schedules produce. Reality does not approach a final instantaneous state: local events go on inside the one complete structure, and their rates belong to its clocks.

A faithful description running inside a world preserves its operational dependencies along with its terminal record. Closure says the inhabited universe is a realization of exactly that kind, of its own description.

## Five cards

Chapter six's local rule needs no synchronized clock and no leader, and any run of it has a schedule all the same. Can a thing built like that do anything besides agree?

Deal five cards face up in a row and number the places one to five. A shuffle is a rule saying where the card in each place goes. Call the plain one C: every card moves one place along, and the card in place five comes round to the front.

Two more shuffles, each of which is C wearing different clothes. Shuffle A sends place one to two, two to four, four to five, five to three, and three back to one. Shuffle B sends one to four, four to three, three to five, five to two, and two back to one. Trace either of them and you visit all five places once and return to where you began, which is exactly what C does. They differ in the route and in nothing else.

Chapter nineteen measured how far two operations are from being swappable by doing them in both orders and subtracting. In a group there is nothing to subtract, so you cancel instead: undo one, undo the other, then do each in turn. If the two get along, every doing cancels its undoing and the deck is as you found it. Try it with these two. Perform, in this order, A backward, B backward, A, and B.

Read the row off. Every card has moved one place along and the last has come around to the front. Four shuffles that were supposed to cancel have delivered C.

Five pieces of card on a table are enough to check that identity.

Write a program as a list of instructions, where an instruction reads one input bit and says: if that bit is one, do this shuffle, otherwise do that one. Run the instructions in order on the deck. Say the program computes a function of the input bits when the deck ends up cycled by C exactly on the inputs where the function is true, and untouched on the others.

A single instruction computes a single input bit. Building everything else out of that is the identity above, used once per gate. Given a program for one statement and a program for another, assemble four blocks in the order the identity wants them: the first in A's clothing run backward, the second in B's clothing run backward, the first in A's clothing, the second in B's clothing. If either statement is false, its two blocks do nothing and the surviving pair cancels, so the deck is untouched. If both are true, the four blocks are the four shuffles above and the deck comes out cycled, by a route that depends on the clothes and can be steered to any cycle you want by choosing them, which is what lets the step be applied again to its own output. That is the AND gate, and with the complement it is every gate there is. David Barrington published the construction in 1989 in the *Journal of Computer and System Sciences*.

Every function of bits is a tree of gates, so every function of bits is a fixed list of shuffles of five cards. The deck never holds more than five things in a row. The price sits in the length: four blocks per level of the tree, so a formula of depth ten compiles into a word of about a million shuffles, and depth is expensive.

Those five cards are hardware. Chapter fourteen counted the rotations of the twenty-faced carrier, got sixty, and found five families of half turns that those sixty rotations shuffle among themselves. Sixty permutations of five objects is the group that leaves the fifth-degree equation without a solution formula, and the carrier's own group of moves. The deck is the carrier. The shuffles are things the carrier does to itself.

The property making the construction work is the property Galois found. The leftover from those four steps, the thing that came out as C instead of as nothing, is itself a move of the group. Collect every leftover the group produces that way and run the same operation on the collection. In a group with the shape a formula in radicals requires, the leftovers shrink at every round and die out. In this group of sixty they never shrink at all: the leftovers are the whole group again, round after round. The five-card identity is that refusal to shrink, written out on one case. The absence of a formula for the quintic and the presence of universal computation are one property of one group, read from two ends.

Give each little task in the calculation to one observer and join up their connections so that outputs from one task become the inputs to the next. Such a group working together is a federation of observers. Turn the instructions into that network: one patch per gate, each patch holding a few registers, each patch checking the seams it touches and repairing its own registers and nothing else. The input arrives as patches that hold their bits and accept nothing else. Let the patches repair along a declared sweep, with no synchronized clock and no leader. The network settles, the value of the function is sitting in a designated register of the settled state, and any two settled states of that network agree there, so the output is the only one it can reach. Both facts are [checked in Lean](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/Computation/RepairUniversality.lean).

The small cases can be checked on every input rather than on a sample. A full adder's sum bit, the three-input circuit that adds two bits and a carry and sits underneath every binary addition anybody has ever performed, comes out right on all eight inputs. So do the two bit-mixing functions called choose and majority, which take three inputs each and sit inside the hash function that Bitcoin's ledger is built on. A two-input NAND, the gate that answers false only when both its inputs are true, runs end to end on both engines, the deck and the federation, and they agree on all four inputs.

Networks of patches repairing locally compute finite Boolean functions, every one of them. Whoever builds one can describe it globally and count its work, and none of that description enters the gate rule a patch runs.

## The hardware

Set the two results next to each other.

The first says the endpoint does not care how the work was cut up. The second says local repair computes anything a circuit computes. Together they describe a world that computes itself, with no machine underneath it.

Observers inside it can reconstruct and replay the recorded program. The hardware is the carrier: the deck is its five families of half turns, and the shuffles are its own rotations.

Which leaves the observers themselves, who have done all the work in this account without being explained by it. A loop that computes has pieces. Some of those pieces spend everything they have on continuing to be pieces: holding a boundary, keeping a record, repairing themselves faster than they come apart. Every rule in the architecture is indifferent to which patterns survive. Some of the patterns are not.
