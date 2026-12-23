import ObserverPatchHolography.CoreAxioms

/-! The executable cell, in native numbering. Verify the literals against the
Python implementation with test_cell.py. All finite checks use kernel reduction. -/

namespace Fold.Cell
open OPH.CoreAxioms
open OPH.PortFrameGram (adj antipode)

set_option maxRecDepth 8192
set_option maxHeartbeats 4000000

abbrev Port := Fin 12

def label : Port → Port := ![0, 1, 10, 11, 9, 3, 8, 2, 5, 7, 4, 6]
def unlabel : Port → Port := ![0, 1, 7, 5, 10, 8, 11, 9, 6, 4, 2, 3]
def opposite : Port → Port := ![3, 2, 1, 0, 7, 6, 5, 4, 11, 10, 9, 8]

def relabel : Port ≃ Port where
  toFun := label
  invFun := unlabel
  left_inv := by change ∀ i : Port, unlabel (label i) = i; decide
  right_inv := by change ∀ i : Port, label (unlabel i) = i; decide

def seams : List (Port × Port) :=
  [(0, 1), (0, 5), (0, 7), (0, 10), (0, 11), (1, 5), (1, 7), (1, 8), (1, 9), (2, 3),
   (2, 4), (2, 6), (2, 10), (2, 11), (3, 4), (3, 6), (3, 8), (3, 9), (4, 5), (4, 9),
   (4, 11), (5, 9), (5, 11), (6, 7), (6, 8), (6, 10), (7, 8), (7, 10), (8, 9), (10, 11)]

def faces : List (Port × Port × Port) :=
  [(0, 1, 7), (0, 5, 1), (0, 7, 10), (0, 11, 5), (0, 10, 11),
   (1, 8, 7), (1, 5, 9), (1, 9, 8), (7, 6, 10), (7, 8, 6),
   (5, 11, 4), (5, 4, 9), (10, 2, 11), (10, 6, 2), (8, 9, 3),
   (8, 3, 6), (11, 2, 4), (9, 4, 3), (6, 3, 2), (4, 2, 3)]

def rings : Port → Fin 5 → Port :=
  ![![1, 7, 10, 11, 5], ![0, 5, 9, 8, 7], ![3, 4, 11, 10, 6],
    ![2, 6, 8, 9, 4], ![2, 3, 9, 5, 11], ![0, 11, 4, 9, 1],
    ![2, 10, 7, 8, 3], ![0, 1, 8, 6, 10], ![1, 9, 3, 6, 7],
    ![1, 5, 4, 3, 8], ![0, 7, 6, 2, 11], ![0, 10, 2, 4, 5]]

def adjacent (i j : Port) : Bool := seams.contains (i,j) || seams.contains (j,i)

theorem exact_edges : ∀ i j : Port, adjacent i j = adj (label i) (label j) := by decide

theorem exact_faces :
    faces.map (fun f => (label f.1, label f.2.1, label f.2.2)) = orientedFaces := by decide

def packet : BoundaryPacket Port where
  adjacent := adjacent
  oriented := faces
  relabel := relabel
  adjacent_iff := exact_edges
  oriented_matches := List.Perm.of_eq exact_faces

theorem inventory : seams.length = 30 ∧ seams.Nodup ∧ faces.length = 20 := by decide

theorem poles : ∀ i : Port, label (opposite i) = antipode (label i) := by decide

theorem exact_neighbors : ∀ i j : Port,
    adjacent i j = true ↔ ∃ k : Fin 5, rings i k = j := by decide

theorem no_repeated_neighbor : ∀ (i : Port) (k l : Fin 5),
    rings i k = rings i l → k = l := by decide

/-- Cyclic shifts alone. Reflections are excluded. -/
def directed := faces.flatMap (fun f =>
  [f, (f.2.1, f.2.2, f.1), (f.2.2, f.1, f.2.1)])

/-- Include the closing step from position four to zero. -/
theorem ring_orientation : ∀ (i : Port) (k : Fin 5),
    (i, rings i k, rings i (k + 1)) ∈ directed := by decide

#print axioms packet
#print axioms inventory
#print axioms poles
#print axioms exact_neighbors
#print axioms no_repeated_neighbor
#print axioms ring_orientation

end Fold.Cell
