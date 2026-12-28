import Statement

namespace Delay
variable {V T : Type}

/-- External theorem, Poincaré–Miranda with weak inward signs on a box. -/
def PoincareMiranda (s : Space V) : Prop :=
  ∀ n (l h : V) (f : State V n → State V n), s.le l h → s.continuousOn n f l h →
    (∀ y, Box s l h y → ∀ i,
      (y i = l → s.le (s.mark 0) (f y i)) ∧ (y i = h → s.le (f y i) (s.mark 0))) →
    ∃ y, Box s l h y ∧ ∀ i, f y i = s.mark 0

-- Codes 0 and 1 distinguish the two ordinary polarities. The mixed suffix
-- uses 2 for its predecessor, 3 and 4 for path rows and 5 and 6 for sources.
def kind (k : Test) (i : Fin (dim k)) : Nat :=
  if k.mixed && decide (k.stages ≤ i.val + 3) then i.val + 5 - k.stages
  else i.val % 2

theorem kind_lt (k : Test) (i : Fin (dim k)) : kind k i < dcRows.length := by
  have := i.isLt
  unfold dim at this
  rw [show dcRows.length = 7 by decide]
  unfold kind
  split <;> split at this <;> omega

def signs (r : DCRow) : Bool :=
  decide (0 < r.loMin ∧ r.loMin ≤ r.loMax ∧ r.hiMin ≤ r.hiMax ∧ r.hiMax < 0)

theorem dcSigns : dcRows.all signs = true ∧ low < high := by decide +kernel

variable (m : Model V T)

/-- The device evaluation and continuity obligations, before any inference
of signs or existence. -/
structure DCInputs (k : Test) (x : Fin (count k) → V) : Prop where
  continuous : m.space.continuousOn (dim k) (m.current k x) (m.space.mark low) (m.space.mark high)
  faces : ∀ y, Box m.space (m.space.mark low) (m.space.mark high) y → ∀ i,
    let r := dcRows[kind k i]'(kind_lt k i)
    let j := m.current k x y i
    (y i = m.space.mark low → m.space.le (m.space.mark r.loMin) j ∧
      m.space.le j (m.space.mark r.loMax)) ∧
    (y i = m.space.mark high → m.space.le (m.space.mark r.hiMin) j ∧
      m.space.le j (m.space.mark r.hiMax))

theorem dc_exists (pm : PoincareMiranda m.space) {k : Test} {x : Fin (count k) → V}
    (h : DCInputs m k x) : ∃ y, m.dc k x y := by
  refine pm (dim k) _ _ (m.current k x) ((m.space.ordered _ _).mpr (Int.le_of_lt dcSigns.2))
    h.continuous ?_
  intro y hy i
  let r := dcRows[kind k i]'(kind_lt k i)
  have hs : signs r = true := List.all_eq_true.mp dcSigns.1 _ (List.getElem_mem (kind_lt k i))
  simp only [signs, decide_eq_true_eq] at hs
  have face := h.faces y hy i
  constructor
  · intro lo
    exact m.space.trans ((m.space.ordered _ _).mpr (Int.le_of_lt hs.1)) (face.1 lo).1
  · intro hi
    exact m.space.trans (face.2 hi |>.2) ((m.space.ordered _ _).mpr (Int.le_of_lt hs.2.2.2))

#print axioms dcSigns
#print axioms dc_exists
end Delay
