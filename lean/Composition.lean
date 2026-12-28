import Passage
import DC

namespace Delay
variable {V T : Type} (m : Model V T)

/-- External analytic obligations. DC is the local equilibrium relation.
Continuation supplies at least one output trace of the inclusion per start. -/
structure Analysis : Prop where
  miranda : PoincareMiranda m.space
  dc : ∀ k ∈ tests, ∀ x, admissible m k x → DCInputs m k x
  continuation : ∀ k ∈ tests, ∀ x, admissible m k x → ∀ v, m.dc k x v →
    ∃ P, m.trace k x v P
  continuous : ∀ k ∈ tests, ∀ x, admissible m k x → ∀ P, m.solution k x P →
    BelowOpen m.axis P

/-- The full and two pointwise results needed from interval analysis. -/
structure LocalBounds (r : Record) : Prop where
  global : ∀ x, admissible m r.test x → ∀ P, m.solution r.test x P →
    Replay m.axis r.box P
  atF : ∀ P, m.solution r.test (vector m r.test false) P → Replay m.axis r.fast P
  atS : ∀ P, m.solution r.test (vector m r.test true) P → Replay m.axis r.slow P

theorem endpoints (k : Test) (slow : Bool) : admissible m k (vector m k slow) :=
  fun _ => m.endpoint _ _

theorem case_sound (r : Record) (hk : r.test ∈ tests)
    (h : Analysis m) (bounds : LocalBounds m r) (ok : check r = true) :
    CaseClaim m r.test r.box.result := by
  simp only [check, Bool.and_eq_true, decide_eq_true_eq] at ok
  obtain ⟨⟨⟨⟨globalOK, fOK⟩, sOK⟩, sep⟩, ratio⟩ := ok
  have existsTrace : ∀ x, admissible m r.test x → ∃ P, m.solution r.test x P := by
    intro x hx
    obtain ⟨v,hv⟩ := dc_exists m h.miranda (h.dc _ hk x hx)
    obtain ⟨P,hP⟩ := h.continuation _ hk x hx v hv
    exact ⟨P,v,hv,hP⟩
  refine ⟨?_,?_,?_⟩
  · simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at globalOK
    exact globalOK.1.1.2
  · intro x hx
    exact ⟨existsTrace x hx, fun P hp => replay_sound m globalOK (bounds.global x hx P hp)
      (h.continuous _ hk x hx P hp)⟩
  · have f := endpoints m r.test false
    have s := endpoints m r.test true
    obtain ⟨P,hp⟩ := existsTrace _ f
    obtain ⟨Q,hq⟩ := existsTrace _ s
    obtain ⟨t,ht,_,hi⟩ := replay_sound m fOK (bounds.atF P hp) (h.continuous _ hk _ f P hp)
    obtain ⟨u,hu,lo,_⟩ := replay_sound m sOK (bounds.atS Q hq) (h.continuous _ hk _ s Q hq)
    exact ⟨P,Q,t,u,_,_,hp,hq,ht,hu,hi,lo,sep,ratio⟩

def report (rs : List Record) := rs.map fun r => (r.test,r.box.result)

def accepted (rs : List Record) : Bool :=
  decide (rs.map Record.test = tests) && rs.all check

theorem checker_sound (rs : List Record) (h : Analysis m)
    (b : ∀ r ∈ rs, LocalBounds m r) (ok : accepted rs = true) : Eight m (report rs) := by
  simp only [accepted, Bool.and_eq_true, decide_eq_true_eq] at ok
  constructor
  · simpa only [report, List.map_map, Function.comp_def] using ok.1
  · intro z hz
    obtain ⟨r,hr,rfl⟩ := List.mem_map.mp hz
    have hk : r.test ∈ tests := ok.1 ▸ List.mem_map_of_mem (f := Record.test) hr
    exact case_sound m r hk h (b r hr) (List.all_eq_true.mp ok.2 r hr)

#print axioms checker_sound
end Delay
