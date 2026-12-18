import Mathlib.Basic.Real.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Positivity

/-! Finite-volume lemmas for three classical winding bits. -/
namespace Winding

section Polymer

variable {α ι : Type*} [DecidableEq α]
variable (Z : Finset α → ℝ) (w : ι → ℝ) (N : ι → Finset α)
variable (terms : Finset α → α → Finset ι)

/-- In the application terms U e lists the small polymers inside U containing e,
    and N is the closed neighbourhood. -/
def Recursion : Prop :=
  ∀ (U : Finset α) (e : α), e ∈ U →
    Z U = Z (U.erase e) +
      ∑ p ∈ terms U e, w p * Z ((U.erase e) \ N p)

def Budget : Prop :=
  ∀ (U : Finset α) (e : α), e ∈ U →
    (∑ p ∈ terms U e, |w p| * (2 : ℝ) ^ (N p).card) ≤ 1/2

/-- Positivity, all finite deletion bounds, and the single-site ratio bounds. -/
theorem polymerDeletion
    (zero : Z ∅ = 1)
    (recurs : Recursion Z w N terms)
    (budget : Budget w N terms) (U : Finset α) :
    0 < Z U ∧ (∀ T : Finset α, Z (U \ T) ≤ 2 ^ T.card * Z U) ∧
    (∀ e ∈ U, Z (U.erase e) ≤ 2 * Z U ∧ 2 * Z U ≤ 3 * Z (U.erase e)) := by
  induction U using Finset.strongInductionOn with
  | _ U ih =>
    have ratios (e : α) (he : e ∈ U) :
        Z (U.erase e) ≤ 2 * Z U ∧ 2 * Z U ≤ 3 * Z (U.erase e) := by
      let R := U.erase e
      have hr : R ⊂ U := Finset.erase_ssubset he
      have hz := (ih R hr).1
      have err : |∑ p ∈ terms U e, w p * Z (R \ N p)| ≤ 1/2 * Z R := by
        calc
          _ ≤ ∑ p ∈ terms U e, |w p * Z (R \ N p)| :=
            Finset.abs_sum_le_sum_abs _ _
          _ ≤ ∑ p ∈ terms U e, (|w p| * 2 ^ (N p).card) * Z R := by
            refine Finset.sum_le_sum fun p _ => ?_
            have hsub : R \ N p ⊂ U :=
              lt_of_le_of_lt (Finset.sdiff_subset : R \ N p ⊆ R) hr
            rw [abs_mul, abs_of_pos (ih _ hsub).1, mul_assoc]
            exact mul_le_mul_of_nonneg_left ((ih R hr).2.1 (N p)) (abs_nonneg _)
          _ ≤ 1/2 * Z R := by
            rw [← Finset.sum_mul]
            exact mul_le_mul_of_nonneg_right (budget U e he) hz.le
      rw [recurs U e he]
      change Z R ≤ 2 * (Z R + _) ∧ 2 * (Z R + _) ≤ 3 * Z R
      obtain ⟨lower, upper⟩ := abs_le.mp err
      constructor <;> linarith
    have hpos : 0 < Z U := by
      by_cases h : U = ∅
      · rw [h, zero]
        exact zero_lt_one
      obtain ⟨e, he⟩ := Finset.nonempty_iff_ne_empty.mpr h
      have hz := (ih _ (Finset.erase_ssubset he)).1
      linarith [(ratios e he).1]
    refine ⟨hpos, ?_, ratios⟩
    intro T
    by_cases h : Disjoint U T
    · rw [Finset.sdiff_eq_self_of_disjoint h]
      exact le_mul_of_one_le_left hpos.le (one_le_pow₀ (by norm_num))
    obtain ⟨e, he, ht⟩ := Finset.not_disjoint_iff.mp h
    have hs : U \ T = (U.erase e) \ (T.erase e) := by
      ext x
      by_cases hx : x = e
      · subst x
        simp [ht]
      · simp [hx]
    calc
      Z (U \ T) = Z ((U.erase e) \ (T.erase e)) := by rw [hs]
      _ ≤ 2 ^ (T.erase e).card * Z (U.erase e) :=
        (ih _ (Finset.erase_ssubset he)).2.1 _
      _ ≤ 2 ^ (T.erase e).card * (2 * Z U) :=
        mul_le_mul_of_nonneg_left (ratios e he).1 (by positivity)
      _ = 2 ^ T.card * Z U := by rw [← mul_assoc, ← pow_succ, Finset.card_erase_add_one ht]

end Polymer

/-- A denotes the adjoint of the jump in the application. -/
theorem jumpDifference {R : Type*} [Ring R] (P J A ρ : R) :
    J * (P * ρ * P) * A - P * (J * ρ * A) * P =
       (J * P - P * J) * ρ * P * A + P * J * ρ * (P * A - A * P) := by
  noncomm_ring

/-- S denotes the positive square root of equilibrium, B the drift, and
    A,C the adjoints of J,B. This gives the detailed-balance intertwining. -/
theorem bathIntertwining {R : Type*} [Ring R] (S J A B C Y : R)
    (jump : J * S = S * A) (drift : B * S = S * C) :
    J * (S * Y * S) * A + B * (S * Y * S) + (S * Y * S) * C =
      S * (A * Y * J + C * Y + Y * B) * S := by
  calc
    _ = (J*S) * Y * (S*A) + (B*S) * Y * S + S * Y * (S*C) := by noncomm_ring
    _ = (S*A) * Y * (J*S) + (S*C) * Y * S + S * Y * (B*S) := by
      rw [jump, drift]
    _ = _ := by noncomm_ring

#print axioms polymerDeletion
#print axioms jumpDifference
#print axioms bathIntertwining
end Winding
