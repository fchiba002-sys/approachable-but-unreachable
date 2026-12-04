/-
Combinatorial cores of two statements of the paper, checked in Lean 4 with Mathlib: of the dichotomy between computable
truths and unbounded description length (Theorem 14(a); in versions of the paper up to 2.2, Theorem 1(a)) and of the
holding bound (Theorem 1(a); up to 2.2, Theorem 2(a)).

- `bounded_description_implies_computable`: if programs of length at most B reach every precision,
  then a single program of length at most B agrees with the truth sequence everywhere.
- `reachable_precision_bounded`: if no program of length at most I agrees with the truth sequence everywhere,
  then some finite precision is reached by none of them.
Both statements hold for an arbitrary interpreter U; universality and the notion of computability are not formalized.
Comments below are in Japanese and use the old numbers.
-/
import Mathlib

/-- 理論（プログラム）。有限のビット列で表す。長さ `p.length` が記述の長さ |p| にあたる。 -/
abbrev Program := List Bool

/- 解釈系（言語）: 理論 `p` と問いの番号 `i` から、答えを返す（答えない場合は `none`）。 -/
variable (U : Program → ℕ → Option Bool)

/-- 理論 `p` が、真理列 `ω` の先頭 `n` 個の問いすべてに正しく答える（一致長が `n` 以上）。 -/
def AgreesUpTo (ω : ℕ → Bool) (p : Program) (n : ℕ) : Prop :=
  ∀ i < n, U p i = some (ω i)

/-- 理論 `p` が、真理列 `ω` を完全に出力する（一致長が無限）。 -/
def ComputesAll (ω : ℕ → Bool) (p : Program) : Prop :=
  ∀ i, U p i = some (ω i)

/-- 定理1 の核心:
長さ `B` 以下の理論だけで、どんな精度 `n` にも届くなら、
その中のある一つの理論が、真理列を完全に出力する。
（直観: 長さ `B` 以下の理論は有限個しかないので、無限に多くの `n` で同じ理論が使われる。） -/
theorem bounded_description_implies_computable
    (ω : ℕ → Bool) (B : ℕ)
    (h : ∀ n, ∃ p : Program, p.length ≤ B ∧ AgreesUpTo U ω p n) :
    ∃ p : Program, p.length ≤ B ∧ ComputesAll U ω p := by
  classical
  -- 長さ B 以下の理論（ビット列）の集合は有限である
  have hS : {p : Program | p.length ≤ B}.Finite := List.finite_length_le Bool B
  haveI : Finite {p : Program | p.length ≤ B} := hS.to_subtype
  -- 各精度 n に、そこまで届く長さ B 以下の理論 g n を一つずつ選ぶ
  choose g hg using h
  let f : ℕ → {p : Program | p.length ≤ B} := fun n => ⟨g n, (hg n).1⟩
  -- 無限の鳩の巣原理: ある一つの理論 p が、無限に多くの n で選ばれている
  obtain ⟨⟨p, hp⟩, hinf⟩ := Finite.exists_infinite_fiber f
  refine ⟨p, hp, ?_⟩
  intro i
  -- p が選ばれている n の中に、i より大きいものがある
  have hset : (f ⁻¹' {⟨p, hp⟩}).Infinite := Set.infinite_coe_iff.mp hinf
  obtain ⟨n, hn, hin⟩ := hset.exists_gt i
  have hfn : f n = ⟨p, hp⟩ := hn
  have hgn : g n = p := congrArg Subtype.val hfn
  -- g n = p は精度 n まで届くので、i < n 番目の問いにも正しく答える
  have hagree := (hg n).2 i hin
  rw [hgn] at hagree
  exact hagree

/-- 定理2 (a) の核心:
長さ `I` 以下のどの理論も真理列を完全には出力しないなら、
長さ `I` 以下のどの理論も届かない精度 `N` が存在する（到達できる精度は有限）。 -/
theorem reachable_precision_bounded
    (ω : ℕ → Bool) (I : ℕ)
    (h : ∀ p : Program, p.length ≤ I → ¬ ComputesAll U ω p) :
    ∃ N, ∀ p : Program, p.length ≤ I → ¬ AgreesUpTo U ω p N := by
  -- 対偶: どの精度にも届くなら、定理1の核心により完全に出力する理論があり、仮定に反する
  by_contra hcon
  push_neg at hcon
  obtain ⟨p, hp, hall⟩ := bounded_description_implies_computable U ω I hcon
  exact h p hp hall

-- 証明が使っている公理（標準の3つ propext・Classical.choice・Quot.sound だけであることを確かめる）
#print axioms bounded_description_implies_computable
#print axioms reachable_precision_bounded
