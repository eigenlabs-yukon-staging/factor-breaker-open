# Quantitative bound for the uniform Rudich–Rousseau machine

All logarithms below are base 2. Write $L(n)=\log_2(n+2)$. We prove the worst-case upper-bound class $2^{O(n/L(n)^{1/1000})}$ for one uniform finite-alphabet Mathlib TM2 computing `Nat.minFac` on the input and output encodings `Computability.encodeNat`. The length parameter is the actual input encoding length. The notation denotes nonnegative time functions eventually bounded by $A2^{C n/L(n)^{1/1000}}$ for some fixed $A,C>0$. Enlarge $A$ for the finitely many small lengths.

## Machine and source of its cost inequalities

We refine the analysis of the uniform program from Rudich and Rousseau using its pointwise cost inequalities. In this section named lemmas refer to the Lean repository `IsaacRudich/SubexponentialDeterministicFactoring` at `5f5ff8f3823fa8fef8ee02a6f29049db3c76a0ce`. We give the interfaces used below so the inference does not require guessing any intermediate proposition from the paper's prose. The correctness and simulation results used are proved in the source development.

The command `uniC UP` handles a trial zero bit in a divisor-prefix query for $N\ge2$. Its input includes the integer, a number $k<n$ of unfixed low bits, and the proposed high $n-k$ bits $x$, with the trial bit zero. By `uniC_val` the result is 0 exactly when $c=\#\{d\ge 2:d\mid N,\,\lfloor d/2^k\rfloor=x\}$ is positive, and 1 otherwise. Matching divisors correspond to pairs with product equal to the input and prescribed prefix of the first member. The multiplication constraints have unique internal values for each pair. The grid expansion reduces the interaction sizes and computes the full matching divisor count modulo each tested modulus, multiplied by an explicitly determined positive integer $D$. In `UniValSpec.lean` the command tests the scaled contribution of 1 separately so its flags record divisibility of $Dc$. The moduli are $2,\dots,2M$ with $M=n+\mathrm{ML}+4$ and $D\le 2^{\mathrm{ML}}$. The least common multiple of these moduli is divisible by $\binom{2M}{M}$, since for each prime the valuation of the binomial has at most one contribution at each prime-power size at most $2M$. The central binomial is at least $4^M/(2M+1)>Dc$ by $c<2^n$, so all flags vanish exactly when $c=0$. The prefix driver follows the lexicographically first branch with a divisor greater than 1. Fixed-width binary order is numeric order, and the least divisor greater than 1 is prime. The driver also handles 0 and 1, and `drvC_spec` certifies the exact canonical encoded output for every natural input.

Here is the quantitative cost transfer. Write $Z=\texttt{Zu}(n)$ for the explicitly defined exponent analyzed below. In `UniExp.lean`, the witness in `uni_exp` is exactly `Zu`. Its first seven inequalities bound, respectively, the top exponent, recursive-level exponents (via `DeepE`), path count, modulus bound, $n+\ell+64$, $K(\ell)^{40}$, and the level value bound. The top and recursive bounds come from the first two nonnegative summands of `Zu` and `deepE_chainMax`. The remaining five follow from the logarithmic bounds in the last summand of `Zu` and `NPof_le`. Their proofs precede or are independent of the final qualitative clause of `uni_exp`.

The requirement construction in `UniMain.lean`, `uniReq_exp`, uses those seven inequalities to establish `UniReq` at $V(n)=2^{16Z+127}$. Specifically `mainReq_of` uses the top and recursive bounds at $2^Z$, and `MainReq.mono` lifts that requirement to $V(n)$. The path, level value, and $n+\ell+64$ inequalities likewise lift to $V(n)$. The search for the next depth uses the remaining bound
$$
 K(\ell+1)^{40}=9^{40}(K(\ell)^{40})^{16}\le 2^{127+16Z}.
$$
Thus parameter selection is covered too. The qualitative clause is irrelevant to the requirement construction.

The theorem `uniC_cost` in `UniCost.lean` gives constants $c,E$ (its proof takes $E=2408$) such that whenever `UniReq` holds at $V$, the command cost for legal prefix length and binary input is at most $c(V+1)^E$. Use $B(n)=c(V(n)+1)^E$. This is a cost envelope, never advice or a new argument to the runtime program. In `UniGlue.lean` the construction of `CSpec (uniC UP) B` in `subexp_of_poly` uses `uniC_keeps`, `uniC_le_one`, `uniC_val`, and the cost inequality. These give preservation of the driver's input and prefix data, a Boolean result, its correctness, and its cost. No asymptotics have entered this inference.

In `UniFinal.lean` the first two constructions of `subexp_of_cspec`, before the per-$k$ estimate, give the following direct upper bound. The driver `drvC_spec` has cost at most $200(n+1)^3(B(n)+1)$. The fixed compiler lemma `timeComp_wrapFn` gives a low-level program with step bound
$$
 U(n)=Q\bigl(n+k_0+200(n+1)^3(B(n)+1)+1\bigr)^2.
$$
The theorem `Sim.factoringInTime_of_timeComp` in `Simulate/Main.lean` then gives `FactoringInTime` at $c_0(U(n)+n+1)^3$, with `FactoringInTime` requiring all stack alphabets finite. The constants $Q,k_0,c_0$ are fixed for the program. This simulation uses the exact input and output encodings above. In particular the command cost is intermediate: costs of growing arithmetic and register access are charged by compiling and simulating, and the input, preprocessing, parameter search, repeated prefix queries, and encoded output are included in the resulting TM2 bound. This gives
$$
 \log_2(1+T_M(n))=O(1+\log_2(n+2)+\texttt{Zu}(n)).
$$

## Bounding the fixed program's exponent

Put $K(d)=\texttt{Kb}(48,d)$, so $K(0)=48$ and $K(d+1)=9K(d)^{16}$. The depth $\ell=\texttt{ellOf}(n)$ is computed by `ellE`, which iterates $n$ times from zero, advancing a depth only if the next depth satisfies $K(d+1)^{40}\le n$. For all sufficiently large $n$, $\ell\ge1$ and
$$
 P^{40}\le n<K(\ell+1)^{40}\le P^{700},\qquad P=K(\ell).
$$
The first two inequalities are `good_ellOf`, and the last follows from the recurrence and $P\ge48$. In particular $n\ge P^{40}$ charges any $O(P^{38})$ exponent term as $O(n^{19/20})$. Solving the linear recurrence for $x_d=\log_2 K(d)$ gives
$$
 x_d=16^d(\log_2 48+\log_2 9/15)-\log_2 9/15.
$$
Consequently $\ell=(\log_2 L(n))/4+O(1)$, $1/P=O(n^{-1/700})$, and $\log_2(n+2)=o(n/L(n)^{1/1000})$.

The three nonnegative summands of `Zu n = Zof (ellOf n) n` in `UniExp.lean` are `zT`, `zC`, and `zP`. Below, $G=3P^8$, $H=G^4=\texttt{Gm4}(48,\ell)$, and $S=2^{\texttt{sOf}(n)}$. We use $S^4\le 4n+4$ from `S_le_n`. Also $G+4\le P^9$, $H\le P^{36}$, and $\ell H\le P^{37}$. Since $P\ge48$ and $\ell\le P$, these follow from the displayed definitions.

**Top exponent.** With $b=\texttt{mbn}(48,\ell,n)$, `eTop_split` bounds `zT` by
$$
 2160S^4/P+1662GS^3+\texttt{ePolyT}(P,G,\texttt{sOf}(n),n,b).
$$
The divisions in the Lean bounds are floored, so real division is an upper bound. The last term is at most $801P^{10}$ by `good_logs` and the expression for `ePolyT`, whose factors are $G+4\le P^9$ and a bit-length upper bound $801P$. Therefore
$$
 z_T=O(n/P+P^8 n^{3/4}+P^{10})
     =O(n^{1-1/700}+n^{19/20}+n^{1/4}).
$$

**Setup and path exponent.** The definition of `zP` sums the logarithmic charges for the path count, the modulus, $n+\ell+64$, $P^{40}$, and the level value bound. Its proof `small_zP` first establishes the pointwise inequality $z_P\le 36000P^{38}$ as the explicit argument to `small_poly`. For example, the path term is $\ell H(\lfloor\log_2(W+1)\rfloor+1)\le801P^{38}$, where $W=\texttt{Wn}(48,\ell,n)$. The modulus and $n+\ell+64$ terms are each at most $801P$. The $P^{40}$ term is at most $40\cdot801P$. The last term is $(3P^8+50)(\lfloor\log_2(P+2)\rfloor+1)\le801P^{10}$. These bit-length bounds follow from `good_bounds` and `good_logs`, which bound the logged arguments by $P^{800}$. Thus $z_P=O(n^{19/20})$.

**Recursive chain exponent.** Write $r=23/24$. Let
$$
 W=720 S^4+306GS^3+2\ell H,qquad
 W_0=\big\lfloor r^\ell(720S^4+306GS^3)\big\rfloor+1+2\ell H .
$$
These are `Wn` and `W0n` in the chain analysis. Hence $W=O(n)$ and $W_0=O(nr^\ell+P^{37})$, by the same input and parameter inequalities used for the top. Here $\texttt{zC}$ is `chainMax` applied to $b,48,\ell,\texttt{Ltop}(P,G,\texttt{sOf}(n))$. The initial hypotheses of `chainMax_le` in `UniExpChain.lean` are discharged exactly by `Kb_le_Gs`, `chain_hyp1`, and `chain_hyp2` in the original application in `small_zC`.

The conclusion of `chainMax_le` reduces an upper bound on the chain to one for the bottom and one for every height $d$. Specifically, the bottom costs at most $W_0+2(\lfloor\log_2(b+48+64)\rfloor+1)$. An internal level with interaction bit bound $X$ costs at most
$$
 14(X+2H)/K(d)+7+(H+9)(\lfloor\log_2(W+b+2G+64)\rfloor+1)
$$
whenever $X+2H\le W$ and $r^{d+1}X\le W_0$. This is the pointwise, nonasymptotic form, including floors if desired. The logarithmic factors are $O(P)$ by `good_logs`. The second constraint comes from contraction as levels are traversed, and the theorem accounts for the additive $2H$ rounding allowance at each level. Using the two constraints separately avoids requiring a single worst-case interaction size all the way down.

Choose $m=\lfloor\ell/2\rfloor$ for the analysis only. For $d\ge m$, use $X+2H\le W$ and $K(d)\ge K(m)\ge48\cdot2^m$. The main portion is $O(n2^{-m})$. For $d<m$, $d+1\le m$ implies
$$
 X\le r^{-m}W_0 = O(n r^{\ell-m}+P^{37} r^{-m}).
$$
We have $r^{-m}\le 2^\ell\le P$, using the recurrence for $K$. For these levels $X+2H=O(n r^{\ell-m}+P^{38})$. The bottom bound is within this same envelope. Including the common $O(P^{37})$ overhead, we obtain
$$
 z_C=O(n2^{-m}+n r^{\ell-m}+P^{38}).
$$
Since $\ell-m\ge\ell/2$, both decaying factors are $O(L(n)^{-1/1000})$. Indeed, $2^{-m}=O(L(n)^{-1/8})$ and $r^{\ell/2}=O(L(n)^{-\log_2(24/23)/8})$. Also $\log_2(24/23)>8/1000$ follows, for example, from $(24/23)^{125}\ge1+125/23>2$. Thus $\texttt{Zu}(n)=O(n/L(n)^{1/1000})$. This closes the cost bound for the same uniform TM2 with its original depth search.

## Strict comparison with B0

Set $a=1/1000$ and $g(n)=2^{n/L(n)^{a/2}}$. B0's class consists of time functions bounded for each fixed positive integer $k$ by $C_k2^{\lfloor n/k\rfloor}$. For any fixed $A,C$, eventually $C/L(n)^a\le1/k$, so $A2^{Cn/L(n)^a}\le2A2^{\lfloor n/k\rfloor}$ there. The finitely many exceptions can be absorbed in $C_k$. Therefore the entire new class is contained in B0. The same argument with $a/2$ and coefficient 1 places $g$ in B0. For each function $f$ in the new class,
$$
 0\le f(n)/g(n)\le A2^{-(n/L(n)^{a/2})(1-C/L(n)^{a/2})}\longrightarrow0.
$$
This one witness gives a genuine gap for all allowed constants, establishing level 1 relative to B0.

## Lean certificate for the cost transfer

The following module checks the pointwise envelope in the exact challenge model, including the existence of a single machine and finite stack alphabets. The real-variable asymptotic comparison is the proof above. The module adapts the requirement construction in `UniExp.lean` and `UniMain.lean` and the driver/specification proof steps in `UniGlue.lean` and `UniFinal.lean` from the Rudich–Rousseau source under its [Apache 2.0 license](https://github.com/IsaacRudich/SubexponentialDeterministicFactoring/blob/5f5ff8f3823fa8fef8ee02a6f29049db3c76a0ce/LICENSE). It replaces the qualitative estimates in those proof steps with a single theorem about the explicit envelope, without referencing the conclusions of `uni_exp`, `uniReq_exp`, or `subexponentialRate`.

For reproduction, check out the source at the revision above, save the following code block as `QuantitativeEnvelope.lean` in the source root, and run `lake build +FactoringAux.UniMain` and `lake env lean QuantitativeEnvelope.lean` using Lean 4.35.0. Both commands completed successfully locally at the pinned revision. The axiom print for `Factoring.Aux.quantitative_envelope` listed `propext`, `Classical.choice`, and `Quot.sound`.

```lean
module

public import FactoringAux.UniMain

@[expose] public section

namespace Factoring.Aux

open Factoring.Aux.Copied Factoring.Aux.Copied.PLib Computability

theorem quantitative_intermediates :
    (∀ n, eTop K0u (ellOf n) n (2 * Mof K0u (ellOf n) n + 1) ≤ Zu n) ∧
    (∀ n, DeepE (Zu n) (2 * Mof K0u (ellOf n) n + 1) K0u (ellOf n)
      (Ltop (Kb K0u (ellOf n)) (Gs K0u (ellOf n)) (sOf n))) ∧
    (∀ n, NPof K0u (ellOf n) (Ltop (Kb K0u (ellOf n)) (Gs K0u (ellOf n)) (sOf n)) ≤ 2 ^ Zu n) ∧
    (∀ n, 2 * Mof K0u (ellOf n) n + 1 ≤ 2 ^ Zu n) ∧ (∀ n, n + ellOf n + 64 ≤ 2 ^ Zu n) ∧
    (∀ n, Kb K0u (ellOf n) ^ 40 ≤ 2 ^ Zu n) ∧ (∀ n, lvlV (Kb K0u (ellOf n)) ≤ 2 ^ Zu n) := by
  have hT : ∀ n, zT (ellOf n) n ≤ Zu n := fun n => by unfold Zu Zof; omega
  have hC : ∀ n, zC (ellOf n) n ≤ Zu n := fun n => by unfold Zu Zof; omega
  have hP : ∀ n, zP (ellOf n) n ≤ Zu n := fun n => by unfold Zu Zof; omega
  refine ⟨ fun n => hT n, fun n => deepE_chainMax _ _ _ _ _ (hC n), fun n => ?_, fun n => ?_, fun n => ?_,
    fun n => ?_, fun n => ?_⟩
  · have h := hP n
    unfold zP at h
    refine le_trans (NPof_le K0u (Wn K0u (ellOf n) n) (Gs K0u (ellOf n)) (le_refl _) (ellOf n) _
      (Kb_le_Gs (K0 := K0u) (ellOf n) (by norm_num)) (chain_hyp1 (K0 := K0u) (ellOf n) (by norm_num) n)) ?_
    refine le_trans (pow_le_two_pow_log _ _) (two_pow_le ?_)
    show ellOf n * Gm4 K0u (ellOf n) * (Nat.log 2 (Wn K0u (ellOf n) n + 1) + 1) ≤ Zu n
    omega
  · have h := hP n
    unfold zP at h
    exact le_trans (le_two_pow_log _).le (two_pow_le (by unfold mbn at h; omega))
  · have h := hP n
    unfold zP at h
    exact le_trans (le_two_pow_log _).le (two_pow_le (by omega))
  · have h := hP n
    unfold zP at h
    refine le_trans (pow_le_two_pow_log _ _) (two_pow_le ?_)
    omega
  · have h := hP n
    unfold zP at h
    refine le_trans (pow_le_two_pow_log _ _) (two_pow_le ?_)
    omega

def quantitativeV (n : ℕ) : ℕ := 2 ^ (16 * Zu n + 127)

theorem quantitative_req : ∀ n, UniReq (quantitativeV n) n := by
  obtain ⟨hT, hD, hNP, hM, hS, hK, hL⟩ := quantitative_intermediates
  unfold quantitativeV
  intro n
  have hmono : 2 ^ Zu n ≤ 2 ^ (16 * Zu n + 127) := Nat.pow_le_pow_right (by norm_num) (by omega)
  have hmain : MainReq (2 ^ Zu n) K0u (ellOf n) n :=
    mainReq_of (by norm_num) (hT n) (hD n) le_rfl
  refine ⟨hmain.mono hmono, le_trans (hNP n) hmono, le_trans (hL n) hmono, le_trans (hS n) hmono, ?_⟩
  rw [Kb_succ_pow]
  calc 9 ^ 40 * (Kb K0u (ellOf n) ^ 40) ^ 16 ≤ 2 ^ 127 * (2 ^ Zu n) ^ 16 :=
        Nat.mul_le_mul (by norm_num) (Nat.pow_le_pow_left (hK n) 16)
    _ = 2 ^ (16 * Zu n + 127) := by rw [← pow_mul, ← pow_add]; ring_nf

theorem quantitative_envelope :
    ∃ c E Q k0 cc : ℕ, FactoringInTime (fun n =>
      cc * (Q * (n + k0 + 200 * (n + 1) ^ 3 *
        (c * (quantitativeV n + 1) ^ E + 1) + 1) ^ 2 + n + 1) ^ 3) := by
  obtain ⟨cf, E, hcost⟩ := uniC_cost
  let B (n : ℕ) := cf * (quantitativeV n + 1) ^ E
  have hc : CSpec (uniC UP) B := by
    refine ⟨fun st => ?_, uniC_le_one, fun st hkn hN hD _ => uniC_val st hkn hN hD,
      fun st hkn hA => hcost _ st hkn hA (quantitative_req _)⟩
    obtain ⟨h1, h2⟩ := uniC_keeps st
    exact ⟨h1 0 (by norm_num) (by simp [Uni.Wu]), h1 2 (by norm_num) (by simp [Uni.Wu]),
      h1 4 (by norm_num) (by simp [Uni.Wu]), fun a ha => h2 a (by omega)⟩
  obtain ⟨hout, hcost⟩ := drvC_spec (uniC UP) B hc
  obtain ⟨Q, k0, hT⟩ := timeComp_wrapFn (drvC (uniC UP)) 2 (fun xs => outOf ((srcOut (drvC (uniC UP)) xs).ar 2))
    (fun xs => 200 * (xs.length + 1) ^ 3 * (B xs.length + 1)) (fun _ => rfl) hcost
  refine ⟨cf, E, Q, k0, ?_⟩
  exact Sim.factoringInTime_of_timeComp (wrapFn (drvC (uniC UP)) 2) _ _ hT hout
    (fun n => Q * (n + k0 + 200 * (n + 1) ^ 3 * (B n + 1) + 1) ^ 2) (fun N => le_rfl)

#print axioms quantitative_envelope

end Factoring.Aux
```
