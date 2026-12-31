# Zero-Omission Colex Euler Coordinate-Drop (`ZO-Colex-DROP-p0`) + Block-Parallel Antipodal `DROP-p0` Hybrid Two-Server PIR at 4 KiB (`rules.md` rev 6.4)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission is 100% self-contained (zero external
> `prior_results` dependencies) and proves three theorems at 4 KiB record width (`w = 32768 = 2^{15}`):
> - **Theorem A (`zo-colex-drop-p0-4KiB`):** For any odd integer `D = 2r + 1 ≥ 5` (`r ≥ 2`) and any integer `m`
>   with `D + r ≤ m ≤ 2D` (`k = m − D`, so `r ≤ k ≤ D`), we store ONLY the `V(m, k)` potentially nonzero evaluations
>   `{f(y) : |y| ≥ D}` in truncated colex rank order, paired with capped mod-2 Euler coordinate-drop (`DROP-p0`)
>   and a provably exact polynomial-time server answer circuit (`GA_zo = Phase1 + Phase2 + V(m − 1, r)·G_adder(m, k)`
>   with zero cross-leaf Phase-3 sharing and zero ODC gates).
> - **Theorem B (`antipodal-drop-p0-4KiB`):** For any odd integer `D = 2r + 1 ≥ 5` (`m = 2D − 1`) and any integer
>   `s ≥ 0` (`b = 2^s` contiguous 4 KiB blocks per folded evaluation point, `w_b = b·w`), antipodal folding halves
>   storage to `b·w·2^{m − 1}` across `b` disjoint banks of `2^{m − 1}` blocks while sharing ONE single
>   `(54 if r = 2 else 32r − 5)`-gate folded coordinate-drop address generator across all `b` banks (zero duplicated
>   query-only subcircuits, zero kind-3 padding).
> - **Theorem C (`zo-ap-mix-4KiB`):** For any valid `ZO(m_1, D_1)` (Theorem A) and `AP(D_2, s_2)` (Theorem B), the
>   `1 + 1` direct sum `1·ZO(m_1, D_1) ⊕ 1·AP(D_2, s_2)` combines one ZO bank and one block-parallel AP bank using
>   a single canonical reference circuit `E(n_mix, n_1)` and `M(2, 1)` (`3` gates), with zero duplicated query-only
>   circuits.
>
> At `n = 10^{14}` within the `S ≤ 4n` storage regime, the nominated direct sum
> `1·ZO34D17 + 1·ZO32D17_AP29D15b2` establishes a new concrete server-work record:
> **`W = 1,211,574,692,604`** (`1.212T`, **`−21.16%`** below the validated prior `S ≤ 4n` record `ca39858`
> `1,536,770,902,660`, and **`41.27×`** below Half-DB `50.000T`), at
> **`S = 397,821,610,131,456`** (`3.9782n ≤ 4n`), **`C = 1,126,414,123,103`** (`−26.70%`),
> **`L = 4,508,099,469,031`** (`−26.70%`), and **`P = 5,434,272,664,846,336`**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is the binomial coefficient, zero when `b < 0` or
`b > a`. `V(m, t) = Σ_{s=0}^{min(m, t)} C(m, s)` for `t ≥ 0` and `0` for `t < 0`. `[m] = {0, …, m − 1}`.
For `U ⊆ [m]`, `1_U ∈ {0, 1}^m` is its indicator vector, `supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`,
and `~y = y ⊕ 1^m`. All polynomial arithmetic is over `F_2`; `⊕` is XOR.

---

## 0. Theorem Statements and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `Theorem A (zo-colex-drop-p0-4KiB): odd integer D = 2*r + 1 >= 5, integer m with D + r <= m <= 2*D, w = 32768; Theorem B (antipodal-drop-p0-4KiB): odd integer D = 2*r + 1 >= 5, m = 2*D - 1, integer s >= 0 (b = 2^s), w = 32768; Theorem C (zo-ap-mix-4KiB): valid Theorem A (m1, D1) and Theorem B (D2, s2), w = 32768`

### Theorem A (`zo-colex-drop-p0-4KiB`)
Let `D = 2r + 1 ≥ 5` (`r ≥ 2`) be an odd integer, and let `m` be any integer satisfying `D + r ≤ m ≤ 2D`. Put
`k = m − D` (so `r ≤ k ≤ D`, `p_0^{cap} = m − r − 1 = k + r ≥ 2r ≥ 4`, `v_{p_0}^{last} = m − r − 3 = k + r − 2 ≥ 2`),
and `B = V(m − 1, r) ≤ V(m, k)`. There is a perfectly correct (`ε_c = 0`), perfectly private (`ε_p = 0`) two-server
PIR scheme for `n_0 = w·C(m, D) = w·C(m, k)` bits with identical per-server costs (`j ∈ {1, 2}`):

| Quantity | Exact formula | Headline `ZO34D17` (`m=34, D=17`) | `ZO32D17` (`m=32, D=17`) |
|---|---|---:|---:|
| `n_0` | `w·C(m, D)` | `76,467,608,616,960` | `18,537,602,088,960` |
| `S_j` | `w·V(m, k)` | `319,708,781,019,136` | `60,520,643,067,904` |
| `R_j = B_j` | `V(m − 1, r)` | `19,548,046` | `11,460,949` |
| `U_j = C_{a,j}` | `w·V(m − 1, r)` | `640,550,371,328` | `375,552,376,832` |
| `G_{A,j}` | `GA_zo(m, D)` (§4.2) | `58,108,351,508` | `27,052,217,869` |
| `G_{P,j}` | `w·D·V(m, k − 1)` | `4,135,099,930,836,992` | `713,711,696,642,048` |
| `C_{q,j}` | `m` | `34` | `32` |
| `G_Q` | `U(m, k) + m` | `9,362` | `7,596` |
| `G_R` | `G_{β,zo}(m, D) + w·(4B − 1) + 3(w − 1)` | `2,563,672,343,768` | `1,503,068,383,954` |

where `GA_zo(m, D) = g_zq + g_ts + g_st + g_tk + g_A + V(m − 1, r)·G_adder(m, k)` (§4.2), `U(m, k)` is the exact
procedure-defined gate count of `build_unrank_circuit(m, k)` (§4.3), and `G_{β,zo}(m, D)` is the exact closed-form
joint two-server scalar reconstruction-coefficient gate count (§4.4):

    G_{β,zo}(m, D) = G_β^{drop}(m, D) + 2·g_{thresh}(m, D) + 2·g_{gecnt}(m, D)
                     + 2·g_{comb}(m, D) + new_par_0(m, D) + new_par_1(m, D) − 2·p_0^{cap},

with `h_s = m − r + s` for `2 ≤ s ≤ r − 2`, `h_s = m − 1` for `s ∈ {r − 1, r}`, `hi_pop = min(m, D + r)`, and

    G_β^{drop}(m, D) = (p_0^{cap} + (m − r + 1) + (2m − 2) + r)
                       + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + body_common(m, D))
                       + 2·Σ_{s=2}^{r} C(h_s, s) − Σ_{s=2}^{r} C(h_s − p_0^{cap}, s) − (2^r − 1 − r) − (r + 1),
    body_common(m, D) = 4·(V(m − 1, r) − m) + (p_0^{cap} + m − 1)
                        + 2·(V(m − 1, r − 2) − 1) + 4·C(m − 1, r − 1) + 3·C(m − 1, r),
    g_{thresh}(m, D)  = Σ_{i=2}^{m} Σ_{t=max(2, (D − r) − (m − i))}^{min(i, hi_pop)} ([t = i] + 2·[2 ≤ t < i]),
    g_{gecnt}(m, D)   = (C(m − 1, 2) − 1) + [r ≥ 3]·(C(m − 2, 2) − 1) + Σ_{s=3}^{r} (C(m − 1, s) − 1)·(2s − 2),
    g_{comb}(m, D)    = 1 + (m − 1)·(2 + [D + 1 ≤ m]) + C(m − 1, 2)·(4 + [D + 2 ≤ m])
                        + Σ_{s=3}^{r} C(m − 1, s)·(2·|{0 ≤ u < s : D − s + 2u ≤ m}| + [D + s ≤ m]),
    new_par_0(m, D)   = C(m − 1, 2) − C(h_2, 2),
    new_par_1(m, D)   = C(m − 1, 2) − (C(h_2, 2) − C(h_2 − p_0^{cap}, 2)).

### Theorem B (`antipodal-drop-p0-4KiB`, block-parallel width `b = 2^s`)
Let `D = 2r + 1 ≥ 5` (`r ≥ 2`) be an odd integer, put `m = 2D − 1 = 4r + 1`, let `s ≥ 0` be an integer, and set
`b = 2^s`, `w_b = b·w = 2^{15 + s}`, `B_1 = V(m − 1, r)`. There is a perfectly correct, perfectly private two-server
PIR scheme for `n_0 = w_b·C(m, D)` bits with identical per-server costs (`j ∈ {1, 2}`):
- `S_j = w_b·2^{m − 1}`, `R_j = B_j = b·B_1`, `U_j = C_{a,j} = w_b·B_1`,
- `G_{A,j} = 54` if `r = 2`, else `32·r − 5` (shared ONCE across all `b` banks — zero duplication!),
- `G_{P,j} = w_b·D·V(m, D − 2)`, `C_{q,j} = m`, `G_Q = U(m, D − 1) + m`,
- `G_R = G_{β,zo}(m, D) + w_b·(4·B_1 − 1) + 3·(w_b − 1)`.
At headline `AP29D15_b2` (`D = 15, m = 29, r = 7, s = 1, b = 2, w_b = 65,536`):
`n_0 = 5,082,890,895,360`, `S_j = 17,592,186,044,416`, `R_j = B_j = 3,366,436`,
`U_j = C_{a,j} = 110,311,374,848`, `G_{A,j} = 219`, `G_{P,j} = 187,639,427,235,840`,
`C_{q,j} = 29`, `G_Q = 5,598`, `G_R = 441,358,718,323`.

### Theorem C (`zo-ap-mix-4KiB`)
For any valid `(m_1, D_1)` of Theorem A and `(D_2, s_2)` of Theorem B, the `1 + 1` direct sum
`1·ZO(m_1, D_1) ⊕ 1·AP(D_2, s_2)` is a perfectly correct, perfectly private two-server PIR scheme for
`n_mix = n_1 + n_2` bits whose per-server quantities sum componentwise (`S, R, B, U, G_A, G_P, C_q, C_a`), with
`G_Q = G_{Q,1} + G_{Q,2} + E(n_mix, n_1)` and `G_R = G_{R,1} + G_{R,2} + 3`.
At headline `ZO32D17_AP29D15b2` (`1·ZO32D17 + 1·AP29D15_b2`):
`n_0 = 23,620,492,984,320`, `S_j = 78,112,829,112,320`, `R_j = B_j = 14,827,385`,
`U_j = C_{a,j} = 485,863,751,680`, `G_{A,j} = 27,052,217,869 + 219 = 27,052,218,088`,
`G_{P,j} = 901,351,123,877,888`, `C_{q,j} = 61`, `E(n_mix, n_ZO32) = 49`,
`G_Q = 7,596 + 5,598 + 49 = 13,243`, `G_R = 1,503,068,383,954 + 441,358,718,323 + 3 = 1,944,427,102,280`.

### Headline Nominated Direct Sum at `n = 10^{14}`
Combining `1 × ZO34D17` and `1 × ZO32D17_AP29D15b2` via `rules.md` §5.3 (`direct_sum`, `a = 1, b = 1`):
- Coverage: `76,467,608,616,960 + 23,620,492,984,320 = 100,088,101,601,280 ≥ 10^{14}`.
- **`W = 32768·(19,548,046 + 14,827,385) + (58,108,351,508 + 27,052,218,088) = 1,211,574,692,604`** (`1.212T`).
- **`S = 319,708,781,019,136 + 78,112,829,112,320 = 397,821,610,131,456`** (`3.9782n ≤ 4n`).
- **`C = (34 + 61) + (640,550,371,328 + 485,863,751,680) = 1,126,414,123,103`**.
- **`L = 9,362 + 13,243 + D(10^{14}, n_X) + E(10^{14}, n_X) + D(10^{14}, n_Y) + 2,563,672,343,768 + 1,944,427,102,280 + 3 = 4,508,099,469,031`**
  (with canonical `D(10^{14}, n_X) = 87`, `E(10^{14}, n_X) = 59`, `D(10^{14}, n_Y) = 229`).
- **`P = 397,821,610,131,456 + 4,135,099,930,836,992 + 901,351,123,877,888 = 5,434,272,664,846,336`**.

---

## 1. Scheme Description for Theorem A (`zo-colex-drop-p0-4KiB`)

**Index and complement subset.** The index `i ∈ [n_0]` splits by wiring into copy index `c = i mod w` (`15` bits)
and rank `s = ⌊i / w⌋ ∈ [C(m, k)]` (`⌈log_2 C(m, k)⌉` bits), where `k = m − D ≤ D` and `m − k = D ≥ 5`. Let
`S' ⊆ [m]` be the `s`-th `k`-subset in colex order, `S = [m] \ S'` (`|S| = D`), `v' = 1_{S'}`, `v = 1_S = ~v'`.

**Polynomials & Zero-Omission Table.** Copy `c ∈ [w]` defines the homogeneous degree-`D` multilinear polynomial
`f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p` over `F_2`, which vanishes identically for `|y| < D`. Setting `u = ~y`
(`|y| ≥ D ⟺ |u| ≤ k`), define the **truncated colex rank** for ANY `u ∈ {0, 1}^m` (with `s' = min(|u|, k)` and
first `s'` one-bits `0 ≤ p_0 < … < p_{s' − 1} ≤ m − 1`):

    rank_colex(u) = (V(m, s' − 1) if s' > 0 else 0) + Σ_{j=0}^{s' − 1} C(p_j, j + 1).

**Lemma 1 (Exact Bijection and Automatic Overflow-Free Property).**
1. Restricted to `{|u| ≤ k}`, `rank_colex` is a bijection onto `{0, …, V(m, k) − 1}`.
2. For ALL `u ∈ {0, 1}^m` (including `|u| > k`), `0 ≤ rank_colex(u) ≤ V(m, k) − 1`.

*Proof.* For each weight `s ∈ {0, …, k}`, colex ranking maps `s`-subsets bijectively onto `[0, C(m, s))`; offsetting
by `V(m, s − 1)` gives a bijection from `{|u| ≤ k}` onto `[0, V(m, k))`. When `|u| > k`, the first `k` one-bits
form a valid `k`-subset of `[m]`, whose rank lies in `[V(m, k − 1), V(m, k) − 1] ⊆ [0, V(m, k) − 1]`. ∎

Each server stores `V(m, k)` contiguous 4 KiB blocks `T[rank_colex(~y)]_c = f_c(y)` for `|y| ≥ D` (`S_j = w·V(m, k)`),
satisfying `f_c(y) = 1[|y| ≥ D] · T[rank_colex(~y)]_c` (`★`) for all `y ∈ {0, 1}^m`. Put `p_0^{cap} = m − r − 1 = k + r`,
`p_0(q) = min({p ≤ p_0^{cap} : q_p = 1} ∪ {p_0^{cap}})`, and `σ_q : [m − 1] → [m] \ {p_0(q)}` order-preserving.
- **Query:** compute `v' = 1_{S'}`, draw uniform `z ∈ {0, 1}^m`, send `q_1 = z` and `q_2 = z ⊕ ~v'`.
- **Answer:** for all `E ⊆ [m − 1]` (`|E| ≤ r`), read and forward `T[rank_colex(~(q_j ⊕ 1_{σ_{q_j}(E)}))]`.
- **Reconstruct:** compute `β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]`, accumulate bitwise across `w`,
  and select bit `c` via `M(w, 1)`.

---

## 2. Self-Contained Correctness Proof for Theorem A (and Common `DROP-p0` Core of Theorem B)

Fix any database `x`, index `i` (`|S| = D = 2r + 1`), coins `z ∈ {0, 1}^m`, copy `c` (`f = f_c`).

**Lemma 2 (Finite-difference identity and half-ball split).** Letting `q_1 = z`, `q_2 = z ⊕ 1_S`,
`a_S = ⊕_{U ⊆ S} f(z ⊕ 1_U) = Σ_1 ⊕ Σ_2`, where `Σ_j = ⊕_{F ⊆ S, |F| ≤ r} f(q_j ⊕ 1_F)`.
*Proof.* On any monomial `g_T` (`|T| = D`), any `p ∈ S \ T` pairs `U` with `U △ {p}` to cancel; `T = S` factors to `1`.
Since `|S| = 2r + 1` is odd, every `U ⊆ S` satisfies either `|U| ≤ r` or `|S \ U| ≤ r`, exclusively. ∎

**Lemma 3 (Homogeneous-degree Euler identity over F₂).** For all `y' ∈ {0, 1}^m`,
`⊕_{p ∈ supp(y')} f(y' ⊕ e_p) = (|y'| + 1)·f(y') (mod 2)`.
*Proof.* On `g_T` (`|T| = D`), if `T ⊆ supp(y')` then `g_T(y' ⊕ e_p) = 1` iff `p ∈ supp(y') \ T`, giving
`|y'| − D ≡ |y'| + 1 (mod 2)` terms; otherwise both sides vanish. ∎

**Lemma 4 (Coordinate elimination and capped boundary vanishing for all `D + r ≤ m ≤ 2D`).**
Write `q = q_j`, `p_0 = p_0(q)`, `S_j^* = σ_q^{-1}(S \ {p_0})`, `Q_j^* = σ_q^{-1}(supp(q) \ {p_0})`.
1. If `(q_0, …, q_{p_0^{cap}}) = 0`, then `|q| ≤ m − 1 − p_0^{cap} = r`, so `|q ⊕ 1_F|, |q ⊕ 1_{σ_q(E)}| ≤ 2r < D`,
   and all terms vanish identically.
2. If `q_{p_0} = 1` and `p_0 ≥ m − r − 2`, then for any `F ∋ p_0` (`|F| ≤ r`), bit `p_0` of `q ⊕ 1_F` is `0`,
   at most `m − 1 − p_0 ≤ r + 1` bits `> p_0` are `1`, and at most `r − 1` bits `< p_0` are `1`, giving
   `|q ⊕ 1_F| ≤ 2r < D` and `f(q ⊕ 1_F) = 0` identically (so replacing `v_{p_0}` by `ṽ_{p_0}` adds `0`).
3. For `q_{p_0} = 1` and `F ∋ p_0` (`|F| ≤ r`), setting `y' = q ⊕ 1_{F \ {p_0}}`, Lemma 3 expands `f(q ⊕ 1_F)`
   strictly into evaluations `f(q ⊕ 1_{σ_q(E)})` with `|E| ≤ r`. ∎

**Lemma 5 (Exact closed-form `DROP-p0` and zero-omission coefficients `β̃_j(E)`).**
Put `v_{p_0}^{last} = m − r − 3 ≥ 2`, `ṽ_{p_0, j} = (q_{j, 0} ∧ ¬v'_0) ∨ ⋁_{p=1}^{v_{p_0}^{last} − 1} ((q_{j, p} ∧ ¬seen_{j, p − 1}) ∧ ¬v'_p) ∨ (¬seen_{j, v_{p_0}^{last} − 1} ∧ ¬v'_{v_{p_0}^{last}})`,
`allS_j(E) = [E ⊆ S_j^*]`, `u_{1, j}(E) = ṽ_{p_0, j} ∧ [|E \ S_j^*| = 1 ∧ (E \ S_j^*) ⊆ Q_j^*]`,
`parQ_j(E) = |E ∩ Q_j^*| mod 2`, `g_{par} = (¬v'_0) ⊕ ⊕_{p=1}^{m − 1} (q_{1, p} ∨ ¬v'_p)`, `g_{bit, j} = (¬ṽ_{p_0, j}) ∨ g_{par}`.
Setting `β_j^{drop}(∅) = g_{bit, j}`, `β_j^{drop}(E) = (allS_j(E) ∧ g_{bit, j}) ∨ u_{1, j}(E)` (`1 ≤ |E| ≤ r − 2`),
`(allS_j(E) ∧ ((¬ṽ_{p_0, j}) ∨ (|q_j| ⊕ (r − 1) ⊕ parQ_j(E)))) ∨ u_{1, j}(E)` (`|E| = r − 1`),
`(allS_j(E) ∧ ¬(ṽ_{p_0, j} ∧ parQ_j(E))) ∨ u_{1, j}(E)` (`|E| = r`), and
`β̃_j(E) = β_j^{drop}(E) ∧ 1[|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D]`, we have
`⊕_{|E| ≤ r} β̃_j(E) ∧ T[rank_colex(~(q_j ⊕ 1_{σ_{q_j}(E)}))] = Σ_j` identically.

*Proof.* By `(★)` and Lemma 4, reduce to `q_{j, p_0} = 1` and collect mod-2 coefficients of `f(q ⊕ 1_{σ_q(E)})` from
direct (`E ⊆ S^*`), diagonal Euler (`|E| ≤ r − 1`), and off-diagonal Euler (`F' = E \ {e}`, `F' = E ∪ {e}`) terms:
- `|E \ S^*| ≥ 2`: all vanish.
- `E \ S^* = {e^*}`: only `F' = E \ {e^*}` contributes `[e^* ∈ Q^*] = u_{1, j}(E)` (disjoint from `allS_j`).
- `E ⊆ S^*`: `|E| = r` gives `1 ⊕ parQ_j(E)`; `|E| = r − 1` gives `|q_j| + (r − 1) + parQ_j(E) (mod 2)`;
  `|E| ≤ r − 2` gives `|q_j| + |S_j^* \ Q_j^*| = |supp(q_j) ∪ S| (mod 2)`, which is identical on both servers and
  equals `g_{par}` whenever either `ṽ_{p_0, j} = 1` (since `(q_{1, 0}, v_0) = (1, 0) ⇒ ṽ_{p_0, 1} = ṽ_{p_0, 2} = 0`). ∎

**Lemma 6 (Compressed-coordinate weight-threshold identity).**
With `q'_{j, e} = seen_{j, e} ∧ q_{j, e + 1}` (`e < p_0^{cap}`) and `q'_{j, e} = q_{j, e + 1}` (`e ≥ p_0^{cap}`),
`q'_{j, e} = q_{σ_q(e)}` holds for ALL `q ∈ {0, 1}^m` and ALL `e ∈ [m − 1]`. Writing `c_E = Σ_{e ∈ E} q'_{j, e}`,
`ge_j[t] = 1[|q_j| ≥ t]`, `ge_cnt_j(E, u) = 1[c_E ≥ u]`:
1. `|q_j ⊕ 1_{σ_q(E)}| ≥ D ⟺ |q_j| ≥ D − |E| + 2·c_E`, with active thresholds in `[D − r, min(m, D + r)]`.
2. `1[|q_j ⊕ 1_{σ_q(E)}| ≥ D] = ge_j[D + s] ∨ ⋁_{u=0}^{s − 1} ((¬ge_cnt_j(E, u + 1)) ∧ ge_j[D − s + 2u])` (dropping terms `> m`).
3. For `s = 2`, `E = {a, b}`: `(ge_j[D + 2] ∨ ((q'_{j, a} ⊕ q'_{j, b}) ∧ ge_j[D])) ∨ ((¬ge_cnt_j(E, 1)) ∧ ge_j[D − 2])`.
4. For prefix `E = {0, …, s − 1}` (`2 ≤ s ≤ r`) and `1 ≤ u ≤ s`: `ge_cnt_j(E, u) = 1[|q_{j, 0..s}| ≥ u + 1]`. ∎

---

## 3. Privacy

In Theorems A and B, `q_1 = z` is uniform on `{0, 1}^m` independent of `i`, and `q_2 = z ⊕ 1_S` is also uniform on
`{0, 1}^m` independent of `i` (`ε_p = 0`).

---

## 4. Circuits and Whole-Range Gate Count Proofs for Theorem A

### 4.1 Preprocessing (`G_{P,j} = w·D·V(m, k − 1)`)
For each copy `c ∈ [w]`, Pruned Yates Subset Zeta Transform updates `table[y] ← table[y] ⊕ table[y ⊕ e_i]` iff
`|y| ≥ D + 1`, `y_i = 1`, and `|y ∩ {i + 1, …, m − 1}| ≤ D − 1`. Every `y` with `|y| ≥ D + 1` (`V(m, k − 1)`
blocks) has exactly `D` such coordinates `i`, giving exact `G_{P,j} = w·D·V(m, k − 1)`. ∎

### 4.2 Answer (`GA_zo(m, D)` and exact `B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`)
- **Worst-case distinct blocks `B_j` and used bits `U_j`:** Clearly `B_j ≤ R_j = V(m − 1, r)` and `U_j ≤ w·V(m − 1, r)`.
  At `q = 1^m`, `p_0(1^m) = 0`, so every `E ⊆ [m − 1]` (`|E| ≤ r`) gives `y_E = 1^m ⊕ 1_{σ_{1^m}(E)}` with
  `|y_E| = m − |E| ≥ m − r ≥ D` (since `m ≥ D + r`), hence `|~y_E| = |E| ≤ r ≤ k`. By Lemma 1, all `V(m − 1, r)`
  addresses are strictly pairwise distinct blocks in `[0, V(m, k))`, attaining exact `B_j = V(m − 1, r) ≤ V(m, k)`
  and `U_j = w·V(m − 1, r) ≤ S_j` across the entire range `D + r ≤ m ≤ 2D`. ∎
- **Exact `GA_zo(m, D) = g_zq + g_ts + g_st + g_tk + g_A + V(m − 1, r)·G_adder(m, k)`:**
  1. `g_zq = 2·p_0^{cap} − 3`: `zero_q[2..p_0^{cap}]` and `first_q[2..p_0^{cap} − 1]` (`p_0^{cap} = k + r ≥ 4`).
  2. `g_ts + g_st + g_tk`: LSB `(zero_q, st_pos)` automaton with exact algebraic cutoff at `p = p_0^{cap} = k + r`
     (`w_zero ≥ k`). By Hamming-sphere symmetry on `{0, 1}^L`, `st_pos(~E, j) = st_pos(E, L − j)` for exactly
     `P_anti(L, r)` unordered pairs `{E, ~E}` (`0` pairs for `L > 2r`), with zero other collisions.
  3. `g_A`: bit-slice XORs of mutually exclusive `tk_p(j)` over `p ≥ j + 1` where `(C(p, j + 1) >> bit) & 1 = 1`;
     two bits collide iff they share the exact prefix mask `nm` (`seen_prefixes`), multiplied by `V(p, r)` (plus
     `C(p, p − j)` when `p < p_0^{cap}` and `0 ≤ p − j < r`).
  4. **Exact leaf-local Phase 3 (`V(m − 1, r)·G_adder(m, k)`, universal across all `D + r ≤ m ≤ 2D`):**
     For every leaf `E ⊆ [m − 1]` (`|E| ≤ r`), `_emit_colex_leaf_adder(c, m, k, st_final, A, bounds_cache)` builds
     `B_0(s') = V(m, k − 1) ⊕ ⊕_{j=0}^{k − 1} (st_final[j] ∧ (V(m, k − 1) ⊕ V(m, j − 1)))` using a **leaf-local**
     XOR table `b0_memo` (completely separate from global `c.memo`), and then adds `A[0], …, A[k − 1]` using a
     **non-memoizing, non-folding** gate emitter `_make_raw_lgate(c)` (which only propagates static `ZERO_L`/`ONE_L`
     constants and NEVER consults global `c.memo` or folds `wa == wb` / same-parent pairs) guided by the exact
     `E`-independent contiguous-interval colex bit-bounds `_colex_bit_bounds(m, k, j, bit)` (`Σ_{t < j} C(p_t, t + 1)`
     ranges bijectively over `[0, C(p_j, j) − 1]`).
     *Universal exactness proof for ALL `D + r ≤ m ≤ 2D`:*
     - **(a) Non-constancy and pairwise distinctness of `st_final[0..k − 1](E)`:** At `q_0 = 1`, `p_0(q) = 0`, so
       `y_E(q)_0 = 1` (`v_E(q)_0 = 0`) and `(v_E(q)_1, …, v_E(q)_{m − 1}) = (~q_1, …, ~q_{m − 1}) ⊕ E` ranges
       surjectively over ALL `{0, 1}^{m − 1}`. Because `st_final[j](E) = 1[|v_E(q)| = j]`, as `q` varies over
       `{q_0 = 1}` every weight `0 ≤ j ≤ k − 1 < m − 1` is attained (`m − 1 ≥ D + r − 1 ≥ k + 2r − 1 ≥ k`), so
       the `k` indicators `st_final[0](E), …, st_final[k − 1](E)` are non-constant (`∉ {ZERO_L, ONE_L}`) and
       mutually exclusive (hence pairwise distinct modulo complement) for EVERY leaf `E`. Consequently, `b0_memo`
       keys inside `B_0(s')` match iff the static binary masks of two bit positions agree, executing the **identical**
       sequence of `b0_memo` insertions as `G_adder_colex(m, k)` on fresh symbolic wires.
     - **(b) Exact `ZERO_L`-support of `A[j][bit](E)`:** For any `j ∈ [k]` and `bit`, `A[j][bit](E)` is built by
       XORing mutually exclusive indicators `tk_p(j)` over `p ∈ {j + 1, …, m − 1}` with `(C(p, j + 1) >> bit) & 1 = 1`.
       On `{q_0 = 1}`, `v_E[1..m − 1]` covers all `{0, 1}^{m − 1}`, so every `p ≥ j + 1 ≥ 1` has a non-empty witness
       where `v_E[p] = 1` and `|v_E[0..p − 1]| = j`. Hence `A[j][bit](E) = ZERO_L` **if and only if**
       `∀ p ∈ {j + 1, …, m − 1}, ((C(p, j + 1) >> bit) & 1) = 0`, and is a non-constant wire (`∉ {ZERO_L, ONE_L}`)
       otherwise — matching the exact `ZERO_L` pattern of `A_s[j][bit]` in `G_adder_colex(m, k)` for EVERY `E`.
     - **(c) Non-negated polarities (`ng = 0`) of `st_final[j](E)` and `A[j][bit](E)`:** Every `st_pos`, `take_pos`,
       `skip_pos`, `a_map`, and `b_map` wire is produced by an `AND`/`AND_NOT`/`XOR` whose truth table has bit `0`
       equal to `0` (hence `ng = 0` inductively on `p`). Whenever `comb(p, j + 1) > 0` (`p ≥ j + 1 ≥ 1`),
       `{0, …, min(p − 1, k − 1)} ⊆ st_pos`, so `j ∈ take_pos` always holds and `zero_q[p + 1]` only enters a
       two-term `tk` built with `allow_neg_out = (p == 1)`: for `p ≥ 2` this forces `ng = 0`, while for `p = 1`
       (`j = 0`, `comb(1, 1) = 1`, bit `0` only) `A[0][0]` is subsequently XORed with `p = 3` (`m − 1 ≥ 6`,
       `comb(3, 1) = 3`) using `allow_neg_out = False`. Thus every `st_final[j](E)` and every non-`ZERO_L`
       `A[j][bit](E)` has exact polarity `ng = 0`, matching `st_s` and `A_s` in `G_adder_colex(m, k)` identically.
     - **(d) Zero cross-leaf/cross-phase sharing, zero folding, and 100% reachability:** Because `b0_memo` is freshly
       allocated per leaf and `_make_raw_lgate` never consults global `c.memo` and never folds `wa == wb` or
       same-parent pairs (even on `A`-only sum gates such as bit `0` of `(8, 5)`), every non-`ZERO_L` call to
       `rlgate` with `table ∈ {XOR, AND_NOT, AND}` appends exactly one new gate whose output depends on both inputs.
       By structural induction on `(j, bit)`, every gate created in `b0_memo` feeds `B_0[bit]` into stage `j = 0`,
       every `s12` feeds `out[bit]`, every `c12`/`c3`/`carry` (only created when `bit < new_w − 1` and `can_cout`)
       feeds `out[bit + 1]`, and every `out[bit]` feeds either stage `j + 1` or the final output `addr_w[bit]`.
       Hence **100% of Phase-3 gates are reachable** and every leaf `E` (`V(m − 1, r)` leaves total) emits
       **identically `G_adder(m, k)`** gates across the entire theorem range `D + r ≤ m ≤ 2D`. Moreover, because
       `m − 1 ≥ 3r > 2r`, `P_anti(m − 1, r) = 0`, so all leaves are distinct and zero gates are ODC-removable.
  Verified `DIFF == 0`, `dead == 0`, singleton `{G_adder(m, k)}` across all **10** cases `(7,5)..(14,7)` and `(13,9)`,
  standalone `_emit_colex_leaf_adder` functional exactness across all `2^m` inputs on `(7,5), (8,5), (9,5), (10,7)`,
  and `total_odc_removable == 0` under `odc_scan.py` (`const_replaceable = input_wire_replaceable = not_absorbable = 0`) on `(7, 5)` and `(8, 5)`.

### 4.3 Query (`G_Q = U(m, k) + m`) and Whole-Range Unranker Proof
`build_zo_query(m, D)` decomposes into two disjoint stages:
1. **Coin-free complement unranking `build_unrank_circuit(m, D')` (`D' = k = m − D`, exact procedure-defined count
   `U(m, D')` gates):** takes ONLY the rank `s` (`b = ⌈log₂ C(m, D')⌉` wires, **zero coins**) and computes the
   non-negated indicator wires `v' = 1_{S'} ∈ {0, 1}^m` (`|S'| = D'`).
2. **Coin masking (`m` gates, exact closed-form):** takes `z_0, …, z_{m − 1}` (`m` uniform coins) and computes
   `q_{2, p} = XNOR(z_p, v'_p)` (`p ∈ [m]`), strictly disjoint from `build_unrank_circuit(m, D')` (`q_1 = z` is pure
   wiring), giving exact `G_Q = U(m, D') + m`.

**Uniform structural colex unranking `build_unrank(c, s, m, D')` (for all `m, D'` with `D' ≥ 1`, `m − D' ≥ 5`).**
In both Theorem A (`D' = k = m − D ⇒ m − D' = D ≥ 5`) and Theorem B (`m = 2D − 1, D' = D − 1 ⇒ m − D' = D ≥ 5`),
the condition `m − D' ≥ 5` holds universally (no Rule-5b stay-folding exception ever applies). Keep physical state
flags `τ_1, …, τ_{D'}` only for non-zero remaining counts `t ∈ {1, …, D'}` (initially `τ_{D'} = 1`; the absorbing done
state `t = 0` emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D')⌉`
wires. All internal wires are tracked as signed literals `(wire, polarity)` while every final output `v'_p` is emitted
non-negated (`allow_neg_out = False` on the final OR). At compile time the builder maintains, for each reachable *true*
remaining count `t* ∈ {0, 1, …, D'}`:
- a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing soundly to the enclosing hull
  `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`; block splits via `split_blocks_c` over `width`-bit
  blocks collapse soundly to `[(k << width, ((ke + 1) << width) − 1)]` whenever `ke − k > BLOCK_CAP = 4`),
- a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending.

At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
- **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if max is `1`), and
  replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
- **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
  - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`. If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken.
  - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
    and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
    `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
    - *Rule 3:* Whenever `j ≥ r_t`, `P_t = ∅`, `k_j = 1`, bit `j` of `C(p, t)` is `0`, and
      `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`) and mark bit `j` in `M_skip`.
- **Rule 5 (sound guard omission).** Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
  `t' ∈ dom(I) \ {t}` (including `t' = 0`), either:
  (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)`, or
  (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
  Otherwise set `ι_t = τ_t ∧ c_{w_t}`. Set `v'_p = ∨_{t ∈ T} ι_t` (`allow_neg_out = False` on the final OR), and
  update each `t ∈ {1, …, D'}` reachable at `p − 1` by `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}` (`allow_neg_out = False` at
  `p = 1, t = 1` so `v'_0` is non-negated).
- **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p − 1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
  - *Rule 1 (skip `t = 1`):* State `t = 1` enters absorbing `t* = 0`, emitting zero residual-update gates.
  - *Rule 2 (no high-bit clearing):* For `t ≥ 2`, update only bits `j < min(b_{p − 1}, w_t, r_t)`.
  - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
    `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))`. Rule 4b is eligible at `(p, t, j)` only when every `j_1 ∈ P_t` satisfies
    `(j_1 ≥ r_t ∧ j < j_1)` or `(j_1 = j ∧ k_j = 1)`. When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`,
    set `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j` (since `j ≤ r_t − 2 ⇒ s_min + 2^j < C(p + 1, t)`, ONLY `j = r_t − 1`
    can satisfy `s_min + 2^j ≥ C(p + 1, t)`, structurally enforcing `|P_t| ≤ 1`). When `s_min + 2^j ≥ C(p + 1, t)`,
    `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` solely on `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`, whose
    residual `y = s − C(p, t)` lies in `[y_min, y_max]`. Require `y_max < 2^j` and verify the forced-take chain
    `(p − u, t − u)` for `u = 1, 2, …` (updating `y_min ← y_min − C(p − u, t − u)`, `y_max ← y_max − C(p − u, t − u)`):
    if at every step `y_min ≥ C(p − u, t − u)` and `y_max < 2^j` until `t − u = 1` or `⌈log₂ C(p − u, t − u − 1)⌉ ≤ j`,
    replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0` (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).

**Whole-range simulation invariant and proof of correctness for all `m − D' ≥ 5, D' ≥ 1`.**
For any valid rank `s_0 ∈ [0, C(m, D'))`, let `S' ⊆ [m]` be the `s_0`-th `D'`-subset in colex order, and at the start
of step `p` let `(t*, r*)` be the exact mathematical greedy state (`t* = |S' ∩ {0, …, p}|`, `r* ∈ [0, C(p + 1, t*))`),
and `s_bus = int(s[:b_p])`. By downward induction on `p = m − 1, …, 0`, every valid input satisfies:
- **(I1):** For every `t ∈ T` (`t ∈ {1, …, D'}`), `τ_t = [t* = t]` strictly (all `τ_t = 0` when `t* = 0`).
- **(I2):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`, or `δ = 2^j` with `j ∈ P_{t*}`,
  `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract (`C(p − u, t* − u) ≤ r*_u < 2^j` until
  `t* − u = 1` or `r_{t* − u} ≤ j`).
- **(I3):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`).

*Proof of induction.*
- *Base (`p = m − 1`):* `t* = D'`, `r* = s_0 ∈ [0, C(m, D'))`, `τ_{D'} = 1`, `s_bus = s_0 ∈ I_{D'}`, `δ = 0`,
  `P_{D'} = ∅`. Thus (I1)–(I3) hold.
- *Step `p` comparisons & guard omission:* When `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: exact under Rule 3 because
  `P_{t*} = ∅ ⇒ δ = 0`, and any `r* < C(p + 1, t*)` with higher bits matching `C(p, t*)` cannot have bit `j` set
  (since `(C(p, t*) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t*)`), so forcing `c_{j+1} = c_j` preserves `[r* ≥ C(p, t*)]`;
  exact under `δ = 2^j` because Rule 3 is disabled and the forced-take contract guarantees `C(p, t*) ≤ r* < 2^j`, so
  `r* + 2^j ≥ C(p, t*)` and `r* + 2^j < 2^{j+1} ≤ 2^{w_{t*}}` (no wraparound mod `2^{w_{t*}}`). For every active
  `t ≠ t*`, (I3) gives `s_bus ∈ I_{t*}`: clause (a) forces `(s_bus mod 2^{w_t}) & ¬M_skip < C(p, t) ⇒ c_{w_t} = 0` so
  `ι_t = 0 = τ_t ∧ c_{w_t}`; clause (b) (`t = 1, t* ≥ 1`) fires `c_{w_1} = 1` only when
  `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already sets `v'_p = 1`, while
  `t = 1` writes zero bits of `s` (Rule 1) and leaves `stay_1 = τ_1 ∧ ¬ι_1 = 0` unchanged (since `τ_1 = 0` by (I1)).
  Hence `v'_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S']`, and `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact for all `t ≥ 2`.
- *Preservation to `p − 1`:* Exactness of `ι_t` (`t ≥ 2`) and `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]` preserves (I1)
  strictly. Only `ι_{t*}` (`t* ≥ 2`) updates `s`. When Rule 4b does not apply to `(t*, j)`, `s_j ⊕ (c_j ⊕ k_j)` is the
  exact bit `j` of `(s_bus − C(p, t*)) mod 2^{r_{t*}}`. When Rule 4b fires at `(p, t*, j)`, if `c_j = 1` then replacing
  `c_j ⊕ k_j` by `1 − k_j` is algebraically exact (`δ' = 0`); if `c_j = 0`, then `r* ∈ [s_min, min(C(p + 1, t*) − 1, s_min + low − 1)]`,
  so `y = r* − C(p, t*) ∈ [y_min, y_max]` has `y < 2^j` (bit `j` of `y` is `0`), flipping bit `j` adds exactly `+2^j`
  (setting `δ' = 2^j`, `j ∈ P_{t* − 1}`), and the verified chain ensures `C(p − u, t* − u) ≤ r*_u < 2^j` holds at every
  subsequent step until `t* − u = 1` (absorbed into `t* = 0`) or `r_{t* − u} ≤ j` (truncated away by Rule 2). When
  entering step `p` with existing `δ = 2^{j_1}` (`j_1 ∈ P_{t*}`), the eligibility guard prevents any conflicting second
  shift: if `j_1 ≥ r_{t*}`, bit `j_1` lies above the updated low `r_{t*}` bits so subtracting `C(p, t*)` on bits `< r_{t*}`
  with `r* < 2^{j_1}` leaves `s_bus mod 2^{r_{t*}} = r* − C(p, t*)` (`δ' = 0`); if `j_1 < r_{t*}`, subtracting `C(p, t*)`
  on `[0, r_{t*})` with `r* < 2^{j_1}` preserves `δ' = 2^{j_1}` (and if `j_1 = j` with `k_j = 1`, `c_j = 1` identically
  so omitting the flip is exact). Thus (I2) is preserved. Finally, every true transition (`t* = 0` staying or receiving
  `t* = 1`; `t* = t` staying with `δ = 0, s_bus mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` on `[C(p, t + 1), hi_cap]`)
  is soundly over-approximated by `_sub_top` / `_shift_blk` (which subtracts `C(p, t + 1)` mod `2^{r_{t+1}}`, preserves
  high bits `≥ r_{t+1}`, and unions `+2^{sj}` for every `sj ∈ shifts_in` — note `|shifts_in| ≤ 1` since Rule 4b
  only fires at `j = r_t − 1` (`j ≤ r_t − 2 ⇒ s_min + 2^j ≤ C(p, t) + 2^{r_t − 1} − 1 < C(p, t) + C(p, t − 1) = C(p + 1, t)`)
  and `y < 2^j ⇒ y + 2^j < 2^{r_t} = step_r` never wraps mod `step_r`), followed by monotone hull merges
  `split_blocks_c` / `merge_iv_c` and mod `2^{b_{p − 1}}` reduction, preserving (I3). ∎

**Exact procedure-defined counts across all listed Theorem A & B native points:**

| Point | `(m, D)` | `D'` | `U(m, D')` | `G_Q` | `G_adder` / `G_A` | `G_{β,zo}(m, D)` |
|---|---|---:|---:|---:|---:|---:|
| `ZO34D17` | `(34, 17)` | `17` | `9,328` | `9,362` | `2,135` / `58,108,351,508` | `1,470,792,923` |
| `ZO32D17` | `(32, 17)` | `15` | `7,564` | `7,596` | `1,662` / `27,052,217,869` | `858,811,093` |
| `ZO33D17` | `(33, 17)` | `16` | `8,327` | `8,360` | `1,901` / `40,045,760,095` | `1,128,903,623` |
| `ZO31D17` | `(31, 17)` | `14` | `6,910` | `6,941` | `1,502` / `18,241,684,535` | `647,160,061` |
| `ZO30D15` | `(30, 15)` | `15` | `6,246` | `6,276` | `1,637` / `5,043,349,571` | `146,965,572` |
| `AP29D15` / `_b2` | `(29, 15)` | `14` | `5,569` | `5,598` | `—` / `219` | `113,087,862` |
| `AP33D17` | `(33, 17)` | `16` | `8,327` | `8,360` | `—` / `251` | `1,128,903,623` |

`small_case_test()` exhaustively evaluates `build_unrank_circuit` on **100% of all valid inputs** across 10 small
cases `(7,2), (8,3), (9,4), (10,5), (10,3), (11,4), (12,5), (13,6), (17,8), (21,10)` (`380,439` inputs), verifies
(I1)–(I3) at every step on `(7,2), (8,3), (9,4), (10,3)`, and confirms **16/16** target-fired rule-level branches
(`missing = []`):

| Construction branch | Exhaustive small firings | All target firings | Exhaustive `(m, D')` cases firing it |
|---|---:|---:|---|
| `block_hull_collapse` | `2` | `363` | `(21,10)`×2 |
| `carry_kb0` | `1,160` | `9,915` | `(7,2)`×13, `(8,3)`×22, `(9,4)`×31, `(10,5)`×46 |
| `carry_kb1` | `1,162` | `9,410` | `(7,2)`×15, `(8,3)`×29, `(9,4)`×47, `(10,5)`×61 |
| `const_zero` | `50` | `91` | `(7,2)`×2, `(8,3)`×3, `(9,4)`×4, `(10,5)`×5 |
| `iv_hull_collapse` | `1` | `19` | `(21,10)`×1 |
| `rule1_skip_t1` | `68` | `98` | `(7,2)`×5, `(8,3)`×5, `(9,4)`×5, `(10,5)`×5 |
| `rule2_trim_rem_w` | `310` | `1,391` | `(7,2)`×5, `(8,3)`×10, `(9,4)`×15, `(10,5)`×20 |
| `rule3_cap_prefix_skip` | `21` | `112` | `(7,2)`×1, `(8,3)`×1, `(9,4)`×1, `(10,5)`×1 |
| `rule4_normal_kb0` | `935` | `9,022` | `(7,2)`×5, `(8,3)`×11, `(9,4)`×18, `(10,5)`×33 |
| `rule4_normal_kb1` | `848` | `8,167` | `(7,2)`×6, `(8,3)`×16, `(9,4)`×31, `(10,5)`×42 |
| `rule4b_1step_kb0` | `18` | `168` | `(8,3)`×1, `(9,4)`×2, `(10,5)`×2, `(10,3)`×1 |
| `rule4b_1step_kb1` | `24` | `116` | `(8,3)`×1, `(9,4)`×1, `(10,5)`×2, `(10,3)`×1 |
| `rule4b_multistep_kb1` | `7` | `75` | `(13,6)`×1, `(17,8)`×2, `(21,10)`×4 |
| `rule4b_pend_skip` | `18` | `319` | `(13,6)`×2, `(17,8)`×4, `(21,10)`×12 |
| `rule5_guarded` | `363` | `1,483` | `(7,2)`×7, `(8,3)`×13, `(9,4)`×18, `(10,5)`×23 |
| `rule5_unguarded` | `15` | `6` | `(7,2)`×3, `(8,3)`×2, `(9,4)`×2, `(10,5)`×2 |

### 4.4 Reconstruct (`G_R = G_{β,zo}(m, D) + w·(4B − 1) + 3(w − 1)`)
`add_zo_drop_p0_betas_both` implements Lemmas 5 and 6 in four sub-stages:
- **(a) `DROP-p0` core (`G_β^{drop}(m, D)`):** shared `dv`, `q1_pref` (saving `q1_pref_mr1`), `q1_par`, `g_par`,
  `tail_nvq_qq`; per-server `seen`, `ṽ_{p_0}`, `q'`, `v'`, `g_bit`; subset `allS` (minus `2^r − 1 − r` shared tail
  gates), `u_1`, `parQ` (skipping server-2 pure tail `parq_{skip}`), and `β^{drop}` (reusing `q1_pref`, `s0_padj_tail`
  with exact `r mod 2` polarity flip on server 2 since `(|q_2| + r − 1 + parQ_2) − (|q_1| + r − 1 + parQ_1) ≡ r (mod 2)`,
  and `s0_parq_full`).
- **(b) Threshold popcount DP (`2·g_{thresh}(m, D) − 2·p_0^{cap}`):** universally `i_{last, t=1} = m − r = p_0^{cap} + 1`,
  reusing `seen_{j, i − 1}` (`2 ≤ i ≤ p_0^{cap}`), parity overrides `q1_pref_mr1` / `q1_par ⊕ (1 − (r mod 2))` at
  `i = m − r`, and `q'_{j, i − 2}` at `t = 2` (`2·p_0^{cap}` saved ANDs).
- **(c) Subset counters (`2·g_{gecnt}(m, D)`):** reusing `dp_j[s + 1, u + 1]` on prefix subsets `E = {0, …, s − 1}`
  by Lemma 6(4).
- **(d) Threshold selectors + final ANDs (`2·g_{comb}(m, D) + new_par_0 + new_par_1`):** Lemma 6(2)–(3) reusing `parQ_j`.
Bitwise accumulation across `w` bits takes `w·(4B − 1)` gates, plus `M(w, 1)` (`3·(w − 1)` gates).

---

## 5. Self-Contained Proofs of Theorems B & C (`antipodal-drop-p0-4KiB`, `zo-ap-mix-4KiB`)

### 5.1 Theorem B: Block-Parallel Antipodal `DROP-p0` (`m = 2D − 1`, `b = 2^s`, `w_b = b·w`)
Let `fold : {0, 1}^m → {0, 1}^{m − 1}` be `fold(y)_p = y_p ⊕ y_{m − 1}`. Each `u ∈ {0, 1}^{m − 1}` has preimage
`{u‖0, (~u)‖1}`; since `|u‖0| + |(~u)‖1| = 2D − 1`, **exactly one** representative `y_hi(u)` has weight `≥ D`, so
`f_c(y) = 1[|y| ≥ D]·f_c(y_hi(fold(y)))` for every `y ∈ {0, 1}^m` and every copy `c ∈ [w_b]`.

- **Layout (zero duplication, zero gaps):** Partition the `w_b = b·w` copies into `b = 2^s` banks of `w` bits
  (`c = t·w + c_0`, `t ∈ [b]`, `c_0 ∈ [w]`). Server `j` stores bank `t` contiguously in blocks
  `[t·2^{m − 1}, (t + 1)·2^{m − 1})`, with block `t·2^{m − 1} + int(u)` holding `(f_{t·w + c_0}(y_hi(u)))_{c_0 ∈ [w]}`.
  Total storage is `S_j = b·w·2^{m − 1} = w_b·2^{m − 1}` bits (`b·2^{m − 1}` aligned 4 KiB blocks).
- **Preprocessing:** Each of the `w_b` independent bit slices runs Pruned Yates on `{|y| ≥ D}`, outputting
  `T_t[u]_{c_0} = table[y_hi(u)]` in exact `G_{P,j} = w_b·D·V(m, D − 2)` XOR gates (since `m − D − 1 = D − 2`).
- **Answer (`G_{A,j} = 54` for `r = 2`, `32r − 5` for `r ≥ 3`, shared ONCE across all `b` banks!):**
  Because `p_0^{cap} = 3r < 4r = m − 1`, `σ_q(m − 2) = m − 1` unconditionally, so `fold(q ⊕ 1_{σ_q(E)})_p = (y_p ⊕ q_{m − 1}) ⊕ e_{last}`.
  `build_ap_answer(D)` computes: `u_0[0..4r − 1]` (`4r` XORs), `¬u_0` (`4r` NOTs), `seen[1..3r − 1]` (`3r − 1` ORs),
  `¬q_{m − 1}` (`1` NOT), `b10, ¬b10` (`2(3r − 1)`), `b01, ¬b01` (`2(3r)`), `nand, b11` (`2(3r − 1)`), and
  `¬b11` (`3r − 1` iff `r ≥ 3`, since `{p − 1, p, m − 2}` has size `3`), totaling `29r − 4 = 54` (`r = 2`) and
  `32r − 5` (`r ≥ 3`), with all standalone NOTs feeding primary read-address wires directly (0 ODC).
  The resulting `(m − 1)`-bit address `addr_j(E)` is **fanned out with 0 extra gates** to all `b` bank read nodes
  `t ∈ [b]` via hard-wired constant bases `t·2^{m − 1}`! Since `p_0(q) ∉ σ_q(E_1) ∪ σ_q(E_2)` implies
  `addr_j(E_1) ≠ addr_j(E_2)` for `E_1 ≠ E_2` and the `b` banks are disjoint, all `b·V(m − 1, r)` read blocks are
  strictly pairwise distinct on EVERY execution (`R_j = B_j = b·V(m − 1, r)`, `U_j = C_{a,j} = w_b·V(m − 1, r)`).
- **Query & Reconstruct:** Because `w_b = 2^{15 + s}` is a power of two, `i ∈ [w_b·C(m, D)]` splits by wiring into
  `c = i mod w_b` (`15 + s` bits) and `s_rk = ⌊i / w_b⌋`. Thus `G_Q = U(m, D − 1) + m`, and `Reconstruct` computes
  `G_{β,zo}(m, D)` **once** and accumulates across all `w_b` copies followed by `M(w_b, 1)`:
  `G_R = G_{β,zo}(m, D) + w_b·(4·V(m − 1, r) − 1) + 3·(w_b − 1)`.

### 5.2 Theorem C: `1 + 1` Direct Sum `ZO(m_1, D_1) ⊕ AP(D_2, s_2)`
Partition `n_mix = n_1 + n_2` bits into Bank 1 (`ZO(m_1, D_1)` on `[0, n_1)`) and Bank 2 (`AP(D_2, s_2)` on
`[n_1, n_mix)`). Canonical `E(n_mix, n_1)` computes `is_2 = [i ≥ n_1]` and `i_2 = (i − n_1) mod 2^{l_mix}`:
- Bank 1 receives the low `l_1` wires of `i` directly (`0` extra `D` gates); when `i < n_1` this is exact, and when
  `i ≥ n_1` Bank 1's coins `z_1` still make `(q_{1, 1}, q_{1, 2})` perfectly uniform on `{0, 1}^{m_1}`, all Colex
  addresses remain strictly in `[0, V(m_1, k_1))` (Lemma 1), and `M(2, 1)` selects Bank 2's output bit.
- Bank 2 receives `i_2[:l_2]` directly; when `i < n_1` Bank 2's coins `z_2` preserve perfect privacy and all folded
  addresses remain in `[0, b_2·2^{m_2 − 1})`.
- Both banks are distinct schemes running once with independent coins: zero duplicated query-only subcircuits,
  `ε_c = ε_p = 0`, `G_Q = G_{Q,1} + G_{Q,2} + E(n_mix, n_1)`, `G_R = G_{R,1} + G_{R,2} + 3`, and per-server quantities
  sum directly.

---

## 6. No-Padding Verification (`rules.md` §5) and Local Audit Summary

Every listed native point satisfies all five no-padding rules of `rules.md` §5:
1. **No unused stored bits:** Every block of `ZO` (`|y| ≥ D`) is read at `E = ∅` on `q = y`; every block `(t, u)` of
   `AP` is read at `E = ∅` on `q = u‖0`.
2. **No ignored or duplicate message bits:** Every query bit enters `Answer_j`; every answer block enters `Reconstruct`
   with a distinct non-constant coefficient `β̃_j(E)`.
3. **No removable gates or reads (`checkers/odc_scan.py`: `total_odc_removable == 0`):**
   - `ZO` Preprocess (`(5, 3)`), Answer (`(7, 5)` `923` gates, `(8, 5)` `2,589` gates), Unrank (`(7,2),(8,3),(9,4),(10,3)`),
     and Reconstruct betas (`(7, 5)` `648` gates, `(8, 5)` `874` gates): **0 removable gates**.
   - `AP` Answer (`(9, 5)` `54` gates): **0 removable gates**.
   - Zero duplicated query-only subcircuits (`AP29D15_b2` runs its `219`-gate address generator ONCE across both banks).
4. **No static duplicate reads:** `B_j = R_j` is attained at `q = 1^m` for Theorem A (§4.2) and on every query for
   Theorem B (§5.1).
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

`python3 submission/costs.py` with `{"mode": "small_case_test"}` runs **`434,157`** exact assertions in ~4.6 s
verifying all formulas, invariants (I1)–(I3), `16/16` unranker branch coverage, all 10 Colex Answer cases
`(7,5)..(14,7)` + `(13,9)`, all 9 Reconstruct cases `(7,5)..(14,7)`, `AP` Answer on `D ∈ {5, 7, 9, 11}`, end-to-end
two-server PIR for `ZO` and for the Theorem C `1·ZO(7,5) + 1·AP(9,5, b=2)` mix across both banks.
`checkers/depir_point.py` passes (`passed: true`) with exact match on all five headline scores.

---

## 7. Relation to Published Work

Our construction builds on the classical two-server information-theoretic PIR literature (Chor, Goldreich, Kushilevitz,
and Sudan, *Private Information Retrieval*, FOCS 1995 / JACM 1998; Beimel, Ishai, and Malkin, *Reducing the Servers'
Computation in Private Information Retrieval: PIR with Preprocessing*, CRYPTO 2000; Woodruff and Yekhanin, *A Geometric
Approach to Information-Theoretic Private Information Retrieval*, CCC 2005; Dvir and Gopi, *2-Server PIR with
Sub-Polynomial Communication*, STOC 2015 / JACM 2016) and adapts low-degree multilinear / Reed–Muller polynomial
evaluation over `F_2` to exact, gate-counted, 4 KiB-aligned concrete two-server DEPIR in the `S ≤ 4n` storage regime:

1. **Zero-Omission Truncated Colex `DROP-p0` (Theorem A):** Unlike standard full-cube Reed–Muller evaluation
   (`2^m` stored blocks, `S / n_0 = 2^m / C(m, D)`) or antipodal folding (`2^{m − 1}` stored blocks at `m = 2D − 1`),
   storing only the `V(m, m − D)` evaluations with `|y| ≥ D` cuts server storage by `2^m / V(m, m − D)` (`1.74×` at
   `m = 34, D = 17` and `2.30×` at `m = 32, D = 17`) while preserving the exact capped mod-2 Euler coordinate-drop
   read count `R_j = B_j = V(m − 1, r)` across `D + r ≤ m ≤ 2D`. Our truncated colex ranker maps all `2^m` query
   neighbors into `[0, V(m, k))` in-bounds without range clamps, with exact leaf-local Phase 3 gate count
   `V(m − 1, r)·G_adder(m, k)` and Pruned Yates preprocessing `w·D·V(m, k − 1)`.
2. **Block-Parallel Antipodal `DROP-p0` (Theorem B) and `1 + 1` Hybrid Direct Sum (Theorem C):** Packing `b = 2^s`
   4 KiB banks under a single shared `(32r − 5)`-gate folded coordinate-drop address generator eliminates query-only
   subcircuit duplication (`rules.md` §5 kind 3) while providing a fine-grained storage/work trade-off (`S / n_0 = 3.461`,
   `W / n_0 = 0.0217` at `AP29D15_b2`) that combines cleanly with `ZO34D17` (`S / n_0 = 4.181`, `W / n_0 = 0.00914`)
   and `ZO32D17` (`S / n_0 = 3.265`, `W / n_0 = 0.02172`) to achieve `W = 1.212T` at `S = 3.9782n ≤ 4n` (`−21.16%`
   below the validated prior `S ≤ 4n` record `ca39858`).
