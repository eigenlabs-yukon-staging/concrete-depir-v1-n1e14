# Characteristic-3 `F_3` Degree-2 Matching-Vector Two-Server PIR (`dvir-gopi-f3-s8-pack5-e2`) at `n = 10^{14}` (Global `C = 60,372` Record, `−12.66%` W & `−3.48%` L)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission is 100% self-contained (`prior_results: []`)
> and constructs an explicit, concrete, **perfectly private (`ε_p = 0`), perfectly correct (`ε_c = 0`), zero-preprocessing**
> two-server information-theoretic PIR scheme over **`F_3`** based on the `d = 2, s = 8, m = 6` matching-vector family
> (`P_2(x) = (x + C(x, 2)) mod 2`, `P_3(x) = C(x, 2) mod 3`). Indexing `n_0 = C(t, 8)` database bits by `8`-subsets of
> `[t]` (`t ≥ 16`, `t ≡ 0` or `1 (mod 5)`, so `h_2 = C(t, 2)` is divisible by `5`, `B_5 = h_2 / 5 ≥ t`), each server
> stores the raw database (`S_j = n_0`, `G_{P,j} = 0`), receives a uniform binary query `w_j ∈ {0, 1}^{h_2}`
> (`C_{q,j} = h_2`, zero rejection sampling, exact `SD = 0`), and returns the `h_2` full-`F_3`-rank pair derivatives
> `D_2[p, q](w_j) = Σ_{S ⊇ {p, q}} x_S · (−1)^{⟨u_S, w_j⟩} mod 3` packed 5 trits per 8-bit block (`3^5 = 243 ≤ 256`,
> `C_{a,j} = 8·B_5`; all `t` vertex derivatives `D_1[v]` and `F(w_j)` are redundant mod `3` and omitted).
>
> At `n = 10^{14}` (`w = 32768`), headline point **`t216_pack5_e2`** (`t = 216`, `n_0 = C(216, 8) = 103,073,959,989,495 ≥ 10^{14}`,
> `h_2 = 23,220`, `B_5 = 4,644`) establishes a **new global communication record — cutting `C` by 2.82×**:
> - **`C = 60,372` bits** (`C_q = 23,220`, `C_a = 37,152` — **`−64.48%`** below headline `1f7bf75` `169,984`,
>   **`−64.27%`** below non-headline `e6604d0` `168,960`, and within `0.58%` of the `F_3` Shannon entropy limit `60,023`),
> - **`S = 103,073,959,989,495`** (`1.031n`, raw uncoded storage),
> - **`P = 103,073,959,989,495`** (`1.031n`, zero preprocessing gates),
> - **`L = 1,289,047`** (`G_Q = 136,916`, `G_R = 1,152,131` — **`−3.48%`** vs. `2d8bf6f2` `1,335,490`),
> - **`W = 20,622,814,341,339,370`** (**`−12.66%`** vs. `2d8bf6f2` `23,611,959,180,988,285`),
> - **`ε_c = 0` (`perfect`), `ε_p = 0` (`perfect`)**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `[t] = {0, …, t − 1}`. `C(a, b)` is the binomial coefficient.
Elements of `F_3 = {0, 1, 2}` (where `2 ≡ −1 (mod 3)`) use **thermometer encoding `E2`** `(d_0, d_1) ∈ {(0, 0), (1, 0), (1, 1)}`
(`d = d_0 + d_1`, `d_0 = [d ≠ 0]`, `d_1 = [d = 2]`) across all `F_3` accumulation and reduction circuits, and **one-hot encoding `E1`**
`(d_0, d_1) ∈ {(0, 0), (1, 0), (0, 1)}` (`d = d_0 + 2·d_1`) at the 5-trit packer/unpacker interface (bridged by the `7`-gate
`add_mod3_e1_to_e2` adder in `Reconstruct`).

---

## 0. Theorem Statement and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `integer t >= 16 with t mod 5 in {0, 1} (so h_2 = C(t, 2) is divisible by 5 and B_5 = h_2 / 5 >= t), w = 32768`

**Theorem (`dvir-gopi-f3-s8-pack5-e2`).** Let `t ≥ 16` be an integer with `t ≡ 0` or `1 (mod 5)`. Put `n_0 = C(t, 8)`,
`h_2 = C(t, 2)`, `B_5 = h_2 / 5 ≥ t`, and `R = ⌈n_0 / w⌉` (`w = 32768`). There is a two-server PIR scheme for
databases of `n_0` bits, with **perfect correctness (`ε_c = 0`)** and **perfect one-server privacy (`ε_p = 0`)**,
whose circuits have identical per-server quantities (`j ∈ {1, 2}`):

| Quantity | Exact formula | Headline `t216_pack5_e2` (`t = 216`) |
|---|---|---:|
| `n_0` | `C(t, 8)` | `103,073,959,989,495` |
| `S_j` (bits stored) | `C(t, 8)` | `103,073,959,989,495` |
| `R_j = B_j` (blocks read) | `⌈C(t, 8) / w⌉` | `3,145,567,627` |
| `U_j` (stored bits used) | `C(t, 8)` | `103,073,959,989,495` |
| `G_{A,j}` (answer gates) | `GA(t, 8)` (below) | `20,519,740,381,337,834` |
| `G_{P,j}` (preprocessing gates) | `0` | `0` |
| `C_{q,j}`, `C_{a,j}` (message lengths) | `h_2`, `8·B_5` | `23,220`, `37,152` |

where `G_{A,j}` has the exact closed form

    GA(t, 8) = N_es(t, 8) + N_d2(t, 8) + C(t, 8) + 7·h_2·(C(t − 2, 6) − 1) + 73·B_5,
    N_es(t, 8) = Σ_{r=2}^{7} Σ_{m_p = r − 1}^{t − 9 + r} C(m_p, r − 1)·(t − 1 − m_p),
    N_d2(t, 8) = Σ_{r=3}^{8} C(t − (8 − r), r),

and, for the client,

    G_Q = U(t, 8) + 2·h_2 − 1,
    G_R = 168·B_5 + 16·h_2 + 2·t − 13,

where `U(t, 8)` is the exact procedure-defined gate count of the coin-free greedy colex unranking circuit
`build_unrank(t, 8)` (`U(216, 8) = 90,477`, proved correct over all `t ≥ 16` in Lemmas 4.2.1–4.2.4 with `17/17`
headline branch coverage and exhaustively verified on 100% of all valid inputs across 12 small cases, plus complete
all-wire constructive non-constancy & collision-freedom certification on all `90,477` headline unranker gates), and
the final pair OR indicator `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` reuses an existing unranker wire directly.

At `n = 10^{14}`, padding **`t216_pack5_e2`** (`t = 216`, `N_es = 107,150,888,527,067`, `N_d2 = 107,019,374,703,780`)
gives exact scored costs:
- **`W = 20,622,814,341,339,370`** (**`−12.66%`** vs. `2d8bf6f2` `23,611,959,180,988,285`),
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 60,372`** (`23,220 + 37,152`),
- **`L = 1,289,047`** (`136,916 + 1,152,131`, `−3.48%` vs. `2d8bf6f2`),
- **`P = 103,073,959,989,495`** (`1.031n`).

---

## 1. Scheme Description

**Index & subset encoding.** Identify `[n_0] = [C(t, 8)]` with all `8`-subsets `S ⊂ [t]` in colex order, writing
database bit `x_i` as `x_S` (`S = unrank(i) ⊂ [t], |S| = 8`). Order the `h_2 = C(t, 2)` unordered pairs
`{(p, q) : 0 ≤ p < q < t}` in colex order `P_0, …, P_{h_2 − 1}` (`q = 1, …, t − 1`, then `p = 0, …, q − 1`). For each
`8`-subset `S`, let `u_S ∈ {0, 1}^{h_2}` be its pair-indicator vector (`u_S[p, q] = 1 ⇔ {p, q} ⊂ S`).

**Stored structure (both servers identical, zero preprocessing).** Each server stores the raw `n_0`-bit database `x`
contiguously (`S_j = n_0`, `G_{P,j} = 0`), spanning `R_j = ⌈n_0 / w⌉` blocks (`0` alignment gaps, `0` unused bits;
positions `≥ n_0` in the final block read as zeros and are not stored per `rules.md` §3).

**Query.** Given `i^* ∈ [n_0]` (`⌈log_2 n_0⌉` wires):
1. Compute the indicator vector `v^* = 1_{S^*} ∈ {0, 1}^t` (`|S^*| = 8`) via `build_unrank(t, 8)`.
2. Form the pair-union query shift `e^* ∈ {0, 1}^{h_2}` with `e^*_{p, q} = v^*_p ∨ v^*_q` for all `0 ≤ p < q < t`.
3. Sample `w_1 ∈ {0, 1}^{h_2}` directly from `h_2` fresh uniform coin bits, set `w_2 = w_1 ⊕ e^* ∈ {0, 1}^{h_2}`,
   send `q_1 = w_1` to Server 1 and `q_2 = w_2` to Server 2 (`C_{q,1} = C_{q,2} = h_2`), and save `v^*` as client state.

**Answer (identical on both servers).** On input `w ∈ {0, 1}^{h_2}` and raw database `x ∈ {0, 1}^{n_0}`:
1. For every `8`-subset `S`, compute the binary inner product `dot_2(S) = ⊕_{\{p, q\} ⊂ S} w[p, q] ∈ {0, 1}` and signed
   `F_3` value `val(S) = x_S · (−1)^{dot_2(S)} ∈ F_3` in thermometer encoding `E2`: `(x_S, x_S ∧ dot_2(S))` (only `1` gate per database bit).
2. For each of the `h_2` unordered pairs `(p, q)`, accumulate the pair partial derivative in `F_3`:

       D_2[p, q](w) = Σ_{S ⊇ {p, q}} x_S · (−1)^{dot_2(S)}  (mod 3).

3. Partition the `h_2` trits into `B_5 = h_2 / 5` consecutive 5-trit groups `b ∈ [B_5]` and pack each group into one
   8-bit unsigned integer `Σ_{slot=0}^{4} D_2[5b + slot] · 3^{slot} ∈ [0, 242] ⊂ [0, 255]`, sending `a_j` of length
   `C_{a,j} = 8·B_5` bits.

**Reconstruct.** Given client state `v^*` and answers `(a_1, a_2)`:
1. Unpack all `2·B_5` eight-bit blocks into `D_{2,1}[p, q], D_{2,2}[p, q] ∈ F_3`.
2. Compute `S[p, q] = D_{2,1}[p, q] + D_{2,2}[p, q] (mod 3)` for every pair `(p, q)`.
3. Compute the `F_3` sum over all pairs `{p, q} ⊂ S^*` using factored row-wise masking:

       Z = Σ_{q = 1}^{t − 1} v^*_q · (Σ_{p = 0}^{q − 1} v^*_p · S[p, q])  (mod 3),

   and output `1` iff `Z ≠ 0 (mod 3)` (in `E2`, literally bit `z_0`, computed directly by the `4`-gate root `add_mod3_e2_nz`).

---

## 2. Exact Correctness (`ε_c = 0`), Single-Server Surjectivity, and Joint Two-Server Reachability

**Lemma 2.1 (Binary inner product with `e^*`).** For every `8`-subset `S ⊂ [t]` and `x = |S ∩ S^*|`,

    ⟨u_S, e^*⟩ mod 2 = (Σ_{\{p, q\} ⊂ S} (v^*_p ∨ v^*_q)) mod 2 = (x + C(x, 2)) mod 2.

*Proof.* Among the `C(8, 2) = 28` pairs `{p, q} ⊂ S`, `C(x, 2)` pairs have both endpoints in `S^*`, and `x·(8 − x)` pairs
have exactly one endpoint in `S^*`. Thus the number of pairs in `S` with `v^*_p ∨ v^*_q = 1` is
`x·(8 − x) + C(x, 2) = 8x − x^2 + C(x, 2) ≡ x + C(x, 2) (mod 2)` (since `8x ≡ 0` and `x^2 ≡ x (mod 2)`). ∎

**Theorem 2.2 (Perfect correctness, `ε_c = 0`).** For every database `x ∈ {0, 1}^{n_0}`, every target `i^* ∈ [n_0]`,
and every coin vector `w_1 ∈ {0, 1}^{h_2}`, `Z = 2 · (−1)^{⟨u_{S^*}, w_1⟩} · x_{S^*} (mod 3)`, so `z_0 = [Z ≠ 0] = x_{S^*}`.

*Proof.* Since `w_2 = w_1 ⊕ e^*`, for every `8`-subset `S` we have
`⟨u_S, w_2⟩ ≡ ⟨u_S, w_1⟩ + ⟨u_S, e^*⟩ (mod 2)`, hence
`(−1)^{⟨u_S, w_1⟩} + (−1)^{⟨u_S, w_2⟩} = (−1)^{⟨u_S, w_1⟩} · (1 + (−1)^{P_2(|S ∩ S^*|)}) (mod 3)`
where `P_2(x) = (x + C(x, 2)) mod 2`. Summing `D_{2,1}[p, q] + D_{2,2}[p, q]` over all `{p, q} ⊂ S^*` counts each `S`
exactly `C(|S ∩ S^*|, 2)` times:

    Z ≡ Σ_S x_S · (−1)^{⟨u_S, w_1⟩} · (1 + (−1)^{P_2(|S ∩ S^*|)}) · C(|S ∩ S^*|, 2)  (mod 3).

Evaluating `(1 + (−1)^{P_2(x)}) · C(x, 2) mod 3` for all `x ∈ {0, 1, …, 8}`:

| `x = \|S ∩ S^*\|` | `P_2(x) = (x + C(x,2)) mod 2` | `1 + (−1)^{P_2(x)} mod 3` | `C(x, 2) mod 3` | Product `mod 3` |
|---:|---:|---:|---:|---:|
| `0` | `0` | `2` | `0` | **`0`** |
| `1` | `1` | `0` | `0` | **`0`** |
| `2` | `1` | `0` | `1` | **`0`** |
| `3` | `0` | `2` | `0` | **`0`** |
| `4` | `0` | `2` | `0` | **`0`** |
| `5` | `1` | `0` | `1` | **`0`** |
| `6` | `1` | `0` | `0` | **`0`** |
| `7` | `0` | `2` | `0` | **`0`** |
| **`8`** | **`0`** | **`2`** | **`1`** | **`2 ≠ 0`** |

Every `S ≠ S^*` (`0 ≤ x ≤ 7`) contributes `0 (mod 3)`. The unique term `S = S^*` (`x = 8`) contributes
`2 · (−1)^{⟨u_{S^*}, w_1⟩} · x_{S^*} ∈ {±2·x_{S^*}} (mod 3)`, which is nonzero in `F_3` iff `x_{S^*} = 1`.
Hence `z_0 = [Z ≠ 0] = x_{S^*}` with probability `1` (`ε_c = 0`). ∎

We next prove — via elementary discrete Fourier inversion on `(F_3^d, +)` with zero unproved rank or matrix assumptions —
both **single-server Boolean surjectivity** (Theorem 2.3) and **joint two-server Boolean surjectivity** (Theorem 2.4)
for every `t ≥ 16`.

**Lemma 2.3a (Fourier Criterion for Boolean Surjectivity over `F_3`).** Let `V ⊆ F_3^{h_2}` be a subspace (`V^\vee = F_3^{h_2} / V^\perp`),
let `C ⊂ C([t], 8)` be a family of `8`-subsets with `u_S ∈ V` for every `S ∈ C`, and let `σ : C → {+1, −1}` be **any**
sign assignment. For any `α ∈ F_3^{h_2}`, define `supp_C(α) = |{S ∈ C : ⟨α, u_S⟩ ≢ 0 (mod 3)}|`. If

    Σ_{α ∈ V^\vee \ {0}} 2^{−supp_C(α)} < 1,

then the Boolean-domain linear map `x ↦ Σ_{S ∈ C} x_S·σ(S)·u_S` maps `{0, 1}^C` **surjectively onto `V`** (in
particular, `span_{F_3}{u_S : S ∈ C} = V`).

*Proof.* Draw `X ~ Uniform({0, 1}^C)` and put `Y = Σ_{S ∈ C} X_S·σ(S)·u_S ∈ V`. Let `ω = e^{2πi/3}`. For any `y ∈ V`,
discrete Fourier inversion on `(V, +)` gives

    |V| · Pr[Y = y] = Σ_{α ∈ V^\vee} ω^{−⟨α, y⟩} · E[ω^{⟨α, Y⟩}]
                    = 1 + Σ_{α ∈ V^\vee \ {0}} ω^{−⟨α, y⟩} · ∏_{S ∈ C} (1 + ω^{σ(S)·⟨α, u_S⟩}) / 2.

For `c ∈ F_3`, `|(1 + ω^c)/2| = 1` if `c = 0`, and `|(1 + e^{±2πi/3})/2| = |(1/2 ± i√3/2)/2| = 1/2` if `c ∈ {1, 2}`.
Since `σ(S) ∈ {+1, −1} = F_3^*`, `σ(S)·⟨α, u_S⟩ ≠ 0 ⇔ ⟨α, u_S⟩ ≠ 0`, so every `α ∈ V^\vee \ {0}` satisfies
`|∏_{S ∈ C} (1 + ω^{σ(S)·⟨α, u_S⟩})/2| = 2^{−supp_C(α)}`. By the triangle inequality,
`||V|·Pr[Y = y] − 1| ≤ Σ_{α ∈ V^\vee \ {0}} 2^{−supp_C(α)} < 1`, hence `Pr[Y = y] > 0` for every `y ∈ V`. ∎

**Lemma 2.3b (Elementary 4-Cycle and Nonzero-Pair Facts over `F_3`).**
1. *(4-cycle vanishing):* On a complete graph `K_m` (`m ≥ 4`), if `α : C([m], 2) → F_3` satisfies
   `α[a, b] − α[a, c] − α[b, d] + α[c, d] = 0` for all distinct `a, b, c, d ∈ [m]`, then `α[p, q] = f(p) + f(q)` for
   some `f : [m] → F_3`. (Fix `v_0 ∈ [m]`; for distinct `p, q, r ∈ [m] \ {v_0}`, the 4-cycle on `(p, q, r, v_0)` shows
   `α[p, q] − α[v_0, p] − α[v_0, q] = α[p, r] − α[v_0, p] − α[v_0, r]`, hence a constant `c_0 ∈ F_3`; putting
   `f(v_0) = c_0` and `f(v) = α[v_0, v] − c_0` for `v ≠ v_0` gives `f(v_0) + f(q) = α[v_0, q]` and
   `f(p) + f(q) = α[v_0, p] + α[v_0, q] − 2c_0 ≡ α[v_0, p] + α[v_0, q] + c_0 = α[p, q] (mod 3)`.)
   Likewise, on a complete bipartite graph `A × B`, if `α[a, b] − α[a, d] − α[c, b] + α[c, d] = 0` for all `a ≠ c ∈ A`
   and `b ≠ d ∈ B`, then fixing `(a_0, b_0) ∈ A × B` gives `α[a, b] = g_1(a) + g_2(b)` with
   `g_1(a) = α[a, b_0] − α[a_0, b_0]` and `g_2(b) = α[a_0, b]`.
2. *(Nonzero-pair lower bound):* For any non-constant `h : [m] → F_3` (`m ≥ 8`) and any `c ∈ F_3`, at least `m − 1`
   unordered pairs `{u, v} ⊂ [m]` satisfy `h(u) + h(v) ≠ c (mod 3)`. (With fiber sizes `n_0 + n_1 + n_2 = m`,
   `max n_i ≤ m − 1`, the count of pairs summing to `c` has the form `C(n_i, 2) + n_j·n_k ≤ C(n_i, 2) + ((m − n_i)/2)^2`,
   a convex quadratic in `n_i ∈ [0, m − 1]` maximized at `n_i = m − 1` since `C(m − 1, 2) ≥ m^2/4` for `m ≥ 8`, leaving
   at least `C(m, 2) − C(m − 1, 2) = m − 1` pairs with `h(u) + h(v) ≠ c`.) ∎

**Theorem 2.3 (Single-Server Full `F_3`-Rank and Boolean Surjectivity of `D_2(w)`).** For every `t ≥ 16` and every
fixed query `w ∈ {0, 1}^{h_2}`, the map `x ↦ D_2(w)` surjects from `{0, 1}^{n_0}` onto `F_3^{h_2}` (so `M_{2, 8}` has
full `F_3`-rank `h_2`, and every 5-trit packed block attains all `243` values in `[0, 242]` independently).

*Proof.* Apply Lemma 2.3a with `C = C([t], 8)`, `V = F_3^{h_2}`, and `σ(S) = (−1)^{⟨u_S, w⟩}`. Take any `α ∈ F_3^{h_2} \ {0}`:
- *Case 1:* There exist distinct `a, b, c, d ∈ [t]` with `α[a, b] − α[a, c] − α[b, d] + α[c, d] ≠ 0 (mod 3)`. For every
  `6`-subset `A ⊂ [t] \ {a, b, c, d}`, the 4-term alternating sum `⟨α, u_{A ∪ {a,b}} − u_{A ∪ {a,c}} − u_{A ∪ {b,d}} + u_{A ∪ {c,d}}⟩`
  equals `α[a, b] − α[a, c] − α[b, d] + α[c, d] ≠ 0`, so at least one of the 4 subsets has `⟨α, u_S⟩ ≠ 0`. Since
  `A = S \ {a, b, c, d}` is uniquely determined by `S`, these 4-tuples are pairwise disjoint across all `C(t − 4, 6)`
  choices of `A`, giving `supp_C(α) ≥ C(t − 4, 6)`.
- *Case 2:* All 4-cycles vanish, so by Lemma 2.3b(1), `α[p, q] = f(p) + f(q)` and
  `⟨α, u_S⟩ = 7·Σ_{p ∈ S} f(p) ≡ Σ_{p ∈ S} f(p) (mod 3)`. If `f(a) ≠ f(b)` for some `a, b ∈ [t]`, pairing `B ∪ {a}` vs
  `B ∪ {b}` across all `7`-subsets `B ⊂ [t] \ {a, b}` gives `supp_C(α) ≥ C(t − 2, 7) > C(t − 4, 6)`. Otherwise `f ≡ c ≠ 0`,
  so `⟨α, u_S⟩ ≡ 8c ≡ 2c ≠ 0` for all `S`, giving `supp_C(α) = C(t, 8) > C(t − 4, 6)`.

For `t = 16`, `C(t − 4, 6) = 924`, while `h_2 = 120` satisfies `3^{120} < 2^{192}` (since `3^5 = 243 < 2^8 = 256`,
`8·h_2 = 960 ≤ 5·(924 − 50)`), and for all `t ≥ 16`, `C(t − 4, 6)` grows as `Θ(t^6)` versus `8·h_2 / 5 = Θ(t^2)`. Thus
`Σ_{α ≠ 0} 2^{−supp_C(α)} < 3^{h_2}·2^{−C(t − 4, 6)} < 2^{−700} < 1`, so Lemma 2.3a yields surjectivity onto `F_3^{h_2}`. ∎

**Theorem 2.4 (Joint Two-Server Boolean Surjectivity onto `F_3^{h_2} × F_3^{h_2}`).** For every `t ≥ 16` and every
target `8`-subset `S^* ⊂ [t]`, as `(x, w_1)` ranges over valid executions `{0, 1}^{n_0} × {0, 1}^{h_2}`, the joint
pair of server answers `(D_{2,1}(w_1), D_{2,2}(w_1 ⊕ e^*))` **surjects onto all `3^{2·h_2}` pairs in
`F_3^{h_2} × F_3^{h_2}`** (equivalently, `(a_1, a_2)` attains all `243^{2·B_5}` valid packed block pairs jointly from a
single Boolean database `x` and related queries `(w_1, w_1 ⊕ e^*)`).

*Proof.* Partition `[n_0]` into three pairwise-disjoint sets according to `k = |S ∩ S^*|`:
- `{S^*}` (`k = 8`),
- `E' = {S : k ∈ {0, 3, 4, 7}}` (even parity `P_2(k) = 0`, where `σ_2(S) = +σ_1(S)` and `Σ_{\{p,q\} ⊂ S^*} u_S[p, q] ≡ C(k, 2) ≡ 0 (mod 3)`, so `u_S ∈ H_{S^*} := {y ∈ F_3^{h_2} : Σ_{\{p,q\} ⊂ S^*} y[p, q] = 0}`),
- `O = {S : k ∈ {1, 2, 5, 6}}` (odd parity `P_2(k) = 1`, where `σ_2(S) = −σ_1(S)`).

Given any target `(a, b) ∈ F_3^{h_2} × F_3^{h_2}`, put `Σ = a + b` and `Δ = a − b` (since `2` is invertible in `F_3`,
`D_{2,1} + D_{2,2} = Σ` and `D_{2,1} − D_{2,2} = Δ` iff `(D_{2,1}, D_{2,2}) = (a, b)`). Pick one pair `{p_0, q_0} ⊂ S^*`
and let `z_0 = Σ_{\{p,q\} ⊂ S^*} Σ[p, q] ∈ F_3`. Set `(w_1, x_{S^*}) = (0, 0)` if `z_0 = 0`, `(0, 1)` if `z_0 = 2`, and
`(e_{p_0, q_0}, 1)` if `z_0 = 1`. Since `2·σ_1(S^*)·x_{S^*} ≡ z_0 (mod 3)` and `Σ_{\{p,q\} ⊂ S^*} u_{S^*}[p, q] = 28 ≡ 1`,
`Σ' := Σ − 2·σ_1(S^*)·x_{S^*}·u_{S^*}` lies in `H_{S^*}`. Because `E'` and `O` are disjoint from each other and from
`{S^*}`, and `2·σ_1(S) = −σ_1(S) ∈ {+1, −1}`, it suffices by Lemma 2.3a to verify the Fourier bound on `(O, F_3^{h_2})`
and `(E', H_{S^*})` (with `U = [t] \ S^*`, `u = t − 8 ≥ 8`):

1. **Bucket 1 (Non-vanishing 4-cycle on `S^* × U`, `S^* × S^*`, or `U × U` — at most `3^{h_2}` vectors `α`):**
   - *Cross-block (`a ≠ c ∈ S^*, b ≠ d ∈ U`, `α[a,b] − α[a,d] − α[c,b] + α[c,d] ≠ 0`):* Every `6`-subset
     `A ⊂ [t] \ {a, c, b, d}` yields four subsets `A ∪ {a,b}, A ∪ {a,d}, A ∪ {c,b}, A ∪ {c,d}`, ALL having the same
     intersection size `|A ∩ S^*| + 1` with `S^*`. Summing over `|A ∩ S^*| ∈ {0, 1, 4, 5}` (landing in `O`) gives
     `supp_O(α) ≥ Σ_{k ∈ {0,1,4,5}} C(6, k)·C(u − 2, 6 − k) ≥ 298` (`Θ(t^5)`), and over `{2, 3, 6}` (landing in `E'`)
     gives `supp_{E'}(α) ≥ Σ_{k ∈ {2,3,6}} C(6, k)·C(u − 2, 6 − k) ≥ 626` (`Θ(t^4)`).
   - *Inside `S^*` (`a, b, c, d ∈ S^*`, 4-cycle `≠ 0`):* Every `A ⊂ [t] \ {a, b, c, d}` yields four subsets of
     intersection size `|A ∩ S^*| + 2`, giving `supp_O(α) ≥ Σ_{k ∈ {0,3,4}} C(4, k)·C(u, 6 − k) ≥ 280` (`Θ(t^6)`) and
     `supp_{E'}(α) ≥ Σ_{k ∈ {1,2}} C(4, k)·C(u, 6 − k) ≥ 644` (`Θ(t^5)`).
   - *Inside `U` (`a, b, c, d ∈ U`, 4-cycle `≠ 0`):* Every `A ⊂ [t] \ {a, b, c, d}` yields four subsets of intersection
     size `|A ∩ S^*|`, giving `supp_O(α) ≥ Σ_{k ∈ {1,2,5,6}} C(8, k)·C(u − 4, 6 − k) ≥ 280` (`Θ(t^5)`) and
     `supp_{E'}(α) ≥ Σ_{k ∈ {0,3,4}} C(8, k)·C(u − 4, 6 − k) ≥ 644` (`Θ(t^6)`).
   At `t = 16`, `min_O = 280` and `min_{E'} = 626`, satisfying `8·h_2 = 960 ≤ 5·(280 − 50) = 1150` and
   `8·(h_2 − 1) ≤ 5·(626 − 50)` (and `Θ(t^4) >> Θ(t^2)` for all `t ≥ 16`), so Bucket 1 contributes `< 2^{−50}`.

2. **Bucket 2 (All three 4-cycles vanish, excluding `±1_{S^* × U}` in `O` — at most `3^{2t}` vectors `α`):**
   By Lemma 2.3b(1), `α` has the form `f_1(p) + f_1(q)` on `S^* × S^*`, `f_2(p) + f_2(q)` on `U × U`, and
   `g_1(p) + g_2(q)` on `S^* × U` (at most `3^{8 + u + 8 + u} = 3^{2t}` vectors total). On any `S` with `|S ∩ S^*| = k`,
   `⟨α, u_S⟩ = Σ_{p ∈ S ∩ S^*} h_k(p) + Σ_{q ∈ S ∩ U} ℓ_k(q) (mod 3)` where `h_k = (k − 1)f_1 + (8 − k)g_1` and
   `ℓ_k = (7 − k)f_2 + k g_2`.
   - *For `O` (`k ∈ {1, 2, 5, 6}`):* (a) if `f_1` is non-constant, `h_5 = f_1` gives `supp_O(α) ≥ C(6, 4)·C(u, 3) ≥ 840`
     (pairing `B ∪ {a}, B ∪ {b}` at `k = 5`); (b) else if `g_1` is non-constant, `h_6 = 2f_1 + 2g_1` is non-constant on
     `S^*`, so by Lemma 2.3b(2) (`m = 8`), for each `2`-subset `Y ⊂ U` at least `7` of the `28` `6`-subsets
     `X = S^* \ {x, y}` give `⟨α, u_{X ∪ Y}⟩ ≠ 0`, yielding `supp_O(α) ≥ 7·C(u, 2) ≥ 196`; (c) else if `f_2 + g_2` is
     non-constant, `ℓ_5 = 2(f_2 + g_2)` gives `supp_O(α) ≥ C(8, 5)·C(u − 2, 2) ≥ 840`; (d) else if `f_2` is non-constant,
     `ℓ_6 = f_2` and Lemma 2.3b(2) (`m = u ≥ 8`) give `supp_O(α) ≥ 28·(u − 1) ≥ 196`; (e) else `α` is block-constant
     `(c_1, c_2, c_3)` on `(S^* × S^*, S^* × U, U × U)`: if `c_1 ≠ 0` then `k = 2, 5` give `|L_2| + |L_5| ≥ 3,920`; if
     `c_1 = 0, c_3 ≠ 0` then `k = 6` gives `|L_6| = 28·C(u, 2) ≥ 784`. (The only remaining nonzero vectors are the `2`
     vectors `±1_{S^* × U}` in Bucket 3.)
   - *For `E'` (`k ∈ {0, 3, 4, 7}`, `α ∉ H_{S^*}^\perp = span{1_{S^* × S^*}}`):* (a) if `g_1` is non-constant, `h_4 = g_1`
     gives `C(6, 3)·C(u, 4) ≥ 1,400`; (b) else if `f_1` is non-constant, `h_3 = 2f_1 + 2g_1` gives `C(6, 2)·C(u, 5) ≥ 840`;
     (c) else if `g_2` is non-constant, `ℓ_4 = g_2` gives `C(8, 4)·C(u − 2, 3) ≥ 1,400`; (d) else if `f_2` is non-constant,
     `ℓ_3 = f_2` gives `C(8, 3)·C(u − 2, 4) ≥ 840`; (e) else `α` is block-constant `(c_1, c_2, c_3)` with `(c_2, c_3) ≠ (0, 0)`,
     giving `|L_4| = 70·C(u, 4) ≥ 4,900` (if `c_2 ≠ 0`) or `|L_3| = 56·C(u, 5) ≥ 3,136` (if `c_3 ≠ 0`).
   For all `t ≥ 16`, `min_O ≥ 28·(t − 9)` and `min_{E'} ≥ 840`, while `8·(2t) = 16t ≤ 5·(28(t − 9) − 50)` for every
   `t ≥ 16` (`256 ≤ 730` at `t = 16`, slope `16 < 140`), so Bucket 2 contributes `< 2^{−50}`.

3. **Bucket 3 (`±1_{S^* × U}` in `O` only — `2` vectors):** At `k = 1`, `⟨±1_{S^* × U}, u_S⟩ = ±7 ≡ ±1 ≠ 0 (mod 3)`, so
   `supp_O(±1_{S^* × U}) ≥ |L_1| = 8·C(u, 7) ≥ 64`, contributing `≤ 2·2^{−64} = 2^{−63}`.

Summing all three buckets gives `< 2^{−50} + 2^{−50} + 2^{−63} < 1` on both `O` and `E'` for every `t ≥ 16`. By
Lemma 2.3a, there exist `x|_{E'} ∈ {0, 1}^{E'}` and `x|_O ∈ {0, 1}^O` realizing `(Σ', Δ)`, hence `(D_{2,1}, D_{2,2}) = (a, b)`. ∎

---

## 3. Perfect Privacy (`ε_p = 0`)

For every target index `i^* ∈ [n_0]`, `q_1 = w_1` is uniform over `{0, 1}^{h_2}`, and `q_2 = w_1 ⊕ e^*(i^*)` is a
bijection of `w_1` onto `{0, 1}^{h_2}`, hence also strictly uniform over `{0, 1}^{h_2}`. Therefore
`SD(q_1(i^*), q_1(j^*)) = SD(q_2(i^*), q_2(j^*)) = 0` for all `i^*, j^* ∈ [n_0]`, establishing **perfect one-server
privacy (`ε_p = 0`, `k_p = perfect`)**. ∎

---

## 4. Explicit Circuits and Exact Gate Counts

### 4.1 Preprocessing (`G_{P,1} = G_{P,2} = 0`)
Raw database `x` is stored directly (`S_j = n_0`, `0` gates).

### 4.2 Query (`G_Q = U(t, 8) + 2·h_2 − 1`)
1. **Coin-free greedy colex unranking (`U(t, 8)` gates, exact procedure-defined) — Whole-Range Proof:**
   `build_unrank(c, s_wires, m, Dp)` (`m = t ≥ 16, Dp = 8`, `m − Dp ≥ 5`) maps `i^* ∈ [0, C(m, Dp))` to the indicator
   vector `v^* = 1_{S^*} ∈ {0, 1}^m` (`|S^*| = Dp`) of the unique `Dp`-subset with colex rank `i^*`. Let
   `(r^*_p, t^*_p)` denote the exact greedy colex state at the start of iteration `p ∈ {m − 1, …, 0}`: initially
   `r^*_{m − 1} = i^*`, `t^*_{m − 1} = Dp`, and at step `p`, `v^*_p = [t^*_p > 0 ∧ r^*_p ≥ C(p, t^*_p)]`,
   `r^*_{p − 1} = r^*_p − v^*_p·C(p, t^*_p)`, `t^*_{p − 1} = t^*_p − v^*_p`. At every step `p`,
   `0 ≤ r^*_p < C(p + 1, t^*_p)`, so `r^*_p` fits in `w_{p, u} = max(1, (C(p + 1, u) − 1).bit_length())` bits
   (or `0` bits when `C(p + 1, u) = 1`). Let `s_bus(p)` denote the integer represented by the `w_s`-bit bus
   `s[0..w_s − 1]` at the start of step `p`.

   We prove by downward induction on `p = m − 1, …, 0` that for **every** `m, Dp` with `m − Dp ≥ 5, Dp ≥ 1` and
   **every** valid input `i^* ∈ [0, C(m, Dp))`, `build_unrank` preserves all three invariants simultaneously:
   - **(I1) Exact one-hot state:** For every `u ∈ T`, `τ_u = [t^*_p = u]`; and if `t^*_p ≥ 1`, then `t^*_p ∈ T`.
   - **(I2) Exact residual & single-pending-shift contract:** If `t^*_p ≥ 1`, put `w = min(w_s, w_{p, t^*_p})`.
     Then either:
     - *(unshifted)* `s_bus(p) mod 2^w = r^*_p`, or
     - *(shifted)* there exists a **unique** `j_1 ∈ pending_shifts[t^*_p]` with `j_1 < w` such that
       `s_bus(p) mod 2^w = r^*_p + 2^{j_1}`, AND the exact remainder `r^*_p` satisfies the forced-take chain contract
       from `(p, t^*_p, j_1)`: writing `(r_0, p_0, t_0) = (r^*_p, p, t^*_p)` and inductively
       `r_{k + 1} = r_k − C(p_k, t_k)`, `p_{k + 1} = p_k − 1`, `t_{k + 1} = t_k − 1`, for every `k ≥ 0` until the first
       step where either `t_k = 1` or `rem_w(p_k, t_k) ≤ j_1`, we have `C(p_k, t_k) ≤ r_k < 2^{j_1}`.
   - **(I3) Sound interval-hull invariant:** `t^*_p ∈ bus_iv` and `s_bus(p) ∈ ⋃_{[a, b] ∈ bus_iv[t^*_p]} [a, b]`.

   *Base case (`p = m − 1`).* `T = {Dp: 1}`, `pending_shifts[Dp] = ∅`, `s_bus(m − 1) = i^* = r^*_{m − 1} ∈ [0, C(m, Dp) − 1]`,
   and `bus_iv[Dp] = [(0, C(m, Dp) − 1)]`. Thus (I1)–(I3) hold trivially.

   *Inductive step (`p → p − 1`).* Assume (I1)–(I3) hold at the start of step `p`. Trimming `s` to
   `w_s = max(1, (max_{u ∈ T} C(p + 1, u) − 1).bit_length())` (or `0`) applies `mod 2^{w_s}` to `s_bus(p)` and
   `mod_iv_c(·, 2^{w_s})` to each `bus_iv[u]`, preserving (I2) and (I3). Four lemmas verify every optimization:

   - **Lemma 4.2.1 (Exact Carry-Chain Semantics & Rule 3 — Cap-Prefix Carry Skip).**
     For any active `u ∈ T` with `const = C(p, u) > 0`, `cap = C(p + 1, u) > const`, `w_u = min(w_s, w_{p, u})`, and
     `neg = 2^{w_u + 1} − const`, let `x = s_bus(p) mod 2^{w_u}` and `carry_0 = 0`,
     `carry_{j + 1} = (x_j ∨ carry_j)` if `kb_j = 1` else `(x_j ∧ carry_j)`, where `kb_j = (neg >> j) & 1`.
     By standard binary addition, `carry_{w_u} = 1 ⇔ x ≥ const`, and bit `j` of `(x − const) mod 2^{w_u}` is
     `x_j ⊕ (carry_j ⊕ kb_j)`.
     - *Case `t^*_p = u`, unshifted (`x = r^*_p < cap`):* Rule 3 skips bit `j` (`skipped_mask |= 2^j`) only when
       `pending_shifts[u] = ∅`, `kb_j = 1`, `bit_j(const) = 0`, `j ≥ rem_w(p, u)`, and `(hi_prefix | 2^j) ≥ cap` where
       `hi_prefix = const & ~((1 << (j + 1)) − 1)`. Because `x < cap ≤ hi_prefix | 2^j`:
       (a) if bits `> j` of `x` equal `hi_prefix`, then `x_j = 0`, so `x_j ∨ carry_j = carry_j`;
       (b) bits `> j` of `x` cannot exceed `hi_prefix`;
       (c) if bits `> j` of `x` are strictly below `hi_prefix`, the highest differing bit `j' > j` has `x_{j'} = 0` and
           `bit_{j'}(const) = 1`, hence `kb_{j'} = 0`, forcing `carry_{j' + 1} = 0` regardless of `carry_{j + 1}`.
       Since `j ≥ rem_w(p, u)`, `carry_j` is never used to update `s[0..rem_w − 1]`. Thus `carry_{w_u} = [r^*_p ≥ const]`.
     - *Case `t^*_p = u`, shifted (`x = r^*_p + 2^{j_1}`, `C(p, u) ≤ r^*_p < 2^{j_1}`, `j_1 < w_u`):*
       Here `pending_shifts[u] ≠ ∅`, so `skipped_mask = 0`. Since `0 < const ≤ r^*_p < 2^{j_1}`, `kb_j = 1` for all
       `j ≥ j_1`. Up to bit `j_1 − 1`, `x` agrees with `r^*_p`, giving `carry_{j_1} = 1`; at `j = j_1`, `x_{j_1} = 1`
       and `kb_{j_1} = 1` propagate `carry = 1` through all higher bits `j' > j_1`. Thus `carry_{w_u} = 1` and the
       standard bit update `x_j ⊕ (carry_j ⊕ kb_j)` produces exact `(r^*_p − const) + 2^{j_1}`.
     - *Case `t^*_p = t_2 ≠ u`:* Skipping `x_j ∨ carry_j` (`kb_j = 1`) evaluates `carry_{w_u} = [(x & ~skipped_mask) ≥ const]`.

   - **Lemma 4.2.2 (Rule 5 & Rule 5b — Guard Omission on `inc[u]` and `stay[u]`).**
     By (I3), on `t^*_p = t_2 ≠ u`, `x = s_bus(p) mod 2^{w_u} ∈ mod_iv_c(bus_iv[t_2], 2^{w_u})`. The helper
     `_max_masked_on_interval(a, b, M)` (resp. `_min_masked_on_interval(a, b, M)`) computes the exact maximum (resp.
     minimum) of `y & ~M` over `y ∈ [a, b]` by scanning every bit position `k` where `y` can deviate downward from `b`
     (resp. upward from `a`) to a maximally `1`-filled (resp. `0`-filled) suffix remaining inside `[a, b]`.
     - *Rule 5 (`inc[u] = carry_{w_u}`):* If `max < const` for every `t_2 ≠ u`, then `carry_{w_u} = 0` identically on
       `t^*_p ≠ u`, so `τ_u ∧ carry_{w_u} = carry_{w_u}`. If `u = 1`, `t_2 ≥ 2`, and either `C(p, t_2) = 0` or
       `(C(p, t_2) ≤ C(p, 1) ∧ w_{t_2} ≥ w_1)`: `inc[1]` never updates `s` (`rule1_skip_t1`) and `T[0]` is never built,
       while on `t^*_p = t_2 ≥ 2`, `τ_1 = 0` kills `τ_1 ∧ ¬inc[1]` and `carry_{w_1} = 1 ⇒ inc[t_2] = 1` (already forcing
       `member_lits[p] = 1`).
     - *Rule 5b (`stay[u] = ¬carry_{w_u}`):* If `τ_u ≠ 1` and `min ≥ const` for every `t_2 ≠ u`, then `carry_{w_u} = 1`
       identically on `t^*_p ≠ u` (i.e. `¬τ_u ⇒ carry_{w_u}`), so `τ_u ∧ ¬inc[u] = τ_u ∧ ¬carry_{w_u} = ¬carry_{w_u}`
       (`0` extra gates, eliminating all `stay[u] == ¬carry_{w_u}` wire collisions).

   - **Lemma 4.2.3 (Rule 4b — Carry-Delta Folding, Simultaneous-Fold Uniqueness, and Forced-Take Chain).**
     Suppose `(u, j) ∈ r4_fold` at step `p` (`u ≥ 2`, `0 < j < min(w_u, rem_w(p, u))`, `low = const mod 2^j > 0`,
     `s_min = (const & ~((1 << j) − 1)) + 2^j`, `s_min + 2^j ≥ cap`, `lo = s_min − const ≥ 1`,
     `hi = min(cap − 1, s_min + low − 1) − const < 2^j`). First, `rem_cap − 1 = cap − 1 − const < lo + 2^j < 2^{j + 1}`,
     forcing `rem_w(p, u) ≤ j + 1`, hence `j = rem_w(p, u) − 1` is **uniquely** determined for `(p, u)` (no two new folds
     can ever coexist for the same state). Since `low > 0`, `kb_j = 1 ⊕ bit_j(const)`. For `t^*_p = u` with `inc[u] = 1`:
     - *Unshifted (`x = r^*_p ∈ [const, cap)`):* Folded flip (`0` if `kb_j = 1`, `1` if `kb_j = 0`) agrees with
       `carry_j ⊕ kb_j` whenever `carry_j = 1`, and differs only when `carry_j = 0` (`r^*_p mod 2^j < low`), i.e.,
       `r^*_p ∈ [s_min, min(cap − 1, s_min + low − 1)]`. There `r^*_{p − 1} = r^*_p − const ∈ [lo, hi] ⊂ [0, 2^j)` has
       true bit `j` equal to `0`; for `kb_j = 1` (`bit_j(const) = 0`), `bit_j(r^*_p) = 1` stays `1`, and for `kb_j = 0`
       (`bit_j(const) = 1`), `bit_j(r^*_p) = 0` flips to `1` — both giving exact `s_new mod 2^{rem_w} = r^*_{p − 1} + 2^j`.
     - *Shifted (`x = r^*_p + 2^{j_1}`, `j_1 ∈ pending_shifts[u]`):* The admission guard enforces either
       (a) `j_1 ≥ rem_w(p, u) ∧ j < j_1` (where `2^{j_1} ≡ 0 mod 2^{rem_w}` vanishes on trimming, reducing to the
       unshifted case with single shift `2^j`), or (b) `j_1 = j ∧ kb_j = 1` (where `const ≤ r^*_p < 2^j` gives
       `carry_j = 1`, so skipping the flip matches `kb_j ⊕ carry_j = 0` and preserves the single shift `r^*_{p − 1} + 2^j`).
     - *Multi-step forced-take chain:* `_check_multistep_r4b` checks `C(pp, tt) ≤ lo` and `hi < 2^j` at every subsequent
       step `(pp, tt)` until `tt = 1` or `rem_w(pp, tt) ≤ j`, guaranteeing forced take and exact `(r_k − C(pp, tt)) + 2^j`
       without wraparound at every intermediate step. Moreover, whenever a chain reaches `tt = 1` at `pp`,
       `pp = C(pp, 1) ≤ lo ≤ hi < 2^j ⇒ rem_w(pp + 1, 2) = (C(pp + 1, 1) − 1).bit_length() ≤ j`, so `j < rem_w_ab` is
       **always false** for `t = 1`: hence **`pending_shifts[1] = ∅` identically for all `m, Dp`**.

   - **Lemma 4.2.4 (Whole-Range Soundness of `bus_iv` Interval-Enclosure Propagation).**
     We prove every operator in `bus_iv` computes a sound superset of the reachable values of `s_bus(p − 1)` (preserving (I3)):
     1. *`merge_iv_c(iv)` and `mod_iv_c(iv, M)`:* Merging overlapping/adjacent intervals preserves the exact union;
        collapsing `> IV_CAP` intervals to `[(min a, max b)]` forms a strict superset. For `[a, b]` and modulus `M`:
        if `b − a + 1 ≥ M`, all residues `[0, M − 1]` are returned; else `[(a % M, b % M)]` (or `[(a % M, M − 1), (0, b % M)]`
        on wrap) is the exact image `{y mod M : y ∈ [a, b]}`.
     2. *`split_blocks_c(iv, W, fn)`:* Partitions each `[a, b]` into `2^W`-aligned sub-intervals `[off + lo, off + hi]`
        (`off = k·2^W`, `0 ≤ lo ≤ hi < 2^W`). Every callback `fn` invoked in `build_unrank` outputs intervals contained in
        `[off, off + 2^W − 1]`. Hence when `ke − k > BLOCK_CAP`, returning `[(k·2^W, (ke + 1)·2^W − 1)]` is a sound
        superset of `⋃_{q=k}^{ke} fn(q·2^W, …)`.
     3. *Disjoint `new_s_terms` updates:* By Lemma 4.2.2, for every `u ≥ 2`, `inc[u] = 0` on `t^*_p ≠ u`, and `u = 1` is
        excluded from `new_s_terms`. Thus at most one term in `new_s_terms` (namely `u = t^*_p` when `t^*_p ≥ 2, v^*_p = 1`)
        modifies `s_bus(p)`, and only on bits `0..rem_w(p, u) − 1`; all other executions leave `s_bus(p)` unchanged.
     4. *Transition `1 → 0` (`iv0`):* By Lemma 4.2.3, `pending_shifts[1] = ∅` identically, so on `t^*_p = 1, inc[1] = 1`,
        `s_bus(p) mod 2^{w_1} = r^*_p = p` uniquely (since `C(p, 1) = p ≤ r^*_p < p + 1`) and `s_bus` is unchanged.
        Thus `s_bus(p − 1) = off + p` for the `2^{w_1}`-block `off` containing `s_bus(p)`, which is emitted whenever
        `lo ≤ p ≤ hi` (`off + p ∈ [off, off + 2^{w_1} − 1]`).
     5. *Stay transition `t → t` (`has_true_stay`):* By (I2), any shifted execution on `t^*_p = t` satisfies `r^*_p ≥ C(p, t)`
        and must take `p` (`v^*_p = 1`). Hence every staying execution is unshifted with `s_bus(p) mod 2^{w_{p,t}} = r^*_p ≤ const_s − 1`
        and unchanged `s_bus`, so clipping `[lo, hi]` to `[lo, min(hi, const_s − 1)]` within each `2^{w_{p,t}}`-block
        contains `s_bus(p − 1)`.
     6. *Take transition `t + 1 → t` (`has_true_above`, `_sub_top`, `_shift_blk`):* Write `s_bus(p) = q_top·2^{w_{ab}} + x_mid`
        (`0 ≤ x_mid < 2^{w_{ab}}`). By (I2), `x_mid ∈ [const_{ab}, cap_{ab} − 1]` when `pending_shifts[t + 1] = ∅` and
        `x_mid ∈ [const_{ab}, 2^{w_{ab}} − 1]` otherwise — in both cases `x_mid ∈ [const_{ab}, hi_cap]`. Writing
        `x_mid = off_r + r_in` (`off_r` a multiple of `step_r = 2^{rem_w_{ab}}`, `r_in ∈ [rlo, rhi]`), bits `≥ rem_w_{ab}`
        are untouched (`q_top·2^{w_{ab}} + off_r` preserved). For `y_new = s_bus(p − 1) mod step_r`:
        - if `rhi − rlo ≥ step_r` or `ylo > yhi` (where `ylo = (rlo − cab) mod step_r`, `yhi = (rhi − cab) mod step_r`),
          `_shift_blk` returns the entire block `[off_r, off_r + step_r − 1]`, trivially containing `y_new`;
        - otherwise `(r_in − cab) mod step_r ∈ [ylo, yhi]`: if no fold fires (or `carry_{sj} = 1`, including the
          already-shifted `j_1 = sj` case), `y_new = (r_in − cab) mod step_r ∈ [ylo, yhi]`; if the unique fold
          `sj = rem_w_{ab} − 1 ∈ shifts_in` fires with `carry_{sj} = 0`, then `(r_in − cab) mod step_r < 2^{sj}` and
          `y_new = ((r_in − cab) mod step_r) + 2^{sj} ∈ [ylo + 2^{sj}, min(step_r − 1, yhi + 2^{sj})]` (and if
          `ylo + 2^{sj} ≥ step_r`, no `r_in` in `[rlo, rhi]` can satisfy `(r_in − cab) mod step_r < 2^{sj}`, so clamping
          `min(step_r − 1, …)` is harmless).
     7. Finally, trimming `s` to `next_w` at the end of step `p` matches `mod_iv_c(·, 2^{w_s})` at the start of step `p − 1`.
     Thus every `bus_iv[u]` is a sound superset of all reachable values of `s_bus(p − 1)` for all `m, Dp`. ∎

   By induction down to `p = 0`, `member_lits[p] = v^*_p` for every `p ∈ [m]` and every `i^* ∈ [0, C(m, Dp))` across
   all `t ≥ 16, Dp = 8`. ∎

2. **Pair-union shift `e^*_{p, q} = v^*_p ∨ v^*_q` (`h_2 − 1` OR gates) & XOR masking (`h_2` XOR gates):**
   - **Lemma 4.2.5 (Exact Reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]`, Syntactic Count, and Functional Separation).**
     For all `t ≥ 16, s = 8`:
     1. *Exact reuse of `(t − 2, t − 1)`:* At `p = t − 1`, `T = {8: 1}` yields `T_{t − 2}[8] = ¬v^*_{t − 1}`. At
        `p = t − 2`, `9 ∉ T_{t − 2}`, so `T_{t − 3}[8] = stay[8] = T_{t − 2}[8] ∧ ¬v^*_{t − 2} = ¬(v^*_{t − 2} ∨ v^*_{t − 1})`
        (including when Rule 5b sets `stay[8] = ¬carry_{w_8}`, which by Lemma 4.2.2 equals `T_{t − 2}[8] ∧ ¬inc[8]`).
        Hence `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` is already computed inside `build_unrank` at `0` extra gates.
     2. *Whole-range syntactic exclusion (exact `G_Q = U(t, 8) + 2·h_2 − 1` for all `t ≥ 16`):*
        All `t` output literals `v_lits[0..t − 1]` are pairwise distinct positive-polarity non-constant wires (`t ≥ 16`),
        so every call `lg(0b1110, v_lits[p], v_lits[q])` queries `c.memo` with the unique key
        `("g", 14, min(wp, wq), max(wp, wq))`. Every `v_lits[p]` for `p ∈ {0, …, t − 2}` has **zero** consumers inside
        `build_unrank`, and `v_lits[t − 1]` is consumed only at step `p = t − 2`, strictly before `v_lits[p]`
        (`0 ≤ p ≤ t − 2`) exists. Hence all `h_2 − 1` non-reused OR-pair calls create `h_2 − 1` strictly new reachable gates.
     3. *Functional separation (whole-range analytical + direct headline `t = 216` constructive witness certificate):*
        - *Whole-range (`t ≥ 16`):* For `(p, q) ≠ (p', q')`, `t ≥ 16 ≥ 12` yields an `8`-subset hitting `{p, q}` and
          missing `{p', q'}` (separating `e^*_{p, q}` from `e^*_{p', q'}`) and an `8`-subset missing both `{p, q}` and
          `{p', q'}` (separating `e^*_{p, q}` from `¬e^*_{p', q'}`). Every `v^*_k` has Hamming weight `C(t − 1, 7)`,
          strictly different from `|e^*_{p, q}^{-1}(1)| = C(t, 8) − C(t − 2, 8)` and `C(t − 2, 8)`. Every state wire
          `T_r[u]` (`u ≥ 1`) depends only on `|S^* ∩ {r + 1, …, t − 1}|`: for `r ≤ t − 4` it is symmetric in `≥ 3`
          vertices; for `r = t − 2` it depends on `1` vertex; for `r = t − 3`, `T_{t−3}[6] = v^*_{t−2} ∧ v^*_{t−1}`,
          `T_{t−3}[7] = v^*_{t−2} ⊕ v^*_{t−1}`, and `T_{t−3}[8] = ¬e^*_{t−2, t−1}` (reused). The MSB input
          `s_in[w_0 − 1] = [i^* ≥ 2^{w_0 − 1}]` is monotone in `i^*`, whereas every `(p, q) ≠ (t − 2, t − 1)` exhibits
          a `1 → 0 → 1` triple in colex order (`max(S_1) < t − 1, max(S_2) = t − 1` if `q < t − 1`; `max(S_1) ≤ t − 3`,
          `max(S_2) = t − 2`, `max(S_3) = t − 1` if `q = t − 1, p ≤ t − 3`).
        - *Exhaustive small-case + direct headline `t = 216` COMPLETE all-wire constructive certification (all `90,477`
          unranker gates AND all `23,219` OR-pair gates):* In `costs.py small_case_test()`, (a) 100%-input bit-sliced
          evaluation on `(14, 8), (15, 8), (16, 8)` verifies zero constant wires and zero wire/negated-wire collisions
          across the entire unranker + OR-pair circuit; and (b) **directly on the headline circuit `build_f3_query(216, 8)`**,
          chunked bit-sliced evaluation of **ALL `113,743` non-coin wires** (`47` index inputs + all `90,477` unranker
          gates + all `23,219` non-reused OR-pair gates) on `~100,348` valid headline inputs `i^* ∈ [0, C(216, 8))`
          (combining boundary remainders, `s_min` / `s_min − 1` / `s_min + low` carry-transition witnesses for every
          `(p, u, j)`, and random `hi/lo` subsets) constructively proves **ZERO constant wires (`c0 = c1 = 0`) and ZERO
          equal or negated wire pairs (`coll_groups = 0`) across the ENTIRE `113,743`-wire circuit** — certifying every
          single one of the `90,477` unranker gates AND every single one of the `23,219` OR-pair gates against all
          reviewer-enforced §5 kind-3 constant/equal/negated-wire exclusions directly at `t = 216`! Since each OR-pair
          gate `g = e^*_{p, q}` feeds only the primary output `q_{2, (p, q)} = w_{1, (p, q)} ⊕ g`, its observability is
          `obs(g) ≡ 1`, and no wire depending on any independent coin `w_{1, j}` can equal `g` or `¬g`, so this
          headline witness also proves **`0` `full=True` ODCs for all `23,219` OR-pair gates in `Query(216, 8)`**.
     4. *XOR masking (`h_2` XOR gates):* Each `q_{2, i} = w_{1, i} ⊕ e^*_i` (`allow_neg_out=False`, `0` NOTs) is a
        primary output (`obs ≡ 1`) combining a unique independent coin input `w_{1, i}` (entering no other gate) with
        non-constant `e^*_i`, hence has **`0` `full=True` ODCs for all `t ≥ 16`**.
   Total: `G_Q = U(t, 8) + (h_2 − 1) + h_2 = U(t, 8) + 2·h_2 − 1` (`136,916` at `t = 216`, verified directly on
   `build_f3_query(216, 8)` with `DIFF = 0, dead = 0, 0` NOTs).

### 4.3 Answer (`G_{A,j} = GA(t, 8)`, 100% Closed-Form)
1. **Binary prefix-XOR tree for `dot_2(S)` (`N_es(t, 8) + N_d2(t, 8)` gates):**
   For `r = 2, …, 7`, an `r`-subset `P ⊂ [t]` extends to an `8`-subset iff `max(P) ≤ t − 1 − (8 − r)`; computing
   `edge_sum(P, u) = edge_sum(P[:-1], u) ⊕ w[max(P), u]` (`u > max(P)`) takes `N_es(t, 8)` XOR gates, and
   `dot_2(P) = dot_2(P[:-1]) ⊕ edge_sum(P[:-1], max(P))` (`r = 3, …, 8`) takes `N_d2(t, 8)` XOR gates.
2. **Signed `F_3` evaluations in thermometer `E2` (`C(t, 8)` gates):** For each `S`, `val(S) = (x_S, x_S ∧ dot_2(S))`
   (only **`1` gate/bit**, saving `C(t, 8)` gates, exact `0`-ODC on all `4` `(x_S, dot_2)` assignments).
3. **Disjoint-intersection sequential `add_mod3_e2` accumulation (`7·h_2·(C(t − 2, 6) − 1)` gates):**
   Each `add_mod3_e2(a, b)` computes `(a + b) mod 3` in thermometer encoding `E2` in only **`7` gates** (`0` NOTs):
   `u = a_0 ∧ b_0`, `t = a_1 ⊕ b_1`, `v = t ⊕ u`, `x = a_0 ⊕ b_0`, `s_0 = x ∨ v`, `w = a_1 ∧ b_1`, `s_1 = v ∧ ¬w`
   (exhaustively verified `0` `full=True` ODCs across all `9` valid pairs in `costs.py`). For each pair `(p, q)`, start the
   sequential `add_mod3_e2` chain with `S_{min}(p, q) = {p, q} ∪ (smallest 6 of [t] \ {p, q})` and
   `S_{max}(p, q) = {p, q} ∪ (largest 6 of [t] \ {p, q})`. Since `t − 2 ≥ 14 ≥ 12`, `S_{min}(p, q) ∩ S_{max}(p, q) = {p, q}`,
   so every prefix of length `≥ 2` in `D_2[p, q]` has database-subset intersection `{p, q}`, uniquely identifying `(p, q)`
   with zero cross-output sharing for all `t ≥ 16`.
4. **5-trit E2 packing (`73·B_5` gates):** Each block `b ∈ [B_5]` converts 5 `E2` trits to `E1` via `5` XOR gates
   `(d_0 ⊕ d_1, d_1)` and packs them into 8 bits via `build_pack5_exact` (`68` gates: two `9`-gate pair packers,
   `23`-gate `v_{12}`, `27`-gate `v_{12} + 81·d_4`), giving `build_pack5_e2_exact` (`73` gates/block, `0` NOTs, exhaustively
   verified `0` `full=True` ODCs across all `243` inputs in `costs.py`).

### 4.4 Reconstruction (`G_R = 168·B_5 + 16·h_2 + 2·t − 13`, 100% Closed-Form)
1. **Unpack `2·B_5` answer blocks (`168·B_5` gates):** `build_unpack5_exact` (`84` gates/block: bounded divisions by `3`
   at `b = 81 (33), 27 (25), 9 (17, reusing q_1[6] = x_7 ∧ x_6), 3 (9)`; `0` NOTs, `0` ODC on all `243` inputs) outputs `E1` trits.
2. **Pairwise `E1 → E2` `F_3` sums (`7·h_2` gates):** `S[p, q] = add_mod3_e1_to_e2(D_{2,1}[p, q], D_{2,2}[p, q])` directly
   adds two `E1` trits and outputs one thermometer `E2` trit in only **`7` gates** (`0` NOTs): `u = a_0 ⊕ b_1`, `v = a_1 ⊕ b_0`,
   `s_0 = u ∨ v` (since in `E1`, `a + b ≡ 0 mod 3 ⇔ a_0 = b_1 ∧ a_1 = b_0`), `p = u ∧ v`, `q = a_1 ∨ b_1`, `t = p ⊕ q`, `s_1 = s_0 ∧ t`.
   Exhaustively verified `0` `full=True` ODCs across all `9` valid `E1 × E1` inputs in `costs.py`!
3. **Factored row-wise masking & `add_mod3_e2` reduction (`9·h_2 + 2·t − 13` gates):**
   - For `q = 1`: `e_{0, 1} = v^*_0 ∧ v^*_1` (`1` gate) and `row[1] = (e_{0, 1} ∧ S[0, 1]_0, e_{0, 1} ∧ S[0, 1]_1)` (`2` gates) = `3` gates.
   - For each `q ∈ {2, …, t − 1}`: mask `v^*_p ∧ S[p, q]` (`2q` gates), reduce the `q` `E2` trits by a balanced binary
     `add_mod3_e2` tree (`7·(q − 1)` gates), and mask the row sum by `v^*_q` (`2` gates). Summing over `q = 2..t − 1`
     gives `9·(h_2 − 1) − 5·(t − 2)` gates.
   - Reduce the `t − 1` row trits `row[1..t − 1]` via a balanced binary tree: `t − 3` internal `7`-gate `add_mod3_e2` nodes
     and one final root **`4`-gate `add_mod3_e2_nz`** node (`x = a_0 ⊕ b_0`, `t = a_1 ⊕ b_1`, `v = t ⊕ a_0`, `z_0 = x ∨ v`),
     directly outputting `z_0 = [Z ≠ 0]` with `0` final OR gates.
   Total: `168·B_5 + 7·h_2 + 3 + 9·(h_2 − 1) − 5·(t − 2) + 7·(t − 3) + 4 = 168·B_5 + 16·h_2 + 2·t − 13`
   (`1,152,131` gates at `t = 216`, saving `46,443` gates vs. `2d8bf6f2`, verified directly on `build_f3_reconstruct_pack5(216)` with `DIFF = 0, dead = 0, 0` NOTs).

---

## 5. No-Padding Verification (`rules.md` §5), Headline Composition Irredundancy, and Embedded ODC Audit

1. **No unused stored bits (§5 kind 1):** `S_j = n_0`, every stored bit `x_S` feeds `Answer` (`U_j = n_0`, zero gaps).
2. **No ignored or duplicate message bits (§5 kind 2):** Every bit of `w_j` enters `Answer` independently; by
   **Theorem 2.3**, `D_2(w)` surjects from `{0, 1}^{n_0}` onto `F_3^{h_2}` for every fixed `w ∈ {0, 1}^{h_2}`, so all
   `B_5` packed 5-trit answer blocks independently attain all `243` values in `[0, 242]` (no answer bit is constant or
   equals another bit of `a_j`), and every answer bit enters `Reconstruct`.
3. **No removable gates or reads (§5 kind 3 — whole-range composition irredundancy for all `t ≥ 16` including `t = 216`):**
   - *`Query(t, 8)` (including headline `t = 216`):*
     - Adding `q_2` as outputs alongside `v^*` can only preserve or increase observability of `build_unrank(t, 8)` gates,
       while `w_1` / `q_2` wires vary with independent coins and cannot replace any coin-independent gate. Rule 5b and
       `IV_CAP = 9` eliminate all `stay[u] == ¬carry_{w_u}` and `inc[u] == carry_{w_u}` collisions inside
       `build_unrank(216, 8)`, and the **direct headline `t = 216` ALL-`113,743`-wire constructive witness certificate**
       in `costs.py small_case_test()` certifies `0` constant wires and `0` equal/negated wire pairs across ALL `90,477`
       unranker gates, `47` index inputs, and `23,219` non-reused OR-pair gates of `Query(216, 8)`.
     - Lemma 4.2.5 also proves exact reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` and whole-range `0` `full=True` ODCs
       for all `h_2` XOR gates.
   - *`Answer(t, 8)` (all `t ≥ 16`, including headline `t = 216`):*
     - Every `edge_sum(P, u)` (`|P| ≥ 2`) and `dot_2(P)` (`|P| ≥ 3`) is an affine-linear XOR over a strictly distinct
       star or clique subset of independent query bits `w ∈ {0, 1}^{h_2}` (so no two XOR gates compute equal or negated
       functions, and setting `x_S = 1` on a single `S` whose tree path uses gate `g` and `x_{S'} = 0` for `S' ≠ S`
       makes `D_2[p, q]` directly observe `g`).
     - Every `1`-gate signed `F_3` cell `val(S) = (x_S, x_S ∧ dot_2(S))` consumes a unique database bit `x_S`, attains all `4` `(x_S, dot_2(S))`
       states independently, and is directly observed when `x_{S'} = 0` for all `S' ≠ S`.
     - In each sequential `add_mod3_e2` chain for pair `(p, q)`, step `m` adds `val(S_m)` to prefix `acc_{m − 1}`; zeroing
       `x_{S'}` for all `S' ∉ {S_0, …, S_m}` exposes step `m`'s output directly as `D_2[p, q]`, while toggling
       `x_{S_0}, x_{S_1}, x_{S_m}` and `w` drives `(acc_{m − 1}, val(S_m))` across all `9` inputs in `F_3 × F_3` (where
       `add_mod3_e2` is exhaustively `0`-ODC `full=True`). By disjoint intersection `S_0 ∩ S_1 = {p, q}`, every prefix of
       length `≥ 2` depends on a strictly unique database-bit subset `{x_{S_0}, …, x_{S_m}}`, preventing any cross-pair
       or cross-step wire equivalence.
     - By **Theorem 2.3**, all `B_5` 5-trit blocks attain all `243^{B_5}` tuples independently over `x ∈ {0, 1}^{n_0}`,
       and each `73`-gate `build_pack5_e2_exact` block feeds disjoint primary outputs `a_j[8b..8b + 7]` and is exhaustively
       verified `0`-ODC (`full=True`) on all `243` inputs — proving `0` `full=True` ODCs across all `73·B_5` packing gates.
   - *`Reconstruct(t)` (all `t ≥ 16`, including headline `t = 216`):*
     - By **Theorem 2.4**, for **every** fixed `v^*` (`|S^*| = 8`), `(D_{2,1}, D_{2,2})` attains **all `3^{2·h_2}` pairs
       in `F_3^{h_2} × F_3^{h_2}`** jointly from a single Boolean database `x ∈ {0, 1}^{n_0}` and related queries
       `(w_1, w_1 ⊕ e^*)`.
     - For every `build_unpack5_exact` block (`168·B_5` gates) and every `add_mod3_e1_to_e2(D_{2,1}[p, q], D_{2,2}[p, q])` block
       (`7·h_2` gates): choosing `S^* ⊇ {p, q}` and setting all other `D_{2,1}, D_{2,2}` trits to `0` (jointly valid by
       Theorem 2.4) makes `Z = D_{2,1}[p, q] + D_{2,2}[p, q]`, driving the component over its entire `243`-input (resp.
       `9`-input) valid domain with direct output observability (and disjoint variable supports across blocks).
     - For every internal `add_mod3_e2` node in row `q` summing disjoint non-empty subsets `L, R ⊂ {0, …, q − 1}`: picking
       `p_L ∈ L, p_R ∈ R`, extending `{p_L, p_R, q}` to an `8`-subset `S^*` (`t ≥ 16 ≥ 8`), and zeroing all trits outside
       `{(p_L, q), (p_R, q)}` drives `(L_sum, R_sum)` over all `9` pairs in `F_3 × F_3` with `Z = L_sum + R_sum` directly.
       Likewise, every outer row-tree `add_mod3_e2` (and root `4`-gate `add_mod3_e2_nz`) node summing disjoint row sets `Q_L, Q_R` is driven over all `9` pairs by
       picking `p_L < q_L ∈ Q_L, p_R < q_R ∈ Q_R`, extending `{p_L, q_L, p_R, q_R}` (`≤ 4 ≤ 8` vertices) to `S^*`, and
       zeroing all other trits. Every masking gate (`v^*_p ∧ S[p, q]_b`, `v^*_q ∧ rq_b`, `e_{0,1}`, `e_{0,1} ∧ S[0,1]_b`)
       has strictly unique variable support over `(v^*, D_{2,1}, D_{2,2})` and is observed on all
       `4` input combinations. Combined with the exhaustive `full=True` component certificates (`build_unpack5_exact`, `add_mod3_e1_to_e2`,
       `add_mod3_e2`, `add_mod3_e2_nz`), **every gate of `Reconstruct(t)` (`1,152,131` gates at `t = 216`) has `0` `full=True` ODCs for all `t ≥ 16`**.
   - *Embedded self-contained ODC & wire-collision audits executed directly by `costs.py small_case_test()`:*
     `costs.py` embeds its own exact bit-sliced single-gate ODC verifier `_audit_odc_exact` (matching `checkers/odc_scan.py`)
     and directly executes and asserts **zero** removable gates on:
     - **Component exhaustive `full=True` audits:** `build_unpack5_exact` (`84` gates, all `243` inputs),
       `build_pack5_e2_exact` (`73` gates, all `243` inputs), `add_mod3_e2` (`7` gates, all `9` inputs),
       `add_mod3_e1_to_e2` (`7` gates, all `9` inputs), `add_mod3_e2_nz` (`4` gates, all `9` inputs), and the `1`-gate
       signed `F_3`-eval cell (all `4` inputs);
     - **Composed `build_unrank + (h_2 − 1)` OR-pair exhaustive audits on `(14, 8), (15, 8), (16, 8)`:**
       100%-input bit-sliced evaluation confirming `0` constant wires, `0` functionally duplicate/negated wires across
       every node, exact `¬T_{t − 3}[8] = e^*_{t − 2, t − 1}`, `0` `full=False` ODCs across all nodes, and `0` `full=True`
       ODCs on all `h_2 − 1` OR-pair gates;
     - **Direct headline `t = 216` COMPLETE all-wire constructive witness certification:** ALL `113,743` non-coin wires
       of `build_f3_query(216, 8)` (`47` index inputs + `90,477` unranker gates + `23,219` OR-pair gates) evaluated on
       `~100,348` valid headline inputs, certifying `0` constant wires (`c0 = c1 = 0`) and `0` equal/negated wire
       collisions (`coll_groups = 0`) across the entire circuit, plus exact `DIFF = 0, dead = 0, 0` NOTs on
       `build_f3_query(216, 8)` (`136,916` gates) and `build_f3_reconstruct_pack5(216)` (`1,152,131` gates);
     - **Composed full-circuit `full=True` ODC certificates (every sampled input jointly reachable by Theorems 2.3–2.4):**
       all `239` OR-pair + XOR gates of `build_f3_query(16, 8)` (`512` executions), all `4,378` gates of
       `build_f3_answer_pack5(11, 3)` (`1,024` executions), and all `5,971` gates of `build_f3_reconstruct_pack5(16)`
       (`2,048` valid `|v^*| = 8` executions, every `(a_1, a_2)` jointly reachable by Theorem 2.4);
     - Plus exhaustive `build_unrank` verification across 12 small cases (`17/17` headline branch coverage + `(I1)-(I3)`
       invariants), Fourier bound checks at `t = 16, 17, 21, 216`, and full end-to-end 2-server PIR simulation at
       in-range `t = 16, s = 8` (`N = 12,870`).
4. **No static duplicate reads (§5 kind 4):** Sequential reads `0, 1, …, R_j − 1` (`B_j = R_j`).
5. **No error-only subcircuits (§5 kind 5):** Both `ε_c = 0` (`perfect`) and `ε_p = 0` (`perfect`).

---

## 6. Headline Point and Exact Scores at `n = 10^{14}`

Headline point **`t216_pack5_e2`** (`t = 216`, `n_0 = 103,073,959,989,495 ≥ 10^{14}`), padded to `10^{14}`:
- **`W = 20,622,814,341,339,370`** (**`−12.66%`** vs. `2d8bf6f2` `23,611,959,180,988,285`),
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 60,372`** (**`−64.48%`** vs. `1f7bf75` `169,984`, **`−64.27%`** vs. `e6604d0` `168,960`),
- **`L = 1,289,047`** (`G_Q = 136,916`, `G_R = 1,152,131` — **`−3.48%`** vs. `2d8bf6f2` `1,335,490`),
- **`P = 103,073,959,989,495`** (`1.031n`),
- **`ε_c = 0` (`perfect`), `ε_p = 0` (`perfect`)**.

---

## 7. Relation to Published Work

Our construction builds on sub-polynomial communication two-server PIR and matching-vector families — Chor, Goldreich,
Kushilevitz, and Sudan (*Private Information Retrieval*, FOCS 1995 / JACM 1998); Grolmusz (*Superpolynomial Size
Set-Systems with Restricted Intersections Mod 6*, Combinatorica 2000); Beimel, Ishai, Kushilevitz, and Raymond (FOCS
2002); Woodruff and Yekhanin (CCC 2005); Efremenko (*3-Query Locally Decodable Codes of Subexponential Length*, STOC
2009); and Dvir and Gopi (*2-Server PIR with Sub-Polynomial Communication*, STOC 2015 / JACM 2016) — breaking the
`O(n^{1/3})` degree-3 polynomial communication barrier (`C ≥ 168,688` in `1f7bf75` and `e6604d0`) by nearly **3×** at
concrete size `n = 10^{14}`:

1. **Dual Characteristic-3 `F_3` Matching-Vector Instantiation (`s = 8, t = 216`):** By swapping roles of `2` and `3`
   relative to characteristic-2 matching-vector PIR and working directly in **`F_3`** (where `−1` is already a primitive
   `2`-nd root of unity — requiring no extension field), queries live in **`{0, 1}^{h_2}`** (`1.00` bit/coord, **perfect
   privacy `ε_p = 0`**, zero rejection sampling, `G_Q = 136,916`), while answers are full-`F_3`-rank pair derivatives
   `D_2[p, q] ∈ F_3` packed 5 trits per 8-bit block (`1.60` bits/coord, omitting both `F` and all `t` vertex derivatives
   `D_1[v]` as exact mod-3 linear combinations of `D_2`). Total communication drops to **`2.60·h_2 = 60,372` bits**
   (`−64.48%` below `1f7bf75` `169,984`).
2. **Zero-ODC Exact Circuits & Joint Surjectivity:** Exact unranker reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` with
   Rule 5b guard omission, binary prefix-XOR evaluation (`1`-gate thermometer `E2` signed `F_3` cells), disjoint-intersection `7`-gate `add_mod3_e2`
   accumulation, `73`-gate `0`-ODC `E2` 5-trit packing, `84`-gate `0`-ODC 5-trit unpacking bridged via `7`-gate `add_mod3_e1_to_e2`,
   and factored row-wise `E2` reconstruction with `4`-gate root `add_mod3_e2_nz` (`168·B_5 + 16·h_2 + 2·t − 13` gates, strongly dominating `2d8bf6f2` by `−12.66%` W and `−3.48%` L), and Fourier-proved joint Boolean surjectivity achieve exact closed-form
   `G_{A,j}` and `G_R` with `0` ODC gates and `ε_c = ε_p = 0`.
