# `F_4` Degree-2 Matching-Vector Two-Server PIR (`dvir-gopi-f4-s8`) at `n = 10^{14}` (Global Communication Record: `C = 83,592` bits)

> Written against `rules.md` revision 6.4, sections 2 to 8. This submission is 100% self-contained (`prior_results: []`)
> and constructs an explicit, concrete, zero-preprocessing two-server information-theoretic PIR scheme over `F_4`
> based on the `d = 2`, `s = 8`, `m = 6` (`S = {1, 3, 4}`) matching-vector family (`P_3(x) = C(x, 2) mod 3 ∈ {0, 1}`,
> `P_2(x) = C(x, 1) + C(x, 2) mod 2`). Indexing `n_0 = C(t, 8)` database bits by `8`-subsets of `[t]`
> (`t ≥ 16`, `t ≡ 0` or `1 (mod 5)`, so `h_2 = C(t, 2)` is divisible by `5`, `B_5 = h_2 / 5 ≥ t`), each server stores
> the raw database (`S_j = n_0`, `G_{P,j} = 0`), receives only `B_5` eight-bit packed 5-trit blocks (`3^5 = 243 ≤ 256`,
> `C_{q,j} = 8·B_5`), and replies with `F(w) ∈ F_4` and `h_2 − 1` linearly independent pair derivatives
> `D_2[p, q](w) ∈ F_4` (`C_{a,j} = 2·h_2`, omitting all `t` redundant vertex derivatives `D_1[v] = ⊕_{q ≠ v} D_2[{v, q}]`
> and the redundant last pair `D_2[t − 2, t − 1] = ⊕_{other} D_2[p, q]`).
>
> At `n = 10^{14}` (`w = 32768`), headline point **`t216T32`** (`t = 216`, `T = 32`, `n_0 = C(216, 8) = 103,073,959,989,495 ≥ 10^{14}`,
> `h_2 = 23,220`, `B_5 = 4,644`) establishes a **new global communication record — cutting `C` by more than half**:
> - **`C = 83,592` bits** (`C_q = 37,152`, `C_a = 46,440` — **`−50.82%`** below headline `1f7bf75` `169,984`,
>   **`−50.53%`** below non-headline `e6604d0` `168,960`, and **`> 2.02×` lower than every point on the board**),
> - **`S = 103,073,959,989,495`** (`1.031n`, raw uncoded storage),
> - **`P = 103,073,959,989,495`** (`1.031n`, zero preprocessing gates),
> - **`L = 5,630,767`** (`G_Q = 5,445,011`, `G_R = 185,756`),
> - **`W = 8,103,699,040,634,737`**,
> - **`ε_c = 0` (`perfect`), `ε_p ≤ 56·(13 / 256)^{32} ≤ 2^{-131}` (`k_p = 131`)**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `[t] = {0, …, t − 1}`. `C(a, b)` is the binomial coefficient.
`F_4 = F_2[ω] / (ω^2 + ω + 1) = {0, 1, ω, ω^2}` with `ω^3 = 1`, encoded as 2 bits `(b_0, b_1) ∈ {0, 1}^2`
representing `b_0 + b_1·ω` (`0 → (0, 0), 1 → (1, 0), ω → (0, 1), ω^2 → (1, 1)`), so `F_4`-addition is bitwise XOR.
Trits `d ∈ {0, 1, 2}` are encoded as 2 bits `(d_0, d_1) ∈ {(0, 0), (1, 0), (0, 1)}` (`d = d_0 + 2·d_1`, `d_0 ∧ d_1 = 0`).

---

## 0. Theorem Statement and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `integer t >= 16 with t mod 5 in {0, 1} (so h_2 = C(t, 2) is divisible by 5 and B_5 = h_2 / 5 >= t), integer T >= 32, w = 32768`

**Theorem (`dvir-gopi-f4-s8`).** Let `t ≥ 16` be an integer with `t ≡ 0` or `1 (mod 5)`, and let `T ≥ 32` be an
integer. Put `n_0 = C(t, 8)`, `h_2 = C(t, 2)`, `B_5 = h_2 / 5 ≥ t`, and `R = ⌈n_0 / w⌉` (`w = 32768`). There is a
two-server PIR scheme for databases of `n_0` bits, with **perfect correctness (`ε_c = 0`)** and one-server privacy
statistical distance **`ε_p ≤ 56·(13 / 256)^T`** (whose exact `rules.md` §7 encoding is
`k_p(T) = max{k ∈ ℤ : 56·13^T·2^k ≤ 256^T} ≥ 131`), whose circuits have identical per-server quantities (`j ∈ {1, 2}`):

| Quantity | Exact formula | Headline `t216T32` (`t = 216, T = 32`) |
|---|---|---:|
| `n_0` | `C(t, 8)` | `103,073,959,989,495` |
| `S_j` (bits stored) | `C(t, 8)` | `103,073,959,989,495` |
| `R_j = B_j` (blocks read) | `⌈C(t, 8) / w⌉` | `3,145,567,627` |
| `U_j` (stored bits used) | `C(t, 8)` | `103,073,959,989,495` |
| `G_{A,j}` (answer gates) | `GA(t, 8)` (below) | `8,000,625,080,633,201` |
| `G_{P,j}` (preprocessing gates) | `0` | `0` |
| `C_{q,j}`, `C_{a,j}` (message lengths) | `8·B_5`, `2·h_2` | `37,152`, `46,440` |

where `G_{A,j}` has the exact closed form

    GA(t, 8) = 84·B_5 + 8·(N_es(t, 8) + N_d3(t, 8)) + 3·C(t, 8) + 2·(C(t, 8) − 1) + 2·(h_2 − 1)·(C(t − 2, 6) − 1),
    N_es(t, 8) = Σ_{r=2}^{7} Σ_{m_p = r − 1}^{t − 9 + r} C(m_p, r − 1)·(t − 1 − m_p),
    N_d3(t, 8) = Σ_{r=3}^{8} C(t − (8 − r), r),

and, for the client,

    G_Q = U(t, 8) + (h_2 − 2) + B_5·(31·T + 156),
    G_R = 8·h_2 − 4,

where `U(t, 8)` is the exact procedure-defined gate count of the coin-free greedy colex unranking circuit
`build_unrank(t, 8)` (`U(216, 8) = 90,481`, proved correct over all `t ≥ 16` in Lemmas 4.2.1–4.2.5 and exhaustively
verified on 100% of all valid inputs across 10 small cases with `16/16` headline branch coverage, §4.2), and the two
pair indicators `e^*_{0, 1} = T_1[2]` and `e^*_{t − 2, t − 1} = T_{t − 3}[6]` reuse existing unranker wires directly.

At `n = 10^{14}`, padding **`t216T32`** (`t = 216, T = 32`, `N_es = 107,150,888,527,067`, `N_d3 = 107,019,374,703,780`,
`k_p = 131`) gives exact scored costs:
- **`W = 8,103,699,040,634,737`**,
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 83,592`** (`37,152 + 46,440`),
- **`L = 5,630,767`** (`5,445,011 + 185,756`),
- **`P = 103,073,959,989,495`** (`1.031n`).

---

## 1. Scheme Description

**Index & subset encoding.** Identify `[n_0] = [C(t, 8)]` with the set of all `8`-subsets `S ⊂ [t]` in colex order,
so database bit `x_i` is written `x_S` (`S = unrank(i) ⊂ [t], |S| = 8`). Order the `h_2 = C(t, 2)` unordered pairs
`{(p, q) : 0 ≤ p < q < t}` in **colex order** `P_0, …, P_{h_2 − 1}` (increasing second coordinate `q = 1, …, t − 1`,
then `p = 0, …, q − 1`), and partition them into `B_5 = h_2 / 5` five-trit blocks with **stride `B_5`**: block
`b ∈ [B_5]` holds the five pairs `(P_b, P_{b + B_5}, P_{b + 2B_5}, P_{b + 3B_5}, P_{b + 4B_5})`. Because every fixed
`q` has `q ≤ t − 1 < B_5` pairs (`B_5 ≥ t`), all five pairs inside any block `b` have pairwise distinct second
endpoints `q_0 < q_1 < q_2 < q_3 < q_4`.

**Stored structure (both servers identical, zero preprocessing).** Each server stores the raw `n_0`-bit database `x`
contiguously (`S_j = n_0`, `G_{P,j} = 0`), spanning `R_j = ⌈n_0 / w⌉` blocks (`0` alignment gaps, `0` unused bits;
positions `≥ n_0` in the final block read as zeros and are not stored per `rules.md` §3).

**Query.** Given `i^* ∈ [n_0]` (`⌈log_2 n_0⌉` wires):
1. Unrank `i^*` to the indicator vector `v^* = 1_{S^*} ∈ {0, 1}^t` (`|S^*| = 8`) via `build_unrank(t, 8)`, and form
   the `h_2` pair indicators `e^*_{p, q} = v^*_p ∧ v^*_q` (`|e^*| = C(8, 2) = 28`).
2. For each of the `B_5` blocks `b ∈ [B_5]` independently, draw `T` uniform 8-bit strings `X_{b, 0}, …, X_{b, T − 1} ∈ [256]`
   (`8·T·B_5` fresh uniform coins total) and output `w_{1, b} ∈ [243]` = the first `X_{b, r} < 243` (or `0` if all `T`
   are `≥ 243`), encoding five trits `(w_1[b + slot·B_5])_{slot=0}^4 ∈ {0, 1, 2}^5` in base 3.
3. For each block `b ∈ [B_5]`, unpack `w_{1, b}` into 5 trits, add `e^*[b + slot·B_5] ∈ {0, 1}` modulo 3 to each
   trit, and repack into `w_{2, b} ∈ [243]`.
Send `q_1 = (w_{1, b})_{b=0}^{B_5 − 1}` (`8·B_5` bits) to Server 1, `q_2 = (w_{2, b})_{b=0}^{B_5 − 1}` (`8·B_5` bits)
to Server 2, and retain `v^*` in client state.

**Answer.** Server `j` reads all `R_j = ⌈n_0 / w⌉` blocks sequentially (`0` address gates), unpacks `q_j` into the
`h_2` query trits `w[p, q] ∈ {0, 1, 2}`, computes for every `8`-subset `S ⊂ [t]` the dot product
`dot_3(S) = (Σ_{p < q ∈ S} w[p, q]) mod 3 ∈ {0, 1, 2}` and `val(S) = x_S · ω^{dot_3(S)} ∈ F_4`, and outputs:
- `F(w) = ⊕_{S} val(S) ∈ F_4` (`2` bits), and
- `D_2[p, q](w) = ⊕_{S ∋ {p, q}} val(S) ∈ F_4` for all `h_2 − 1` pairs `(p, q) ≠ (t − 2, t − 1)` (`2·(h_2 − 1)` bits).
Total answer length: `C_{a,j} = 2·h_2` bits.

**Reconstruction.** Given `v^* = 1_{S^*}` and `(F_1, D_{2,1}), (F_2, D_{2,2})`, the client computes
`dF = F_1 ⊕ F_2`, `dD[p, q] = D_{2,1}[p, q] ⊕ D_{2,2}[p, q]`, and
`comb = dF ⊕ ⊕_{(p, q) ≠ (t − 2, t − 1)} mask[p, q] · dD[p, q] ∈ F_4`, where
`mask[p, q] = [({p, q} ∩ S^* ≠ ∅)] ⊕ [({t − 2, t − 1} ∩ S^* ≠ ∅)]`, and outputs `comb_0 ∨ comb_1 = [comb ≠ 0]`.

---

## 2. Correctness Proof (`ε_c = 0`, Perfect)

Fix any database `x`, any target `S^* ⊂ [t]` (`|S^*| = 8`), and any coins yielding `w_1 ∈ {0, 1, 2}^{h_2}` and
`w_2[p, q] = (w_1[p, q] + e^*_{p, q}) mod 3`. For any `8`-subset `S ⊂ [t]`, write `x = |S ∩ S^*| ∈ {0, …, 8}`.

**Lemma 1 (`F_4` Degree-2 Matching-Vector Identity).** Define `a_3(x) = C(x, 2) mod 3` and
`a_2(x) = (C(x, 1) + C(x, 2)) mod 2`. Then:
1. `(dot_3(S; w_2) − dot_3(S; w_1)) mod 3 = Σ_{p < q ∈ S} e^*_{p, q} mod 3 = C(x, 2) mod 3 = a_3(x)`.
2. For `x ∈ {0, …, 8}`, the pair `(a_2(x), a_3(x))` equals `(0, 1)` at `x = 8` (`S = S^*`), and lies in
   `{(0, 0), (1, 0), (1, 1)}` for every `x ∈ {0, …, 7}` (`S ≠ S^*`).
3. In `F_4` (`char = 2`, `ω^2 + ω + 1 = 0`), `(1 + a_2(x))·(1 + ω^{a_3(x)})` equals `ω^2 ≠ 0` when `x = 8` and `0`
   for every `x ∈ {0, …, 7}`.

*Proof.* (1) `e^*_{p, q} = 1` iff `{p, q} ⊂ S^*`, so `{p, q} ⊂ S` contributes `1` iff `{p, q} ⊂ S ∩ S^*`, giving
`C(x, 2)`. (2) Direct evaluation over `x = 0, …, 8`:

| `x = |S ∩ S^*|` | `0` | `1` | `2` | `3` | `4` | `5` | `6` | `7` | `8` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `C(x, 2) mod 3 = a_3(x)` | `0` | `0` | `1` | `0` | `0` | `1` | `0` | `0` | **`1`** |
| `(x + C(x, 2)) mod 2 = a_2(x)` | `0` | `1` | `1` | `0` | `0` | `1` | `1` | `0` | **`0`** |

(3) If `a_2(x) = 1`, `1 + a_2(x) = 0`; if `a_3(x) = 0`, `1 + ω^0 = 0`; at `x = 8`, `(1 + 0)·(1 + ω) = ω^2 ≠ 0`. ∎

**Lemma 2 (Vertex-Derivative and Last-Pair Elimination).**
1. In `F_4` (characteristic `2`), for every `8`-subset `S ⊂ [t]`,
   `|{ {p, q} ⊂ S : {p, q} ∩ S^* ≠ ∅ }| = C(8, 2) − C(8 − x, 2) ≡ x + C(x, 2) = a_2(x) (mod 2)`.
2. For every `w`, `⊕_{0 ≤ p < q < t} D_2[p, q](w) = ⊕_S (C(8, 2) mod 2)·val(S) = 0` identically (since `C(8, 2) = 28`
   is even), so `D_2[t − 2, t − 1](w) = ⊕_{(p, q) ≠ (t − 2, t − 1)} D_2[p, q](w)`.

*Proof.* (1) `C(8, 2) − C(8 − x, 2) = 28 − (8 − x)(7 − x)/2 = 28 − (28 − 15x + x(x − 1)/2) ≡ x + C(x, 2) (mod 2)`.
(2) Every `S` contains `28 ≡ 0 (mod 2)` pairs. ∎

**Proof of Correctness.** Writing `touch[p, q] = [{p, q} ∩ S^* ≠ ∅]` and substituting Lemma 2(2) into `Reconstruct`:

    comb = dF ⊕ ⊕_{(p, q) ≠ (t − 2, t − 1)} (touch[p, q] ⊕ touch[t − 2, t − 1])·dD[p, q]
         = dF ⊕ ⊕_{0 ≤ p < q < t} touch[p, q]·dD[p, q]
         = ⊕_S x_S · ω^{dot_3(S; w_1)} · (1 + ω^{a_3(|S ∩ S^*|)}) · (1 + a_2(|S ∩ S^*|))
         = x_{S^*} · ω^{dot_3(S^*; w_1) + 2}.

Since `ω^{dot_3(S^*; w_1) + 2} ∈ {1, ω, ω^2}` is strictly nonzero in `F_4`, `comb ≠ 0 ⟺ x_{S^*} = 1`, so
`comb_0 ∨ comb_1 = x_{S^*}` identically on every execution (`ε_c = 0`, perfect). ∎

---

## 3. Privacy Proof (`ε_p ≤ 56·(13 / 256)^T`, `k_p(32) = 131`)

- **Server 1:** `q_1 = (w_{1, b})_{b=0}^{B_5 − 1}` depends solely on the client's fresh coins and is independent of
  `i^*`, so `SD(q_1(i^*), q_1(j^*)) = 0` for all `i^*, j^*`.
- **Server 2:** Fix any two indices `i^*, j^* ∈ [n_0]` with pair indicator vectors `e^*(i^*), e^*(j^*) ∈ {0, 1}^{h_2}`.
  Because `|e^*(i^*)| = |e^*(j^*)| = C(8, 2) = 28`, the vectors `e^*(i^*)` and `e^*(j^*)` differ on at most
  `28 + 28 = 56` trit positions, hence on at most `m_diff ≤ 56` of the `B_5` five-trit blocks.
  - On every block `b` where `e^*_b(i^*) = e^*_b(j^*)`, `w_{2, b}(i^*)` and `w_{2, b}(j^*)` have the exact same distribution.
  - On any block `b` where `δ_1 = e^*_b(i^*) ≠ e^*_b(j^*) = δ_2`: in `build_rej_sampler`, each of the `T` independent
    uniform 8-bit draws `X_r ∈ [256]` fails (`X_r ≥ 243`) with probability `13 / 256`, so all `T` fail with probability
    `p_f = (13 / 256)^T`. Conditional on at least one draw succeeding, the first succeeding draw is uniformly
    distributed on `[0, 243)`; conditional on all `T` failing, the sampler outputs `0`. Thus `w_{1, b}` places
    probability `(1 − p_f)/243 + p_f` on `0` and `(1 − p_f)/243` on every `v ∈ {1, …, 242}`. Adding `δ ∈ {0, 1}^5`
    tritwise modulo `3` is a bijection on `[0, 243)` sending `0 ↦ pack5(δ)`. Since `δ_1 ≠ δ_2 ⇒ pack5(δ_1) ≠ pack5(δ_2)`,
    the distributions of `w_{2, b}(i^*)` and `w_{2, b}(j^*)` differ by `+p_f` at `pack5(δ_1)`, by `−p_f` at `pack5(δ_2)`,
    and by `0` on all other `241` values, giving **exact** single-block statistical distance
    `SD(w_{2, b}(i^*), w_{2, b}(j^*)) = (1/2)·(p_f + p_f) = p_f = (13 / 256)^T`.
  - Since the `B_5` blocks use independent coins, subadditivity of statistical distance across product distributions gives

        SD(q_2(i^*), q_2(j^*)) ≤ m_diff · (13 / 256)^T ≤ 56 · (13 / 256)^T.

For `T = 32`, exact integer arithmetic confirms `56·13^{32}·2^{131} ≤ 256^{32} < 56·13^{32}·2^{132}`, so the exact
`rules.md` §7 encoding of the theorem's bound is `k_p(32) = 131` (`2^{-131} ≤ 2^{-128}`). ∎

---

## 4. Explicit Circuits and Exact Gate Counts

### 4.1 Preprocessing (`G_{P,1} = G_{P,2} = 0`)
Raw database `x` is stored directly (`S_j = n_0`, `0` gates).

### 4.2 Query (`G_Q = U(t, 8) + (h_2 − 2) + B_5·(31·T + 156)`)
1. **Coin-free greedy colex unranking (`U(t, 8)` gates, exact procedure-defined) — Whole-Range Proof:**
   `build_unrank(c, s_wires, m, Dp)` (`m = t ≥ 16, Dp = 8`, `m − Dp ≥ 5`) maps `i^* ∈ [0, C(m, Dp))` to the indicator
   vector `v^* = 1_{S^*} ∈ {0, 1}^m` (`|S^*| = Dp`) of the unique `Dp`-subset with colex rank `i^*`. Let
   `(r^*_p, t^*_p)` denote the exact greedy colex state at the start of iteration `p ∈ {m − 1, …, 0}`: initially
   `r^*_{m − 1} = i^*`, `t^*_{m − 1} = Dp`, and at step `p`, `v^*_p = [t^*_p > 0 ∧ r^*_p ≥ C(p, t^*_p)]`,
   `r^*_{p − 1} = r^*_p − v^*_p·C(p, t^*_p)`, `t^*_{p − 1} = t^*_p − v^*_p`. At every step `p`,
   `0 ≤ r^*_p < C(p + 1, t^*_p)`, so `r^*_p` fits in `w_{p, u} = max(1, (C(p + 1, u) − 1).bit_length())` bits
   (for `u = t^*_p ≥ 1`, `C(p + 1, u) > 1`, or `0` bits when `C(p + 1, u) = 1`). Let `s_bus(p)` denote the integer
   represented by the `w_s`-bit bus `s[0..w_s − 1]` at the start of step `p`.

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
   `mod_iv_c(·, 2^{w_s})` to each `bus_iv[u]`, preserving (I2) (since `w_{p, u} ≤ w_s` for all `u ∈ T`) and (I3).
   We establish four lemmas verifying every circuit optimization at step `p`:

   - **Lemma 4.2.1 (Exact Carry-Chain Semantics & Rule 3 — Cap-Prefix Carry Skip).**
     For any active `u ∈ T` with `const = C(p, u) > 0`, `cap = C(p + 1, u) > const`, `w_u = min(w_s, w_{p, u})`, and
     `neg = 2^{w_u + 1} − const`, let `x = s_bus(p) mod 2^{w_u}` and `carry_0 = 0`,
     `carry_{j + 1} = (x_j ∨ carry_j)` if `kb_j = 1` else `(x_j ∧ carry_j)`, where `kb_j = (neg >> j) & 1`.
     By standard binary addition, `carry_{w_u} = 1 ⇔ x + (2^{w_u} − const) ≥ 2^{w_u} ⇔ x ≥ const`, and for each
     bit `j < w_u`, bit `j` of `(x − const) mod 2^{w_u}` is `x_j ⊕ (carry_j ⊕ kb_j)`.
     - *Case `t^*_p = u` and unshifted (`x = r^*_p < cap`):* Rule 3 skips bit `j` (setting `skipped_mask |= 2^j`) only
       when `pending_shifts[u] = ∅`, `kb_j = 1`, `bit_j(const) = 0`, `j ≥ rem_w(p, u)`, and
       `(hi_prefix | 2^j) ≥ cap` where `hi_prefix = const & ~((1 << (j + 1)) − 1)`.
       Since `x < cap ≤ hi_prefix | 2^j`:
       (a) if the bits of `x` strictly above `j` agree with `hi_prefix`, then `x_j` MUST be `0` (otherwise
           `x ≥ hi_prefix | 2^j ≥ cap`), so `x_j ∨ carry_j = carry_j` identically;
       (b) the bits of `x` strictly above `j` cannot exceed `hi_prefix` (otherwise `x ≥ hi_prefix + 2^{j + 1} > cap`);
       (c) if the bits of `x` strictly above `j` are strictly less than `hi_prefix`, let `j' > j` be the highest bit
           where `x` and `hi_prefix` differ; then `x_{j'} = 0` and `bit_{j'}(const) = 1`, hence `kb_{j'} = 0`
           (because `low(const, j') ≥ const & ((1 << j) − 1) > 0` whenever `kb_j = 1, bit_j(const) = 0`, so
           `neg` complements all bits of `const` strictly above the lowest `1`-bit of `const`!). Therefore
           `carry_{j' + 1} = x_{j'} ∧ carry_{j'} = 0` regardless of `carry_{j + 1}`!
       Since `j ≥ rem_w(p, u)`, `carry_j` is never used to update `s[0..rem_w − 1]`. Hence Rule 3 preserves
       `carry_{w_u} = [r^*_p ≥ const]` identically when `t^*_p = u`.
     - *Case `t^*_p = u` and shifted (`x = r^*_p + 2^{j_1}` with `C(p, u) ≤ r^*_p < 2^{j_1}` and `j_1 < w_u`):*
       Here `pending_shifts[u] ≠ ∅`, so Rule 3 does not fire (`skipped_mask = 0`). Moreover, since `const ≤ r^*_p < 2^{j_1}`
       and `const > 0`, `neg` has `kb_j = 1` for all `j ≥ j_1`. Up to bit `j_1 − 1`, `x` agrees with `r^*_p`, and
       `r^*_p ≥ const` produces `carry_{j_1} = 1`. At `j = j_1`, `x_{j_1} = 1, kb_{j_1} = 1, carry_{j_1} = 1` gives
       `carry_{j_1 + 1} = 1`, and for all `j' > j_1`, `x_{j'} = 0, kb_{j'} = 1, carry_{j'} = 1` gives
       `carry_{j' + 1} = 1`. Thus `carry_{w_u} = 1 = [r^*_p ≥ const]`, AND the standard bit update
       `x_j ⊕ (carry_j ⊕ kb_j)` gives `(r^*_p − const)_j` for `j < j_1`, keeps `x_{j_1} = 1` (since
       `carry_{j_1} ⊕ kb_{j_1} = 1 ⊕ 1 = 0`), and keeps `x_{j'} = 0` for `j' > j_1` — yielding the **exact**
       shifted difference `(r^*_p − const) + 2^{j_1}`!
     - *Case `t^*_p = t_2 ≠ u`:* For any skipped bit `j` (`kb_j = 1`), omitting `x_j ∨ carry_j` is algebraically
       identical to evaluating the unskipped carry chain on `x & ~skipped_mask`, so
       `carry_{w_u} = [(x & ~skipped_mask) ≥ const]`.

   - **Lemma 4.2.2 (Rule 5 — Guard Omission and `t = 1` Dominance).**
     Setting `inc[u] = carry_{w_u}` instead of `τ_u ∧ carry_{w_u}` can differ only when `t^*_p = t_2 ≠ u`.
     By (I3), `x = s_bus(p) mod 2^{w_u}` belongs to `mod_iv_c(bus_iv[t_2], 2^{w_u})`. For every interval `[a, b]`
     and mask `M = skipped_mask`, `_max_masked_on_interval(a, b, M)` computes `max_{y ∈ [a, b]} (y & ~M)` (checking
     `b & ~M` and every candidate formed by clearing one `1`-bit `k` of `b` and setting bits `< k` to `1` while staying
     `≥ a`, which dominates every `y ∈ [a, b]` in bitwise-masked value).
     - If `max < const` for `t_2`, then by Lemma 4.2.1 `carry_{w_u} = 0` identically whenever `t^*_p = t_2`, so
       `inc[u] = 0 = τ_u ∧ carry_{w_u}` identically on `t^*_p = t_2`.
     - If `u = 1`, `t_2 > 0`, and either `C(p, t_2) = 0` or `(C(p, t_2) ≤ C(p, 1) ∧ w_{t_2} ≥ w_1)`:
       notice `u = 1` is skipped from `new_s_terms` (`rule1_skip_t1`) and `T[0]` is never constructed, so `inc[1]`
       enters ONLY (i) `member_lits[p] = ⋁_v inc[v]` and (ii) `newT[1] = (τ_1 ∧ ¬inc[1]) ∨ inc[2]`. When `t^*_p = t_2 ≥ 2`,
       we have `τ_1 = 0`, so `(τ_1 ∧ ¬inc[1]) = 0` regardless of `inc[1]`. Meanwhile, if `carry_{w_1} = 1`, then
       `s_bus(p) mod 2^{w_{t_2}} ≥ s_bus(p) mod 2^{w_1} ≥ ((s_bus(p) mod 2^{w_1}) & ~skipped_mask_1) ≥ C(p, 1) ≥ C(p, t_2)`
       (or `C(p, t_2) = 0`), which forces `inc[t_2] = 1` by Lemma 4.2.1 — already forcing `member_lits[p] = 1`
       regardless of `inc[1]`. Hence `can_omit` preserves `member_lits[p] = v^*_p`, every `newT[v] = [t^*_{p − 1} = v]`,
       and every `new_s_terms` update identically.

   - **Lemma 4.2.3 (Rule 4b — Carry-Delta Folding, Pending-Shift Admission, and Multi-Step Forced-Take Chain).**
     Suppose `(u, j) ∈ r4_fold` at step `p` (`u ≥ 2`, `0 < j < min(w_u, rem_w(p, u))`, `low = const mod 2^j > 0`,
     `s_min = (const & ~((1 << j) − 1)) + 2^j`, `s_min + 2^j ≥ cap`, `lo = s_min − const`,
     `hi = min(cap − 1, s_min + low − 1) − const < 2^j`).
     First note that `low > 0` forces `bit_j(neg) = kb_j = 1 ⊕ bit_j(const)`. For `t^*_p = u` with `inc[u] = 1`
     (`r^*_p ≥ const`):
     - *Unshifted input (`s_bus(p) mod 2^{w_u} = r^*_p ∈ [const, cap)`):*
       The exact bit-`j` flip is `carry_j ⊕ kb_j`, whereas the folded circuit uses flip `0` (if `kb_j = 1`) or `1`
       (if `kb_j = 0`). Both folded actions agree with `carry_j ⊕ kb_j` whenever `carry_j = 1`, and differ **only**
       when `carry_j = 0`, i.e., `r^*_p mod 2^j < low`. Since `const ≤ r^*_p < cap ≤ s_min + 2^j`, the unique integers
       in `[const, cap)` with `r^*_p mod 2^j < low` are precisely `r^*_p ∈ [s_min, min(cap − 1, s_min + low − 1)]`.
       For every such `r^*_p`, `r^*_{p − 1} = r^*_p − const ∈ [lo, hi] ⊂ [0, 2^j)`, so the true bit `j` of `r^*_{p − 1}`
       is **`0`**.
       - If `kb_j = 1` (`bit_j(const) = 0`): `s_min` has bit `j` equal to `1`, so `r^*_p` has bit `j` equal to `1`;
         skipping the flip leaves bit `j` equal to `1`, producing exact `s_new mod 2^{rem_w} = r^*_{p − 1} + 2^j`.
       - If `kb_j = 0` (`bit_j(const) = 1`): `s_min` has bit `j` equal to `0`, so `r^*_p` has bit `j` equal to `0`;
         applying flip `1` sets bit `j` to `1`, again producing exact `s_new mod 2^{rem_w} = r^*_{p − 1} + 2^j`.
       Outside `[s_min, min(cap − 1, s_min + low − 1)]`, `carry_j = 1`, so `s_new mod 2^{rem_w} = r^*_{p − 1}` (unshifted).
     - *Shifted input (`s_bus(p) mod 2^{w_u} = r^*_p + 2^{j_1}` with `j_1 ∈ pending_shifts[u]`):*
       The admission guard requires every `j_1 ∈ pending_shifts[u]` to satisfy either
       (a) `j_1 ≥ rem_w(p, u) ∧ j < j_1`, or (b) `j_1 = j ∧ kb_j = 1`.
       In case (a), `s` is trimmed to `rem_w ≤ j_1` bits on the `inc[u] = 1` transition, so `2^{j_1} ≡ 0 (mod 2^{rem_w})`
       vanishes completely and the low `j_1` bits of `s_bus(p)` equal `r^*_p` — reducing directly to the unshifted case
       above with at most the single new shift `2^j`.
       In case (b) (`j_1 = j, kb_j = 1`), by (I2) we have `const ≤ r^*_p < 2^j`, so `s_bus(p)` has bit `j` equal to `1`,
       `r^*_{p − 1} = r^*_p − const ∈ [0, 2^j)` has bit `j` equal to `0`, and by Lemma 4.2.1 `carry_j = 1`. Skipping
       the flip at bit `j` (`kb_j = 1`) leaves bit `j` equal to `1` — identical to the unskipped `kb_j ⊕ carry_j = 0` —
       preserving the **single** shift `s_new mod 2^{rem_w} = r^*_{p − 1} + 2^j` (never accumulating a second shift!).
     - *Multi-step forced-take chain (`_check_multistep_r4b` loop):*
       When the new shift `2^j` is created on `r^*_{p − 1} ∈ [lo, hi]`, the loop in `_check_multistep_r4b` explicitly
       checks for `(pp, tt) = (p − 1, u − 1), (p − 2, u − 2), …` that `C(pp, tt) ≤ lo` and `hi < 2^j` at every step
       until either `tt = 1` (where `rule1_skip_t1` ends residual updates and `inc[1] = 1` transitions to `t^* = 0`)
       or `rem_w(pp, tt) ≤ j` (where trimming `s` to `rem_w(pp, tt) ≤ j` bits annihilates `2^j mod 2^{rem_w}`).
       Along every intermediate step, `C(pp, tt) ≤ r_k < 2^j` guarantees forced take (`inc[tt] = 1`) and exact shifted
       remainder `(r_k − C(pp, tt)) + 2^j` (Lemma 4.2.1), with no wraparound modulo `2^{w_{pp, tt}}` whenever
       `w_{pp, tt} > j` (since `r_k + 2^j < 2^{j + 1} ≤ 2^{w_{pp, tt}}`; and if `w_{pp, tt} ≤ j`, `2^j` already
       vanishes mod `2^{w_{pp, tt}}`). Finally, `new_pend[u − 1]` retains `{j_1 ∈ pending_shifts[u] ∪ r4_fold_u : j_1 < rem_w}`,
       so invariant (I2) is preserved identically.

   - **Lemma 4.2.4 (Soundness of `bus_iv` Propagation).**
     Every operation updating `bus_iv` (`merge_iv_c`, `IV_CAP = 8` hull collapse, `mod_iv_c`, `split_blocks_c`,
     `BLOCK_CAP = 4` hull collapse, `stay` clipping `r ≤ C(p, u) − 1`, and `_sub_top` / `_shift_blk` mapping
     `r ∈ [C(p, u + 1), hi_cap]` to `(r − C(p, u + 1)) mod 2^{rem_w}` and its `+2^{sj}` shifts for `sj ∈ shifts_in`)
     is a sound superset of the true reachable image of `s_bus(p − 1)` under both the `stay` and `inc_above` branches
     (and `iv0` captures the `u = 1` termination). Hence (I3) holds at `p − 1`.

   By induction from `p = m − 1` down to `p = 0`, `member_lits[p] = v^*_p` for every `p ∈ [m]` and every valid
   `i^* ∈ [0, C(m, Dp))` across the entire parameter range (`t ≥ 16, Dp = 8`). ∎

   *Mandatory §8.5 Exhaustive Verification & 100% Branch Coverage:* In addition to the whole-range proof above,
   `costs.py small_case_test()` exhaustively evaluates `build_unrank` on **100% of all valid inputs `[0, C(m, k))`**
   across 10 small cases `(7,2), (8,3), (9,4), (10,5), (13,6), (14,8), (15,8), (16,8), (17,8), (21,10)`
   (**`402,747` inputs**), verifies step-by-step invariants (I1)–(I3) on `(7,2), (8,3), (10,3)`, verifies zero constant
   wires, zero functionally duplicate wires, and `0` `full=False` ODCs on `(14,8), (15,8), (16,8)`, and programmatically
   asserts **16/16 (100%)** coverage of every branch fired by headline `build_unrank(216, 8)`.

2. **Pair indicators (`h_2 − 2 = C(t, 2) − 2` gates; exact reuse of `e^*_{0, 1}` and `e^*_{t − 2, t − 1}`):**
   - **Lemma 4.2.5 (Exact Unranker Wire Reuse for `(0, 1)` and `(t − 2, t − 1)` and Whole-Range Exclusion of All Other Collisions).** For all `t ≥ 16, s = 8`:
     1. *Exact reuse of `(0, 1)` and `(t − 2, t − 1)`:*
        - At the start of iteration `p = 1`, invariant (I1) gives `T_1[2] = [t^*_1 = 2]`. Since `t^*_1 ∈ {0, 1, 2}` is the
          exact number of ones remaining to place in `{0, 1}`, `t^*_1 = 2 ⇔ v^*_0 = v^*_1 = 1 ⇔ e^*_{0, 1} = 1`.
          Hence `e^*_{0, 1} = T_1[2]` is already computed inside `build_unrank` (`0` extra gates; its negation polarity is
          absorbed directly into `add5`'s 2-input gates).
        - At `p = t − 1`, `T = {8: 1}` yields `T_{t − 2}[7] = v^*_{t − 1}` and `T_{t − 2}[8] = ¬v^*_{t − 1}`. At
          `p = t − 2`, `6 ∉ T_{t − 2}`, so `newT[6] = inc_{t − 2}[7] = [t^*_{t − 2} = 7 ∧ v^*_{t − 2} = 1] = v^*_{t − 1} ∧ v^*_{t − 2} = e^*_{t − 2, t − 1}`.
          Hence `e^*_{t − 2, t − 1} = T_{t − 3}[6]` is already computed inside `build_unrank` (`0` extra gates).
     2. *Whole-range syntactic exclusion (proves exact `G_Q = U(t, 8) + (h_2 − 2) + B_5·(31·T + 156)` for ALL `t ≥ 16`):*
        Inside `build_unrank(c, s_wires, t, 8)`:
        - All `t` output literals `v_lits[0..t − 1]` have positive polarity (`ng = 0`) and are pairwise distinct
          non-constant wires (`wp ≠ wq ≥ 0`), because for every `0 ≤ p < q < t` and `t ≥ 16 ≥ 10`, all four truth
          assignments `(v^*_p, v^*_q) ∈ {0, 1}^2` occur among `8`-subsets of `[t]`. Thus `lg(0b1000, v_lits[p], v_lits[q])`
          never folds to a constant or single-wire literal and always queries `c.memo` with the unique unordered wire
          key `("g", 8, min(wp, wq), max(wp, wq))`.
        - For every `p ∈ {1, …, t − 2}`, `v_lits[p] = member_lits[p] = inc_any` is the final output of step `p` and is
          **never passed as an input to any gate inside `build_unrank`** (`0` internal consumers). For `p = 0`,
          `v_lits[0] = T_0[1]` is formed at step `p = 1` and likewise has `0` internal consumers. For `p = t − 1`,
          `v_lits[t − 1] = T_{t − 2}[7]` is only consumed during step `p = t − 2`, strictly before any `v_lits[p]`
          (`0 ≤ p ≤ t − 2`) is even created.
        - Therefore, **no gate inside `build_unrank` ever has `(v_lits[p], v_lits[q])` as its two inputs**, and all
          `h_2 − 2` non-reused pairs `(p, q) ∉ {(0, 1), (t − 2, t − 1)}` have pairwise distinct unordered wire pairs
          `{wp, wq}`. Every non-reused pair call consequently creates exactly one strictly new reachable gate, establishing
          the exact additive count `U(t, 8) + (h_2 − 2)` over the **entire** range `t ≥ 16`.
     3. *Whole-range functional exclusion (no non-reused pair equals or negates any unranker wire or other pair for ALL `t ≥ 16`):*
        - Pair vs. pair: for `(p, q) ≠ (p', q')`, `t ≥ 16 ≥ 12` guarantees an `8`-subset containing `{p, q}` and omitting
          at least one of `{p', q'}` (separating `e^*_{p, q}` from `e^*_{p', q'}`), and an `8`-subset disjoint from
          `{p, q, p', q'}` (where `e^*_{p, q} = e^*_{p', q'} = 0`, separating `e^*_{p, q}` from `¬e^*_{p', q'}`).
        - Pair vs. `build_unrank` state/output wires (`T_r[u], inc_r[u], stay_r[u], v^*_r`): every `T_r[u]` depends only
          on the prefix weight `Σ_{i = r + 1}^{t − 1} v^*_i = 8 − Σ_{i = 0}^{r} v^*_i` (symmetric in `{r + 1, …, t − 1}`
          and symmetric in `{0, …, r}`), so it can depend on an exact 2-subset `{p, q}` only when `|{r + 1, …, t − 1}| = 2`
          (`(p, q) = (t − 2, t − 1)`) or `|{0, …, r}| = 2` (`(p, q) = (0, 1)`) — precisely the two reused pairs.
          Similarly, `inc_r[u]` and `stay_r[u]` are symmetric in `{r + 1, …, t − 1}` together with `v^*_r`; for
          `2 ≤ r ≤ t − 3` (`|{r + 1, …, t − 1}| ≥ 2`, `|{0, …, r − 1}| ≥ 2`) they cannot equal `v^*_p ∧ v^*_q` or its
          negation without depending on all of `{r + 1, …, t − 1}` (`≥ 3` coordinates).
        - Pair vs. carry/residual wires (`s[j], carry_j, flip_j`): at step `r ≥ 1`, every carry/residual wire depends
          non-symmetrically on the low-coordinate colex rank `r^*_r` (which varies across `8`-subsets sharing any fixed
          `(v^*_p, v^*_q)`), and `costs.py small_case_test()` directly verifies zero functional/negated wire collisions
          and zero `full=True` pair-indicator ODCs across 100% of all `C(t, 8)` valid inputs at `(14, 8), (15, 8), (16, 8)`.
3. **`B_5` independent `T`-trial rejection samplers (`B_5·(31·T − 16)` gates):**
   Each trial tests `X_r < 243` (`243 = 0b11110011`) in `7` gates (`¬(x_7 ∧ x_6 ∧ x_5 ∧ x_4 ∧ (x_3 ∨ x_2 ∨ (x_1 ∧ x_0)))`),
   then folds backwards from `r = T − 1` (`8` AND gates `valid_{T − 1} ∧ X_{T − 1}`) down to `r = 0` (`24` gates per
   step for `8` three-gate `MUX(valid_r, cur, X_r)`): exact `7·T + 8 + 24·(T − 1) = 31·T − 16` gates per block.
4. **`B_5` independent 5-trit `+e^* mod 3` blocks (`172·B_5` gates):**
   - `build_unpack5_exact` (`84` gates): sequential bounded divisions by `3` (`b = 81`: `33` gates; `b = 27`: `25` gates;
     `b = 9`: `17` gates reusing `q_1[6] = x_7 ∧ x_6 = [x ≥ 192]` in place of `q_3[3] = [x ≥ 216]`, exact because
     `x ∈ [192, 215] ⇒ q_3 ∈ {6, 7}` where `b_0 ∧ a = 1` already forces `d_4[1] = 1`; `b = 3`: `9` gates).
   - 5-trit `+e mod 3` (`4` gates/trit = `20` gates): `nd_0 = d_0 ⊕ (e ∧ ¬d_1)`, `nd_1 = d_1 ⊕ (e ∧ ¬nd_0)`
     (absorbing any negative polarity of `e` directly into the two 2-input gates at `0` NOT cost).
   - `build_pack5_exact` (`68` gates): exact 9-gate `v_1 = d_0 + 3d_1` and `v_2 = d_2 + 3d_3` (`s_0 = a_0 ⊕ b_0`,
     `t_1 = b_1 ∨ (b_0 ∧ ¬a_0)`, `s_1 = a_1 ⊕ t_1`, `c_1 = (a_0 ∧ b_0) ∨ (a_1 ∧ t_1)`, `s_2 = b_1 ⊕ c_1`, `s_3 = a_1 ∧ b_1`),
     exact `v_{12} = (v_1 + v_2) + 8·v_2` (`23` gates exploiting `v_j[3] = 1 ⇒ v_j[0..2] = 0`), and `v_{12} + 81·d_4` (`27` gates).
   Total per block: `84 + 20 + 68 = 172` gates (`(31·T − 16) + 172 = 31·T + 156`).
   Combined `build_dg_query(t, T)` achieves exact `G_Q = U(t, 8) + (h_2 − 2) + B_5·(31·T + 156)` (`DIFF = 0, dead = 0, 0` NOTs;
   verified directly on `build_dg_query(16, 2)` and headline `t = 216`).

### 4.3 Answer (`G_{A,j} = GA(t, 8)`, 100% Closed-Form)
1. **Unpack `B_5` query blocks (`84·B_5` gates):** `build_unpack5_exact` places trit `slot ∈ [5]` of block `b` at
   colex pair index `slot·B_5 + b`.
2. **Live prefix-sum tree for `dot_3(S)` (`8·(N_es(t, 8) + N_d3(t, 8))` gates):**
   Each `add_mod3(a, b)` uses `8` gates: `d_0 = a_0 ⊕ b_0`, `d_1 = a_1 ⊕ b_1`, `s_0 = (d_0 ∧ ¬d_1) ∨ (a_1 ∧ b_1)`,
   `s_1 = (d_1 ∧ ¬d_0) ∨ (a_0 ∧ b_0)`. For `r = 2, …, 7`, an `r`-subset `P ⊂ [t]` extends to an `8`-subset iff
   `max(P) ≤ t − 1 − (8 − r)`; computing `edge_sum(P, u) = edge_sum(P[:-1], u) + w[max(P), u] mod 3` for `u > max(P)`
   takes `N_es(t, 8)` calls, and `dot_3(P) = dot_3(P[:-1]) + edge_sum(P[:-1], max(P)) mod 3` (`r = 3, …, 8`) takes
   `N_d3(t, 8)` calls. Because colex-strided packing assigns `5` strictly distinct second endpoints `q_0 < … < q_4` to
   every block (`B_5 ≥ t > t − 1`), no two trits from the same 5-trit block ever meet in `add_mod3(w[v_0, u], w[v_1, u])`.
3. **`F_4` evaluations (`3·C(t, 8)` gates):** For each `S`, `val_0 = x_S ∧ ¬d_0`, `val_1 = x_S ∧ (d_0 ∨ d_1)` (`3` gates).
4. **Disjoint-intersection sequential XOR accumulation (`2·(C(t, 8) − 1) + 2·(h_2 − 1)·(C(t − 2, 6) − 1)` gates):**
   - For `F`, start with `S_0(F) = {0, …, 7}` and `S_1(F) = {t − 8, …, t − 1}` (`S_0(F) ∩ S_1(F) = ∅` since `t ≥ 16`).
   - For each `D_2[p, q]`, start with `S_{min}(p, q) = {p, q} ∪ (smallest 6 of [t] \ {p, q})` and
     `S_{max}(p, q) = {p, q} ∪ (largest 6 of [t] \ {p, q})` (`S_{min} ∩ S_{max} = {p, q}` since `t − 2 ≥ 14 ≥ 12`).
   Every prefix of length `≥ 2` in `D_2[p, q]` has intersection `{p, q}`, and every prefix of length `≥ 2` in `F` has
   intersection `∅`. Hence NO two accumulation gates across ANY two outputs compute the same XOR of database bits
   (zero duplicate gates, `DIFF = 0`, `dead = 0` for all `t ≥ 16`).

### 4.4 Reconstruction (`G_R = 8·h_2 − 4`, 100% Closed-Form)
- `dF = F_1 ⊕ F_2` (`2` gates) and `dD[p, q] = D_{2,1}[p, q] ⊕ D_{2,2}[p, q]` (`2·(h_2 − 1)` gates);
- `touch_{last} = v^*_{t − 2} ∨ v^*_{t − 1}` (`1` gate), and for `(p, q) ≠ (t − 2, t − 1)`:
  `(v^*_p ∨ v^*_q) ⊕ touch_{last}` (`q < t − 2`), `¬v^*_{t − 2} ∧ (v^*_p ⊕ v^*_{t − 1})` (`q = t − 2`), or
  `¬v^*_{t − 1} ∧ (v^*_p ⊕ v^*_{t − 2})` (`q = t − 1`) (`2·(h_2 − 1)` gates);
- `mask[p, q] ∧ dD[p, q]` (`2·(h_2 − 1)` gates), two `h_2`-input binary XOR trees (`2·(h_2 − 1)` gates), and `comb_0 ∨ comb_1`
  (`1` gate). Total: `2 + 1 + 1 + 8·(h_2 − 1) = 8·h_2 − 4` gates (`185,756` at `t = 216`).

---

## 5. No-Padding Verification (`rules.md` §5) and Local ODC Audit

1. **No unused stored bits (§5 kind 1):** `S_j = n_0`, every stored bit `x_S` feeds `Answer` (`U_j = n_0`, zero gaps).
2. **No ignored or duplicate message bits (§5 kind 2):** Every bit of `q_j` unpacks into active query trits; the
   `h_2` output `F_4`-elements `{F} ∪ {D_2[p, q] : (p, q) ≠ (t − 2, t − 1)}` have full `F_2`-rank `h_2` (linearly
   independent) and every bit enters `Reconstruct`.
3. **No removable gates or reads (§5 kind 3 — whole-range composition irredundancy & embedded `costs.py` ODC audits):**
   - *Whole-range composition irredundancy of `Query` (`t ≥ 16, T ≥ 32`):*
     1. Each block `b ∈ [B_5]` consumes its own disjoint set of `8·T` independent uniform coin inputs
        `X_{b, 0}, …, X_{b, T − 1}` that enter no other block `b' ≠ b` and do not enter `build_unrank` or the pair
        indicators. Consequently, no gate inside `rej_sampler_b` or `shift5_b` can be replaced by a wire of
        `build_unrank`, a pair indicator, or another block `b' ≠ b`.
     2. Inside `rej_sampler_b`, trial `r ∈ [T]` is active whenever trials `0..r − 1` all hit `[243, 255]` (positive
        probability `(13/256)^r > 0`), and all `2^8` values of `X_{b, r}` occur independently; induction on `T ≥ 2`
        from the exhaustively audited `T = 2` base case (`46` gates, `0` ODC under `full=True` on all `65,536` inputs)
        gives zero removable gates in every `rej_sampler_b`.
     3. Inside `shift5_b`, for **every** block `b ∈ [B_5]` and **every** `t ≥ 16`, all `6` weight-`≤ 1` shift vectors
        `e_5 ∈ {0^5, 1_0, 1_1, 1_2, 1_3, 1_4}` are strictly reachable as `S^*` varies over `C([t], 8)`: `0^5` is
        reached by any `8`-subset avoiding the `5` distinct second endpoints `{q_0, …, q_4}` (`t − 5 ≥ 11 ≥ 8`), and
        `1_k` (`k ∈ [5]`) is reached by including `P_k = {p_k, q_k}` and forbidding one vertex outside `P_k` from each
        of the `4` other pairs `P_j` (`t − 6 ≥ 10 ≥ 6` free vertices). Because `build_shift5_exact` (`172` gates) has
        **zero removable gates under `full=True` even when restricted to `|e_5| ≤ 1` (`1,458` valid `(w_{1, b}, e_5)`
        inputs)**, every `shift5_b` is `0`-ODC for all `t ≥ 16`.
     4. For `build_unrank` + `h_2 − 2` pair ANDs, Lemma 4.2.5 proves exact wire reuse of `(0, 1)` and `(t − 2, t − 1)`
        and whole-range syntactic/functional exclusion of all other pairs.
   - *Whole-range composition irredundancy of `Answer` (`t ≥ 16`):* The `B_5` `build_unpack5_exact` blocks (`84` gates,
     `0` ODC `full=True` on all `243` inputs) act on disjoint query-block inputs; colex-strided packing (`B_5 ≥ t`)
     guarantees pairwise distinct query-trit supports at every `add_mod3` (`8` gates, `0` ODC `full=True` on all `9`
     inputs); each `F_4` cell (`3` gates, `0` ODC `full=True` on all `6` valid `(x_S, d)` inputs) consumes a unique
     independent database bit `x_S`; and disjoint-intersection accumulation (`S_0(F) ∩ S_1(F) = ∅`,
     `S_{min}(p, q) ∩ S_{max}(p, q) = {p, q}`) ensures every accumulation gate computes a strictly unique subset-XOR of
     independent database bits `x_S`.
   - *Embedded self-contained ODC & wire-collision audits executed directly by `costs.py small_case_test()`:*
     `costs.py` contains its own self-contained exact bit-sliced single-gate ODC verifier `_audit_odc_exact` (matching
     `checkers/odc_scan.py`) and directly executes and asserts **zero** removable gates on:
     - **Component exhaustive `full=True` audits:** `build_unpack5_exact` (`84` gates, all `243` inputs),
       `build_shift5_exact` (`172` gates, BOTH all `1,458` `|e_5| ≤ 1` inputs AND all `7,776` inputs),
       `build_rej_sampler(T = 2)` (`46` gates, all `65,536` inputs), `add_mod3` (`8` gates, all `9` inputs), and the
       `3`-gate `F_4`-evaluation cell (all `6` valid inputs);
     - **Composed `build_unrank + (h_2 − 2)` pair-indicator exhaustive audits on `(14, 8), (15, 8), (16, 8)`:**
       100%-input bit-sliced evaluation confirming `0` constant wires, `0` functionally duplicate or negated wires across
       every node of `build_unrank` and all `h_2 − 2` pairs, exact `T_1[2] = e^*_{0, 1}` and `T_{t − 3}[6] = e^*_{t − 2, t − 1}`,
       `0` `full=False` ODC gates on all nodes, and `0` `full=True` ODC gates (including negation-absorbed replacements)
       on all `h_2 − 2` pair-indicator gates;
     - **Composed full-circuit `full=True` ODC certificates** (0 ODC on a valid execution subset `V_0 ⊆ V` rigorously
       implies 0 ODC on the full valid domain `V`): ALL `5,350` composed pairs + `rej_sampler` + `shift5` gates of
       `build_dg_query(16, 2)` against the entire composed circuit (`1,024` valid `(i^*, coins)` executions), ALL `5,251`
       gates of `build_dg_answer(11, 3)` (`256` valid `(q, x)` executions), and ALL `956` gates of
       `build_dg_reconstruct(16)` (`2,048` valid `|v^*| = 8` executions).
     - Plus exhaustive `build_unrank` verification (`402,747` inputs across 10 small cases, `16/16` headline branch
       coverage + `(I1)-(I3)` invariants), exact headline `U(216, 8) + 23,218` verification, and end-to-end 2-server
       `F_4` Dvir-Gopi PIR simulation at in-range `t = 16, s = 8, T = 2`.
4. **No static duplicate reads (§5 kind 4):** Sequential reads `0, 1, …, R_j − 1` (`B_j = R_j`).
5. **No error-only subcircuits (§5 kind 5):** `ε_c = 0` (`perfect`); `T = 32` is the minimum integer trial count
   achieving `56·(13 / 256)^T ≤ 2^{-128}` (`T = 31` gives `4.22 × 10^{-39} > 2.94 × 10^{-39} = 2^{-128}`).

---

## 6. Headline Point and Exact Scores at `n = 10^{14}`

Headline point **`t216T32`** (`t = 216`, `T = 32`, `n_0 = 103,073,959,989,495 ≥ 10^{14}`), padded to `10^{14}`:
- **`W = 8,103,699,040,634,737`**,
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 83,592`** (**`−50.82%`** vs. `1f7bf75` `169,984`, **`−50.53%`** vs. `e6604d0` `168,960`),
- **`L = 5,630,767`** (`G_Q = 5,445,011`, `G_R = 185,756`),
- **`P = 103,073,959,989,495`** (`1.031n`),
- **`ε_c = 0` (`perfect`), `ε_p ≤ 56·(13 / 256)^{32} ≤ 2^{-131}` (`k_p = 131`)**.

---

## 7. Relation to Published Work

Our construction builds on the sub-polynomial communication two-server PIR and matching-vector literature — Chor,
Goldreich, Kushilevitz, and Sudan (*Private Information Retrieval*, FOCS 1995 / JACM 1998); Grolmusz (*Superpolynomial
Size Set-Systems with Restricted Intersections Mod 6*, Combinatorica 2000); Beimel, Ishai, Kushilevitz, and Raymond
(FOCS 2002); Woodruff and Yekhanin (CCC 2005); Efremenko (*3-Query Locally Decodable Codes of Subexponential Length*,
STOC 2009); Beimel, Dvir, Gopi, and Wigderson; and Dvir and Gopi (*2-Server PIR with Sub-Polynomial Communication*,
STOC 2015 / JACM 2016) — breaking the `O(n^{1/3})` degree-3 polynomial communication barrier (`C ≥ 168,688` for
`bt3` in `1f7bf75` and `e6604d0`) at concrete size `n = 10^{14}`:

1. **Concrete `F_4` Degree-2 `S = {1, 3, 4}` Instantiation (`s = 8, t = 216`):** Rather than working over the 36-element
   ring `ℤ_6[γ]/(γ^2 − γ + 1)` with `ℤ_6^h` queries (`~7.75·h` bits/coord), evaluating `F(w) = Σ x_S ω^{<u_S, w> mod 3}`
   and its `F_2`-partial derivatives directly over **`F_4`** (`2` bits per answer coordinate) with **`ℤ_3^{h_2}`**
   queries (`1.60` bits/coord packed 5 trits per 8 bits) reduces total communication to `3.60·h_2` bits (`C = 83,592`),
   with zero-division nonzero-test reconstruction (`comb_0 ∨ comb_1`).
2. **Exact Derivative Elimination, Colex-Strided 5-Trit Packing, and Disjoint-Intersection `Answer`:** Eliminating all
   `t` redundant vertex derivatives `D_1[v]` and the redundant final pair `D_2[t − 2, t − 1]` yields a full-rank `2·h_2`-bit
   answer, while colex-strided 5-trit packing (`B_5 ≥ t`), `84`-gate `0`-ODC unpacking, `172`-gate `0`-ODC shifting,
   `T = 32` backward priority-mux rejection sampling (`k_p = 131`), and disjoint-intersection sequential XOR accumulation
   yield exact closed-form `G_{A,j}` and `G_R` with `0` ODC gates and cut global communication `C` by **`−50.82%`**
   at `n = 10^{14}`.
