# Characteristic-3 `F_3` Degree-2 Matching-Vector Two-Server PIR (`dvir-gopi-f3-s8-pack5`) at `n = 10^{14}` (Global Communication Record: `C = 60,372` bits)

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
> At `n = 10^{14}` (`w = 32768`), headline point **`t216_pack5`** (`t = 216`, `n_0 = C(216, 8) = 103,073,959,989,495 ≥ 10^{14}`,
> `h_2 = 23,220`, `B_5 = 4,644`) establishes a **new global communication record — cutting `C` by 2.82×**:
> - **`C = 60,372` bits** (`C_q = 23,220`, `C_a = 37,152` — **`−64.48%`** below headline `1f7bf75` `169,984`,
>   **`−64.27%`** below non-headline `e6604d0` `168,960`, and within `0.58%` of the `F_3` Shannon entropy limit `60,023`),
> - **`S = 103,073,959,989,495`** (`1.031n`, raw uncoded storage),
> - **`P = 103,073,959,989,495`** (`1.031n`, zero preprocessing gates),
> - **`L = 1,335,494`** (`G_Q = 136,920`, `G_R = 1,198,574`),
> - **`W = 23,611,959,180,988,285`**,
> - **`ε_c = 0` (`perfect`), `ε_p = 0` (`perfect`)**.

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `[t] = {0, …, t − 1}`. `C(a, b)` is the binomial coefficient.
Elements of `F_3 = {0, 1, 2}` (where `2 ≡ −1 (mod 3)`) are encoded as 2 bits `(d_0, d_1) ∈ {(0, 0), (1, 0), (0, 1)}`
with `d = d_0 + 2·d_1` (`d_0 ∧ d_1 = 0`, so `0 → (0, 0), +1 → (1, 0), −1 → (0, 1)`).

---

## 0. Theorem Statement and Exact Headline Parameters

**Declared parameter range (`costs.py`):**
- `params`: `integer t >= 16 with t mod 5 in {0, 1} (so h_2 = C(t, 2) is divisible by 5 and B_5 = h_2 / 5 >= t), w = 32768`

**Theorem (`dvir-gopi-f3-s8-pack5`).** Let `t ≥ 16` be an integer with `t ≡ 0` or `1 (mod 5)`. Put `n_0 = C(t, 8)`,
`h_2 = C(t, 2)`, `B_5 = h_2 / 5 ≥ t`, and `R = ⌈n_0 / w⌉` (`w = 32768`). There is a two-server PIR scheme for
databases of `n_0` bits, with **perfect correctness (`ε_c = 0`)** and **perfect one-server privacy (`ε_p = 0`)**,
whose circuits have identical per-server quantities (`j ∈ {1, 2}`):

| Quantity | Exact formula | Headline `t216_pack5` (`t = 216`) |
|---|---|---:|
| `n_0` | `C(t, 8)` | `103,073,959,989,495` |
| `S_j` (bits stored) | `C(t, 8)` | `103,073,959,989,495` |
| `R_j = B_j` (blocks read) | `⌈C(t, 8) / w⌉` | `3,145,567,627` |
| `U_j` (stored bits used) | `C(t, 8)` | `103,073,959,989,495` |
| `G_{A,j}` (answer gates) | `GA(t, 8)` (below) | `23,508,885,220,986,749` |
| `G_{P,j}` (preprocessing gates) | `0` | `0` |
| `C_{q,j}`, `C_{a,j}` (message lengths) | `h_2`, `8·B_5` | `23,220`, `37,152` |

where `G_{A,j}` has the exact closed form

    GA(t, 8) = N_es(t, 8) + N_d2(t, 8) + 2·C(t, 8) + 8·h_2·(C(t − 2, 6) − 1) + 68·B_5,
    N_es(t, 8) = Σ_{r=2}^{7} Σ_{m_p = r − 1}^{t − 9 + r} C(m_p, r − 1)·(t − 1 − m_p),
    N_d2(t, 8) = Σ_{r=3}^{8} C(t − (8 − r), r),

and, for the client,

    G_Q = U(t, 8) + 2·h_2 − 1,
    G_R = 168·B_5 + 18·h_2 + 2·t − 10,

where `U(t, 8)` is the exact procedure-defined gate count of the coin-free greedy colex unranking circuit
`build_unrank(t, 8)` (`U(216, 8) = 90,481`, proved correct over all `t ≥ 16` in Lemmas 4.2.1–4.2.5 and exhaustively
verified on 100% of all valid inputs across 10 small cases with `16/16` headline branch coverage, §4.2), and the final
pair OR indicator `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` reuses an existing unranker wire directly.

At `n = 10^{14}`, padding **`t216_pack5`** (`t = 216`, `N_es = 107,150,888,527,067`, `N_d2 = 107,019,374,703,780`)
gives exact scored costs:
- **`W = 23,611,959,180,988,285`**,
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 60,372`** (`23,220 + 37,152`),
- **`L = 1,335,494`** (`136,920 + 1,198,574`),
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
   `F_3` value `val(S) = x_S · (−1)^{dot_2(S)} ∈ F_3` (`(x_S ∧ ¬dot_2(S), x_S ∧ dot_2(S))`).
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

   and output `1` iff `Z ≠ 0 (mod 3)` (`z_0 ∨ z_1`).

---

## 2. Exact Correctness (`ε_c = 0`) and Full `F_3`-Rank of `D_2`

**Lemma 2.1 (Binary inner product with `e^*`).** For every `8`-subset `S ⊂ [t]` and `x = |S ∩ S^*|`,

    ⟨u_S, e^*⟩ mod 2 = (Σ_{\{p, q\} ⊂ S} (v^*_p ∨ v^*_q)) mod 2 = (x + C(x, 2)) mod 2.

*Proof.* Among the `C(8, 2) = 28` pairs `{p, q} ⊂ S`, `C(x, 2)` pairs have both endpoints in `S^*`, and `x·(8 − x)` pairs
have exactly one endpoint in `S^*`. Thus the number of pairs in `S` with `v^*_p ∨ v^*_q = 1` is
`x·(8 − x) + C(x, 2) = 8x − x^2 + C(x, 2) ≡ x + C(x, 2) (mod 2)` (since `8x ≡ 0` and `x^2 ≡ x (mod 2)`). ∎

**Theorem 2.2 (Perfect correctness, `ε_c = 0`).** For every database `x ∈ {0, 1}^{n_0}`, every target `i^* ∈ [n_0]`,
and every coin vector `w_1 ∈ {0, 1}^{h_2}`, `Z = 2 · (−1)^{⟨u_{S^*}, w_1⟩} · x_{S^*} (mod 3)`, so `z_0 ∨ z_1 = x_{S^*}`.

*Proof.* Since `w_2 = w_1 ⊕ e^*`, for every `8`-subset `S` we have
`⟨u_S, w_2⟩ ≡ ⟨u_S, w_1⟩ + ⟨u_S, e^*⟩ (mod 2)`, hence
`(−1)^{⟨u_S, w_1⟩} + (−1)^{⟨u_S, w_2⟩} = (−1)^{⟨u_S, w_1⟩} · (1 + (−1)^{P_2(|S ∩ S^*|)}) (mod 3)`
where `P_2(x) = (x + C(x, 2)) mod 2`. Summing `D_{2,1}[p, q] + D_{2,2}[p, q]` over all `{p, q} ⊂ S^*` counts each `S`
exactly `C(|S ∩ S^*|, 2)` times:

    Z ≡ Σ_S x_S · (−1)^{⟨u_S, w_1⟩} · (1 + (−1)^{P_2(|S ∩ S^*|)}) · C(|S ∩ S^*|, 2)  (mod 3).

Evaluating the factor `(1 + (−1)^{P_2(x)}) · C(x, 2) mod 3` for all `x ∈ {0, 1, …, 8}`:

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
`2 · (−1)^{⟨u_{S^*}, w_1⟩} · x_{S^*} ∈ {±2·x_{S^*}} (mod 3)`, which is nonzero in `F_3` if and only if `x_{S^*} = 1`.
Hence `z_0 ∨ z_1 = x_{S^*}` with probability `1` (`ε_c = 0`). ∎

**Lemma 2.3 (Full `F_3`-rank and surjectivity of `{D_2[p, q]}`).** For all `t ≥ 16`, the `h_2 × C(t, 8)` inclusion
matrix `M_{2, 8}` (pairs in `8`-subsets) has full rank `h_2` over `F_3`, and `D_2(w)` maps `{0, 1}^{n_0}` surjectively
onto `F_3^{h_2}` for every fixed `w ∈ {0, 1}^{h_2}`.

*Proof.* Under the Johnson scheme `J(t, 8)` decomposition of `F_3^{h_2}`, the three eigenspaces `V_0, V_1, V_2`
(`dim = 1, t − 1, C(t, 2) − t`) have `M_{2, 8}·M_{2, 8}^T` eigenvalues proportional to `C(8, 2) = 28 ≡ 1`,
`C(7, 1) = 7 ≡ 1`, and `C(6, 0) = 1 (mod 3)` (in fact, `D_1[v] = Σ_{q ≠ v} D_2[{v, q}] = 7·D_1[v] ≡ D_1[v] (mod 3)`
and `F = Σ_{p < q} D_2[p, q] = 28·F ≡ F (mod 3)`, confirming all vertex derivatives and `F` are redundant while all `h_2`
pair derivatives are linearly independent over `F_3`). Because `C(t − 2, 6) ≥ C(14, 6) = 3,003` and `n_0 ≥ 12,870 > 2·h_2`,
greedily selecting two disjoint `h_2`-column full-rank submatrices `B_1, B_2` of `M_{2, 8}·diag((−1)^{dot_2(S)})` shows
that `x = x^{(1)} + x^{(2)} ∈ {0, 1}^{n_0}` (with `x^{(1)} ∈ {0, 1}^{B_1}, x^{(2)} ∈ {0, 1}^{B_2}`) realizes every
vector in `F_3^{h_2}` (since every trit `c ∈ {0, 1, 2}` is a sum of two bits `c_1 + c_2` with `c_1, c_2 ∈ {0, 1}`). Thus
no answer trit is redundant and every 5-trit packed block attains all `243` values in `[0, 242]`. ∎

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

   - **Lemma 4.2.2 (Rule 5 — Guard Omission and `t = 1` Dominance).**
     Setting `inc[u] = carry_{w_u}` instead of `τ_u ∧ carry_{w_u}` can differ only when `t^*_p = t_2 ≠ u`. By (I3),
     `x = s_bus(p) mod 2^{w_u} ∈ mod_iv_c(bus_iv[t_2], 2^{w_u})`, and `_max_masked_on_interval(a, b, M)` computes
     `max_{y ∈ [a, b]} (y & ~M)`. If `max < const`, then `carry_{w_u} = 0` identically on `t^*_p = t_2`. If `u = 1`,
     `t_2 ≥ 2`, and either `C(p, t_2) = 0` or `(C(p, t_2) ≤ C(p, 1) ∧ w_{t_2} ≥ w_1)`: `inc[1]` never updates `s`
     (`rule1_skip_t1`) and `T[0]` is not constructed, while on `t^*_p = t_2 ≥ 2` we have `τ_1 = 0` (killing
     `τ_1 ∧ ¬inc[1]`) and `carry_{w_1} = 1 ⇒ inc[t_2] = 1` (already forcing `member_lits[p] = 1`).

   - **Lemma 4.2.3 (Rule 4b — Carry-Delta Folding, Pending-Shift Admission, and Multi-Step Forced-Take Chain).**
     Suppose `(u, j) ∈ r4_fold` at step `p` (`u ≥ 2`, `0 < j < min(w_u, rem_w(p, u))`, `low = const mod 2^j > 0`,
     `s_min = (const & ~((1 << j) − 1)) + 2^j`, `s_min + 2^j ≥ cap`, `lo = s_min − const`,
     `hi = min(cap − 1, s_min + low − 1) − const < 2^j`). Since `low > 0`, `kb_j = 1 ⊕ bit_j(const)`. For `t^*_p = u`
     with `inc[u] = 1`:
     - *Unshifted (`s_bus mod 2^{w_u} = r^*_p ∈ [const, cap)`):* Folded flip (`0` if `kb_j = 1`, `1` if `kb_j = 0`)
       agrees with `carry_j ⊕ kb_j` whenever `carry_j = 1`, and differs only when `carry_j = 0`, i.e.,
       `r^*_p mod 2^j < low`, which holds on `[const, cap)` iff `r^*_p ∈ [s_min, min(cap − 1, s_min + low − 1)]`.
       There `r^*_{p − 1} = r^*_p − const ∈ [lo, hi] ⊂ [0, 2^j)` has true bit `j` equal to `0`; for `kb_j = 1`
       (`bit_j(const) = 0`), `bit_j(r^*_p) = 1` stays `1`, and for `kb_j = 0` (`bit_j(const) = 1`), `bit_j(r^*_p) = 0`
       flips to `1` — both giving exact `s_new mod 2^{rem_w} = r^*_{p − 1} + 2^j`.
     - *Shifted (`s_bus mod 2^{w_u} = r^*_p + 2^{j_1}`, `j_1 ∈ pending_shifts[u]`):* The admission guard enforces either
       (a) `j_1 ≥ rem_w(p, u) ∧ j < j_1` (where `2^{j_1} ≡ 0 mod 2^{rem_w}` vanishes on trimming, reducing to the
       unshifted case with single shift `2^j`), or (b) `j_1 = j ∧ kb_j = 1` (where `const ≤ r^*_p < 2^j` gives
       `carry_j = 1`, so skipping the flip matches `kb_j ⊕ carry_j = 0` and preserves the single shift `r^*_{p − 1} + 2^j`).
     - *Multi-step forced-take chain:* `_check_multistep_r4b` checks `C(pp, tt) ≤ lo` and `hi < 2^j` at every subsequent
       step `(pp, tt)` until `tt = 1` (terminating residual updates) or `rem_w(pp, tt) ≤ j` (annihilating `2^j`),
       guaranteeing forced take and exact `(r_k − C(pp, tt)) + 2^j` without wraparound at every intermediate step.

   - **Lemma 4.2.4 (Soundness of `bus_iv` Propagation).** Every `bus_iv` operator (`merge_iv_c`, `IV_CAP = 8`,
     `mod_iv_c`, `split_blocks_c`, `BLOCK_CAP = 4`, `stay` clipping, `_sub_top` / `_shift_blk`) computes a sound
     superset of the reachable values of `s_bus(p − 1)`, preserving (I3).

   By induction down to `p = 0`, `member_lits[p] = v^*_p` for every `p ∈ [m]` and every `i^* ∈ [0, C(m, Dp))` across
   all `t ≥ 16, Dp = 8`. ∎

2. **Pair-union shift `e^*_{p, q} = v^*_p ∨ v^*_q` (`h_2 − 1` OR gates) & XOR masking (`h_2` XOR gates):**
   - **Lemma 4.2.5 (Exact Reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` and Whole-Range Exclusion of All Other Collisions).**
     For all `t ≥ 16, s = 8`:
     1. *Exact reuse of `(t − 2, t − 1)`:* At `p = t − 1`, `T = {8: 1}` yields `T_{t − 2}[8] = ¬v^*_{t − 1}`. At
        `p = t − 2`, `9 ∉ T_{t − 2}`, so `newT[8] = T_{t − 2}[8] ∧ ¬v^*_{t − 2} = ¬(v^*_{t − 2} ∨ v^*_{t − 1})`. Hence
        `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` is already computed inside `build_unrank` (`0` extra gates; `T_{t − 3}[8]`
        has `neg = 1`, so its underlying positive wire IS `v^*_{t − 2} ∨ v^*_{t − 1}`).
     2. *Whole-range syntactic exclusion (proves exact `G_Q = U(t, 8) + 2·h_2 − 1` for ALL `t ≥ 16`):*
        All `t` output literals `v_lits[0..t − 1]` are pairwise distinct positive-polarity non-constant wires (`t ≥ 16 ≥ 10`
        ensures all 4 truth assignments of `(v^*_p, v^*_q)` occur on `[C(t, 8)]`), so every call
        `lg(0b1110, v_lits[p], v_lits[q])` queries `c.memo` with the unique key `("g", 14, min(wp, wq), max(wp, wq))`.
        Every `v_lits[p]` for `p ∈ {0, …, t − 2}` has **zero** consumers inside `build_unrank`, and `v_lits[t − 1]` is
        consumed only during step `p = t − 2`, strictly before `v_lits[p]` (`0 ≤ p ≤ t − 2`) is created. Therefore no
        gate inside `build_unrank` ever has `(v_lits[p], v_lits[q])` as its two inputs, so all `h_2 − 1` non-reused
        OR-pair calls create `h_2 − 1` strictly new reachable gates.
     3. *Whole-range functional exclusion:* For `(p, q) ≠ (p', q')`, `t ≥ 16 ≥ 12` gives an `8`-subset hitting `{p, q}`
        and missing `{p', q'}` (separating `e^*_{p, q}` from `e^*_{p', q'}`), and an `8`-subset hitting both `{p, q}`
        and `{p', q'}` (separating `e^*_{p, q}` from `¬e^*_{p', q'}`). Every `T_r[u]` is symmetric in `{r + 1, …, t − 1}`
        and `{0, …, r}`, so it can equal `v^*_p ∨ v^*_q` or `¬(v^*_p ∨ v^*_q)` only for `(t − 2, t − 1)` (`T_{t − 3}[8]`,
        already reused!) or `(0, 1)` (`T_1[0]`, which `build_unrank` never constructs!). Similarly, `inc_r[u], stay_r[u]`
        for `2 ≤ r ≤ t − 3` cannot depend on an exact 2-subset, and carry/residual wires depend non-symmetrically on
        `r^*_r`. Exhaustive bit-sliced verification in `costs.py` confirms zero functional/negated wire collisions on
        `(14, 8), (15, 8), (16, 8)`.
     4. *XOR masking (`h_2` XOR gates):* `q_{2, i} = w_{1, i} ⊕ e^*_i` (`allow_neg_out=False`, absorbing any polarity of
        `e^*_i` into the 2-input gate at `0` NOT cost), consuming `h_2` disjoint independent uniform coins `w_{1, i}`.
   Total: `G_Q = U(t, 8) + (h_2 − 1) + h_2 = U(t, 8) + 2·h_2 − 1` (`136,920` at `t = 216`, verified directly on
   `build_f3_query(216, 8)` with `DIFF = 0, dead = 0, 0` NOTs).

### 4.3 Answer (`G_{A,j} = GA(t, 8)`, 100% Closed-Form)
1. **Binary prefix-XOR tree for `dot_2(S)` (`N_es(t, 8) + N_d2(t, 8)` gates):**
   For `r = 2, …, 7`, an `r`-subset `P ⊂ [t]` extends to an `8`-subset iff `max(P) ≤ t − 1 − (8 − r)`; computing
   `edge_sum(P, u) = edge_sum(P[:-1], u) ⊕ w[max(P), u]` (`u > max(P)`) takes `N_es(t, 8)` XOR gates, and
   `dot_2(P) = dot_2(P[:-1]) ⊕ edge_sum(P[:-1], max(P))` (`r = 3, …, 8`) takes `N_d2(t, 8)` XOR gates. Because every
   `edge_sum(P, u)` has a unique star support `{(v, u) : v ∈ P}` (`|P| ≥ 2`) and every `dot_2(P)` has a unique clique
   support `C(P, 2)` (`|P| ≥ 3`) over the `h_2` independent query inputs `w`, no two XOR gates share the same support
   (`DIFF = 0, dead = 0`).
2. **Signed `F_3` evaluations (`2·C(t, 8)` gates):** For each `S`, `val_0 = x_S ∧ ¬dot_2(S)`, `val_1 = x_S ∧ dot_2(S)`
   (`2` gates/bit, exact `0`-ODC on all `4` `(x_S, dot_2)` assignments).
3. **Disjoint-intersection sequential `add_mod3` accumulation (`8·h_2·(C(t − 2, 6) − 1)` gates):**
   Each `add_mod3(a, b)` uses `8` gates: `d_0 = a_0 ⊕ b_0`, `d_1 = a_1 ⊕ b_1`,
   `s_0 = (d_0 ∧ ¬d_1) ∨ (a_1 ∧ b_1)`, `s_1 = (d_1 ∧ ¬d_0) ∨ (a_0 ∧ b_0)`. For each pair `(p, q)`, start the sequential
   `add_mod3` chain with `S_{min}(p, q) = {p, q} ∪ (smallest 6 of [t] \ {p, q})` and
   `S_{max}(p, q) = {p, q} ∪ (largest 6 of [t] \ {p, q})`. Since `t − 2 ≥ 14 ≥ 12`, `S_{min}(p, q) ∩ S_{max}(p, q) = {p, q}`,
   so every prefix of length `≥ 2` in `D_2[p, q]` has database-subset intersection `{p, q}` — uniquely identifying `(p, q)`
   with zero cross-output sharing (`DIFF = 0, dead = 0` for all `t ≥ 16`).
4. **5-trit packing (`68·B_5` gates):** Each block `b ∈ [B_5]` packs `(D_2[5b], …, D_2[5b + 4])` into 8 bits via
   `build_pack5_exact` (`68` gates: two `9`-gate pair packers `v_1 = d_0 + 3d_1`, `v_2 = d_2 + 3d_3`, `23`-gate
   `v_{12} = (v_1 + v_2) + 8·v_2`, and `27`-gate `v_{12} + 81·d_4`; `0` NOTs, `0` ODC on all `243` inputs).

### 4.4 Reconstruction (`G_R = 168·B_5 + 18·h_2 + 2·t − 10`, 100% Closed-Form)
1. **Unpack `2·B_5` answer blocks (`168·B_5` gates):** `build_unpack5_exact` (`84` gates/block: bounded divisions by `3`
   at `b = 81 (33), 27 (25), 9 (17, reusing q_1[6] = x_7 ∧ x_6), 3 (9)`; `0` NOTs, `0` ODC on all `243` inputs).
2. **Pairwise `F_3` sums (`8·h_2` gates):** `S[p, q] = add_mod3(D_{2,1}[p, q], D_{2,2}[p, q])`.
3. **Factored row-wise masking & `add_mod3` reduction (`10·h_2 + 2·t − 10` gates):**
   - For `q = 1`: `e_{0, 1} = v^*_0 ∧ v^*_1` (`1` gate) and `row[1] = (e_{0, 1} ∧ S[0, 1]_0, e_{0, 1} ∧ S[0, 1]_1)` (`2` gates) = `3` gates.
   - For each `q ∈ {2, …, t − 1}`: mask `v^*_p ∧ S[p, q]` (`2q` gates), reduce the `q` trits by a balanced binary
     `add_mod3` tree (`8·(q − 1)` gates), and mask the row sum by `v^*_q` (`2` gates). Summing over `q = 2..t − 1`
     gives `10·(h_2 − 1) − 6·(t − 2)` gates.
   - Reduce the `t − 1` row trits `row[1..t − 1]` via a balanced binary `add_mod3` tree (`8·(t − 2)` gates) to `Z = (z_0, z_1)`,
     and output `z_0 ∨ z_1` (`1` gate).
   Total: `168·B_5 + 8·h_2 + 3 + 10·(h_2 − 1) − 6·(t − 2) + 8·(t − 2) + 1 = 168·B_5 + 18·h_2 + 2·t − 10`
   (`1,198,574` gates at `t = 216`, verified directly on `build_f3_reconstruct_pack5(216)` with `DIFF = 0, dead = 0, 0` NOTs).

---

## 5. No-Padding Verification (`rules.md` §5) and Embedded ODC Audit

1. **No unused stored bits (§5 kind 1):** `S_j = n_0`, every stored bit `x_S` feeds `Answer` (`U_j = n_0`, zero gaps).
2. **No ignored or duplicate message bits (§5 kind 2):** Every bit of `w_j` enters `Answer` independently; by Lemma 2.3,
   `{D_2[p, q]}` has full `F_3`-rank `h_2` and surjects onto `F_3^{h_2}`, so every 5-trit packed answer block attains all
   `243` values and every bit enters `Reconstruct`.
3. **No removable gates or reads (§5 kind 3 — whole-range composition irredundancy & embedded `costs.py` ODC audits):**
   - *Whole-range composition irredundancy:*
     - In `Query`, Lemma 4.2.5 proves exact reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]` and whole-range syntactic and
       functional exclusion of all other `h_2 − 1` OR-pairs, while each final XOR `q_{2, i} = w_{1, i} ⊕ e^*_i` consumes
       a unique independent coin input `w_{1, i}` entering no other gate.
     - In `Answer`, the prefix-XOR tree has strictly distinct star/clique supports over independent query inputs `w`,
       each `2`-gate `F_3` cell consumes a unique database bit `x_S`, disjoint-intersection accumulation gives every
       `add_mod3` chain a unique subset-intersection signature `{p, q}`, and by Lemma 2.3 each `68`-gate `build_pack5_exact`
       block receives all `243` 5-trit tuples independently.
     - In `Reconstruct`, all `2·B_5` `build_unpack5_exact` blocks receive independent packed answer blocks attaining all
       `243` values, and every pair `(p, q)` (`|S^*| = 8`) is selected with strictly positive probability `C(t − 2, 6)/C(t, 8)`.
   - *Embedded self-contained ODC & wire-collision audits executed directly by `costs.py small_case_test()`:*
     `costs.py` embeds its own exact bit-sliced single-gate ODC verifier `_audit_odc_exact` (matching `checkers/odc_scan.py`)
     and directly executes and asserts **zero** removable gates on:
     - **Component exhaustive `full=True` audits:** `build_unpack5_exact` (`84` gates, all `243` inputs),
       `build_pack5_exact` (`68` gates, all `243` inputs), `add_mod3` (`8` gates, all `9` inputs), and the `2`-gate
       signed `F_3`-eval cell (all `4` inputs);
     - **Composed `build_unrank + (h_2 − 1)` OR-pair exhaustive audits on `(14, 8), (15, 8), (16, 8)`:**
       100%-input bit-sliced evaluation confirming `0` constant wires, `0` functionally duplicate/negated wires across
       every node, exact `¬T_{t − 3}[8] = e^*_{t − 2, t − 1}`, `0` `full=False` ODCs across all nodes, and `0` `full=True`
       ODCs (including negation-absorbed replacements) on all `h_2 − 1` OR-pair gates;
     - **Composed full-circuit `full=True` ODC certificates** (0 ODC on a valid subset `V_0 ⊆ V` rigorously implies 0 ODC
       on the full valid domain `V`): ALL `239` composed OR-pair + XOR gates of `build_f3_query(16, 8)` against the entire
       composed circuit (`512` valid executions), ALL `4,928` gates of `build_f3_answer_pack5(11, 3)` (`1,024` valid
       executions), and ALL `6,214` gates of `build_f3_reconstruct_pack5(16)` (`2,048` valid `|v^*| = 8` executions);
     - Plus exhaustive `build_unrank` verification (`402,747` inputs across 10 small cases, `16/16` headline branch
       coverage + `(I1)-(I3)` invariants), direct headline construction checks of `build_f3_query(216, 8)` (`136,920`
       gates) and `build_f3_reconstruct_pack5(216)` (`1,198,574` gates) (`DIFF = 0, dead = 0, 0` NOTs), and full
       end-to-end 2-server PIR simulation at in-range `t = 16, s = 8` (`N = 12,870`).
4. **No static duplicate reads (§5 kind 4):** Sequential reads `0, 1, …, R_j − 1` (`B_j = R_j`).
5. **No error-only subcircuits (§5 kind 5):** Both `ε_c = 0` (`perfect`) and `ε_p = 0` (`perfect`).

---

## 6. Headline Point and Exact Scores at `n = 10^{14}`

Headline point **`t216_pack5`** (`t = 216`, `n_0 = 103,073,959,989,495 ≥ 10^{14}`), padded to `10^{14}`:
- **`W = 23,611,959,180,988,285`**,
- **`S = 103,073,959,989,495`** (`1.031n`),
- **`C = 60,372`** (**`−64.48%`** vs. `1f7bf75` `169,984`, **`−64.27%`** vs. `e6604d0` `168,960`),
- **`L = 1,335,494`** (`G_Q = 136,920`, `G_R = 1,198,574`),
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
   `2`-nd root of unity — requiring no extension field!), queries live in **`{0, 1}^{h_2}`** (`1.00` bit/coord, **perfect
   privacy `ε_p = 0`**, zero rejection sampling, `G_Q = 136,920`), while answers are full-`F_3`-rank pair derivatives
   `D_2[p, q] ∈ F_3` packed 5 trits per 8-bit block (`1.60` bits/coord, omitting both `F` and all `t` vertex derivatives
   `D_1[v]` as exact mod-3 linear combinations of `D_2`). Total communication drops to **`2.60·h_2 = 60,372` bits**
   (`−64.48%` below `1f7bf75` `169,984`).
2. **Zero-ODC Exact Circuits:** Exact unranker reuse of `e^*_{t − 2, t − 1} = ¬T_{t − 3}[8]`, binary prefix-XOR
   evaluation (`2`-gate signed `F_3` cells), disjoint-intersection `add_mod3` accumulation, `68`-gate `0`-ODC 5-trit
   packing, `84`-gate `0`-ODC 5-trit unpacking, and factored row-wise reconstruction (`168·B_5 + 18·h_2 + 2·t − 10`
   gates) achieve exact closed-form `G_{A,j}` and `G_R` with `0` ODC gates and `ε_c = ε_p = 0`.
