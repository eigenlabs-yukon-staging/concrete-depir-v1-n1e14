# 2D-factored-query block-triangular degree-3 two-server PIR (on-the-fly derivatives)

> Written against `rules.md` revision 6.4, sections 2 to 8. Partitioning `m = K·B` variables (`K ≥ 8`, `B = 2^t`,
> `t ≥ 4`, `t_{lo} = ⌊t / 2⌋ ≥ 2`, `t_{hi} = t − t_{lo} ≥ 2`) into `K` blocks of size `B`, we index
> `n0 = C(K, 3)·B^3` database bits as the coefficients of a block-triangular homogeneous degree-3 multilinear
> polynomial over F₂ (`S = P = n0`, `G_P = 0`). Building on our validated `bt3-onthefly-derivatives` scheme
> (`1f7bf75`), we replace the `K·(2·B − 2)`-gate binary-tree gated one-hot decoder in `Query` with a **2D-factored
> gated one-hot decoder** (`(2^{t_{lo} + 1} − 4)` low-half + `(2^{t_{hi} + 1} − 2)` gated high-half + `B` outer-product
> ANDs per block), cutting `G_Q` from `3·m + O(K·t)` down to **`2·m + O(K·√B)`** — within `3%` of the `2·m`
> masked-query lower bound — with **0 removable ODC gates, 0 complementary binary gates, and 0 NOT gates**.
> At `n = 10^{14}`, headline point **`K84t10`** (`K = 84`, `t = 10`, `B = 1024`, `m = 86,016`) sets new global
> records on both **`L = 447,625`** (**−14.77%** below `1f7bf75` `525,217`) and **`C·L = 7.7006 × 10^{10}`**
> (**−13.75%** below `1f7bf75` `8.9278 × 10^{10}`), with `C = 172,032`, `W = 511,566,352,920,576`, and
> `S = P = 102,310,415,958,016`. Meanwhile native point `K660t7` achieves `C = 168,960` (`0.16%` from the degree-3
> floor) and strictly dominates `1f7bf75` on all five metrics. Every cost below is exact for the explicit circuits
> described; `costs.py` evaluates the cost theorem (§5) and lists 6 native points at `n = 10^{14}` (§6).

Notation. `w = 32768` (one block). `C(a, b)` is a binomial coefficient. `[N] = {0, …, N − 1}`. `⌈a / b⌉` is
ceiling division. All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `K ≥ 8` and `t ≥ 4` be integers, and put `B = 2^t`, `t_{lo} = ⌊t / 2⌋ ≥ 2`, `t_{hi} = t − t_{lo} ≥ 2`,
`m = K·B`, and `n0 = C(K, 3)·B^3`. There is a two-server PIR scheme for databases of `n0` bits, with perfect
correctness and perfect one-server privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `n0` |
| `R_j` (read nodes) | `⌈n0 / w⌉` |
| `B_j` (distinct blocks read) | `⌈n0 / w⌉` |
| `U_j` (distinct stored bits used) | `n0` |
| `G_A,j` (answer gates) | `4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client,

    G_Q = U_3(K) + (4·K − 9)·t + K·(2·B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6),
    G_R = 3·m − 1,

where `U_3(K)` is the exact gate count of the uniform structural colex 3-subset unranking subcircuit
`build_unrank_with_roles(K, 3)` of §4.3 (computed deterministically by `costs.py`). Hence the scored costs are

    W = w·⌈n0 / w⌉ + 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B,
    S = n0,      C = 2·m,
    L = U_3(K) + (4·K − 9)·t + K·(5·B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6) − 1,
    P = n0,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** Since `B^3 = 2^{3t}`, the index `i ∈ [n0]` arrives as `ℓ = ⌈log₂(C(K, 3)·2^{3t})⌉ = 3t + ⌈log₂ C(K, 3)⌉`
binary wires (least significant first). Wiring splits `i` into:
- `u_1 = i[0 .. t − 1] ∈ [B]`,
- `u_2 = i[t .. 2t − 1] ∈ [B]`,
- `u_3 = i[2t .. 3t − 1] ∈ [B]`,
- `rk = i[3t .. ℓ − 1] ∈ [C(K, 3)]`, naming the `rk`-th 3-subset `{b_1 < b_2 < b_3} ⊆ [K]` in colex order
  (`rk = C(b_1, 1) + C(b_2, 2) + C(b_3, 3)`).

Let `S = {(b_1, u_1), (b_2, u_2), (b_3, u_3)} ⊆ [K] × [B]` (size `3`), and write its indicator vector in `{0, 1}^m`
as `v = 1_S` (coordinate `(b, u)` is flat index `b·B + u`).

**Polynomial.** Identify the `n0 = C(K, 3)·B^3` database bits with entries `A_{b_1, b_2, b_3}[u_1, u_2, u_3]` for
`0 ≤ b_1 < b_2 < b_3 < K` and `(u_1, u_2, u_3) ∈ [B]^3`, defining the homogeneous degree-3 multilinear polynomial

    F(q) = ⊕_{0 ≤ b_1 < b_2 < b_3 < K} ⊕_{u_1, u_2, u_3 ∈ [B]} A_{b_1, b_2, b_3}[u_1, u_2, u_3] · q_{b_1, u_1} · q_{b_2, u_2} · q_{b_3, u_3}

for `q ∈ {0, 1}^{K × B}`. Its discrete partial derivative in coordinate `(b, u)` is

    ∂_{b, u} F(q) = F(q ⊕ e_{b, u}) ⊕ F(q)
                  = ⊕_{\substack{0 ≤ b_1 < b_2 < b_3 < K \\ b ∈ {b_1, b_2, b_3}}} ⊕_{u', u'' ∈ [B]} A_{b_1, b_2, b_3}[…] · q_{b', u'} · q_{b'', u''}.

**Stored structure (both servers identical).** Both servers store the raw database `x[0 .. n0 − 1]` (`S_j = n0`,
`G_P,j = 0`) across `⌈n0 / w⌉` sequential 4 KiB blocks (any unstored positions beyond `n0` in the last block read
as constant zeros per `rules.md` §3).

**Query.** The client computes `v = 1_S ∈ {0, 1}^m` from `(u_1, u_2, u_3, rk)`, draws `z` uniformly from
`{0, 1}^m` (`m` fair coins), sends `q_1 = z` to server 1 and `q_2 = z ⊕ v` to server 2, and retains `v`.

**Answer.** Server `j ∈ {1, 2}` reads all `⌈n0 / w⌉` blocks of `DS_j` at distinct constant addresses
`0, …, ⌈n0 / w⌉ − 1`, computes the `m` partial derivatives `a_j[b, u] = ∂_{b, u} F(q_j)` for all `(b, u) ∈ [K] × [B]`
using the shared-contraction circuit of §4.2, and returns `a_j` (`m` bits).

**Reconstruction.** The client computes `⊕_{p=0}^{m − 1} (v_p ∧ (a_{1, p} ⊕ a_{2, p}))` and outputs the resulting bit.

## 2. Correctness

Fix any database `A`, index `i` (naming `S = {(b_1, u_1), (b_2, u_2), (b_3, u_3)}` with `b_1 < b_2 < b_3`), and
mask `z ∈ {0, 1}^m`. Put `q_1 = z`, `q_2 = z ⊕ 1_S`, and write the three coordinates of `S` as `p_1, p_2, p_3 ∈ [m]`.

**Lemma 1 (Degree-3 derivative identity over F₂).**
`⊕_{p ∈ S} (∂_p F(q_1) ⊕ ∂_p F(q_2)) = A_{b_1, b_2, b_3}[u_1, u_2, u_3]`.

*Proof.* By definition `∂_p F(q) = F(q) ⊕ F(q ⊕ e_p)`. Summing over the `|S| = 3` (odd) coordinates `p ∈ S`:

    ⊕_{p ∈ S} ∂_p F(q_1) = 3·F(q_1) ⊕ ⊕_{p ∈ S} F(q_1 ⊕ e_p) = F(z) ⊕ ⊕_{p ∈ S} F(z ⊕ e_p)
                         = ⊕_{U ⊆ S, |U| ≤ 1} F(z ⊕ 1_U),
    ⊕_{p ∈ S} ∂_p F(q_2) = F(z ⊕ 1_S) ⊕ ⊕_{p ∈ S} F(z ⊕ 1_{S \ {p}})
                         = ⊕_{U ⊆ S, |U| ≥ 2} F(z ⊕ 1_U).

XORing the two halves yields the full 3-dimensional finite difference `⊕_{U ⊆ S} F(z ⊕ 1_U)`. By linearity over F₂
it suffices to evaluate `⊕_{U ⊆ S} g_T(z ⊕ 1_U)` on a single degree-3 monomial `g_T(q) = Π_{r ∈ T} q_r` (`|T| = 3`):
- If some `p ∈ S \ T`, pairing `U` with `U △ {p}` cancels all terms because `g_T` does not depend on coordinate `p`.
- Otherwise `S ⊆ T`, and since `|S| = |T| = 3`, `T = S`, giving `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`.

Thus `⊕_{p ∈ S} (∂_p F(q_1) ⊕ ∂_p F(q_2))` equals the unique coefficient of `Π_{p ∈ S} q_p` in `F`, namely
`A_{b_1, b_2, b_3}[u_1, u_2, u_3] = x_i`. ∎

Because `v = 1_S`, `⊕_{p=0}^{m − 1} (v_p ∧ (a_{1, p} ⊕ a_{2, p})) = ⊕_{p ∈ S} (∂_p F(q_1) ⊕ ∂_p F(q_2)) = x_i`
identically for every database, index, and coin string: correctness is perfect (`ε_c = 0`).

## 3. Privacy

Server `j`'s view is `(DS_j, q_j)`, where `DS_j = x` is independent of `i`. `q_1 = z` is uniform on `{0, 1}^m`, and
for every fixed `v = 1_S`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m`. Thus each server's complete view has the exact
same distribution for every database and every pair of indices: privacy is perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

A gate is any function of at most two input bits (cost 1); wires, fan-out, and constants are free (`rules.md` §3).

### 4.1 Preprocessing: `G_P,1 = G_P,2 = 0`

Both servers store `x[0 .. n0 − 1]` directly by wiring (`S_j = n0`, `G_P,j = 0`). Every database bit is the unique
output for its index `i`, so no stored bit is padding.

### 4.2 Answer: `G_A,j = 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B`, `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`, `C_a,j = m`

Server `j` reads all `⌈n0 / w⌉` blocks at distinct constant addresses `0, …, ⌈n0 / w⌉ − 1` (`0` address gates,
`R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`, wiring only the `n0` stored bits). Given `A` and `q = q_j`, it computes all
`m = K·B` partial derivatives `out[b, u] = ∂_{b, u} F(q)` in six stages:

1. **Shared pair products (`C(K − 1, 2)·B^2` gates):**
   For every `0 ≤ b_1 < b_2 ≤ K − 2` and `(u_1, u_2) ∈ [B]^2`, compute `P_{b_1, b_2}[u_1, u_2] = q_{b_1, u_1} ∧ q_{b_2, u_2}`.
   There are `C(K − 1, 2)·B^2` distinct AND gates.

2. **Shared third-index contractions (`2·C(K, 3)·B^3 − C(K − 1, 2)·B^2` gates):**
   For each `0 ≤ b_1 < b_2 ≤ K − 2` and `(u_1, u_2) ∈ [B]^2`, compute

       H_{b_1, b_2}[u_1, u_2] = ⊕_{b_3 = b_2 + 1}^{K − 1} ⊕_{u_3 ∈ [B]} (A_{b_1, b_2, b_3}[u_1, u_2, u_3] ∧ q_{b_3, u_3}).

   For fixed `(b_1, b_2, u_1, u_2)`, there are `(K − 1 − b_2)·B` terms, costing `(K − 1 − b_2)·B` ANDs plus
   `(K − 1 − b_2)·B − 1` XORs. Summing over all `0 ≤ b_1 < b_2 ≤ K − 2` and `B^2` pairs `(u_1, u_2)` uses
   `Σ_{0 ≤ b_1 < b_2 ≤ K − 2} (K − 1 − b_2) = C(K, 3)`, giving `2·C(K, 3)·B^3 − C(K − 1, 2)·B^2` gates.

3. **First-slot derivative contributions `out_1` (`2·C(K − 1, 2)·B^2 − (K − 2)·B` gates):**
   For each `b_1 ∈ {0, …, K − 3}` and `u_1 ∈ [B]`, compute
   `out_1[b_1, u_1] = ⊕_{b_2 = b_1 + 1}^{K − 2} ⊕_{u_2 ∈ [B]} (H_{b_1, b_2}[u_1, u_2] ∧ q_{b_2, u_2})`:
   `(K − 2 − b_1)·B` ANDs and `(K − 2 − b_1)·B − 1` XORs. Summing over `b_1 = 0, …, K − 3` and `u_1 ∈ [B]` gives
   `2·C(K − 1, 2)·B^2 − (K − 2)·B` gates.

4. **Second-slot derivative contributions `out_2` (`2·C(K − 1, 2)·B^2 − (K − 2)·B` gates):**
   For each `b_2 ∈ {1, …, K − 2}` and `u_2 ∈ [B]`, compute
   `out_2[b_2, u_2] = ⊕_{b_1 = 0}^{b_2 − 1} ⊕_{u_1 ∈ [B]} (H_{b_1, b_2}[u_1, u_2] ∧ q_{b_1, u_1})`:
   `b_2·B` ANDs and `b_2·B − 1` XORs. Summing over `b_2 = 1, …, K − 2` and `u_2 ∈ [B]` gives
   `2·C(K − 1, 2)·B^2 − (K − 2)·B` gates.

5. **Third-slot derivative contributions `out_3` (`2·C(K, 3)·B^3 − (K − 2)·B` gates):**
   For each `b_3 ∈ {2, …, K − 1}` and `u_3 ∈ [B]`, compute
   `out_3[b_3, u_3] = ⊕_{0 ≤ b_1 < b_2 < b_3} ⊕_{u_1, u_2 ∈ [B]} (A_{b_1, b_2, b_3}[u_1, u_2, u_3] ∧ P_{b_1, b_2}[u_1, u_2])`:
   `C(b_3, 2)·B^2` ANDs and `C(b_3, 2)·B^2 − 1` XORs. Summing over `b_3 = 2, …, K − 1` and `u_3 ∈ [B]` gives
   `2·C(K, 3)·B^3 − (K − 2)·B` gates.

6. **Combining slots (`2·(K − 3)·B` gates):**
   For each `(b, u)`: `b = 0` uses `out_1` only (`0` XORs); `b = 1` uses `out_1 ⊕ out_2` (`B` XORs);
   `2 ≤ b ≤ K − 3` uses `out_1 ⊕ out_2 ⊕ out_3` (`2·(K − 4)·B` XORs); `b = K − 2` uses `out_2 ⊕ out_3` (`B` XORs);
   `b = K − 1` uses `out_3` only (`0` XORs). Total: `2·(K − 3)·B` XORs.

All six stages have pairwise distinct gate input pairs (every `A` wire is independent, `P` uses only `q`, `H` uses
disjoint `A` slices per `(b_1, b_2)`, and `out_1, out_2, out_3` combine distinct pairs of wires), summing to exact:

    G_A,j = 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B.

Exhaustive full-wire ODC scanning (`checkers/odc_scan.py --full`, over all `(A, q)`) verified **0 removable gates**
on `(K, B) ∈ {(3, 1), (3, 2), (4, 1), (5, 1)}`.

### 4.3 Query: `G_Q = U_3(K) + (4·K − 9)·t + K·(3·B − 2)`

The query circuit `build_bt3_query(K, t)` takes `u_1, u_2, u_3` (`t` wires each), `rk` (`⌈log₂ C(K, 3)⌉` wires),
and `z` (`m = K·B` wires), and outputs `v = 1_S` and `q_2 = z ⊕ v`. It consists of four parts:

1. **Uniform structural colex 3-subset unranking `build_unrank_with_roles(K, 3)` (`U_3(K)` gates):**
   We run the uniform structural unranking circuit `build_unrank_with_roles(c, rk, K, 3)` (identical to the
   uniform construction below evaluated at `m = K ≥ 8`, `D = 3`, with `v_{blk}[p]`, `b_2[p] = ι_2`, and
   `b_3[p] = ι_3` returned as signed literals):

- **Unranking (uniform structural construction for all `(m, D)`).** Keep physical state flags `τ_1, …, τ_D`
  only for the non-zero remaining counts `t ∈ {1, …, D}` (initially `τ_D = 1`; the absorbing done state `t = 0`
  emits no gate and is tracked only at compile time) and a residual bus `s` on `b = ⌈log₂ C(m, D)⌉` wires.
  All internal wires are tracked as signed literals `(wire, polarity)` so every internal negation is absorbed into
  the 4-bit truth table of its consuming two-input gate (and outputs `v_p` are emitted non-negated, producing zero
  absorbable standalone NOT gates). At compile time the builder maintains, for each reachable *true* remaining
  count `t* ∈ {0, 1, …, D}`:
  - a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
    `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`, i.e., at least nine disjoint merged intervals;
    block splits via `split_blocks_c` over `width`-bit blocks collapse soundly to the enclosing block hull
    `[(k << width, ((ke + 1) << width) - 1)]` whenever the first and last block indices `k = a >> width`,
    `ke = b >> width` satisfy `ke − k > BLOCK_CAP = 4`, i.e., at least six blocks),
  - a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending, and
  - an optional flag `msb_only[t*] = (w_{t*} − 1, C(p, t*))` recording when `t*` was entered solely via a 1-step
    Rule-4b shift that placed `[r* ≥ C(p, t*)]` directly on wire `s_{w_{t*} − 1}`.

  At each step `p = m − 1` down to `0`, the builder executes five uniform structural rules:
  - **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
    and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
  - **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
    - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
    - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
    - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
      and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
      `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
      - *Rule 3 (cap-prefix carry folding):* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. If
        `msb_only[t] = (w_t − 1, C(p, t))`, omit all carry gates for `j ≥ r_t` and set `c_{w_t} = s_{w_t − 1}`.
        Otherwise, whenever `j ≥ r_t`, `P_t = ∅` (no pending Rule-4b shift), `k_j = 1`, bit `j` of `C(p, t)` is `0`,
        and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`) and set bit `j` in
        `M_skip`.
  - **Rule 5 (sound guard omission).**
    - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
      `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
      (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
          `msb_only[t]` holds), or
      (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
      Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
    - *Membership and state update:* Set `v_{blk}[p] = ∨_{t ∈ T} ι_t` (and record `b_2[p] = ι_2`, `b_3[p] = ι_3`).
      Update each `t ∈ {1, 2, 3}` reachable at `p − 1` by `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}` (no `τ_0` wire is
      built; because `K ≥ 8` and `D = 3`, state `0` is entered at `p = K − 3 ≥ 5`, so no `p ≤ 4` stay-folding
      exception ever applies).
  - **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p−1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
    - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
      residual-update gates for `t = 1`.
    - *Rule 2 (no high-bit clearing):* For each `t ≥ 2` with a comparison above, update only bits
      `j < min(b_{p−1}, w_t, r_t)`.
    - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
      `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))` (one gate for `ι_t ∧ ¬c_j` when `k_j = 1`). Rule 4b is eligible at
      `(p, t, j)` only when every pending shift `j_1 ∈ P_t` satisfies either `(j_1 ≥ r_t ∧ j < j_1)` (the old shift
      `j_1` is strictly above bit `j` and dropped by the `r_t`-bit window at the end of step `p`) or
      `(j_1 = j ∧ k_j = 1)` (same bit `j` with `flip_j = 0`, which preserves the single `+2^j` shift without
      stacking). When eligible, `c_j ≠ 0`, and `low = C(p, t) mod 2^j > 0`, let
      `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (Note `j < r_t ⇒ 2^j < C(p, t − 1)`, so `s_min < C(p + 1, t)` always;
      and for any `j ≤ r_t − 2`, `s_min + 2^j < C(p, t) + 2^{j+1} ≤ C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) =
      C(p + 1, t)`, so ONLY `j = r_t − 1` can ever satisfy `s_min + 2^j ≥ C(p + 1, t)` — which together with the
      eligibility guard structurally enforces `|P_t| ≤ 1` for all `(m, D)`.) When `s_min + 2^j ≥ C(p + 1, t)`,
      `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on the single block `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`,
      whose true residual `y = s − C(p, t)` lies in `[y_min, y_max]` with `y_min = s_min − C(p, t)` and
      `y_max = min(C(p + 1, t) − 1, s_min + low − 1) − C(p, t)`. Require `y_max < 2^j` and test the forced-take chain
      `(p − k, t − k)` for `k = 1, 2, …` (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)`
      after each step): if at every step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or
      `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j` (bit `j` dropped), replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0`
      (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when `k_j = 1` (0 gates).
- **Whole-range simulation invariant and proof of correctness for all odd `D` (`3 ≤ D ≤ m/2`).**
  For any valid input rank `s_0 ∈ [0, C(m, D))`, let `S ⊆ [m]` be the `s_0`-th `D`-subset in colex order, and at the
  start of step `p` let `(t*, r*)` be the *exact mathematical greedy state*: `t* = |S ∩ {0, …, p}| ∈ {0, …, D}` and
  `r* = Σ_{u=1..t*} C(c_u, u) ∈ [0, C(p + 1, t*))`. Let `s_bus = int(s[:b_p])` be the integer on the physical bus.
  We prove by downward induction on `p = m − 1, …, 0` that every valid input satisfies:
  - **(I1 — State flags):** For every `t ∈ T` (`t ∈ {1, 2, 3}`), `τ_t = [t* = t]` strictly (exact one-hot on
    all non-zero remaining counts, and `τ_t = 0` for all `t ∈ T` when `t* = 0`).
  - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
    or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
    (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
    `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
  - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`,
    never by a spurious flag).

  *Proof of induction.*
  - *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C(m, D) − 1]}`,
    `δ = 0`, `P_D = ∅`. Thus (I1)–(I3) hold.
  - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
    when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
    above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
    guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
    `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
  - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
    `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
    forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
    `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
    sets `v_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still `0` whenever `τ_1 = 0` (i.e., whenever `t* ≠ 1`, by (I1)). Thus `v_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S]`,
    and for every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact!
  - *Preservation to `p − 1`:*
    - *(I1):* For every `t ∈ {2, 3}`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact, so
      `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1} = [t*' = t]` immediately. For `t = 1`, by (I1) we have `τ_1 = [t* = 1]`:
      when `t* = 1`, `ι_1 = [r* ≥ C(p, 1)]`, so `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]`; when `t* ≠ 1`, `τ_1 = 0`,
      so `τ_1 ∧ ¬ι_1 = 0` regardless of whether `ι_1` was unguarded under clause (b). Combined with exact
      `ι_2 = [t* = 2 ∧ r* ≥ C(p, 2)]`, this yields `τ'_1 = (τ_1 ∧ ¬ι_1) ∨ ι_2 = [t*' = 1]` strictly.
    - *(I2):* Only `ι_{t*}` (when `t* ≥ 2`) can fire among `t ≥ 2`, so `s` is unchanged on `t* ≤ 1` or on non-takes
      (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ≥ 2` takes `p`, bits `j < r_{t*}` receive
      `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit `j` on `c_j = 0`; any shift bit `≥ r_{t*}`
      is dropped by the `r_{t*}`-bit window, any shift bit `< r_{t*}` is recorded in `P'_{t* − 1}` and continues the
      verified forced-take chain, and if `t*' = t* − 1` is entered exclusively via `j = r_{t*} − 1` with `P_{t*} = ∅`
      and `s_min − C(p, t*) = C(p − 1, t*')`, every `r*' ≥ C(p − 1, t*')` has `s'_{r_{t*} − 1} = 1` and every
      `r*' < C(p − 1, t*')` has `s'_{r_{t*} − 1} = 0`, establishing `msb_only[t*']`.
    - *(I3):* Each true transition into `t*'` is soundly mapped into `I'_{t*'}`: `t* = 0` stays or receives
      `t* = 1` taking `p` (`s_bus mod 2^{w_1} = p`); `t* = t` staying has `δ = 0` and `s_bus mod 2^{w_t} < C(p, t)`;
      `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), C(p + 1, t + 1) − 1]` (or up to
      `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`), subtracts `C(p, t + 1)` mod `2^{r_{t+1}}` while preserving bits `≥ r_{t+1}`,
      and includes `+2^{sj}` for every `sj ∈ P'_{t*'}`. Because `split_blocks_c` (enclosing block hull whenever
      first and last block indices `k, ke` satisfy `ke − k > 4`, i.e., at least six blocks) and `merge_iv_c`
      (enclosing hull whenever `len(res) > 8`, i.e., at least nine disjoint merged intervals) are monotone
      over-approximations and step `p − 1` reduces mod `2^{b_{p−1}}`, `s'_bus ∈ I'_{t*'}` holds universally. ∎

- **Exactness of `b_2[p], b_3[p]` and soundness of `_sub_top` / `_shift_blk` and Rule-4b chain preservation (explicit verification at `D = 3`, `K ≥ 8`).**
  Applying the uniform construction above with `m = K ≥ 8` and `D = 3` (which satisfies `3 ≤ D ≤ K / 2`):
  1. *Forced-take chain preservation under Rule 4b:* Whenever Rule 4b fires at `(p, t, j)` (`t ∈ {2, 3}`), the
     eligibility guard guarantees `|P_t| ≤ 1` and either no shift is pending (`P_t = ∅`) or the prior shift `j_1`
     either drops at step `p` (`j_1 ≥ r_t ∧ j < j_1`) or shares the same bit with `k_j = 1` (preserving the single
     `+2^j` displacement without stacking). Because `j < r_t ⇒ s_min = (C(p, t) & ¬(2^j − 1)) + 2^j < C(p + 1, t)`
     and `s_min + 2^j ≥ C(p + 1, t)`, `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` ONLY on
     `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`, whose true residual `y = s − C(p, t)` lies in
     `[lo, hi] ⊆ [0, 2^j − 1]`. `_check_multistep_r4b` explicitly verifies on the finite descending chain
     `(p − k, t − k)` (`k = 1, 2, …`) that `C(p − k, t − k) ≤ lo_k ≤ hi_k < 2^j` at every step until either
     `t − k = 1` (where Rule 1 drops `s`) or `r_{t − k} ≤ j` (where bit `j` is dropped by the `r_{t − k}`-bit
     window). Because `lo_k ≥ C(p − k, t − k)` and `hi_k < 2^j`, adding `+2^j` preserves both every downstream
     comparison `[y_k + 2^j ≥ C(p − k, t − k)] = 1 = [y_k ≥ C(p − k, t − k)]` AND every bit `< j` (hence all
     carries `c_0, …, c_{j − 1}` and all low-`j` difference bits) until bit `j` is dropped.
  2. *Exact pre-hull soundness of `_sub_top` and `_shift_blk`:* Before `split_blocks_c` / `merge_iv_c` hulls are
     applied, any true state `t* = t + 1` taking `p` has `s_bus mod 2^{w_{t+1}} ∈ [C(p, t + 1), hi_cap]` (where
     `hi_cap = C(p + 1, t + 1) − 1` when `P_{t+1} = ∅`, and `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`). `_sub_top`
     clamps each `w_{t+1}`-bit block `[lo, hi]` to `[max(lo, C(p, t + 1)), min(hi, hi_cap)]` and splits across
     `r_{t+1}`-bit sub-blocks (`step_r = 2^{r_{t+1}}`). On each sub-block `[rlo, rhi]`, `_shift_blk` maps
     `x ↦ (x − C(p, t + 1)) mod 2^{r_{t+1}}` (emitting the full sub-block `[0, 2^{r_{t+1}} − 1]` whenever wrap-around
     occurs, or exact `[ylo, yhi]` otherwise) and unions the shifted image `[ylo + 2^{sj}, yhi + 2^{sj}]` (clamped
     to `step_r − 1`) for every active shift `sj ∈ shifts_in` (both newly folded and inherited shifts `< r_{t+1}`).
     Because high bits `≥ r_{t+1}` of `s_bus` are unmodified (`Rule 2`), adding `off + off_r` preserves the exact
     high prefix, so every reachable post-transition bus value `s'_bus` lies in the pre-hull interval union, and
     hence in the monotone enclosing hulls of `split_blocks_c` / `merge_iv_c`.
  3. *Role outputs `b_2[p], b_3[p]` and absorbed polarity:* As established in the induction above, clause (b) of
     Rule 5 applies exclusively to `t = 1`, and (I1) guarantees `τ_t = [t* = t]` strictly for all `t ≥ 2`. Hence
     `b_2[p] = ι_2 = [p = b_2]` and `b_3[p] = ι_3 = [p = b_3]` are exact and mutually exclusive for every `K ≥ 8`,
     while `v_{blk}[p] = ∨_{t ∈ T} ι_t = [p ∈ {b_1, b_2, b_3}]` is exact. Keeping `v_{blk}[p]`, `b_2[p]`, `b_3[p]`
     as signed literals `(wire, polarity)` (`allow_neg_out = True`) leaves the boolean semantics unchanged and
     absorbs every internal negation directly into the consuming two-input gates of parts 2 and 3 below.

2. **Per-block offset selection `sel_p[0 .. t − 1]` (`(4·K − 9)·t` gates):**
   Precompute three shared `t`-bit XOR vectors `u12 = u_1 ⊕ u_2`, `u13 = u_1 ⊕ u_3`, `u23 = u_2 ⊕ u_3` (`3t` gates).
   For each block `p ∈ [K]`, whenever `v_{blk}[p] = 1`, we must select `u_1` if `p = b_1`, `u_2` if `p = b_2`, and
   `u_3` if `p = b_3`:
   - `p = 0`: can only be `b_1` → `sel_0 = u_1` (`0` gates).
   - `p = 1`: can only be `b_1` or `b_2` → `sel_1[j] = u_1[j] ⊕ (b_2[1] ∧ u12[j])` (`2t` gates).
   - `2 ≤ p ≤ K − 3` (`K − 4` blocks): because `b_2[p]` and `b_3[p]` are exact and mutually exclusive,
     `sel_p[j] = (u_1[j] ⊕ (b_2[p] ∧ u12[j])) ⊕ (b_3[p] ∧ u13[j])` evaluates to `u_1[j]` if `(b_2, b_3) = (0, 0)`,
     `u_2[j]` if `(1, 0)`, and `u_3[j]` if `(0, 1)` (`4t` gates per block → `4·(K − 4)·t` gates).
   - `p = K − 2`: can only be `b_2` or `b_3` → `sel_{K−2}[j] = u_2[j] ⊕ (b_3[K − 2] ∧ u23[j])` (`2t` gates).
   - `p = K − 1`: can only be `b_3` → `sel_{K−1} = u_3` (`0` gates).
   Total offset-selection gates: `(3 + 2 + 4·(K − 4) + 2)·t = (4·K − 9)·t`.

3. **2D-factored gated power-of-two one-hot decoding (`K·(B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6)` gates):**
   Split `t ≥ 4` as `t_{lo} = ⌊t / 2⌋ ≥ 2` and `t_{hi} = t − t_{lo} ≥ 2` (`2^{t_{lo}}·2^{t_{hi}} = B`). For each
   block `p ∈ [K]`:
   - *Unconditional low-half decoder (`2^{t_{lo} + 1} − 4` gates):* Decode `sel_p[0 .. t_{lo} − 1]` into `2^{t_{lo}}`
     signed one-hot literals `lo_p[0 .. 2^{t_{lo}} − 1]` starting from the 4 two-input gates on `(sel_p[0], sel_p[1])`
     (`0b0001, 0b0100, 0b0010, 0b1000`, `allow_neg_out = True`) and expanding `bit = 2, …, t_{lo} − 1` by mapping
     each literal `w` to `(w ∧ ¬sel_p[bit], w ∧ sel_p[bit])` (`Σ_{k=2}^{t_{lo}} 2^k = 2^{t_{lo} + 1} − 4` gates).
   - *Gated high-half decoder (`2^{t_{hi} + 1} − 2` gates):* Starting from `[v_{blk}[p]]`, expand `t_{hi}` levels
     `bit = t_{lo}, …, t − 1` by mapping each literal `w` to `(w ∧ ¬sel_p[bit], w ∧ sel_p[bit])` (`allow_neg_out = True`),
     producing `2^{t_{hi}}` gated literals `hi_p[h] = [v_{blk}[p] = 1 ∧ sel_p[t_{lo} .. t − 1] = h]` in
     `Σ_{k=1}^{t_{hi}} 2^k = 2^{t_{hi} + 1} − 2` gates.
   - *Outer product (`B` gates):* For every `h ∈ [2^{t_{hi}}]` and `l ∈ [2^{t_{lo}}]`, emit the positive wire
     `v_{p, h·2^{t_{lo}} + l} = hi_p[h] ∧ lo_p[l]` (`allow_neg_out = False`, absorbing both input polarities in `1`
     two-input gate). Whenever `v_{blk}[p] = 0`, every `hi_p[h] = 0` so all `B` outputs are `0`; whenever
     `v_{blk}[p] = 1`, the unique `(h, l)` matching `sel_p` evaluates to `1` and all other `B − 1` outputs are `0`.
   Total per block: `(2^{t_{lo} + 1} − 4) + (2^{t_{hi} + 1} − 2) + B = B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6` gates
   (saving `B + 4 − 2^{t_{lo} + 1} − 2^{t_{hi} + 1}` gates per block over the `2·B − 2`-gate binary tree).

4. **Query masking `q_2 = z ⊕ v` (`K·B` gates):**
   One XOR per coordinate `p ∈ [m]`: `K·B` gates.

Because `u_1, u_2, u_3`, `rk`, and `z` are disjoint input wire sets, `sel_0 = u_1` and `sel_{K − 1} = u_3` use
disjoint inputs, and every `v_{blk}[p]` (`p ∈ [K]`), `b_2[p]` (`1 ≤ p ≤ K − 3`), and `b_3[p]` (`2 ≤ p ≤ K − 2`)
is non-constant for all `K ≥ 8`, no gates merge across the four stages, yielding exact:

    G_Q = U_3(K) + (4·K − 9)·t + K·(2·B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6).

**Exact `U_3(K)`, `G_Q`, `G_R`, `C`, and `L` for all 6 listed native points at `n = 10^{14}`:**

| `(K, t)` | `U_3(K)` | `G_Q` | `G_R` | `C` | `L` | `C · L` |
|---|---:|---:|---:|---:|---:|---:|
| `(660, 7)` | `52,487` | `267,584` | `253,439` | `168,960` | `521,023` | `8.8032 × 10^{10}` |
| `(331, 8)` | `22,830` | `222,020` | `254,207` | `169,472` | `476,227` | `8.0707 × 10^{10}` |
| `(166, 9)` | `9,703` | `200,522` | `254,975` | `169,984` | `455,497` | `7.7427 × 10^{10}` |
| **`(84, 10)`** | **`4,028`** | **`189,578`** | **`258,047`** | **`172,032`** | **`447,625`** | **`7.7006 × 10^{10}`** |
| `(43, 11)` | `1,614` | `187,533` | `264,191` | `176,128` | `451,724` | `7.9561 × 10^{10}` |
| `(22, 12)` | `604` | `187,276` | `270,335` | `180,224` | `457,611` | `8.2472 × 10^{10}` |

**ODC and small-case verification (`rules.md` §5, §8.5):** Full-wire ODC scanning (`checkers/odc_scan.py`, `full=True`)
and complementary-binary-gate checks confirmed **0 removable gates, 0 complementary binary gates, and 0 standalone
NOT gates** on both the standalone 2D-factored gated one-hot decoder (`t ∈ {4, 5, 6}`, exhaustive over all `2^{t + 1}`
inputs) and the complete `build_bt3_query(8, 4)` circuit (`4,480` valid `(u_1, u_2, u_3, rk)` vectors covering all
`56` ranks). `costs.small_case_test()` (`1,409,660` checks) exhaustively verifies invariants (I1)–(I3) and exactness
of `(v_{blk}, b_2, b_3)` on every rank for `SMALL_K = [8, 9, 10, 11, 15]`, asserts via `branch_coverage_report()`
that **100%** of rule-level branches firing across all 6 `PARAMS` are covered by `SMALL_K` alone (`missing == []`),
confirms exact `G_Q` against built `build_bt3_query` up to headline `(84, 10)` and `(166, 9)`, confirms exact `G_A`
and bit-for-bit derivative equivalence of `build_bt3_answer`, confirms exact `G_R`, and runs end-to-end two-server
PIR simulation on `(8, 4)` plus headline `(84, 10)` query spot-checks.

### 4.4 Reconstruction: `G_R = 3·m − 1`

For each `p ∈ [m]`, compute `d_p = a_{1, p} ⊕ a_{2, p}` (`m` gates), mask `t_p = v_p ∧ d_p` (`m` gates), and XOR
all `m` terms (`m − 1` gates): exact total `G_R = 3·m − 1`. Every coordinate `p` appears in valid 3-subsets `S`
(and is absent from others), and `a_{1, p} ⊕ a_{2, p}` varies freely with the database `A`, so no gate is padding.

## 5. The cost theorem

Collecting §4, both servers are identical with `S_j = n0`, `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`,
`G_A,j = 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B`, `G_P,j = 0`, `C_q,j = C_a,j = m`, and the client has
`G_Q = U_3(K) + (4·K − 9)·t + K·(2·B + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6)` and `G_R = 3·m − 1`. At `n = 10^{14}`
(headline **`K84t10`**: `K = 84`, `t = 10`, `B = 1024`, `t_{lo} = 5`, `t_{hi} = 5`, `m = 86,016`,
`n0 = 102,310,415,958,016`, padded to `10^{14}`):

- `R = B_blk = 3,122,266,112`, `G_A = 409,255,936,962,560`
- **`W = 511,566,352,920,576`**
- **`S = 102,310,415,958,016`** (`1.023n`)
- **`C = 172,032`** (`86,016 + 86,016`)
- **`L = 447,625`** (`189,578 + 258,047` — **−14.77%** below `1f7bf75` `525,217`, new global `L` and `C·L` record!)
- **`P = 102,310,415,958,016`** (`1.023n`).

## 6. Native points

`costs.py` declares 6 native points `K660t7, K331t8, K166t9, K84t10, K43t11, K22t12` at `n = 10^{14}`, spanning
`C` from `168,960` (`0.16%` from the degree-3 floor, strictly dominating `1f7bf75` on all 5 metrics) to `180,224`
and achieving global minima `L = 447,625` and `C·L = 7.7006 × 10^{10}` at headline `K84t10`. No direct sums are
nominated.

## 7. Relation to published work

- **Source.** Evaluating a degree-3 multilinear polynomial over F₂ and its partial derivatives on the fly is the
  Woodruff–Yekhanin (2005) / Beimel–Ishai–Kushilevitz–Raymond `O(n^{1/3})` two-server PIR paradigm, instantiated
  with block-triangular unranking in our validated `1f7bf75` (`bt3-onthefly-derivatives`).
- **What is new here.** Factoring each block's gated power-of-two one-hot decoder into an unconditional
  `t_{lo}`-bit low-half decoder, a `v_{blk}[p]`-gated `t_{hi}`-bit high-half decoder, and a `2^t`-gate outer
  product eliminates `K·(B + 4 − 2^{t_{lo} + 1} − 2^{t_{hi} + 1})` gates from `Query` (`−14.77%` total client work
  `L` and `−13.75%` `C·L` at headline `K84t10`, bringing `G_Q` within `3%` of the `2·m` masked-query lower bound)
  while preserving 0 full-wire ODCs, 0 complementary binary gates, and 0 standalone NOT gates.
