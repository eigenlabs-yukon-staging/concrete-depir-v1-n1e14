# Block-triangular degree-3 two-server PIR (on-the-fly derivatives)

> Written against `rules.md` revision 6.4, sections 2 to 8. Partitioning `m = K·B` variables (`K ≥ 6`, `B = 2^t`,
> `t ≥ 1`) into `K` blocks of size `B`, we index `n0 = C(K, 3)·B^3` database bits as the coefficients of a
> block-triangular homogeneous degree-3 multilinear polynomial over F₂. Storing the database raw (`S = P = n0`,
> `G_P = 0`), each server evaluates all `m = K·B` discrete partial derivatives `∂_{b, u} F(q_j)` on the fly in
> `G_A = 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B` gates. Because `m ≈ (6·n0)^{1/3}` is `1.65×` smaller than a
> 3D-cube's `3·n0^{1/3}`, this cuts both communication `C = 2m` and client work `L = G_Q + G_R` by **~40%**
> compared to 3D-cube PIR (`C = 169,984` vs. `289,742`, `L = 525,217` vs. `869,280` at `n = 10^14`, `K = 166, t = 9`)
> with perfect correctness and perfect privacy. Every cost below is exact for the explicit circuits described.
> `costs.py` evaluates the cost theorem (§5) and lists 16 native points across `n = 10^9, …, 10^24` (§6).

Notation. `w = 32768` (one block). `C(a, b)` is a binomial coefficient. `[N] = {0, …, N − 1}`. `⌈a / b⌉` is
ceiling division. All arithmetic on bits is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `K ≥ 6` and `t ≥ 1` be integers, and put `B = 2^t`, `m = K·B`, and `n0 = C(K, 3)·B^3`. There is a
two-server PIR scheme for databases of `n0` bits, with perfect correctness and perfect one-server privacy, whose
circuits have, for each server `j ∈ {1, 2}`,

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

    G_Q = U_3(K) + (4·K − 9)·t + K·(3·B − 2),
    G_R = 3·m − 1,

where `U_3(K)` is the exact gate count of the uniform structural colex 3-subset unranking subcircuit
`build_unrank_with_roles(K, 3)` of §4.3 (computed deterministically by `costs.py`). Hence the scored costs are

    W = w·⌈n0 / w⌉ + 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B,
    S = n0,      C = 2·m,      L = U_3(K) + (4·K − 9)·t + K·(6·B − 2) − 1,      P = n0,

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
   uniform construction below evaluated at `m = K ≥ 6`, `D = 3`, with `v_{blk}[p]`, `b_2[p] = ι_2`, and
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
  - **Rule 5 (sound guard omission and `p ≤ 4` stay folding).**
    - *State-guard omission:* Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state
      `t' ∈ dom(I) \ {t}` (explicitly including `t' = 0` whenever `0 ∈ dom(I)`), either:
      (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)` (or `max(I_{t'} mod 2^{w_t}) < 2^{w_t − 1}` when
          `msb_only[t]` holds), or
      (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
      Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
    - *Membership and state update:* Set `v_p = ∨_{t ∈ T} ι_t`. Update each `t ∈ {1, …, D}` reachable at `p − 1` by
      `τ'_t = stay_t ∨ ι_{t+1}` where normally `stay_t = τ_t ∧ ¬ι_t` (no `τ_0` wire is built). When `t = 1`,
      `0 ∉ dom(I)`, and `p ≤ 4` (which, since `D ≥ 3` is odd and `m ≥ 2D ⇒ m − D ≥ D`, holds iff
      `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), set `stay_1 = ¬ι_1` and mark `r5b_fired = True` (omitting `∨ ι_2`
      when `ι_1` was guarded by `τ_1`, and omitting `∨ ι_2` at `p = 1` whenever `r5b_fired = True`).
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
  - **(I1 — State flags):** For every `t ∈ T` with `t ≥ 2`, `τ_t = [t* = t]`. For `1 ∈ T`: if `r5b_fired = False`
    (which holds at every step for all `(m, D) ∉ {(6, 3), (7, 3)}`, and for `p ≥ m − D` on `(6, 3)` and `(7, 3)`),
    `τ_1 = [t* = 1]`; if `r5b_fired = True` (which occurs only for `(m, D) ∈ {(6, 3), (7, 3)}` at steps `p < m − D`,
    i.e., `p ≤ 3`), `τ_1 = 1` when `t* = 1`, `τ_1 = 0` when `t* = 0`, and when `t* ≥ 2`, `τ_1 ∈ {0, 1}` with
    `τ_1 = 1` guaranteed whenever `r* < p`.
  - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_bus mod 2^{w_{t*}} = r* + δ`, where either `δ = 0`,
    or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain contract
    (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`). Moreover, if
    `msb_only[t*] = (w_{t*} − 1, C(p, t*))`, then `s_{w_{t*} − 1} = [r* ≥ C(p, t*)]`.
  - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_bus ∈ I_{t*}` (indexed by the *true* state `t*`,
    never by a spurious flag).

  *Proof of induction.*
  - *Base (`p = m − 1`):* `t* = D`, `r* = s_0 ∈ [0, C(m, D))`, `τ_D = 1`, `s_bus = s_0 ∈ I_D = {[0, C(m, D) − 1]}`,
    `δ = 0`, `P_D = ∅`, `r5b_fired = False`. Thus (I1)–(I3) hold.
  - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`: when `msb_only[t*]` holds this is (I2);
    when `δ = 0`, `r* < C(p + 1, t*)` so every Rule-3 skipped bit `j ≥ r_{t*}` has `r*_j = 0` on the boundary prefix
    above `j`, leaving `c_{w_{t*}}` exact; when `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2)
    guarantees `C(p, t*) ≤ r* < 2^j`, so `s_lo = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and agrees with
    `r*` on all bits `< j` (giving identical carries `c_0, …, c_{j−1}` and identical low-`j` difference bits).
  - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_bus ∈ I_{t*}`. Under clause (a),
    `s_bus mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value `< C(p, t)` (or `< 2^{w_t − 1}` under `msb_only[t]`),
    forcing `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`. Under clause (b) (`t = 1`, `t* ≥ 1`), whenever
    `c_{w_1} = 1` we have `s_bus mod 2^{w_{t*}} ≥ s_bus mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already
    sets `v_p = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1` is still
    `0` when `τ_1 = 0` (while if `r5b_fired`, `p ≤ 3` and `C(q, t') ≤ C(q, 1) = q` for every `q ≤ 3, t' ≥ 2`, so any
    `τ_1 = 1` during `t* ≥ 2` can fire `ι_1 = 1` only when `ι_{t*} = 1` already fires). Thus `v_p = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ S]`,
    and for every `t ≥ 2`, `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact!
  - *Preservation to `p − 1`:*
    - *(I1):* Exactness of `ι_t` for `t ≥ 2` immediately yields `τ'_t = [t*' = t]` for all `t ≥ 2`. For `t = 1`,
      when `r5b_fired = False` and Rule 5b does not fire, `ι_1` is `1` on `t* = 1` iff `r* ≥ C(p, 1)` and `τ_1 = 0`
      on `t* ≠ 1`, so `τ'_1 = [t*' = 1]`.
      - When Rule 5b fires (`0 ∉ dom(I)`, `p ≤ 4`, i.e., `(m, D) ∈ {(6, 3), (7, 3)}` at `p = m − D`), `stay_1 = ¬ι_1`
        yields `τ'_1 = 1` on `t*' = 1` (`t* = 1, ι_1 = 0` or `t* = 2, ι_2 = 1`), `τ'_1 = 0` on `t*' = 0` (`t* = 1,
        ι_1 = 1, ι_2 = 0`), and on `t*' ≥ 2`: if `ι_1` is guarded (`(7, 3)` at `p = 4`), `t* ≥ 2 ⇒ τ_1 = 0 ⇒ ι_1 = 0
        ⇒ stay_1 = ¬ι_1 = 1` (which also makes `∨ ι_2` redundant since `ι_2 = 1 ⇒ t* = 2 ⇒ stay_1 = 1`); if `ι_1` is
        unguarded (`(6, 3)` at `p = 3`), any `t*' ≥ 2` with `r*' < p − 1 = 2` had either `t* = t*' ≥ 2, r* = r*' < 2 < 3 = C(3, 1)`
        or `t* = 3, r* = r*' + C(3, 3) = r*' + 1 < 3 = C(3, 1)`, so in both cases `s_bus mod 2^{w_1} = r* < 3` (since
        `δ = 0` at `p = 3` on `(6, 3)`), giving `ι_1 = 0` and hence `τ'_1 = stay_1 = 1`.
      - At subsequent steps `p ≤ 3` with `r5b_fired = True` (i.e., `p ∈ {2, 1}` on `(6, 3)` and `p ∈ {3, 2, 1}` on
        `(7, 3)`), whenever `t*' ≥ 2` and `r*' < p − 1`: either `t* = t*' ≥ 2` stayed with `r* = r*' < p − 1 < p`
        (so by the induction hypothesis `τ_1 = 1`, and `s_bus mod 2^{w_1} = r* < p = C(p, 1)` gives `ι_1 = 0`), or
        `t* = t*' + 1 ≥ 3` took `p` (`C(p, t*) = 1` on `p = 3, t* = 3`, the only reachable case) with
        `r* = r*' + 1 < (p − 1) + 1 = p` (so again by the induction hypothesis `τ_1 = 1` and `ι_1 = 0`), yielding
        `τ'_1 = stay_1 = τ_1 ∧ ¬ι_1 = 1`. In particular, at `p = 1`, `t* = 2` implies `r* ∈ [0, C(2, 2)) = {0}`, so
        `r* = 0 < 1 = p` gives `τ_1 = 1` by (I1), and by (I2) the bus LSB satisfies `s_bus[0] = (r* + δ) mod 2 = 0`
        (since `C(1, 2) = 0` and `w_2 = 0`, no shift is active at `p = 1`), giving `ι_1 = τ_1 ∧ s_bus[0] = 0` and
        hence `stay_1 = τ_1 ∧ ¬ι_1 = 1`, making `∨ ι_2` redundant (`stay_1 ∨ ι_2 = stay_1`). (Both `(6, 3)` and `(7, 3)`
        are also verified exhaustively over all ranks and masks, and mechanically for the strengthened (I1), inside
        `costs.small_case_test()`.)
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

- **Exactness of `b_2[p], b_3[p]` and soundness of `_sub_top` / `_shift_blk` and Rule-4b chain preservation (explicit verification at `D = 3`, `K ≥ 6`).**
  Applying the uniform construction above with `m = K ≥ 6` and `D = 3` (which satisfies `3 ≤ D ≤ K / 2`):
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
     `b_2[p] = ι_2 = [p = b_2]` and `b_3[p] = ι_3 = [p = b_3]` are exact and mutually exclusive for every `K ≥ 6`,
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

3. **Gated power-of-two one-hot decoding (`K·(2·B − 2)` gates):**
   For each block `p ∈ [K]`, starting from `[v_{blk}[p]]`, expand `t` levels `bit = 0, …, t − 1` by mapping each
   wire `w` to `(w ∧ ¬sel_p[bit], w ∧ sel_p[bit])` (`allow_neg_out = False` on the final level `bit = t − 1` so all
   `v` outputs are non-negated). Level `bit` produces `2^{bit + 1}` gates, totaling `Σ_{bit=0}^{t−1} 2^{bit + 1} = 2·B − 2`
   gates per block (`K·(2·B − 2)` total).

4. **Query masking `q_2 = z ⊕ v` (`K·B` gates):**
   One XOR per coordinate `p ∈ [m]`: `K·B` gates.

Because `u_1, u_2, u_3`, `rk`, and `z` are disjoint input wire sets and every `v_{blk}[p]` (`p ∈ [K]`),
`b_2[p]` (`1 ≤ p ≤ K − 3`), and `b_3[p]` (`2 ≤ p ≤ K − 2`) is non-constant for all `K ≥ 6`, no gates merge across
the four stages, yielding exact:

    G_Q = U_3(K) + (4·K − 9)·t + K·(2·B − 2) + K·B = U_3(K) + (4·K − 9)·t + K·(3·B − 2).

**Exact `U_3(K)` values for the 16 listed points:**

| `(K, t)` | `U_3(K)` | `G_Q` | `(K, t)` | `U_3(K)` | `G_Q` |
|---|---:|---:|---|---:|---:|
| (115, 4) | 6,079 | 13,173 | (207, 12) | 12,808 | 2,565,838 |
| (124, 5) | 6,718 | 20,809 | (112, 14) | 5,897 | 5,516,843 |
| (133, 6) | 7,305 | 35,713 | (121, 15) | 6,513 | 11,908,180 |
| (143, 7) | 8,028 | 66,595 | (130, 16) | 7,117 | 25,574,073 |
| (154, 8) | 8,833 | 131,653 | (140, 17) | 7,807 | 55,067,134 |
| (166, 9) | 9,703 | 270,242 | (151, 18) | 8,607 | 118,770,247 |
| (179, 10) | 10,670 | 567,270 | (162, 19) | 9,417 | 254,825,202 |
| (193, 11) | 11,768 | 1,205,567 | (175, 20) | 10,381 | 550,526,251 |

**ODC and small-case verification (`rules.md` §5, §8.5):** Exhaustive restricted-ODC scanning (`odc_scan.py`) on the
complete `build_bt3_query(K, t)` circuit confirmed **0 removable gates** on `(6, 1)`, `(6, 2)`, `(7, 1)`, and
`(8, 1)`. `costs.small_case_test()` exhaustively verifies invariants (I1)–(I3) and exactness of `(v_{blk}, b_2, b_3)`
on every rank for `SMALL_K = [6, 7, 8, 9, 10, 11, 15]`, asserts via `branch_coverage_report()` that **100%** of
rule-level branches firing across all 16 `PARAMS` are covered by `SMALL_K` alone (`missing == []`), confirms exact
`G_Q` against built `build_bt3_query` up to headline `(166, 9)`, confirms exact `G_A` and `G_R`, and runs full
end-to-end PIR simulation.

### 4.4 Reconstruction: `G_R = 3·m − 1`

For each `p ∈ [m]`, compute `d_p = a_{1, p} ⊕ a_{2, p}` (`m` gates), mask `t_p = v_p ∧ d_p` (`m` gates), and XOR
all `m` terms (`m − 1` gates): exact total `G_R = 3·m − 1`. Every coordinate `p` appears in valid 3-subsets `S`
(and is absent from others), and `a_{1, p} ⊕ a_{2, p}` varies freely with the database `A`, so no gate is padding.

## 5. The cost theorem

Collecting §4, both servers are identical with `S_j = n0`, `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`,
`G_A,j = 4·C(K, 3)·B^3 + 4·C(K − 1, 2)·B^2 − K·B`, `G_P,j = 0`, `C_q,j = C_a,j = m`, and the client has
`G_Q = U_3(K) + (4·K − 9)·t + K·(3·B − 2)` and `G_R = 3·m − 1`. At `n = 10^14` (`K = 166, t = 9, B = 512`,
`m = 84,992`, `n0 = 100,483,444,244,480`, padded by 1):

- `R = B_blk = 3,066,511,360`, `G_A = 401,947,964,126,208`
- **`W = 502,431,408,370,688`**
- **`S = 100,483,444,244,480`** (`1.005n`)
- **`C = 169,984`** (`84,992 + 84,992`)
- **`L = 525,217`** (`270,242 + 254,975`)
- **`P = 100,483,444,244,480`** (`1.005n`).

## 6. Native points

`costs.py` declares 16 native points `K115t4, …, K175t20`, one per grid size `k = 9, …, 24`, each with
`1.0007 ≤ n0 / 10^k ≤ 1.0162` and `C ≈ 2·(6n)^{1/3}`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Evaluating a degree-3 multilinear polynomial over F₂ and its partial derivatives on the fly is the
  Woodruff–Yekhanin (2005) / Beimel–Ishai–Kushilevitz–Raymond `O(n^{1/3})` two-server PIR paradigm.
- **What is new here.** Partitioning `m = K·2^t` variables into `K` power-of-two blocks of size `B = 2^t`
  (`n0 = C(K, 3)·B^3`) retains `99%` of the symmetric `C(m, 3)` communication efficiency (`C = 169,984` vs.
  `168,690`, **−41.3%** below 3D-cube's `289,742`) while replacing large-`m` unranking with a tiny `K`-block
  structural unranker (`U_3(166) = 9,703` gates) plus mutually-exclusive role-driven offset selection and gated
  one-hot decoding (`L = 525,217`, **−39.6%** below 3D-cube's `869,280`), together with shared-contraction
  on-the-fly derivative evaluation (`G_A ≈ 4·n0`, `G_P = 0`).
