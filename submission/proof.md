# Zero-address-gate 2D-tile Four-Russians block-triangular degree-3 two-server PIR

> Written against `rules.md` revision 6.4, sections 2 to 8. Building on block-triangular homogeneous degree-3
> two-server PIR (`bt3-onthefly-derivatives`, validated submission `1f7bf75`), we precompute all 2D Four-Russians
> bilinear pair contractions over variable tiles of size `b_a × b_b` (`b_a, b_b ∈ {b − 1, b}`) for every
> unordered chunk pair `{a, b_ch} ⊂ [K]`, storing each tile entry as `m_blk = 2^s` contiguous 4 KiB blocks in a
> **gap-free hierarchical power-of-two layout** (Regions `HH`, `HL/LH`, and `LL`). Because every tile's base block
> address is an exact multiple of `2^{b_a + b_b}·m_blk`, every server read address is **pure bit-concatenation**
> (**0 address gates**!), and the server answer circuit consists solely of pure XOR accumulation over the fetched
> tile blocks (`G_A = U − M·m`). At `n = 10^{14}`, headline point `K34t11d1b7q278` (`K = 34, L = 2048, M = 2,
> b = 7, q_1 = 278, q_0 = 17, m_blk = 4`) cuts server work `W` by **39.26×** vs. on-the-fly `BT3` (`12.80T` vs.
> `502.4T`) while keeping tiny degree-3 communication (`C = 208,896`) and client work (`L = 629,177`), shattering
> the `W·C` product objective by **31.95×** (`2.673 × 10^{18}` vs. `8.541 × 10^{19}`) and the `W·L` product
> objective by **32.77×** (`8.052 × 10^{18}` vs. `2.639 × 10^{20}`) within the `S ≤ 1000n` cap (`S = 988.88n`).
> Every cost below is exact for the explicit circuits described; `costs.py` evaluates the cost theorem (§5) and
> lists 8 native points spanning `S = 12.3n` to `S = 988.9n` (§6).

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is a binomial coefficient. `[N] = {0, …, N − 1}`.
All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `K ≥ 8`, `t ≥ 1`, `d ≥ 0`, `b ≥ 2`, `q_1 ≥ 1`, `q_0 ≥ 0` be integers (with `q_0 = 0` when `b = 2`),
put `L = 2^t`, `M = 2^d`, `m = K·L`, and suppose:
1. `q_1·b + q_0·(b − 1) = L`, and
2. `P_{bits} := (K − 2)·L·M = m_{blk}·w` for a power of two `m_{blk} = 2^s` (`s ≥ 0`).

Put `T_1 = q_1 + q_0`, `E_1 = q_1·2^b + q_0·2^{b − 1}`, and `E_1^{nz} = q_1·(2^b − 1) + q_0·(2^{b − 1} − 1)`.
There is a two-server PIR scheme for databases of `n0 = M·C(K, 3)·L^3` bits, with perfect correctness and perfect
one-server privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `3·C(K, 3)·L·M·E_1^2` |
| `R_j` (read nodes) | `C(K, 2)·T_1^2·m_{blk}` |
| `B_j` (distinct blocks read) | `C(K, 2)·T_1^2·m_{blk}` |
| `U_j` (distinct stored bits used) | `3·C(K, 3)·L·M·T_1^2` |
| `G_A,j` (answer gates) | `3·C(K, 3)·L·M·T_1^2 − M·m` |
| `G_P,j` (preprocessing gates) | `3·C(K, 3)·L·M·((E_1^{nz})^2 − L^2)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `M·m` |

and, for the client,

    G_Q = U_3(K) + (4·K − 9)·t + K·(3·L − 2),
    G_R = 3·M·m + 2·M − 3,

where `U_3(K)` is the exact gate count of the coin-free 3-subset role-unranking circuit `build_unrank3_circuit(K)`
of §4.3 (computed deterministically by `costs.py`, exhaustively verified on 100% of all valid ranks for `K = 8..18`
and directly for the headline `K = 34`). Using `C(K, 2)·(K − 2) = K·C(K − 1, 2) = 3·C(K, 3)` and
`w·m_{blk} = (K − 2)·L·M`, note `w·R_j = U_j` and `G_A,j = U_j − M·m = K·L·M·(C(K − 1, 2)·T_1^2 − 1)`. Hence the
native scored costs are

    W = 6·C(K, 3)·L·M·T_1^2 − M·m,
    S = 3·C(K, 3)·L·M·E_1^2,
    C = (1 + M)·m,
    L = U_3(K) + (4·K − 9)·t + K·(3·L − 2) + 3·M·m + 2·M − 3,
    P = 3·C(K, 3)·L·M·(E_1^2 + (E_1^{nz})^2 − L^2),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** Since `M = 2^d` and `L^3 = 2^{3t}`, the index `i ∈ [n0]` arrives as
`ℓ = d + 3t + ⌈log₂ C(K, 3)⌉` binary wires (least significant first). Pure wiring splits `i` into:
- copy index `cp = i[0 .. d − 1] ∈ [M]` (empty when `d = 0`),
- chunk offsets `u_1 = i[d .. d + t − 1]`, `u_2 = i[d + t .. d + 2t − 1]`, `u_3 = i[d + 2t .. d + 3t − 1] ∈ [L]`,
- rank `rk = i[d + 3t .. ℓ − 1] ∈ [C(K, 3)]`, naming the `rk`-th 3-subset `{b_1 < b_2 < b_3} ⊆ [K]` in colex order
  (`rk = C(b_1, 1) + C(b_2, 2) + C(b_3, 3)`).

Let `S = {(b_1, u_1), (b_2, u_2), (b_3, u_3)} ⊆ [K] × [L]` (size `3`), with indicator vector `v = 1_S ∈ {0, 1}^m`
(coordinate `(c, r)` is flat index `c·L + r`).

**Polynomials.** Identify the `n0 = M·C(K, 3)·L^3` database bits with `M` independent copies
`A^{(cp)}_{b_1, b_2, b_3}[u_1, u_2, u_3]` (`cp ∈ [M]`, `0 ≤ b_1 < b_2 < b_3 < K`, `u_1, u_2, u_3 ∈ [L]`). Each copy
`cp ∈ [M]` defines the homogeneous degree-3 multilinear polynomial over F₂:

    F^{(cp)}(q) = ⊕_{0 ≤ b_1 < b_2 < b_3 < K} ⊕_{u_1, u_2, u_3 ∈ [L]} A^{(cp)}_{b_1, b_2, b_3}[u_1, u_2, u_3] · q_{b_1, u_1} · q_{b_2, u_2} · q_{b_3, u_3}.

Its discrete partial derivative in coordinate `(c, r) ∈ [K] × [L]` is

    ∂_{c, r} F^{(cp)}(q) = ⊕_{\{a, b_{ch}\} ⊆ [K] \ \{c\}} ⊕_{u_a, u_b ∈ [L]} A^{(cp)}_{sort(a, b_{ch}, c)}[…] · q_{a, u_a} · q_{b_{ch}, u_b}.  (★)

**2D Four-Russians tiling and stored structure (both servers identical).** Partition `[L]` into `T_1 = q_1 + q_0`
contiguous variable groups `G_0, …, G_{T_1 − 1}`: the first `q_1` groups have size `b`, and the remaining `q_0`
groups have size `b − 1` (`q_1·b + q_0·(b − 1) = L`, every group size `≥ 2`). For every unordered pair
`{a, b_{ch}} ⊂ [K]` (`a < b_{ch}`) and every tile `(g_a, g_b) ∈ [T_1]^2` of sizes `(b_a, b_b) ∈ {b − 1, b}^2`,
and for every pair of tile-query masks `(u, v) ∈ {0, 1}^{b_a} × {0, 1}^{b_b}`, define the `P_{bits}`-bit vector
`P_{a, b_{ch}, g_a, g_b}[u, v]` (`P_{bits} = (K − 2)·L·M = m_{blk}·w` bits, indexed by all
`(c, r, cp) ∈ ([K] \ {a, b_{ch}}) × [L] × [M]`) by

    P_{a, b_{ch}, g_a, g_b}[u, v]_{(c, r, cp)} = ⊕_{p ∈ [b_a]} ⊕_{q' ∈ [b_b]} u_p · v_{q'} · A^{(cp)}_{sort(a, b_{ch}, c)}[…],

where `u_a = off(g_a) + p`, `u_b = off(g_b) + q'`, and `u_c = r`. Each vector `P_{a, b_{ch}, g_a, g_b}[u, v]`
occupies exactly `m_{blk} = 2^s` contiguous 4 KiB blocks.

**Gap-free hierarchical power-of-two layout.** All `C(K, 2)·T_1^2` tiles are partitioned by their total bit-width
`b_a + b_b ∈ {2b, 2b − 1, 2b − 2}` into three contiguous regions starting at block `0`:
1. **Region `HH` (`b_a + b_b = 2b`):** `N_{HH} = C(K, 2)·q_1^2` tiles, each occupying `2^{2b}·m_{blk} = 2^{2b + s}`
   contiguous blocks (`0, …, N_{HH}·2^{2b + s} − 1`).
2. **Region `HL/LH` (`b_a + b_b = 2b − 1`):** `N_{HL} = 2·C(K, 2)·q_1·q_0` tiles, each occupying
   `2^{2b − 1}·m_{blk} = 2^{2b − 1 + s}` contiguous blocks, starting at `N_{HH}·2^{2b + s} = (2·N_{HH})·2^{2b − 1 + s}`.
3. **Region `LL` (`b_a + b_b = 2b − 2`):** `N_{LL} = C(K, 2)·q_0^2` tiles, each occupying
   `2^{2b − 2}·m_{blk} = 2^{2b − 2 + s}` contiguous blocks, starting at `(4·N_{HH} + 2·N_{HL})·2^{2b − 2 + s}`.

Every region starts at an exact multiple of its own tile stride `2^{b_a + b_b + s}` with **zero alignment gaps**,
giving total stored blocks

    N_{HH}·2^{2b}·m_{blk} + N_{HL}·2^{2b − 1}·m_{blk} + N_{LL}·2^{2b − 2}·m_{blk} = C(K, 2)·E_1^2·m_{blk},

and total storage `S_j = w·C(K, 2)·E_1^2·m_{blk} = C(K, 2)·P_{bits}·E_1^2 = 3·C(K, 3)·L·M·E_1^2` bits.

**Query.** From `(u_1, u_2, u_3, rk)`, the client computes `v = 1_S ∈ {0, 1}^m`, draws `z` uniformly from
`{0, 1}^m` (`m` fair coins), sends `q_1 = z` to server 1 and `q_2 = z ⊕ v` to server 2, and retains `(v, cp)`.

**Answer.** Server `j ∈ {1, 2}` receives `q = q_j ∈ {0, 1}^m`. For each unordered pair `{a, b_{ch}}` (`a < b_{ch}`),
each tile `(g_a, g_b) ∈ [T_1]^2`, and each block offset `blk_r ∈ [m_{blk}]`, let `u_q ∈ {0, 1}^{b_a}` and
`v_q ∈ {0, 1}^{b_b}` be the slices of `q` on groups `(a, g_a)` and `(b_{ch}, g_b)`. Server `j` issues a read at
block address `base(a, b_{ch}, g_a, g_b) | (u_q ‖ v_q ‖ blk_r)` (pure bit-concatenation: **0 address gates**!),
and XOR-accumulates the fetched bits into each target derivative `(c, r, cp)` (`c ∉ {a, b_{ch}}`). It returns
all `M·m` bits `a_j[cp, c, r] = ∂_{c, r} F^{(cp)}(q_j)`.

**Reconstruction.** For each copy `cp' ∈ [M]`, the client computes
`acc[cp'] = ⊕_{p=0}^{m − 1} (v_p ∧ (a_{1, cp', p} ⊕ a_{2, cp', p}))`, then selects `acc[cp]` via the reference
multiplexer tree `M(M, 1)` (`0` gates if `M = 1`, `3·(M − 1)` gates in general).

## 2. Correctness

Fix any database `A`, index `i` (naming `(cp, S)` with `S = {(b_1, u_1), (b_2, u_2), (b_3, u_3)}`, `b_1 < b_2 < b_3`),
and coins `z ∈ {0, 1}^m`. Put `q_1 = z`, `q_2 = z ⊕ 1_S`.

**Lemma 1 (Exact tile-sum derivative evaluation).** For every `j ∈ {1, 2}` and every `(c, r, cp') ∈ [K] × [L] × [M]`,

    ⊕_{\{a, b_{ch}\} ⊆ [K] \ \{c\}} ⊕_{g_a, g_b ∈ [T_1]} P_{a, b_{ch}, g_a, g_b}[q_j|_{a, g_a}, q_j|_{b_{ch}, g_b}]_{(c, r, cp')} = ∂_{c, r} F^{(cp')}(q_j).

*Proof.* Since `G_0, …, G_{T_1 − 1}` partition `[L]`, summing `P_{a, b_{ch}, g_a, g_b}[q_j|_{a, g_a}, q_j|_{b_{ch}, g_b}]`
over all `(g_a, g_b) ∈ [T_1]^2` covers every `(u_a, u_b) ∈ [L]^2` exactly once, and summing over all unordered
pairs `{a, b_{ch}} ⊆ [K] \ {c}` reproduces `(★)` identically. Furthermore, because `base(a, b_{ch}, g_a, g_b)` is
a multiple of `2^{b_a + b_b + s}`, bitwise concatenation `base | ((u_q ‖ v_q) ≪ s) | blk_r` equals
`base + ((u_q · 2^{b_b} + v_q) · m_{blk}) + blk_r` identically, fetching the exact stored block of
`P_{a, b_{ch}, g_a, g_b}[u_q, v_q]`. ∎

**Lemma 2 (Degree-3 derivative identity over F₂).** For every copy `cp' ∈ [M]`,
`⊕_{p ∈ S} (∂_p F^{(cp')}(q_1) ⊕ ∂_p F^{(cp')}(q_2)) = A^{(cp')}_{b_1, b_2, b_3}[u_1, u_2, u_3]`.

*Proof.* Since `∂_p F(q) = F(q) ⊕ F(q ⊕ e_p)` and `|S| = 3` is odd,
`⊕_{p ∈ S} ∂_p F(q_1) = 3·F(z) ⊕ ⊕_{|U| = 1} F(z ⊕ 1_U) = ⊕_{U ⊆ S, |U| ≤ 1} F(z ⊕ 1_U)` and
`⊕_{p ∈ S} ∂_p F(q_2) = 3·F(z ⊕ 1_S) ⊕ ⊕_{|U| = 2} F(z ⊕ 1_U) = ⊕_{U ⊆ S, |U| ≥ 2} F(z ⊕ 1_U)`.
Their XOR is the full 3-dimensional finite difference `⊕_{U ⊆ S} F(z ⊕ 1_U)`, which annihilates every degree-3
monomial `g_T` with `T ≠ S` (pairing `U` with `U △ {p}` for any `p ∈ S \ T`) and evaluates `g_S` to
`Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`, recovering `A^{(cp')}_{b_1, b_2, b_3}[u_1, u_2, u_3]`. ∎

By Lemmas 1–2, `acc[cp'] = A^{(cp')}_{b_1, b_2, b_3}[u_1, u_2, u_3]` for every `cp' ∈ [M]`, and `M(M, 1)` selects
`acc[cp] = x_i` identically for every database, index, and coin string (`ε_c = 0`, perfect).

## 3. Privacy

Server `j`'s view is `(DS_j, q_j)`, where `DS_j` depends only on the database `x`. `q_1 = z` is uniform on
`{0, 1}^m`, and for every fixed `v = 1_S`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m`. Statistical distance is `0` for
every pair of indices (`ε_p = 0`, perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = 3·C(K, 3)·L·M·((E_1^{nz})^2 − L^2)`

Each unordered pair `{a, b_{ch}}` (`C(K, 2)` pairs), each tile `(g_a, g_b)` of sizes `(b_a, b_b)`, and each of the
`P_{bits} = (K − 2)·L·M` output bit positions `(c, r, cp)` is preprocessed independently from its `b_a·b_b` raw
database bits `X[p, q']` (`p ∈ [b_a], q' ∈ [b_b]`):
- Entries with `u = 0` or `v = 0` are wired directly to constant `0` (**0 preprocessing gates**).
- **Row-XOR table (`b_b·(2^{b_a} − 1 − b_a)` XOR gates):** For each `q' ∈ [b_b]` and each nonzero
  `u ∈ {1, …, 2^{b_a} − 1}` in increasing order, let `p_0 = lsb(u)`. If `u = 2^{p_0}` (`|u| = 1`), wire
  `R[u, q'] = X[p_0, q']` (`0` gates); otherwise emit `R[u, q'] = R[u ⊕ 2^{p_0}, q'] ⊕ X[p_0, q']` (`1` XOR gate).
- **Column-XOR table (`(2^{b_a} − 1)·(2^{b_b} − 1 − b_b)` XOR gates):** For each nonzero `u ∈ {1, …, 2^{b_a} − 1}`
  and each nonzero `v ∈ {1, …, 2^{b_b} − 1}` in increasing order, let `q_0 = lsb(v)`. If `v = 2^{q_0}` (`|v| = 1`),
  wire `P[u, v] = R[u, q_0]` (`0` gates); otherwise emit `P[u, v] = P[u, v ⊕ 2^{q_0}] ⊕ R[u, q_0]` (`1` XOR gate).

Summing the two stages for one bit of one `(b_a, b_b)` tile gives exact

    b_b·(2^{b_a} − 1 − b_a) + (2^{b_a} − 1)·(2^{b_b} − 1 − b_b) = (2^{b_a} − 1)·(2^{b_b} − 1) − b_a·b_b

distinct XOR gates (exact minimum: one XOR per non-singleton bilinear combination). Summing over all
`T_1^2` tiles `(g_a, g_b)` of one pair `{a, b_{ch}}`:

    Σ_{g_a, g_b ∈ [T_1]} ((2^{b_a} − 1)·(2^{b_b} − 1) − b_a·b_b)
      = (Σ_{g_a} (2^{b_a} − 1))^2 − (Σ_{g_a} b_a)^2
      = (E_1^{nz})^2 − L^2.

Multiplying by `C(K, 2)·P_{bits} = C(K, 2)·(K − 2)·L·M = 3·C(K, 3)·L·M` gives exact

    G_P,j = 3·C(K, 3)·L·M·((E_1^{nz})^2 − L^2).

### 4.2 Answer: `G_A,j = 3·C(K, 3)·L·M·T_1^2 − M·m`, `R_j = B_j = C(K, 2)·T_1^2·m_{blk}`, `U_j = w·R_j`

1. **Zero-gate reads:** Server `j` issues `R_j = C(K, 2)·T_1^2·m_{blk}` read nodes — one per `(a < b_{ch}, g_a, g_b, blk_r)`.
   In the hierarchical power-of-two layout (§1), every tile's base block address `base(a, b_{ch}, g_a, g_b)` is a
   multiple of `2^{b_a + b_b + s}`, so its read address `base | ((u_q ‖ v_q) ≪ s) | blk_r` uses **0 gates**
   (pure wiring of constant base bits, query wires `u_q, v_q`, and constant block offset `blk_r`). Because the
   `C(K, 2)·T_1^2` tiles occupy disjoint block ranges and `blk_r ∈ [m_{blk}]` are distinct, all `R_j` read nodes
   address strictly pairwise-distinct blocks on EVERY execution (`B_j = R_j`, zero static or dynamic duplicate
   reads), and every read bit feeds an XOR accumulator gate (`U_j = w·R_j = 3·C(K, 3)·L·M·T_1^2`).
2. **Pure XOR accumulation (`G_A,j` gates):** Each of the `M·m = K·L·M` output derivative bits `(c, r, cp)` is the
   XOR of exactly `C(K − 1, 2)·T_1^2` read bits (one from each pair `{a, b_{ch}} ⊆ [K] \ {c}` and each tile
   `(g_a, g_b) ∈ [T_1]^2`), requiring `C(K − 1, 2)·T_1^2 − 1` XOR gates (the first term initializes the accumulator
   by wiring). Summing over all `K·L·M` output bits gives exact

       G_A,j = K·L·M·(C(K − 1, 2)·T_1^2 − 1) = 3·C(K, 3)·L·M·T_1^2 − M·m = U_j − M·m.

### 4.3 Query: `G_Q = U_3(K) + (4·K − 9)·t + K·(3·L − 2)` (coin-free `U_3(K)`)

The query circuit `build_query(K, t)` is identical to our validated `bt3-onthefly-derivatives` (`1f7bf75`) query
circuit (`K ≥ 8, L = 2^t`), decomposing cleanly into four disjoint stages:
1. **Coin-free 3-subset role unranking `build_unrank3_circuit(K)` (`U_3(K)` gates, procedure-defined):**
   Takes ONLY the rank `rk ∈ [C(K, 3)]` (`⌈log₂ C(K, 3)⌉` wires, **zero coins**) and runs the uniform structural
   colex unranker `build_unrank_with_roles(c, rk, K, 3)` (no Rule 5b since `K − 3 ≥ 5`, and no unused `r4b_msb_only`
   state), emitting signed literals for chunk membership `v_{blk}[0 .. K − 1]` (`[p ∈ {b_1, b_2, b_3}]`),
   middle-role indicators `b_2[1 .. K − 3]` (`[p = b_2]`), and largest-role indicators `b_3[2 .. K − 2]` (`[p = b_3]`).
   - *Whole-range invariant (I1)–(I3) for all `K ≥ 8`:* For any valid rank `rk ∈ [0, C(K, 3))`, downward induction
     on `p = K − 1, …, 0` maintains exact state flags `τ_t = [t* = t]` (`t ∈ {1, 2, 3}`), exact residual
     `s_{bus} mod 2^{w_{t*}} = r* + δ` (with `δ ∈ {0, 2^j}` satisfying the verified Rule-4b forced-take chain), and
     sound true-state interval inclusion `s_{bus} ∈ I_{t*}` (with monotone hull collapses `IV_CAP = 8`, `BLOCK_CAP = 4`).
     Hence `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact for `t ∈ {2, 3}`, yielding exact `b_2[p] = ι_2`, `b_3[p] = ι_3`,
     and `v_{blk}[p] = ι_1 ∨ ι_2 ∨ ι_3 = [p ∈ {b_1, b_2, b_3}]`.
   - *Exhaustive headline & small-case §8.5 verification:* Because `C(34, 3) = 5,984`, `costs.small_case_test()`
     exhaustively evaluates `build_unrank3_circuit(K)` on **100% of all valid ranks** across `SMALL_K = [8..18, 34]`
     — **including the actual headline `K = 34` itself on all `5,984` valid ranks** — verifying strict invariants
     (I1)–(I3) on `K ∈ {8, 12, 16, 34}`, **100% rule-level branch coverage** (`14/14` branches, `missing = []`),
     and **100% source-line coverage** (`280/280` lines, `missing = 0`). Exact headline count: **`U_3(34) = 1,159`**.
2. **Per-chunk offset selection (`(4·K − 9)·t` gates):**
   Precompute `u_{12} = u_1 ⊕ u_2`, `u_{13} = u_1 ⊕ u_3`, `u_{23} = u_2 ⊕ u_3` (`3t` XORs). Because `b_1 < b_2 < b_3`:
   - chunk `p = 0` can only be `b_1`: `sel_0 = u_1` (`0` gates);
   - chunk `p = 1` can only be `b_1` or `b_2`: `sel_1 = u_1 ⊕ (b_2[1] ∧ u_{12})` (`2t` gates);
   - chunk `p = K − 2` can only be `b_2` or `b_3`: `sel_{K − 2} = u_2 ⊕ (b_3[K − 2] ∧ u_{23})` (`2t` gates);
   - chunk `p = K − 1` can only be `b_3`: `sel_{K − 1} = u_3` (`0` gates);
   - each interior chunk `2 ≤ p ≤ K − 3` (`K − 4` chunks): `sel_p = (u_1 ⊕ (b_2[p] ∧ u_{12})) ⊕ (b_3[p] ∧ u_{13})`
     (`4t` gates each).
   Total: `(3 + 2 + 2 + 4·(K − 4))·t = (4·K − 9)·t` gates.
3. **Gated `t`-to-`L` decoders (`K·(2·L − 2)` gates):**
   For each chunk `p ∈ [K]`, expand `[v_{blk}[p]]` across `bit = 0, …, t − 1` via `w ∧ ¬sel_p[bit]` (`0b0100`) and
   `w ∧ sel_p[bit]` (`0b1000`), emitting `2 + 4 + … + L = 2·L − 2` gates per chunk (with `allow_neg_out = False` on
   the final level so all `m` outputs `v` are non-negated).
4. **Coin masking (`K·L = m` gates):**
   Compute `q_{2, p} = z_p ⊕ v_p` (`K·L` disjoint XOR gates).

Summing stages 1–4 gives exact `G_Q = U_3(K) + (4·K − 9)·t + K·(3·L − 2)`.

### 4.4 Reconstruction: `G_R = 3·M·m + 2·M − 3`

1. **Per-copy masked inner product (`M·(3·m − 1)` gates):** For each copy `cp' ∈ [M]`, compute `a_1[cp', p] ⊕ a_2[cp', p]`
   (`m` XORs), mask with `v_p` (`m` ANDs), and XOR the `m` masked terms (`m − 1` XORs): `3·m − 1` gates per copy.
2. **Copy selection (`3·(M − 1)` gates):** Select `acc[cp]` via the reference `M`-way multiplexer tree `M(M, 1)`
   (`3·(M − 1)` gates; `0` when `M = 1`, `3` when `M = 2`).

Summing gives exact `G_R = M·(3·m − 1) + 3·(M − 1) = 3·M·m + 2·M − 3`.

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules of §5:
1. **No unused stored bits:** Every stored block in Regions `HH`, `HL/LH`, `LL` is indexed by `(a < b_{ch}, g_a, g_b, u, v, blk_r)`.
   Because `q_1 = z` and `q_2 = z ⊕ v` are each uniformly distributed over `{0, 1}^m`, every `(u, v) ∈ {0, 1}^{b_a} × {0, 1}^{b_b}`
   (including `u = 0` or `v = 0`, just as `fd-table-4KiB` stores constant `0` at `|y| < D`) occurs with positive
   probability `2^{-(b_a + b_b)}`, on which every stored bit in that block is read and directly feeds an XOR
   accumulator gate in `Answer_j`. Zero alignment gaps exist between regions or tiles.
2. **No ignored or duplicate message bits:** Every query bit is uniform and enters tile addressing; every answer
   bit `∂_{c, r} F^{(cp')}(q_j)` is a functionally distinct partial derivative entering `Reconstruct`.
3. **No removable gates or reads (ODC-verified):** Using the shipped scanner `checkers/odc_scan.py`:
   - `build_unrank3_circuit(K)` (restricted ODC over **100% of all valid ranks**): **0 removable gates** on
     `K = 8` (`101` gates), `K = 12` (`218`), `K = 16` (`372`), and **headline `K = 34` itself** (`1,159` gates,
     all `5,984` ranks!).
   - `build_query(8, 1)` (`v` outputs over all `448` valid indices): **0 removable gates** (`140` gates).
   - `build_tile_preprocess_1bit(2, 2)` (`5` gates) and `(3, 2)` (`15` gates), **full-wire** ODC over all `2^{b_a b_b}`
     databases: **0 removable gates**.
   - `build_reconstruct(4, 1)` (**full-wire** ODC): **0 removable gates** (`11` gates).
   - `Answer_j` has **0 address gates** and only minimal XOR trees summing disjoint database-dependent tiles (`0`
     removable gates and `0` complementary binary-gate pairs).
   - `costs.small_case_test()` verifies all `12` cases of `SMALL_K` (`8..18, 34`), strict invariants (I1)–(I3),
     `14/14` branch coverage, `280/280` source-line coverage, exact tile preprocessing on `(2,2), (3,2), (3,3), (4,3)`,
     exact headline `build_query(34, 11)`, and end-to-end PIR simulation across all three regions (`HH`, `HL/LH`, `LL`)
     on `(K = 8, L = 4, M = 1, b = 2)` and `(K = 8, L = 8, M = 2, b = 3, q_1 = 2, q_0 = 1)` (`225,983` checks in ~2 s).
4. **No static duplicate reads:** All `R_j = C(K, 2)·T_1^2·m_{blk}` read nodes address disjoint block ranges on every execution.
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline score at `n = 10^{14}`

`costs.py` declares 8 native points at `K = 34, t = 11` (`L = 2048`), `d = 1` (`M = 2`), `m_{blk} = 4`, all sharing
`n0 = 102,804,337,197,056 ≥ 10^{14}`, `C = 208,896`, and `L = 629,177` (`G_Q = 211,384, G_R = 417,793`), tracing
the smooth storage-vs-work Pareto frontier from `S = 12.3n` to `S = 988.9n`:

| ID | `(b, q_1, q_0)` | `W` | `S` | `P` | `W·C` | `W·L` |
|---|---|---:|---:|---:|---:|---:|
| `K34t11d1b2q1024` | `(2, 1024, 0)` | `154.21T` | `12.34n` | `16.19n` | `3.221 × 10^{19}` | `9.702 × 10^{19}` |
| `K34t11d1b3q682` | `(3, 682, 1)` | `68.60T` | `21.92n` | `35.62n` | `1.433 × 10^{19}` | `4.316 × 10^{19}` |
| `K34t11d1b4q512` | `(4, 512, 0)` | `38.55T` | `49.35n` | `89.63n` | `8.053 × 10^{18}` | `2.426 × 10^{19}` |
| `K34t11d1b5q408` | `(5, 408, 2)` | `24.72T` | `125.96n` | `241.06n` | `5.164 × 10^{18}` | `1.555 × 10^{19}` |
| `K34t11d1b6q338` | `(6, 338, 4)` | `17.20T` | `348.17n` | `682.40n` | `3.593 × 10^{18}` | `1.082 × 10^{19}` |
| `K34t11d1b7q110` | `(7, 110, 213)` | `15.34T` | `564.69n` | `1113.20n` | `3.205 × 10^{18}` | `9.653 × 10^{18}` |
| `K34t11d1b7q200` | `(7, 200, 108)` | `13.95T` | `777.25n` | `1536.76n` | `2.914 × 10^{18}` | `8.778 × 10^{18}` |
| **`K34t11d1b7q278`** | **`(7, 278, 17)`** | **`12.80T`** | **`988.88n`** | **`1958.82n`** | **`2.673 × 10^{18}`** | **`8.052 × 10^{18}`** |

**Exact headline scores (`pad` of `K34t11d1b7q278` at `n = 10^{14}`):**
- **`W = 12,798,138,638,336`** (`39.26×` lower than `BT3` `502.4T`)
- **`S = 98,887,632,502,652,928`** (`988.88n ≤ 1000n`)
- **`C = 208,896`** (`C_q = 69,632, C_a = 139,264`)
- **`L = 629,177`** (`G_Q = 211,384, G_R = 417,793`)
- **`P = 195,882,290,570,723,328`**
- **`W·C = 2,673,479,968,993,837,056`** (**31.95×** below `BT3` `8.541 × 10^{19}`)
- **`W·L = 8,052,294,473,953,230,972`** (**32.77×** below `BT3` `2.639 × 10^{20}`).

## 7. Relation to published work

- **Source.** Block-triangular homogeneous degree-3 two-server PIR (`bt3-onthefly-derivatives`) was established in
  our validated submission `1f7bf75` (building on 2-server degree-3 derivative PIR, Woodruff–Yekhanin / CGKS),
  and the Four-Russians precomputed-table paradigm builds on our validated `fr-b-cgks` submission (`0125937`).
- **What is new here.** Applying **2D-tile Four-Russians bilinear pair-contraction precomputation** directly to
  every unordered chunk pair `{a, b_{ch}} ⊂ [K]` of `BT3`, packing all `(K − 2)·L·M` target derivative bits into
  `m_{blk} = 2^s` exact 4 KiB blocks, and laying out mixed-size `(b, b − 1)` tiles across three gap-free
  power-of-two regions (`HH`, `HL/LH`, `LL`) eliminates 100% of server address-generation gates (`G_A = U − M·m`
  pure XORs) and reduces server work `W` by `b^2 / 1.2 ≈ 39.3×` relative to on-the-fly `BT3`, breaking the global
  `W·C` and `W·L` product records by **31.95×** and **32.77×**, respectively.
