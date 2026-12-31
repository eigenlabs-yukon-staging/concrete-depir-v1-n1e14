# Zero-address-gate 2D-tile Four-Russians block-triangular degree-3 two-server PIR

> Written against `rules.md` revision 6.4, sections 2 to 8. Building on block-triangular homogeneous degree-3
> two-server PIR (`bt3-onthefly-derivatives`, validated submission `1f7bf75`), we precompute all 2D Four-Russians
> bilinear pair contractions over variable tiles of size `b_a × b_b` (`b_a, b_b ∈ {b − 1, b}`) for every
> unordered chunk pair `{a, b_ch} ⊂ [K]` using a **joint 3D-tile shared-axis preprocessing circuit** (sharing all
> 1D axis subset-XOR tables across pairs so every gate computes a strictly distinct linear combination of database
> bits — zero duplicate gates!), storing each tile entry as `m_blk = 2^s` contiguous 4 KiB blocks in a **gap-free
> hierarchical power-of-two layout** (Regions `HH`, `HL/LH`, and `LL`). Because every tile's base block address is
> an exact multiple of `2^{b_a + b_b}·m_blk`, every server read address is **pure bit-concatenation** (**0 address
> gates**!), and the server answer circuit consists solely of pure XOR accumulation over the fetched tile blocks
> (`G_A = U − M·m`). At `n = 10^{14}`, headline point `K34t11d1b7q278` (`K = 34, L = 2048, M = 2, b = 7, q_1 = 278,
> q_0 = 17, m_blk = 4`) cuts server work `W` by **39.26×** vs. on-the-fly `BT3` (`12.80T` vs. `502.4T`) while
> keeping tiny degree-3 communication (`C = 208,896`) and client work (`L = 629,177`), shattering the `W·C` product
> objective by **31.95×** (`2.673 × 10^{18}` vs. `8.541 × 10^{19}`) and the `W·L` product objective by **32.77×**
> (`8.052 × 10^{18}` vs. `2.639 × 10^{20}`) within the `S ≤ 1000n` cap (`S = 988.88n`, `P = 190.71P`). Every cost
> below is exact for the explicit circuits described; `costs.py` evaluates the cost theorem (§5) and lists 8 native
> points spanning `S = 12.3n` to `S = 988.9n` (§6).

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is a binomial coefficient. `[N] = {0, …, N − 1}`.
All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `K ≥ 8`, `t ≥ 1`, `d ≥ 0`, `b ≥ 2`, `q_1 ≥ 1`, `q_0 ≥ 0` be integers satisfying `(b > 2 or q_0 = 0)`,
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
| `G_P,j` (preprocessing gates) | `3·C(K, 3)·L·M·E_1^{nz}·(E_1^{nz} − L)` |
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
    P = 3·C(K, 3)·L·M·(E_1^2 + E_1^{nz}·(E_1^{nz} − L)),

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
groups have size `b − 1` (`q_1·b + q_0·(b − 1) = L`, every group size `≥ 2` since `q_0 = 0` when `b = 2`). For
every unordered pair `{a, b_{ch}} ⊂ [K]` (`a < b_{ch}`) and every tile `(g_a, g_b) ∈ [T_1]^2` of sizes
`(b_a, b_b) ∈ {b − 1, b}^2`, and for every pair of tile-query masks `(u, v) ∈ {0, 1}^{b_a} × {0, 1}^{b_b}`, define
the `P_{bits}`-bit vector `P_{a, b_{ch}, g_a, g_b}[u, v]` (`P_{bits} = (K − 2)·L·M = m_{blk}·w` bits, indexed by all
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
giving total stored blocks `C(K, 2)·E_1^2·m_{blk}` and total storage
`S_j = w·C(K, 2)·E_1^2·m_{blk} = 3·C(K, 3)·L·M·E_1^2` bits.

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

### 4.1 Joint 3D-tile shared-axis preprocessing: `G_P,j = 3·C(K, 3)·L·M·E_1^{nz}·(E_1^{nz} − L)`

The `n0 = M·C(K, 3)·L^3` database bits partition into `M·C(K, 3)·T_1^3` **strictly disjoint 3D sub-tensors**
`A[p, q', r]` (`p ∈ [b_a], q' ∈ [b_b], r ∈ [b_c]`), one for each copy `cp ∈ [M]`, each triple
`0 ≤ a < b_{ch} < c < K`, and each 3D group tuple `(g_a, g_b, g_c) ∈ [T_1]^3` of sizes `(b_a, b_b, b_c)`.
Notice that the stored entries depending on `A[p, q', r]` appear in **all three** pair tables:
- `P^{(ab)}[u, v, r] = ⊕_{p, q'} u_p v_{q'} A[p, q', r]` (for pair `(a, b_{ch})`, target `c`),
- `P^{(ac)}[u, q', w] = ⊕_{p, r} u_p w_r A[p, q', r]` (for pair `(a, c)`, target `b_{ch}`),
- `P^{(bc)}[p, v, w] = ⊕_{q', r} v_{q'} w_r A[p, q', r]` (for pair `(b_{ch}, c)`, target `a`).

Because 1D axis contractions are shared across pairs (`P^{(ab)}[u, e_{q'}, r] = P^{(ac)}[u, q', e_r] = R_1[u, q', r]`,
`P^{(ab)}[e_p, v, r] = P^{(bc)}[p, v, e_r] = R_2[p, v, r]`, `P^{(ac)}[e_p, q', w] = P^{(bc)}[p, e_{q'}, w] = R_3[p, q', w]`),
`build_3d_tile_preprocess(b_a, b_b, b_c)` computes all three pair tables jointly in two stages:

1. **Shared 1D axis subset-XOR tables (`d_a·b_b·b_c + b_a·d_b·b_c + b_a·b_b·d_c` XOR gates, where `d_x := 2^{b_x} − 1 − b_x`):**
   - `R_1[u, q', r]` (`1 ≤ u < 2^{b_a}`, `q' ∈ [b_b]`, `r ∈ [b_c]`): for `|u| = 1`, wire `A[lsb(u), q', r]` (`0` gates);
     for `|u| ≥ 2`, emit `R_1[u ⊕ 2^{lsb(u)}, q', r] ⊕ A[lsb(u), q', r]` (`1` XOR). Count: `d_a·b_b·b_c`.
   - `R_2[p, v, r]` (`p ∈ [b_a]`, `1 ≤ v < 2^{b_b}`, `r ∈ [b_c]`): `b_a·d_b·b_c` XORs.
   - `R_3[p, q', w]` (`p ∈ [b_a]`, `q' ∈ [b_b]`, `1 ≤ w < 2^{b_c}`): `b_a·b_b·d_c` XORs.
2. **Strictly-2D pair tables (`d_a·d_b·b_c + d_a·b_b·d_c + b_a·d_b·d_c` XOR gates):**
   - Zero entries (`u = 0` or `v = 0` or `w = 0`) are wired directly to constant `0` (`0` gates).
   - Entries where either mask has weight `1` are wired directly to `R_1`, `R_2`, or `R_3` (`0` gates!).
   - Entries where BOTH masks have weight `≥ 2` emit `1` XOR gate each:
     - `P^{(ab)}[u, v, r] = P^{(ab)}[u, v ⊕ 2^{lsb(v)}, r] ⊕ R_1[u, lsb(v), r]` (`|u| ≥ 2, |v| ≥ 2`): `d_a·d_b·b_c` XORs.
     - `P^{(ac)}[u, q', w] = P^{(ac)}[u, q', w ⊕ 2^{lsb(w)}] ⊕ R_1[u, q', lsb(w)]` (`|u| ≥ 2, |w| ≥ 2`): `d_a·b_b·d_c` XORs.
     - `P^{(bc)}[p, v, w] = P^{(bc)}[p, v, w ⊕ 2^{lsb(w)}] ⊕ R_2[p, v, lsb(w)]` (`|v| ≥ 2, |w| ≥ 2`): `b_a·d_b·d_c` XORs.

**Provable zero duplicate/complementary gates across the entire server preprocessing circuit:**
Every 3D sub-tensor `(cp, a, b_{ch}, c, g_a, g_b, g_c)` operates on a strictly disjoint set of database input wires.
Within one 3D sub-tensor, every gate computes a non-empty linear combination `⊕_{(p, q', r) ∈ U × V × W} A[p, q', r]`
uniquely identified by its rectangular support `(U, V, W) ⊆ [b_a] × [b_b] × [b_c]`:
- `R_1` has `|U| ≥ 2, |V| = 1, |W| = 1`; `R_2` has `|U| = 1, |V| ≥ 2, |W| = 1`; `R_3` has `|U| = 1, |V| = 1, |W| ≥ 2`;
- `P^{(ab)}` has `|U| ≥ 2, |V| ≥ 2, |W| = 1`; `P^{(ac)}` has `|U| ≥ 2, |V| = 1, |W| ≥ 2`; `P^{(bc)}` has `|U| = 1, |V| ≥ 2, |W| ≥ 2`.
These six support families are pairwise disjoint, every gate computes a distinct non-constant linear function (hence
neither equal nor complementary to any other wire in the entire circuit), and every gate feeds stored outputs
directly (`0` dead gates, `0` duplicate gates, `0` ODCs).

**Exact gate count (`G_P,j`):** Writing `D_1 := Σ_{g ∈ [T_1]} d_g = Σ_{g ∈ [T_1]} (2^{b_g} − 1 − b_g) = E_1^{nz} − L`
and `Σ_{g ∈ [T_1]} b_g = L`, summing over all `(g_a, g_b, g_c) ∈ [T_1]^3` for one copy `cp` and one triple `(a, b_{ch}, c)` gives

    Σ_{g_a, g_b, g_c} (d_a·b_b·b_c + b_a·d_b·b_c + b_a·b_b·d_c + d_a·d_b·b_c + d_a·b_b·d_c + b_a·d_b·d_c)
      = 3·D_1·L^2 + 3·D_1^2·L = 3·L·D_1·(L + D_1) = 3·L·E_1^{nz}·(E_1^{nz} − L).

Multiplying by `M·C(K, 3)` disjoint `(cp, a, b_{ch}, c)` instances gives exact

    G_P,j = 3·C(K, 3)·L·M·E_1^{nz}·(E_1^{nz} − L).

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

The query circuit `build_query(K, t)` decomposes cleanly into four disjoint stages:

1. **Coin-free 3-subset role unranking `build_unrank3_circuit(K)` (`U_3(K)` gates, procedure-defined):**
   Takes ONLY the rank `rk ∈ [C(K, 3)]` (`b_0 = ⌈log₂ C(K, 3)⌉` wires, **zero coins**) and runs the uniform
   structural colex unranker `build_unrank_with_roles(c, rk, K, 3)` for any `K ≥ 8` (since `K − 3 ≥ 5 > 4`, no
   Rule 5b stay-folding exception ever applies), keeping physical state flags `τ_1, τ_2, τ_3` only for non-zero
   remaining counts `t ∈ {1, 2, 3}` (initially `τ_3 = 1`; the absorbing done state `t = 0` emits no gate and is
   tracked only at compile time) and a residual bus `s` on `b_0` wires. All internal wires are tracked as signed
   literals `(wire, polarity)` so every internal negation is absorbed into the 4-bit truth table of its consuming
   two-input gate. At compile time the builder maintains, for each reachable *true* remaining count `t* ∈ {0, 1, 2, 3}`:
   - a union `I_{t*}` of closed integer intervals (merged via `merge_iv_c`, collapsing to the enclosing hull
     `[(res[0][0], res[-1][1])]` whenever `len(res) > IV_CAP = 8`; block splits via `split_blocks_c` over
     `width`-bit blocks collapse soundly to `[(k << width, ((ke + 1) << width) − 1)]` whenever `ke − k > BLOCK_CAP = 4`),
   - a set `P_{t*}` of bit indices `j` where a Rule-4b shift `+2^j` may currently be pending.

   At each step `p = K − 1` down to `0`, the builder executes five uniform structural rules:
   - **Per-step bus trim.** Truncate `s` to `b_p = ⌈log₂ max_{t ∈ T} C(p + 1, t)⌉` wires (`0` if the maximum is `1`),
     and replace each `I_{t*}` (`t* ∈ {0} ∪ T`) by `I_{t*} mod 2^{b_p}`.
   - **Per-state comparison and Rule 3 (cap-prefix carry folding).** For each active `t ∈ T` (`t ≥ 1`):
     - If `C(p, t) = 0` (`p < t`), set `ι_t = τ_t`.
     - If `C(p, t) ≥ C(p + 1, t)`, element `p` is never taken at state `t`.
     - Otherwise let `w_t = min(b_p, ⌈log₂ C(p + 1, t)⌉)` and `r_t = ⌈log₂ C(p, t − 1)⌉` (`0` if `C(p, t − 1) ≤ 1`),
       and form the ripple carry chain of `s[:w_t] + (2^{w_t + 1} − C(p, t))`: `c_0 = 0`, `c_{j+1} = s_j ∨ c_j` if
       `k_j = 1` else `s_j ∧ c_j`, where `k_j` is bit `j` of `2^{w_t + 1} − C(p, t)`.
       - *Rule 3:* For `j ≥ r_t`, `c_{j+1}` feeds only `c_{w_t}`. Whenever `j ≥ r_t`, `P_t = ∅`, `k_j = 1`, bit
         `j` of `C(p, t)` is `0`, and `(C(p, t) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t)`, omit the OR gate (`c_{j+1} = c_j`)
         and set bit `j` in `M_skip`.
   - **Rule 5 (sound guard omission).**
     - Set `ι_t = c_{w_t}` (omitting `τ_t`) iff for every other reachable true state `t' ∈ dom(I) \ {t}` (explicitly
       including `t' = 0` whenever `0 ∈ dom(I)`), either:
       (a) `max_{x ∈ I_{t'} mod 2^{w_t}} (x & ¬M_skip) < C(p, t)`, or
       (b) `t = 1`, `t' ≥ 1`, and either `C(p, t') = 0` or (`C(p, t') ≤ C(p, 1)` and `w_{t'} ≥ w_1`).
       Otherwise set `ι_t = τ_t ∧ c_{w_t}`.
     - Record role outputs `b_2[p] = ι_2` (when `2 ∈ incs`) and `b_3[p] = ι_3` (when `3 ∈ incs`), set
       `v_{blk}[p] = ∨_{t ∈ T} ι_t`, and update each `t ∈ {1, 2, 3}` reachable at `p − 1` by
       `τ'_t = (τ_t ∧ ¬ι_t) ∨ ι_{t+1}` (no `τ_0` wire is built).
   - **Rules 1, 2, and 4 (carry-delta residual update).** Truncate `s` to `b_{p − 1} = ⌈log₂ max_{t ∈ T'} C(p, t)⌉`.
     - *Rule 1 (skip `t = 1`):* State `t = 1` transitions to `t* = 0`, which never reads `s` again; emit zero
       residual-update gates for `t = 1`.
     - *Rule 2 (no high-bit clearing):* For each `t ∈ {2, 3}` with a comparison above, update only bits
       `j < min(b_{p − 1}, w_t, r_t)`.
     - *Rule 4 (multi-step carry-delta / MSB observability folding):* Normally bit `j < r_t` updates as
       `s_j ← s_j ⊕ (ι_t ∧ (c_j ⊕ k_j))`. Rule 4b is eligible at `(p, t, j)` only when every `j_1 ∈ P_t` satisfies
       either `(j_1 ≥ r_t ∧ j < j_1)` (old shift dropped by the `r_t`-bit window) or `(j_1 = j ∧ k_j = 1)` (same
       bit `j` with `flip_j = 0`, preserving the single `+2^j` shift without stacking). When eligible, `c_j ≠ 0`,
       and `low = C(p, t) mod 2^j > 0`, let `s_min = (C(p, t) & ¬(2^j − 1)) + 2^j`. (Note for `j ≤ r_t − 2`,
       `s_min + 2^j < C(p, t) + 2^{r_t − 1} < C(p, t) + C(p, t − 1) = C(p + 1, t)`, so ONLY `j = r_t − 1` can
       satisfy `s_min + 2^j ≥ C(p + 1, t)`, structurally enforcing `|P_t| ≤ 1` for all `K ≥ 8`.) When
       `s_min + 2^j ≥ C(p + 1, t)`, `c_j = 0` occurs on `[C(p, t), C(p + 1, t))` only on
       `[s_min, min(C(p + 1, t) − 1, s_min + low − 1)]`, whose true residual `y = s − C(p, t)` lies in
       `[y_min, y_max]`. Require `y_max < 2^j` and verify the forced-take chain `(p − k, t − k)` for `k = 1, 2, …`
       (updating `y_min ← y_min − C(p − k, t − k)`, `y_max ← y_max − C(p − k, t − k)` after each step): if at every
       step `y_min ≥ C(p − k, t − k)` and `y_max < 2^j` until `t − k = 1` or `⌈log₂ C(p − k, t − k − 1)⌉ ≤ j`,
       replace `ι_t ∧ (c_j ⊕ k_j)` with `ι_t` when `k_j = 0` (`s_j ← s_j ⊕ ι_t`, 1 gate) and with `0` when
       `k_j = 1` (0 gates).

   **Whole-range simulation invariant and proof of correctness for all `K ≥ 8`.**
   For any valid rank `rk ∈ [0, C(K, 3))`, let `{b_1 < b_2 < b_3} ⊆ [K]` be the `rk`-th 3-subset in colex order,
   and at the start of step `p` let `(t*, r*)` be the exact mathematical greedy state (`t* = |{b_1, b_2, b_3} ∩ {0, …, p}| ∈ {0, 1, 2, 3}`,
   `r* = Σ_{u=1}^{t*} C(b_u, u) ∈ [0, C(p + 1, t*))`), and `s_{bus} = int(s[:b_p])`. We prove by downward induction
   on `p = K − 1, …, 0` that every valid input satisfies:
   - **(I1 — Exact state flags):** For every `t ∈ T` (`t ∈ {1, 2, 3}`), `τ_t = [t* = t]` strictly (and all `τ_t = 0`
     when `t* = 0`).
   - **(I2 — Residual and pending shift):** If `t* ≥ 1`, then `s_{bus} mod 2^{w_{t*}} = r* + δ`, where either
     `δ = 0`, or `δ = 2^j` with `j ∈ P_{t*}`, `j < w_{t*}`, and `(p, t*, r*, j)` satisfies the forced-take chain
     contract (`C(p − k, t* − k) ≤ r*_k < 2^j` until `t* − k = 1` or `r_{t* − k} ≤ j`).
   - **(I3 — Sound true-state bus inclusion):** `t* ∈ dom(I)` and `s_{bus} ∈ I_{t*}` (indexed by the *true* state `t*`).

   *Proof of induction.*
   - *Base (`p = K − 1`):* `t* = 3`, `r* = rk ∈ [0, C(K, 3))`, `τ_3 = 1`, `s_{bus} = rk ∈ I_3 = {[0, C(K, 3) − 1]}`,
     `δ = 0`, `P_3 = ∅`. Thus (I1)–(I3) hold.
   - *Step `p` comparisons:* If `t* ≥ 1`, `c_{w_{t*}} = [r* ≥ C(p, t*)]`:
     - When `δ = 0`, `r* < C(p + 1, t*)`; for every Rule-3 skipped bit `j ≥ r_{t*}`, the condition
       `(C(p, t*) & ¬(2^{j+1} − 1)) | 2^j ≥ C(p + 1, t*)` ensures that whenever `r*` matches the high prefix of
       `C(p, t*)` above bit `j`, bit `j` of `r*` MUST be `0`, so omitting `s_j ∨ c_j` (`c_{j+1} = c_j`) leaves
       `c_{w_{t*}} = [r* ≥ C(p, t*)]` exact!
     - When `δ = 2^j` (`P_{t*} ≠ ∅`), Rule 3 is disabled (`M_skip = 0`) and (I2) guarantees `C(p, t*) ≤ r* < 2^j`,
       so `s_{lo} = r* + 2^j ≥ r* ≥ C(p, t*)` (giving `c_{w_{t*}} = 1`) and `s_{lo}` agrees with `r*` on all bits
       `< j` (giving identical carries `c_0, …, c_{j − 1}` and identical low-`j` difference bits).
   - *Step `p` guard omission:* For every active `t ≠ t*`, (I3) ensures `s_{bus} ∈ I_{t*}`.
     - Under clause (a), `s_{bus} mod 2^{w_t} ∈ I_{t*} mod 2^{w_t}` has masked value
       `(s_{bus} mod 2^{w_t}) & ¬M_skip < C(p, t)`. Since omitting the OR gates on bits in `M_skip` computes the
       same carry-out as zeroing those bits of `s`, `c_{w_t} = 0` and hence `ι_t = 0 = τ_t ∧ c_{w_t}`.
     - Under clause (b) (`t = 1`, `t* ≥ 1`), whenever `c_{w_1} = 1` we have
       `s_{bus} mod 2^{w_{t*}} ≥ s_{bus} mod 2^{w_1} ≥ C(p, 1) ≥ C(p, t*)`, so `ι_{t*} = 1` already sets
       `v_{blk}[p] = 1`; `t = 1` does not modify `s` (Rule 1), no `τ_0` wire exists, and `stay_1 = τ_1 ∧ ¬ι_1 = 0`
       because `τ_1 = 0` by (I1) (since `t* ≠ 1`).
     Therefore, `v_{blk}[p] = [t* ≥ 1 ∧ r* ≥ C(p, t*)] = [p ∈ {b_1, b_2, b_3}]`, AND for every `t ∈ {2, 3}`,
     `ι_t = [t* = t ∧ r* ≥ C(p, t)]` is exact — so `b_2[p] = [p = b_2]` and `b_3[p] = [p = b_3]` are exact!
   - *Preservation to `p − 1`:*
     - *(I1):* Exactness of `ι_2, ι_3` immediately gives `τ'_t = [t*' = t]` for `t ∈ {2, 3}`. For `t = 1`, when
       `t* = 1`, `ι_1 = [r* ≥ C(p, 1)]` so `τ_1 ∧ ¬ι_1 = [t* = 1 ∧ r* < C(p, 1)]`; when `t* ≠ 1`, `τ_1 = 0` by (I1)
       so `τ_1 ∧ ¬ι_1 = 0` regardless of clause (b). Combined with exact `ι_2`, this preserves `τ'_1 = [t*' = 1]` strictly.
     - *(I2) and forced-take chain preservation:* Only `ι_{t*}` (when `t* ∈ {2, 3}`) can fire among `t ≥ 2`, so `s`
       is unchanged on `t* ≤ 1` or on non-takes (`r* < C(p, t*)`, which by (I2) forces `δ = 0`). When `t* ∈ {2, 3}`
       takes `p`, bits `j < r_{t*}` receive `((r* + δ) − C(p, t*)) mod 2^{r_{t*}}` plus `+2^j` if Rule 4b folds bit
       `j` on `c_j = 0`. Whenever Rule 4b fires at `(p, t*, j)`, the eligibility guard guarantees `|P_{t*}| ≤ 1`
       and either `P_{t*} = ∅` or the prior shift `j_1` either drops (`j_1 ≥ r_{t*} ∧ j < j_1`) or shares `j_1 = j`
       with `k_j = 1` (no stacking). On the single block `[s_min, min(C(p + 1, t*) − 1, s_min + low − 1)]` where
       `c_j = 0`, `_check_multistep_r4b` verifies `C(p − k, t* − k) ≤ lo_k ≤ hi_k < 2^j` at every step until
       `t* − k = 1` or `r_{t* − k} ≤ j`, preserving every downstream comparison and all bits `< j` until bit `j` is
       dropped. Any shift bit `≥ r_{t*}` is dropped by the `r_{t*}`-bit window; any shift bit `< r_{t*}` is recorded
       in `P'_{t* − 1}`.
     - *(I3) and pre-hull soundness of `_sub_top` / `_shift_blk`:* Each true transition into `t*'` is soundly
       mapped into `I'_{t*'}`: `t* = 0` stays or receives `t* = 1` taking `p` (`s_{bus} mod 2^{w_1} = p`); `t* = t`
       staying has `δ = 0` and `s_{bus} mod 2^{w_t} < C(p, t)`; `t* = t + 1` taking `p` has
       `s_{bus} mod 2^{w_{t+1}} ∈ [C(p, t + 1), hi_cap]` (`hi_cap = C(p + 1, t + 1) − 1` when `P_{t+1} = ∅`, and
       `2^{w_{t+1}} − 1` when `P_{t+1} ≠ ∅`). `_sub_top` clamps each `w_{t+1}`-bit block `[lo, hi]` to
       `[max(lo, C(p, t + 1)), min(hi, hi_cap)]` and splits across `r_{t+1}`-bit sub-blocks (`step_r = 2^{r_{t+1}}`).
       On each sub-block `[rlo, rhi]`, `_shift_blk` maps `x ↦ (x − C(p, t + 1)) mod 2^{r_{t+1}}` (emitting the full
       sub-block `[0, 2^{r_{t+1}} − 1]` on wrap-around, or exact `[ylo, yhi]` otherwise) and unions the shifted
       image `[ylo + 2^{sj}, yhi + 2^{sj}]` (clamped to `step_r − 1`) for every `sj ∈ shifts_in` (both newly folded
       and inherited shifts `< r_{t+1}`). Because high bits `≥ r_{t+1}` of `s_{bus}` are unmodified (Rule 2),
       adding `off + off_r` preserves the exact high prefix, so every reachable post-transition bus value `s'_{bus}`
       lies in the pre-hull interval union and hence in the monotone enclosing hulls of `split_blocks_c` /
       `merge_iv_c`, and step `p − 1` reduces mod `2^{b_{p − 1}}`. ∎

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
   - `build_3d_tile_preprocess(2, 2, 2)` (**full-wire** ODC over all `2^8 = 256` databases): **0 removable gates**
     (`18` gates), and `(3, 2, 2)` (`47` gates across all `4,096` databases): **0 duplicate/complementary gates**.
   - `build_reconstruct(4, 1)` (**full-wire** ODC): **0 removable gates** (`11` gates).
   - `Answer_j` has **0 address gates** and only minimal XOR trees summing disjoint database-dependent tiles (`0`
     removable gates and `0` complementary binary-gate pairs).
   - `costs.small_case_test()` verifies all `12` cases of `SMALL_K` (`8..18, 34`), strict invariants (I1)–(I3),
     `14/14` branch coverage, `280/280` source-line coverage, exact joint 3D-tile preprocessing on
     `(2,2,2), (3,2,2), (3,3,2), (3,3,3)`, exact headline `build_query(34, 11)`, and end-to-end PIR simulation
     across all three regions (`HH`, `HL/LH`, `LL`) on `(K = 8, L = 4, M = 1, b = 2)` and
     `(K = 8, L = 8, M = 2, b = 3, q_1 = 2, q_0 = 1)` (`225,647` checks in ~2 s).
4. **No static duplicate reads:** All `R_j = C(K, 2)·T_1^2·m_{blk}` read nodes address disjoint block ranges on every execution.
5. **No error-only subcircuits:** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline score at `n = 10^{14}`

`costs.py` declares 8 native points at `K = 34, t = 11` (`L = 2048`), `d = 1` (`M = 2`), `m_{blk} = 4`, all sharing
`n0 = 102,804,337,197,056 ≥ 10^{14}`, `C = 208,896`, and `L = 629,177` (`G_Q = 211,384, G_R = 417,793`), tracing
the smooth storage-vs-work Pareto frontier from `S = 12.3n` to `S = 988.9n`:

| ID | `(b, q_1, q_0)` | `W` | `S` | `P` | `W·C` | `W·L` |
|---|---|---:|---:|---:|---:|---:|
| `K34t11d1b2q1024` | `(2, 1024, 0)` | `154.21T` | `12.34n` | `14.65n` | `3.221 × 10^{19}` | `9.702 × 10^{19}` |
| `K34t11d1b3q682` | `(3, 682, 1)` | `68.60T` | `21.92n` | `31.51n` | `1.433 × 10^{19}` | `4.316 × 10^{19}` |
| `K34t11d1b4q512` | `(4, 512, 0)` | `38.55T` | `49.35n` | `81.15n` | `8.053 × 10^{18}` | `2.426 × 10^{19}` |
| `K34t11d1b5q408` | `(5, 408, 2)` | `24.72T` | `125.96n` | `225.05n` | `5.164 × 10^{18}` | `1.555 × 10^{19}` |
| `K34t11d1b6q338` | `(6, 338, 4)` | `17.20T` | `348.17n` | `653.23n` | `3.593 × 10^{18}` | `1.082 × 10^{19}` |
| `K34t11d1b7q110` | `(7, 110, 213)` | `15.34T` | `564.69n` | `1075.04n` | `3.205 × 10^{18}` | `9.653 × 10^{18}` |
| `K34t11d1b7q200` | `(7, 200, 108)` | `13.95T` | `777.25n` | `1491.34n` | `2.914 × 10^{18}` | `8.778 × 10^{18}` |
| **`K34t11d1b7q278`** | **`(7, 278, 17)`** | **`12.80T`** | **`988.88n`** | **`1907.13n`** | **`2.673 × 10^{18}`** | **`8.052 × 10^{18}`** |

**Exact headline scores (`pad` of `K34t11d1b7q278` at `n = 10^{14}`):**
- **`W = 12,798,138,638,336`** (`39.26×` lower than `BT3` `502.4T`)
- **`S = 98,887,632,502,652,928`** (`988.88n ≤ 1000n`)
- **`C = 208,896`** (`C_q = 69,632, C_a = 139,264`)
- **`L = 629,177`** (`G_Q = 211,384, G_R = 417,793`)
- **`P = 190,712,607,819,300,864`** (`G_P = 91,824,975,316,647,936`, zero duplicate gates!)
- **`W·C = 2,673,479,968,993,837,056`** (**31.95×** below `BT3` `8.541 × 10^{19}`)
- **`W·L = 8,052,294,473,953,230,972`** (**32.77×** below `BT3` `2.639 × 10^{20}`).

## 7. Relation to published work

- **Source.** Block-triangular homogeneous degree-3 two-server PIR (`bt3-onthefly-derivatives`) was established in
  our validated submission `1f7bf75` (building on 2-server degree-3 derivative PIR, Woodruff–Yekhanin / CGKS),
  and the Four-Russians precomputed-table paradigm builds on our validated `fr-b-cgks` submission (`0125937`).
- **What is new here.** Applying **2D-tile Four-Russians bilinear pair-contraction precomputation** with **joint
  3D-tile shared-axis preprocessing** (`G_P = 3·C(K, 3)·L·M·E_1^{nz}·(E_1^{nz} − L)`, zero duplicate gates) to
  every unordered chunk pair `{a, b_{ch}} ⊂ [K]` of `BT3`, packing all `(K − 2)·L·M` target derivative bits into
  `m_{blk} = 2^s` exact 4 KiB blocks, and laying out mixed-size `(b, b − 1)` tiles across three gap-free
  power-of-two regions (`HH`, `HL/LH`, `LL`) eliminates 100% of server address-generation gates (`G_A = U − M·m`
  pure XORs) and reduces server work `W` by `39.26×` relative to on-the-fly `BT3`, breaking the global `W·C` and
  `W·L` product records by **31.95×** and **32.77×**, respectively.
