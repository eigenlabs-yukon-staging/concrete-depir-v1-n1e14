# Zero-address-gate 2D-tile Four-Russians cyclic regular 3-hypergraph degree-3 PIR (`reg3-fr2d-bt3-4KiB`)

> Written against `rules.md` revision 6.4, sections 2 to 8. Replacing the complete 3-hypergraph `K_K^{(3)}`
> (`M = 2` copies in `2a47496`) with an explicit **cyclic `QR_p` regular 3-uniform hypergraph `H_p`** on
> `K = p + 1` vertices (`ℤ_p ∪ {∞}`, `p ∈ {11, 23}`) whose every pair has power-of-two co-degree `d_2 = p − 7 ∈ {4, 16}`
> and whose `E = p·Q_p` triples partition into a power-of-two number `Q_p = (p + 1)(p − 7) / 6 ∈ {8, 64}` of
> cyclic shifts of size `p` achieves **exact single-copy (`M = 1`) 4 KiB block alignment** (`d_2·L = m_{blk}·w`
> with `m_{blk} = 2^s`) while eliminating combinatorial unranking completely. Combined with our gap-free
> hierarchical power-of-two 2D-tile Four-Russians layout (`0` server address gates, `0` masking gates), joint
> 3D-tile shared-axis preprocessing (`0` duplicate gates), and a 2D-factored gated one-hot query decoder (`0`
> removable ODC gates), headline point **`p23t12b7q574`** (`p = 23`, `K = 24`, `d_2 = 16`, `L = 4096`, `m_{blk} = 2`,
> `b = 7`, `q_1 = 574`, `q_0 = 13`, `n0 = 101,155,069,755,392`) at `n = 10^{14}` achieves:
> - **`W = 12,465,083,940,864`** (`12.465T` — **−2.60%** vs. `2a47496`),
> - **`S = 99,865,021,567,205,376`** (`998.65n ≤ 1000n`),
> - **`C = 196,608`** (`98,304 + 98,304` — **−5.88%** vs. `2a47496`),
> - **`L = 500,289`** (`G_Q = 205,378`, `G_R = 294,911` — **−20.49%** vs. `2a47496`),
> - **`P = 192,696,853,839,740,928`** (`1,926.97n`),
> setting **new global records on both `W·C = 2.4507 × 10^{18}` (−8.33% vs. `2a47496`, 34.85× vs. `BT3`) and
> `W·L = 6.2361 × 10^{18}` (−22.55% vs. `2a47496`, 42.32× vs. `BT3`)**. Every cost below is exact; `costs.py`
> evaluates the cost theorem (§5) and lists 6 native points spanning `b = 2, …, 7` at `n = 10^{14}` (§6).

Notation. `w = 32768 = 2^{15}` (one 4 KiB block). `C(a, b)` is a binomial coefficient. `[N] = {0, …, N − 1}`.
All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `p ∈ {11, 23}` (so `K = p + 1 ∈ {12, 24}`, `d_2 = p − 7 ∈ {4, 16}`, `Q_p = (p + 1)(p − 7) / 6 ∈ {8, 64}`,
`E = p·Q_p ∈ {88, 1472}`, and `deg_1 = p·(p − 7) / 2 ∈ {22, 184}`), and let `t ≥ 4`, `b ≥ 2`, `q_1 ≥ 1`, `q_0 ≥ 0`
be integers satisfying `(b > 2 ∨ q_0 = 0)`, `q_1·b + q_0·(b − 1) = L = 2^t`, and `d_2·L = m_{blk}·w` with
`m_{blk} = 2^s` (`s ≥ 0`, `w = 32768`). Put `t_{lo} = ⌊t / 2⌋ ≥ 2`, `t_{hi} = t − t_{lo} ≥ 2`, `m = K·L`,
`T_1 = q_1 + q_0`, `E_1 = q_1·2^b + q_0·2^{b − 1}`, `E_{1, nz} = q_1·(2^b − 1) + q_0·(2^{b − 1} − 1)`, and
`n0 = E·L^3`. There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness (`ε_c = 0`)
and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `3·E·L·E_1^2 = C(K, 2)·E_1^2·d_2·L` |
| `R_j` (read nodes) | `C(K, 2)·T_1^2·m_{blk}` |
| `B_j` (distinct blocks read) | `C(K, 2)·T_1^2·m_{blk}` |
| `U_j` (distinct stored bits used) | `w·R_j = 3·E·L·T_1^2` |
| `G_A,j` (answer gates) | `U_j − m = 3·E·L·T_1^2 − K·L` |
| `G_P,j` (preprocessing gates) | `3·E·L·E_{1, nz}·(E_{1, nz} − L)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `m` |

and, for the client,

    G_Q = U_H(p) + (4·p + 2)·t + K·(2·L + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6),
    G_R = 3·m − 1,

where `U_H(p)` is the exact gate count of the explicit orbit-to-vertex circuit `build_hp_orbit_vertex_into(p)` of
§4.3 (`U_H(11) = 233`, `U_H(23) = 1,642`). Hence the scored costs are

    W = 6·E·L·T_1^2 − m,      S = 3·E·L·E_1^2,      C = 2·m,
    L_{cli} = U_H(p) + (4·p + 2)·t + K·(5·L + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6) − 1,
    P = 3·E·L·(E_1^2 + E_{1, nz}·(E_{1, nz} − L)),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

### 1.1 Explicit cyclic `QR_p` regular 3-uniform hypergraph `H_p`

Let `p ∈ {11, 23}` (prime `p ≡ 3 (mod 4)`, `p ≥ 11`), vertex set `V = ℤ_p ∪ {∞}` identified with `[p + 1]`
(`∞ ↔ p`), and let `QR_p = {x^2 mod p : x ∈ ℤ_p^*}` (size `(p − 1) / 2`, with `−1 ∉ QR_p`). Because `3 ∤ p`,
translation `x ↦ x + 1 (mod p)` partitions all `C(p, 3)` triples of `ℤ_p` into `(p − 1)(p − 2) / 6` cyclic orbits
of exact size `p`, each represented canonically by its lexicographically smallest translate `(0, b_o, c_o)` with
`0 < b_o < c_o < p`. It likewise partitions all `C(p, 2)` triples containing `∞` into `(p − 1) / 2` cyclic orbits
`O_∞(d) = {{s, (s + d) mod p, ∞} : s ∈ ℤ_p}` of size `p` (`d ∈ {1, …, (p − 1) / 2}`).

**Lemma 1 (Regularity of `H_p`).** Let `SO_1 = {canon(0, q, 3q) : q ∈ QR_p}` and
`SO_2 = {canon(0, q, 2q) : q ∈ QR_p}` (arithmetic mod `p`), and define `H_p` as the complement in `C(V, 3)` of
the union of `(SO_1 ∪ SO_2) \ {canon(0, 1, 3)}` and `{O_∞(1), O_∞(2), O_∞(3)}`. Then:
1. `H_p` consists of `Q_p = (p + 1)(p − 7) / 6` disjoint cyclic orbits of size `p` (`Q_{11} = 8 = 2^3`,
   `Q_{23} = 64 = 2^6`), giving `E = p·Q_p` distinct triples (`E = 88` for `p = 11`, `E = 1,472` for `p = 23`).
2. Every unordered pair `{a, b} ⊆ V` lies in **exactly `d_2 = p − 7`** triples of `H_p` (`d_2 = 4` for `p = 11`,
   `d_2 = 16` for `p = 23`), and every vertex `v ∈ V` lies in **exactly `deg_1 = p·(p − 7) / 2`** triples.

*Proof.* Since `p ≥ 11`, `(0, 1, 2)` has cyclic difference multiset `{1, 1, 2}` (isosceles) whereas `(0, 1, 3)` has
cyclic difference multiset `{1, 2, 3}` (scalene), so `SO_1` and `SO_2` are disjoint; moreover, multiplying
`{1, 1, 2}` or `{1, 2, 3}` by `q ∈ QR_p` fixes the difference multiset only for `q = 1` (as `−1 ∉ QR_p` and
`p ≠ 7`), so `|SO_1| = |SO_2| = (p − 1) / 2`. As `q` ranges over `QR_p`, every cyclic difference `d ∈ {1, …, (p − 1) / 2}`
appears `3` times in `SO_1` and `3` times in `SO_2`, hence `6` times in `SO_1 ∪ SO_2`. Deleting `canon(0, 1, 3)`
reduces the multiplicity of differences `{1, 2, 3}` to `5` while keeping `{4, …, (p − 1) / 2}` at `6`. Adding
`O_∞(1), O_∞(2), O_∞(3)` covers every pair `{∞, x}` exactly `2·3 = 6` times and adds `+1` to each of the
differences `{1, 2, 3}`, so the excluded set is a simple `2-(p + 1, 3, 6)` design! Taking its complement in
`C(V, 3)` (where every pair has co-degree `p − 1`) yields a simple `2-(p + 1, 3, p − 7)` design with
`Q_p = (p − 1)(p − 2)/6 − (p − 2) + (p − 1)/2 − 3 = (p + 1)(p − 7) / 6` cyclic orbits of size `p`. Double-counting
gives `deg_1 = K_other·d_2 / 2 = p·(p − 7) / 2` for every vertex. (Also exhaustively verified by `costs.py` for
both `p = 11` and `p = 23`.) ∎

Order the `Q_p` orbit representatives as `orbs = keep_zp + keep_inf`, where each `orbs[orb] = (0, b_o, c_o)`
(`c_o = p` for `∞`-orbits). For `s ∈ [p]` and `orb ∈ [Q_p]`, define the ordered triple
`tr(s, orb) = (v_0, v_1, v_2)` with `v_0 = s`, `v_1 = (s + b_o) mod p`, and `v_2 = p` if `c_o = p` else
`(s + c_o) mod p`. Note that `v_0, v_1, v_2` are always pairwise distinct.

### 1.2 Index, polynomial, storage, query, answer, and reconstruction

**Index.** Because `L = 2^t` and `Q_p = 2^{q_{bits}}` (`q_{bits} = 3` for `p = 11`, `6` for `p = 23`), the
database size is `n0 = p·2^{q_{bits} + 3t}` and the binary index `i ∈ [n0]` (`ℓ = 3t + q_{bits} + ⌈log₂ p⌉`
wires, LSB first) splits by **pure wiring** (`0` gates) into:
- `x_0 = i[0 .. t − 1] ∈ [L]`, `x_1 = i[t .. 2t − 1] ∈ [L]`, `x_2 = i[2t .. 3t − 1] ∈ [L]`,
- `orb = i[3t .. 3t + q_{bits} − 1] ∈ [Q_p]`,
- `s = i[3t + q_{bits} .. ℓ − 1] ∈ [p]`.

Identify database bit `x_i` with `X_{s, orb}[x_0, x_1, x_2]`, defining the homogeneous degree-3 polynomial

    F(q) = ⊕_{s ∈ [p]} ⊕_{orb ∈ [Q_p]} ⊕_{x_0, x_1, x_2 ∈ [L]} X_{s, orb}[x_0, x_1, x_2] · q_{v_0, x_0} · q_{v_1, x_1} · q_{v_2, x_2}

on `q ∈ ({0, 1}^L)^K` (`m = K·L` variables). For any unordered pair `a < b_v` in `[K]`, let
`N(a, b_v) = (c_0 < … < c_{d_2 − 1})` be its `d_2` neighbors in `H_p`. Partition `[L]` into `T_1 = q_1 + q_0`
contiguous slices: `q_1` slices of width `b` followed by `q_0` slices of width `b − 1` (`q_1·b + q_0·(b − 1) = L`).

**Stored structure (both servers identical, gap-free hierarchical power-of-two layout).** For every pair
`a < b_v` and every 2D tile `(i, j) ∈ [T_1]^2` of widths `(b_a, b_b) ∈ {b, b − 1}^2`, store `2^{b_a + b_b}`
contiguous `(d_2·L)`-bit records (`m_{blk} = d_2·L / w = 2^s` blocks per record): for `(u, v) ∈ [2^{b_a}] × [2^{b_b}]`,
record `Rec_{a, b_v, i, j}[u, v]` packs the `d_2` partial contractions (`L` bits for each `c ∈ N(a, b_v)`):

    Rec_{a, b_v, i, j}[u, v][pos(c)·L + w_c] = ⊕_{p_a : (u >> p_a) & 1} ⊕_{p_b : (v >> p_b) & 1} A_{\{a, b_v, c\}}[off_i + p_a, off_j + p_b, w_c],

where `A_{\{a, b_v, c\}}` is the `L × L × L` tensor of the unique triple `{a, b_v, c} ∈ H_p` oriented along
`(a, b_v, c)`. Whenever `u = 0` or `v = 0`, the empty sum is the constant zero record `0^{d_2 L}` (`0`
preprocessing gates). Lay out all `C(K, 2)·T_1^2` tile tables contiguously in decreasing power-of-two tile-size
order (**Region HH**: `2^{2b}·m_{blk}` blocks each; **Region HL/LH**: `2^{2b − 1}·m_{blk}` blocks each;
**Region LL**: `2^{2b − 2}·m_{blk}` blocks each). Because each region's total size is a multiple of every
tile size in that region and in every subsequent region, every tile base address `base(a, b_v, i, j)` is an
exact multiple of `2^{b_a + b_b}·m_{blk}` with **zero alignment gaps**, totaling
`C(K, 2)·E_1^2·m_{blk}` blocks (`S_j = C(K, 2)·E_1^2·d_2·L = 3·E·L·E_1^2` bits).

**Query.** Let `Δ = 1_{\{(v_0, x_0), (v_1, x_1), (v_2, x_2)\}} ∈ {0, 1}^m`. The client computes `Δ` via §4.3, draws
uniform `z ∈ {0, 1}^m` (`m` coins), sends `q_1 = z` to Server 1 and `q_2 = z ⊕ Δ` to Server 2, and retains `Δ`.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^m`. For each pair `a < b_v` and each tile `(i, j) ∈ [T_1]^2`
(slices `u ∈ {0, 1}^{b_a}` of `q_{j, a}` and `v ∈ {0, 1}^{b_b}` of `q_{j, b_v}`), Server `j` reads the `m_{blk}`
blocks of `Rec_{a, b_v, i, j}[u, v]` at exact block addresses `base(a, b_v, i, j) | (((u << b_b) | v) << s) | blk`
(`blk ∈ [m_{blk}]`, `0` address gates by pure bit-concatenation). For each output coordinate `(c, w_c) ∈ [K] × [L]`,
Server `j` XORs the `deg_1·T_1^2` read bits belonging to `(c, w_c)` across all `deg_1` pairs `{a, b_v}` with
`{a, b_v, c} ∈ H_p` and all `T_1^2` tiles `(i, j)`, outputting `a_j = ∇F(q_j)` (`m` bits).

**Reconstruction.** The client outputs `⊕_{pos=0}^{m − 1} (Δ_{pos} ∧ (a_{1, pos} ⊕ a_{2, pos}))`.

## 2. Correctness

Fix any database `X`, index `i` (naming `S = {(v_0, x_0), (v_1, x_1), (v_2, x_2)}`, `|S| = 3`), and mask `z ∈ {0, 1}^m`.
For every `(c, w_c) ∈ [K] × [L]`, partitioning `[L]` into the `T_1` disjoint slices gives
`⊕_{\{a, b_v\} : \{a, b_v, c\} ∈ H_p} ⊕_{i, j ∈ [T_1]} Rec_{a, b_v, i, j}[u_{a, i}, v_{b_v, j}][pos(c)·L + w_c] = ∂_{c, w_c} F(q_j)`
identically (holding both when `u = 0` or `v = 0`, where the stored zero record contributes `0`, and when `u, v ≠ 0`).
By the degree-3 derivative identity over F₂ (`⊕_{pos ∈ S} (∂_{pos} F(z) ⊕ ∂_{pos} F(z ⊕ 1_S)) = ⊕_{U ⊆ S} F(z ⊕ 1_U)`),
every degree-3 monomial of `F` other than `q_{v_0, x_0}·q_{v_1, x_1}·q_{v_2, x_2}` cancels identically, leaving
`X_{s, orb}[x_0, x_1, x_2] = x_i` on every execution (`ε_c = 0`, perfect).

## 3. Privacy

Server 1 sees `q_1 = z`, uniform on `{0, 1}^m` independent of `i`. Server 2 sees `q_2 = z ⊕ Δ`, also uniform on
`{0, 1}^m` for every fixed `Δ`. Both `DS_j` depend only on `X`. Statistical distance is `0` (`ε_p = 0`, perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing (joint 3D-tile shared-axis DAG, `0` duplicate gates): `G_P,j = 3·E·L·E_{1, nz}·(E_{1, nz} − L)`

Different triples `e ∈ H_p` hold disjoint database bits. For each triple `e = {a, b_v, c} ∈ H_p`, partition its
`L × L × L` tensor `A_e` into `T_1^3` disjoint 3D sub-tensors of sizes `(b_a, b_b, b_c) ∈ {b, b − 1}^3`. As in
validated `2a47496`, `build_3d_tile_preprocess(b_a, b_b, b_c)` computes all three pair tables `(P_{ab}, P_{ac}, P_{bc})`
simultaneously by computing each 1D axis subset-XOR table `R_1, R_2, R_3` **once** and sharing it across both
consuming pairs:
- `R_1`: `d_a·b_b·b_c` XORs (`d_x = 2^{b_x} − 1 − b_x`); `R_2`: `b_a·d_b·b_c` XORs; `R_3`: `b_a·b_b·d_c` XORs.
- 2D contractions (`|u| ≥ 2` and `|v| ≥ 2`): `P_{ab}` uses `d_a·d_b·b_c` XORs, `P_{ac}` uses `d_a·b_b·d_c` XORs,
  `P_{bc}` uses `b_a·d_b·d_c` XORs (`u = 0` or `v = 0` wire constant `ZERO`, `0` gates; weight-1 axes reuse `R_1, R_2, R_3`, `0` gates).
Summing over all `T_1^3` sub-tensors of one triple gives
`3·L^2·(E_{1, nz} − L) + 3·L·(E_{1, nz} − L)^2 = 3·L·E_{1, nz}·(E_{1, nz} − L)` gates (using `Σ_i b_i = L` and
`Σ_i d_i = E_{1, nz} − L`), and across all `E` disjoint triples yields exact `G_P,j = 3·E·L·E_{1, nz}·(E_{1, nz} − L)`.
Every gate computes a strictly distinct linear combination of database bits (`0` duplicate gates).

### 4.2 Answer: `G_A,j = 3·E·L·T_1^2 − K·L`, `R_j = B_j = C(K, 2)·T_1^2·m_{blk}`, `U_j = 3·E·L·T_1^2`

1. **Zero-gate reads:** Each of the `C(K, 2)·T_1^2` tiles has `m_{blk} = 2^s` read nodes with pure bit-concatenated
   addresses `base(a, b_v, i, j) | (((u << b_b) | v) << s) | blk` (`0` address gates). Distinct `(a, b_v, i, j, blk)`
   address disjoint block intervals, so `B_j = R_j = C(K, 2)·T_1^2·m_{blk}` and `U_j = w·R_j = C(K, 2)·T_1^2·d_2·L = 3·E·L·T_1^2`.
2. **Pure XOR accumulation:** Every vertex `c ∈ [K]` has exact degree `deg_1 = p·d_2 / 2` in `H_p`, so each of the
   `m = K·L` output coordinates `(c, w_c)` XORs `deg_1·T_1^2` read bits in `deg_1·T_1^2 − 1` two-input XOR gates.
   Total: `m·(deg_1·T_1^2 − 1) = 3·E·L·T_1^2 − m` pure XOR gates (`0` address gates, `0` masking gates, `0` NOT gates).

### 4.3 Query: `G_Q = U_H(p) + (4·p + 2)·t + K·(2·L + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6)`

1. **Orbit-to-vertex role decoder `build_hp_orbit_vertex_into(p)` (`U_H(p)` gates: `233` for `p = 11`, `1,642` for `p = 23`):**
   - Decode `s ∈ [p]` into `p` signed one-hot literals `s_{oh}[0 .. p − 1]` via `decode_onehot_msb_exact(c, s, p)` (`r_0[v] = s_{oh}[v]`).
   - Decode `orb ∈ [Q_p]` (`Q_p = 2^{q_{bits}}`) into `Q_p` signed one-hot literals `orb_{oh}[0 .. Q_p − 1]` via the power-of-two one-hot decoder (`2·Q_p − 4` gates).
   - Group `orb_{oh}` by `b_o` into `d_{1, oh}[d] = ∨_{orb : b_o = d} orb_{oh}[orb]` and by `c_o` into `d_{2, oh}[d] = ∨_{orb : c_o = d} orb_{oh}[orb]`.
   - For each `v ∈ [p]`, compute `r_1[v] = ∨_d (d_{1, oh}[d] ∧ s_{oh}[(v − d) mod p])`,
     `r_2[v] = ∨_{d < p} (d_{2, oh}[d] ∧ s_{oh}[(v − d) mod p])`, and `v_{blk}[v] = (r_0[v] ∨ r_1[v]) ∨ r_2[v]`.
   - For vertex `p` (`∞`), set `v_{blk}[p] = r_2[p] = d_{2, oh}[p]` (`0` extra gates).
   Exhaustive truth-table and full-wire ODC scans verified exactness and **0 removable gates** on **100% of all `88`
   inputs (`p = 11`) AND 100% of all `1,472` inputs (`p = 23`, the actual headline circuit!)**.

2. **Per-vertex offset selection (`(4·p + 2)·t` gates):**
   Precompute `u_{01} = x_0 ⊕ x_1` and `u_{02} = x_0 ⊕ x_2` (`2t` gates). For vertex `p` (`∞`), `sel_p = x_2`
   (`0` gates, since `∞` only ever holds role `2`). For each `v ∈ [p]`, since `r_0[v], r_1[v], r_2[v]` are mutually
   exclusive, `sel_v[j] = (x_0[j] ⊕ (r_1[v] ∧ u_{01}[j])) ⊕ (r_2[v] ∧ u_{02}[j])` (`4t` gates per vertex → `4·p·t`
   gates). Total: `(4·p + 2)·t` gates.

3. **2D-factored gated power-of-two one-hot decoding (`K·(L + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6)` gates):**
   With `t_{lo} = ⌊t / 2⌋ ≥ 2`, `t_{hi} = t − t_{lo} ≥ 2`, for each `v ∈ [K]`: decode `sel_v[0 .. t_{lo} − 1]`
   unconditionally (`2^{t_{lo} + 1} − 4` gates), decode `sel_v[t_{lo} .. t − 1]` gated by `v_{blk}[v]`
   (`2^{t_{hi} + 1} − 2` gates), and emit positive wires `Δ_{v, h·2^{t_{lo}} + l} = hi_v[h] ∧ lo_v[l]` (`L` gates).

4. **Query masking `q_2 = z ⊕ Δ` (`K·L` gates):** Exact total `G_Q = U_H(p) + (4·p + 2)·t + K·(2·L + 2^{t_{lo} + 1} + 2^{t_{hi} + 1} − 6)`.
   At headline `(p = 23, t = 12)`: `G_Q = 1,642 + 1,128 + 24·8,442 = 205,378` gates.

### 4.4 Reconstruction: `G_R = 3·m − 1`

Compute `Δ_{pos} ∧ (a_{1, pos} ⊕ a_{2, pos})` for each `pos ∈ [m]` and XOR all `m` terms: exact `3·m − 1` gates
(`294,911` at `K = 24, L = 4096`).

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules:
1. **No unused stored bits (§5 kind 1):** Every stored tile slot — including `(u = 0 ∨ v = 0)` zero records — is
   read on valid uniform queries and every read bit feeds an `Answer` XOR accumulator gate (`U_j = w·R_j`), with
   zero inter-tile alignment gaps.
2. **No ignored or duplicate message bits (§5 kind 2):** Every bit of `q_j` addresses tiles and every bit of `a_j`
   enters `Reconstruct`.
3. **No removable gates or reads (§5 kind 3, ODC-verified):** Using `checkers/odc_scan.py` (`full=True`) and a
   duplicate/complementary binary-gate check:
   - `build_3d_tile_preprocess(2, 2, 2)` (exhaustive `256` inputs): **0 removable gates, 0 duplicate/complementary binary gates, 0 NOT gates**.
   - `build_answer_xor(2, 2, 2)` (exhaustive `256` inputs) and `build_reconstruct(4)` (exhaustive `4,096` inputs): **0 removable gates, 0 comp/dup binary gates, 0 NOT gates**.
   - `build_hp_orbit_vertex_into` on BOTH `p = 11` (exhaustive `88` inputs) AND headline `p = 23` (exhaustive `1,472` inputs): **0 removable gates, 0 comp/dup binary gates, 0 NOT gates**.
   - Complete `build_query(11, 4)` (`3,520` valid vectors covering all `88` `(orb, s)`): **0 removable gates, 0 comp/dup binary gates, 0 NOT gates**.
   - `costs.py` `small_case_test()` (`7,852` checks) verifies `H_p` regularity on `p ∈ {11, 23}`, exhaustive
     orbit-to-vertex truth tables, exact `G_Q` up to headline `(23, 12)`, joint 3D-tile preprocessing, hierarchical
     alignment, and full end-to-end two-server PIR simulation on `(p = 11, t = 4, b = 3, q_1 = 4, q_0 = 2)`.
4. **No static duplicate reads (§5 kind 4):** Distinct `(a, b_v, i, j, blk)` address disjoint block ranges.
5. **No error-only subcircuits (§5 kind 5):** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline point at `n = 10^{14}`

`costs.py` declares 6 native points at `n = 10^{14}` (`p = 23`, `t = 12`, `L = 4096`, `m_{blk} = 2`, `C = 196,608`,
`L_{cli} = 500,289`, `n0 = 101,155,069,755,392`) sweeping `b = 2, …, 7`:

| Point ID | `(b, q_1, q_0)` | `W` | `S / n` | `P / n` | `W · C` | `W · L` |
|---|---|---:|---:|---:|---:|---:|
| `p23t12b2q2048` | `(2, 2048, 0)` | `151.733T` | `12.14n` | `14.41n` | `2.983e19` | `7.591e19` |
| `p23t12b3q1364` | `(3, 1364, 2)` | `67.503T` | `21.57n` | `31.00n` | `1.327e19` | `3.377e19` |
| `p23t12b4q1024` | `(4, 1024, 0)` | `37.933T` | `48.55n` | `79.85n` | `7.458e18` | `1.898e19` |
| `p23t12b5q816` | `(5, 816, 4)` | `24.325T` | `123.94n` | `221.44n` | `4.782e18` | `1.217e19` |
| `p23t12b6q681` | `(6, 681, 2)` | `16.876T` | `344.60n` | `646.67n` | `3.318e18` | `8.443e18` |
| **`p23t12b7q574`** | **`(7, 574, 13)`** | **`12.465T`** | **`998.65n`** | **`1926.97n`** | **`2.451e18`** | **`6.236e18`** |

Headline point **`p23t12b7q574`** (padded to `10^{14}`):
- **`W = 12,465,083,940,864`**, **`S = 99,865,021,567,205,376`**, **`C = 196,608`**, **`L = 500,289`**,
  **`P = 192,696,853,839,740,928`**.

## 7. Relation to published work

- **Source.** Degree-3 multilinear PIR (`O(n^{1/3})` communication) is Woodruff–Yekhanin (2005); 2D-tile
  Four-Russians contraction with gap-free hierarchical power-of-two layout and joint 3D-tile shared-axis
  preprocessing was introduced in our validated `2a47496` (`fr2d-bt3-4KiB`).
- **What is new here.** (1) Constructing an explicit cyclic `QR_p` `2-(p + 1, 3, p − 7)` regular 3-uniform
  hypergraph `H_p` (`p ∈ {11, 23}`) whose pair co-degree `d_2 = p − 7` and orbit count `Q_p = (p + 1)(p − 7) / 6`
  are both powers of two, enabling single-copy (`M = 1`) exact 4 KiB block alignment (`m_{blk} = 2`) with zero
  combinatorial unranking (`U_H(23) = 1,642` gates, exhaustively 0-ODC verified on all `1,472` inputs); and (2)
  combining this with the 2D-factored gated one-hot query decoder (`G_Q = 205,378`, `G_R = 294,911`), cutting
  `W·C` by a further **−8.33%** and `W·L` by a further **−22.55%** below `2a47496`.
