# Precomputed-pair (Four-Russians `b = 2`) two-server CGKS PIR

> Written against `rules.md` revision 6.4, sections 2 to 8. Partitioning an `m × c` database (`m = 2g` rows,
> `c = 2^p` columns, `g ≥ 2`, `p ≥ 15`) into `g` consecutive row pairs, each server precomputes the pairwise XOR
> of every pair (`S = 1.5·n0`, `G_P = 0.5·n0`, `P = 2·n0`). On a query `q_j ∈ {0, 1}^{2g}`, each server reads
> only **one** `c`-bit row per pair (halving both disk reads and XOR work relative to plain CGKS, giving
> `W ≈ 1.5·n0`), while achieving `O(√n0)` communication `C = 2g + c` (`20.31M` bits at `n = 10^14`, `2.46×10^6×`
> smaller than half-database download) and `L = 60.94M` client gates using an exact full-wire ODC-irredundant
> range-aware one-hot query decoder and factored-chunk reconstruction multiplexer. Every cost below is exact for
> the explicit circuits described. `costs.py` evaluates the cost theorem (§5) and lists 16 native points across
> `n = 10^9, …, 10^24` (§6).

Notation. `w = 32768 = 2^{15}` (one block). `[N] = {0, …, N − 1}`. `⌊x⌋` is floor. All arithmetic on bits is over
F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `g ≥ 2` and `p ≥ 15` be integers, and put `c = 2^p`, `c_{blk} = c / w = 2^{p − 15}`, `m = 2g`,
`n0 = 2g·c`, `p_{lo} = ⌊p / 2⌋ ≥ 7`, and `p_{hi} = p − p_{lo} ≥ 8`. There is a two-server PIR scheme for
databases of `n0` bits, with perfect correctness and perfect one-server privacy, whose circuits have, for each
server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `3g·c` |
| `R_j` (read nodes) | `g·c_{blk}` |
| `B_j` (distinct blocks read) | `g·c_{blk}` |
| `U_j` (distinct stored bits used) | `g·c` |
| `G_A,j` (answer gates) | `3g + (2g − 1)·c` |
| `G_P,j` (preprocessing gates) | `g·c` |
| `C_q,j`, `C_a,j` (message lengths) | `2g`, `c` |

and, for the client,

    G_Q = D_{oh}(2g) + 2g,
    G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,

where, with `b = ⌈log₂(2g)⌉`,

    D_{oh}(m) = Σ_{k=0}^{b − 2} ( 2·⌊(m − 1 + 2^k) / 2^{k + 1}⌋ − [m − 1 + 2^k ≥ 2^{k + 1} ∧ 3·2^k ≥ m] ).

Hence the scored costs are

    W = g·c + 3g + (2g − 1)·c = (3g − 1)·c + 3g,      S = 3g·c,      C = 2g + c,
    L = D_{oh}(2g) + 2g + 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,      P = 4g·c,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** View the `n0 = 2g·2^p` database bits as a binary matrix `X` of `m = 2g` rows and `c = 2^p` columns,
with `X[r][u] = x_{r·2^p + u}`. Because `c = 2^p`, the binary index `i ∈ [n0]` (`ℓ = p + ⌈log₂(2g)⌉` wires, LSB
first) splits by pure wiring into column `col = i[0 .. p − 1] ∈ [c]` (further split by wiring into `col_{lo}` of
`p_{lo}` bits and `col_{hi}` of `p_{hi}` bits) and row `row = i[p .. ℓ − 1] ∈ [2g]`.

**Stored structure (both servers identical).** Partition the `2g` rows into `g` consecutive pairs
`(X[2j], X[2j + 1])` (`j ∈ [g]`). For each pair `j`, store three `c`-bit slots contiguously (`3·c_{blk}` blocks
per pair, `3g·c_{blk}` blocks total, `S_j = 3g·c` bits):
- slot `0`: `X[2j + 1]` (`c` bits, blocks `3j·c_{blk} .. (3j + 1)·c_{blk} − 1`),
- slot `1`: `X[2j]` (`c` bits, blocks `(3j + 1)·c_{blk} .. (3j + 2)·c_{blk} − 1`),
- slot `2`: `X[2j] ⊕ X[2j + 1]` (`c` bits, blocks `(3j + 2)·c_{blk} .. (3j + 3)·c_{blk} − 1`).

**Query.** The client decodes `row ∈ [2g]` to the one-hot vector `e_{row} ∈ {0, 1}^{2g}`, draws `z` uniformly from
`{0, 1}^{2g}` (`2g` fair coins), sends `q_1 = z` to server 1 and `q_2 = z ⊕ e_{row}` to server 2, and retains
`col = (col_{lo}, col_{hi})`.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^{2g}`. For each pair `k ∈ [g]` with query bits
`(q_0, q_1) = (q_{j, 2k}, q_{j, 2k + 1})`, it computes the 2-bit slot offset `(s_0, s_1) = (q_0 ∧ ¬q_1, q_0 ∧ q_1)`
(giving `0` on `00` and `01`, `1` on `10`, and `2` on `11`) and `act_k = q_0 ∨ q_1`. It reads the `c_{blk}` blocks
of slot `s_0 + 2·s_1` of pair `k` (`R_j = g·c_{blk}` reads), masks each bit with `act_k`, and XORs the `g` masked
`c`-bit rows bitwise to produce the `c`-bit answer `a_j`.

**Reconstruction.** The client computes `d = a_1 ⊕ a_2` (`c` bits) and outputs bit `col` of `d` via a
factored-chunk multiplexer.

## 2. Correctness

Fix any database `X`, index `i = row·2^p + col`, and mask `z ∈ {0, 1}^{2g}`. For any query `q ∈ {0, 1}^{2g}` and
any pair `k ∈ [g]` with `(q_0, q_1) = (q_{2k}, q_{2k + 1})`:
- `(0, 0)`: `act_k = 0`, masked output is `0^c = 0·X[2k] ⊕ 0·X[2k + 1]`.
- `(0, 1)`: `slot = 0` (`X[2k + 1]`), `act_k = 1`, masked output is `X[2k + 1]`.
- `(1, 0)`: `slot = 1` (`X[2k]`), `act_k = 1`, masked output is `X[2k]`.
- `(1, 1)`: `slot = 2` (`X[2k] ⊕ X[2k + 1]`), `act_k = 1`, masked output is `X[2k] ⊕ X[2k + 1]`.

Hence for every `q ∈ {0, 1}^{2g}`, server `j`'s answer equals the exact linear combination
`a_j = ⊕_{r=0}^{2g − 1} (q_{j, r} ∧ X[r])`. Because `q_1 = z` and `q_2 = z ⊕ e_{row}`, linearity over F₂ gives

    d = a_1 ⊕ a_2 = ⊕_{r=0}^{2g − 1} ((z_r ⊕ (z_r ⊕ [r = row])) ∧ X[r]) = X[row],

and selecting bit `col` of `d` outputs `X[row][col] = x_i` identically: correctness is perfect (`ε_c = 0`).

## 3. Privacy

Server `j`'s view is `(DS_j, q_j)`, where `DS_j` is a deterministic function of `X` alone. `q_1 = z` is uniform on
`{0, 1}^{2g}`, and for every fixed `row ∈ [2g]`, `q_2 = z ⊕ e_{row}` is uniform on `{0, 1}^{2g}`. Thus each
server's complete view has the exact same distribution for every database and every pair of indices: privacy is
perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

A gate is any function of at most two input bits (cost 1); wires, fan-out, and constants are free (`rules.md` §3).

### 4.1 Preprocessing: `G_P,j = g·c`

Slots `0` (`X[2k + 1]`) and `1` (`X[2k]`) are direct database wires (`0` gates). Slot `2` computes
`X[2k][u] ⊕ X[2k + 1][u]` for all `k ∈ [g]` and `u ∈ [c]`: `g·c` distinct XOR gates. Every slot `0, 1, 2` is read
on valid queries (`q = 01, 10, 11`), so no stored bit is padding.

### 4.2 Answer: `G_A,j = 3g + (2g − 1)·c`, `R_j = B_j = g·c_{blk}`, `U_j = g·c`, `C_a,j = c`

1. **Per-pair slot offsets and activity (`3g` gates):** For each `k ∈ [g]`, `s_1 = q_{2k} ∧ q_{2k + 1}`,
   `s_0 = q_{2k} ∧ ¬q_{2k + 1}` (`0b0100`), and `act_k = q_{2k} ∨ q_{2k + 1}`: `3` gates per pair (`3g` total).
2. **Block reads (`0` address gates, `R_j = B_j = g·c_{blk}`, `U_j = g·c`):** Because `c_{blk} = 2^{p − 15}` is a
   power of two, the block address of block `u ∈ [c_{blk}]` in pair `k` is
   `(3k·c_{blk} + u) + (s_0 + 2·s_1)·2^{p − 15}`: a hard-wired constant base `3k·c_{blk} + u` plus the 2-bit wire
   offset `(s_0, s_1)` shifted by `p − 15` (pure wiring, `0` gates!). Since `s_0 + 2·s_1 ∈ {0, 1, 2}`, every
   address lies strictly in `[3k·c_{blk}, 3(k + 1)·c_{blk}) ⊆ [0, 3g·c_{blk})`, and all `g·c_{blk}` addresses are
   pairwise distinct on every execution (`B_j = R_j`, `U_j = g·c`).
3. **Masking and accumulation (`(2g − 1)·c` gates):** Mask each of the `g·c` read bits with `act_k` (`g·c` AND
   gates) and XOR the `g` masked `c`-bit rows bitwise (`(g − 1)·c` XOR gates): `(2g − 1)·c` gates.

Total `G_A,j = 3g + (2g − 1)·c`. Exhaustive full-wire ODC scanning (`odc_scan.py --full`) verified **0 removable
gates** on `(g, c) ∈ {(2, 1), (2, 2), (3, 1), (3, 2)}`.

### 4.3 Query: `G_Q = D_{oh}(2g) + 2g`

Given `row ∈ [m]` (`m = 2g ≥ 4`, `b = ⌈log₂ m⌉` wires `x_0, …, x_{b − 1}`) and `z ∈ {0, 1}^m`, the client builds
signed literals `v_0, …, v_{m − 1}` (`v_r = [row = r]`) via `decode_onehot_msb_exact(c, row, m)` and outputs
`q_{2, r} = z_r ⊕ v_r` (`m` XOR/XNOR gates, absorbing any literal negation of `v_r` with zero standalone NOTs).

**Exact range-aware MSB-to-LSB one-hot decoder (`D_{oh}(m)` gates):** Starting from `states = [(0, ONE)]`, for
each bit `k = b − 1` down to `0` (`step = 2^k`), replace each `(val, lit)` in `states` by:
- `(val, lit)` unchanged (`0` gates) if `val + 2^k ≥ m` (bit `k` is necessarily `0` in `[0, m)` for this prefix);
- otherwise (`val + 2^k < m`), emit `(val, lit ∧ ¬x_k)` and `(val + 2^k, x_k)` if `val = 0 ∧ 3·2^k ≥ m` (because
  every prefix `val' ≥ 2^{k + 1}` has `val' + 2^k ≥ 3·2^k ≥ m`, so `val = 0` is the unique prefix where `x_k = 1`
  is reachable in `[0, m)`, making `lit ∧ x_k = x_k` identically!), or `(val + 2^k, lit ∧ x_k)` otherwise.

*Exact gate count:* At the MSB level `k = b − 1`, `val = 0` has `lit = ONE`, so both branches (`¬x_{b−1}` and
`x_{b−1}`) cost `0` gates (signed literals). At each lower level `k ∈ {0, …, b − 2}`, every existing `(val, lit)`
has a non-constant `lit` depending on at least one bit `> k`. The prefixes `val` at level `k` are multiples
`q·2^{k + 1} < m`, and `val + 2^k < m ⇔ q ≤ ⌊(m − 1 − 2^k) / 2^{k + 1}⌋`, so exactly
`cnt_k = ⌊(m − 1 + 2^k) / 2^{k + 1}⌋` prefixes split at level `k`. Each splitting prefix emits `2` gates, except
`val = 0` emits `1` gate whenever `cnt_k ≥ 1 ∧ 3·2^k ≥ m`. All gate input pairs across levels are distinct (each
new wire depends on a unique prefix of bits `≥ k`), yielding exact `D_{oh}(m)` gates, and `G_Q = D_{oh}(2g) + 2g`.

Exhaustive **full-wire** ODC scanning (`odc_scan.py --full`) verified **0 removable gates** on `build_query(g)` for
every `g ∈ {2, 3, 4, 5, 6, 7, 8}` (`m = 4, 6, …, 16`), and `costs.small_case_test()` confirms exact `G_Q` and
correctness across all `g = 2, …, 32`.

### 4.4 Reconstruction: `G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7`

1. **Bitwise XOR (`c` gates):** `d[u] = a_{1, u} ⊕ a_{2, u}` for `u ∈ [c]`.
2. **Factored-chunk multiplexer on `d[0 .. 2^p − 1]` (`2c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7` gates):**
   With `p_{lo} = ⌊p / 2⌋ ≥ 7` and `p_{hi} = p − p_{lo} ≥ 8` (`q_c = 2^{p_{hi}}`, `chunk = 2^{p_{lo}}`):
   - Decode `col_{lo}` (`p_{lo}` bits) into `2^{p_{lo}}` one-hot wires `e` via a power-of-two tree with absorbed
     negations (`4` gates at level 2, `2^{b+1}` at levels `b = 2, …, p_{lo} − 1`): `2^{p_{lo} + 1} − 4` gates.
   - For each of the `q_c` chunks `j ∈ [q_c]`, compute `y_j = ⊕_{u=0}^{chunk − 1} (e_u ∧ d[j·chunk + u])`:
     `q_c·(2·chunk − 1) = 2c − q_c` gates.
   - Select `y_{col_{hi}}` via the reference multiplexer tree `M(q_c, 1)`: `3·(q_c − 1)` gates.
   Summing gives `G_R = c + (2^{p_{lo} + 1} − 4) + (2c − q_c) + 3·(q_c − 1) = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7`.

All inputs `a_1, a_2` are independent database-dependent bits and every decoder/selector wire is irredundant across
`col ∈ [2^p]`, so `G_R` is exact and ODC-free.

## 5. The cost theorem

Collecting §4, both servers are identical with `S_j = 3g·c`, `R_j = B_j = g·c_{blk}`, `U_j = g·c`,
`G_A,j = 3g + (2g − 1)·c`, `G_P,j = g·c`, `C_q,j = 2g`, `C_a,j = c`, and the client has `G_Q = D_{oh}(2g) + 2g`
and `G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7`. At `n = 10^14` (`g = 5,960,465`, `p = 23`, `c = 8,388,608`,
`c_{blk} = 256`, `n0 = 100,000,008,765,440`, padded by 1):

- `R = B = 1,525,879,040`, `G_A = 100,000,018,258,227`, `G_P = 50,000,004,382,720`
- **`W = 150,000,022,640,947`** (`1.50n`)
- **`S = 150,000,013,148,160`** (`1.50n`)
- **`C = 20,309,538`** (`11,920,930 + 8,388,608`)
- **`L = 60,940,890`** (`35,762,785 + 25,178,105`)
- **`P = 200,000,017,530,880`** (`2.00n`).

## 6. Native points

`costs.py` declares 16 native points `k9g..., …, k24g...`, one per grid size `k = 9, …, 24`, choosing `p ≥ 15`
minimizing `C = 2g + 2^p` with `g = ⌈10^k / 2^{p + 1}⌉`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Two-server linear-combination PIR over a matrix (`C = O(√n)`) is Chor–Goldreich–Kushilevitz–Sudan
  (FOCS 1995 / JACM 1998), accelerated by the classical Four-Russians pairwise precomputation (`b = 2` rows per
  group, halving server reads and server XORs at `1.5×` storage).
- **What is new here.** Exact concrete circuit realization under `rules.md` rev 6.4 combining power-of-two block
  alignment (zero address-addition gates, `3` control gates per pair), an exact full-wire ODC-irredundant
  range-aware MSB-to-LSB one-hot query decoder (`D_{oh}(2g)`), and a factored-chunk client reconstruction
  multiplexer (`3c + O(√c)` gates, saving `25%` of `G_R`), occupying a distinct Pareto frontier point with
  `W = 1.5n, S = 1.5n, P = 2n, C = 20.3M, L = 60.9M` (more than `3.3×` better on at least one cost than every
  prior finite-difference, 3D-cube, block-triangular, and half-database point).
