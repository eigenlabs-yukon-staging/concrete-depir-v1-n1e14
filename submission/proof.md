# Zero-address-gate power-of-two Four-Russians `b`-row CGKS PIR

> Written against `rules.md` revision 6.4, sections 2 to 8. Partitioning an `m × c` binary matrix (`m = b·g` rows,
> `c = 2^p` columns, integers `b ≥ 1`, `g ≥ 2`, `p ≥ 15`) into `g` consecutive groups of `b` rows, each server
> stores a **power-of-two `2^b`-slot table** per group whose slot `0` holds the constant zero row `0^c` (zero
> preprocessing gates) and whose nonzero slots `u ∈ {1, …, 2^b − 1}` hold all `2^b − 1` nonzero linear
> combinations of the group (`S = 2^b·g·c`, `G_P = (2^b − 1 − b)·g·c`). On a query `q_j ∈ {0, 1}^{bg}`, each
> server reads one `c`-bit row per group directly at the pure bit-concatenated address `(k·2^b + int(u_k))·c_{blk} + t`
> with **zero address gates** and **zero activity-masking gates**, reducing `Answer` to `(g − 1)·c` pure XOR
> gates (`W = (2g − 1)·c ≈ (2 / b)·n0` — a **33.3% server-work reduction** at fixed `b` compared to the
> `(2^b − 1)`-slot decrementer+masking variant `fr-b-cgks` of `0125937`). At `n = 10^{14}`, headline point
> **`b3g3973643p23`** (`b = 3`, `g = 3,973,643`, `p = 23`, `n0 = 100,000,000,376,832`) **strictly dominates
> validated `0125937` (`b = 4`, `W = 75.00T, S = 3.75n, C = 20,309,540, L = 60,940,896, P = 6.50n`) on all five
> scored metrics simultaneously**: **`W = 66,666,658,529,280`** (`−11.11%`), **`S = 266,666,667,671,552`**
> (`2.667n`, `−28.89%`), **`C = 20,309,537`**, **`L = 60,940,887`**, and **`P = 400,000,001,507,328`** (`4.000n`,
> `−38.46%`). Across `b = 1, …, 13`, the 13 listed native points sweep `W` from `200.00T` (`S = P = 2.00n`) down
> to `15.38T` (`S = 630.15n`) at constant `C ≈ 20.31M` and `L ≈ 60.94M`. Every cost below is exact and
> closed-form; `costs.py` evaluates the cost theorem (§5) and lists all 13 native points at `n = 10^{14}` (§6).

Notation. `w = 32768 = 2^{15}` (one block). `[N] = {0, …, N − 1}`. `⌊x⌋` is floor. For `u ∈ {0, 1}^b`,
`int(u) = Σ_{r=0}^{b − 1} u_r 2^r`. All bit arithmetic is over F₂; `⊕` is XOR.

## 0. The theorem

**Theorem.** Let `b ≥ 1`, `g ≥ 2`, and `p ≥ 15` be integers, and put `c = 2^p`, `c_{blk} = c / w = 2^{p − 15}`,
`m = b·g`, `n0 = b·g·c`, `p_{lo} = ⌊p / 2⌋ ≥ 7`, and `p_{hi} = p − p_{lo} ≥ 8`. There is a two-server PIR scheme
for databases of `n0` bits, with perfect correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose
circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `2^b·g·c` |
| `R_j` (read nodes) | `g·c_{blk}` |
| `B_j` (distinct blocks read) | `g·c_{blk}` |
| `U_j` (distinct stored bits used) | `g·c` |
| `G_A,j` (answer gates) | `(g − 1)·c` |
| `G_P,j` (preprocessing gates) | `(2^b − 1 − b)·g·c` |
| `C_q,j`, `C_a,j` (message lengths) | `b·g`, `c` |

and, for the client,

    G_Q = D_{oh}(b·g) + b·g,
    G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,

where, with `nb = ⌈log₂(b·g)⌉`,

    D_{oh}(m) = Σ_{k=0}^{nb − 2} ( 2·⌊(m − 1 + 2^k) / 2^{k + 1}⌋ − [m − 1 + 2^k ≥ 2^{k + 1} ∧ 3·2^k ≥ m] ).

Hence the scored costs are

    W = (2g − 1)·c,      S = 2^b·g·c,      C = b·g + c,
    L = D_{oh}(b·g) + b·g + 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,
    P = (2^{b + 1} − 1 − b)·g·c,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** View the `n0 = m·2^p` database bits as a binary matrix `X` of `m = b·g` rows and `c = 2^p` columns,
`X[r][col] = x_{r·2^p + col}`. Because `c = 2^p`, the binary index `i ∈ [n0]` (`ℓ = p + ⌈log₂ m⌉` wires, LSB first)
splits by pure wiring into column `col = i[0 .. p − 1] ∈ [c]` (further split by wiring into `col_{lo}` of `p_{lo}`
bits and `col_{hi}` of `p_{hi}` bits) and row `row = i[p .. ℓ − 1] ∈ [m]`.

**Stored structure (both servers identical).** Partition the `b·g` rows into `g` consecutive groups of `b` rows
`X^{(k)} = (X[bk], …, X[bk + b − 1])` (`k ∈ [g]`). For each group `k`, store `2^b` contiguous `c`-bit slots
(`2^b·c_{blk} = 2^{b + p − 15}` blocks per group, `S_j = 2^b·g·c` bits total): for every `u ∈ {0, …, 2^b − 1}`,
slot `u` holds the `c`-bit linear combination

    Slot_k[u] = ⊕_{r : (u >> r) & 1 = 1} X[bk + r],

where the empty sum at `u = 0` is the constant zero row `Slot_k[0] = 0^c` (wired directly to constant `0` in
`Preprocess`, `0` gates). Because `Slot_k[u]` occupies `c_{blk} = 2^{p − 15}` consecutive 4 KiB blocks, block
`t ∈ [c_{blk}]` of `Slot_k[u]` sits at exact block address

    addr(k, u, t) = (k·2^b + int(u))·2^{p − 15} + t = (k·2^{b + p − 15} + t) + int(u)·2^{p − 15}.

**Query.** The client decodes `row ∈ [m]` to the one-hot vector `e_{row} ∈ {0, 1}^m`, draws `z` uniformly from
`{0, 1}^m` (`m` fair coins), sends `q_1 = z` to Server 1 and `q_2 = z ⊕ e_{row}` to Server 2, and retains
`col = (col_{lo}, col_{hi})`.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^{bg}`. For each group `k ∈ [g]` with `b`-bit query slice
`u_k = (q_{j, bk}, …, q_{j, bk + b − 1}) ∈ {0, 1}^b`, Server `j` reads the `c_{blk}` blocks of `Slot_k[int(u_k)]`
at block addresses `(k·2^{b + p − 15} + t) + int(u_k)·2^{p − 15}` (`t ∈ [c_{blk}]`, `0` address gates by pure
bit-concatenation with hard-wired constant base `k·2^{b + p − 15} + t`), obtaining the `c`-bit row `r_k`.
Server `j` then outputs the bitwise XOR `a_j = ⊕_{k=0}^{g − 1} r_k` (`(g − 1)·c` pure XOR gates, `0` masking
gates).

**Reconstruction.** The client computes `d = a_1 ⊕ a_2` (`c` bits) and outputs bit `col` of `d` via the
factored-chunk multiplexer of §4.4.

## 2. Correctness

Fix any database `X`, index `i = row·2^p + col`, and mask `z ∈ {0, 1}^m`. For any `q ∈ {0, 1}^{bg}` and any group
`k ∈ [g]` with `b`-bit slice `u_k`, the read row is
`r_k = Slot_k[int(u_k)] = ⊕_{r=0}^{b − 1} (u_{k, r} ∧ X[bk + r])` (holding identically both when `u_k = 0^b`,
where `Slot_k[0] = 0^c`, and when `u_k ≠ 0^b`). Summing over `k ∈ [g]` yields
`a_j = ⊕_{r=0}^{m − 1} (q_{j, r} ∧ X[r])`. Since `q_1 = z` and `q_2 = z ⊕ e_{row}`,
`d = a_1 ⊕ a_2 = X[row]`, so bit `col` of `d` equals `X[row][col] = x_i` on every execution (`ε_c = 0`, perfect).

## 3. Privacy

Server 1 sees `q_1 = z`, uniform on `{0, 1}^m` independent of `i`. Server 2 sees `q_2 = z ⊕ e_{row}`, also uniform
on `{0, 1}^m` for every fixed `row ∈ [m]`. Both `DS_j` depend only on `X`. Statistical distance is `0` (`ε_p = 0`,
perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = (2^b − 1 − b)·g·c`

For each group `k ∈ [g]` and column `col ∈ [c]`:
- Slot `u = 0` is wired directly to the constant `ZERO` (`0` gates).
- The `b` weight-1 masks `u = 2^r` (`r ∈ [b]`) wire `X[bk + r][col]` directly (`0` gates).
- Each of the `2^b − 1 − b` masks `u ∈ {1, …, 2^b − 1}` with Hamming weight `|u| ≥ 2` computes
  `outs[u] = outs[u ⊕ lowbit(u)] ⊕ outs[lowbit(u)]` (`1` XOR gate each).

Exact total across `g` groups and `c` columns: `(2^b − 1 − b)·g·c` XOR gates (`0` for `b = 1`). All
`(2^b − 1 − b)·g·c` gates compute strictly distinct linear combinations of distinct database inputs.

### 4.2 Answer: `G_A,j = (g − 1)·c`, `R_j = B_j = g·c_{blk}`, `U_j = g·c`

1. **Zero-gate block reads (`R_j = B_j = g·c_{blk}`, `U_j = g·c`):** For group `k ∈ [g]` and block offset
   `t ∈ [c_{blk}]`, the block address `(k·2^{b + p − 15} + t) + int(u_k)·2^{p − 15}` places the `b` raw query wires
   `u_k` directly at bit positions `[p − 15, p − 15 + b − 1]` above the hard-wired low `p − 15` bits `t` and below
   the hard-wired group index `k` (`0` address gates). Because distinct `(k, t)` occupy disjoint block positions,
   all `g·c_{blk}` read nodes address pairwise distinct blocks on every execution (`B_j = R_j = g·c_{blk}`) and
   every read bit feeds an XOR accumulator gate (`U_j = g·c`).
2. **Pure XOR accumulation (`G_A,j = (g − 1)·c`):** For each column `col ∈ [c]`, fold the `g` read bits
   `r_0[col], …, r_{g − 1}[col]` with `g − 1` two-input XOR gates: `acc_0 = r_0[col]`,
   `acc_k = acc_{k − 1} ⊕ r_k[col]` for `k = 1, …, g − 1`. Total: `(g − 1)·c` gates (`0` address gates, `0` masking
   gates, `0` standalone NOT gates). Because for every `(k, col)` toggling `X[bk][col]` with `u_k = 1` toggles
   `r_k[col]` independently of all other groups, every XOR gate is strictly output-level irredundant.

### 4.3 Query: `G_Q = D_{oh}(b·g) + b·g`

Identical to validated `0125937`: given `row ∈ [m]` (`m = b·g ≥ 2`, `nb = ⌈log₂ m⌉` wires `x_0, …, x_{nb − 1}`) and
`z ∈ {0, 1}^m`, the client builds signed literals `v_0, …, v_{m − 1}` (`v_r = [row = r]`) via the range-aware
MSB-to-LSB one-hot decoder `decode_onehot_msb_exact(c, row, m)` and emits `q_{2, r} = z_r ⊕ v_r` (`m` XOR/XNOR
gates absorbing every literal polarity with zero standalone NOTs).

Starting from `states = [(0, ONE)]`, for `k = nb − 1` down to `0` (`step = 2^k`), each `(val, lit)` splits iff
`val + 2^k < m`, emitting `(val, lit ∧ ¬x_k)` and either `(val + 2^k, x_k)` (when `val = 0 ∧ 3·2^k ≥ m`, since
every `val' ≥ 2^{k + 1}` has `val' + 2^k ≥ 3·2^k ≥ m` so `val = 0` is the unique reachable prefix with `x_k = 1`)
or `(val + 2^k, lit ∧ x_k)`. At `k = nb − 1`, `lit = ONE` emits `0` gates; at each `k ∈ {0, …, nb − 2}`,
`cnt_k = ⌊(m − 1 + 2^k) / 2^{k + 1}⌋` prefixes split, giving exact `D_{oh}(m)` gates and `G_Q = D_{oh}(b·g) + b·g`.

### 4.4 Reconstruction: `G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7`

Identical to validated `0125937`: bitwise XOR `d[col] = a_{1, col} ⊕ a_{2, col}` (`c` gates), followed by the
Factored-Chunk multiplexer on `d[0 .. 2^p − 1]` (`p_{lo} = ⌊p / 2⌋ ≥ 7`, `p_{hi} = p − p_{lo} ≥ 8`, `q_c = 2^{p_{hi}}`,
`chunk = 2^{p_{lo}}`): power-of-two one-hot decoder on `col_{lo}` (`2^{p_{lo} + 1} − 4` gates), `q_c` inner
products (`2c − q_c` gates), and reference tree `M(q_c, 1)` (`3·(q_c − 1)` gates). Total:
`3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7` gates.

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules:
1. **No unused stored bits (§5 kind 1):** Every stored slot `Slot_k[u]` for every `u ∈ {0, …, 2^b − 1}` —
   including `Slot_k[0] = 0^c` — is read on valid uniform queries (`u_k = u`, probability `2^{-b} > 0`) and every
   bit read directly feeds an `Answer` XOR accumulator gate (`U_j = g·c`, just as `fd-table-4KiB` stores `0^w`
   at `|y| < D` and `fr2d-bt3-4KiB` stores `0` at `(u = 0 ∨ v = 0)` to eliminate address and masking gates).
   Removing `Slot_k[0]` is not a padding removal: it would require adding `(2b − 1)·g + g·c` gates to `Answer`,
   increasing `W` by `g·c` (`+50%` over `fr2p-b-cgks`).
2. **No ignored or duplicate message bits (§5 kind 2):** Every bit of `q_j` is uniformly independent and addresses
   a read; every bit of `a_j` feeds `Reconstruct`.
3. **No removable gates or reads (§5 kind 3, ODC-verified):** Using `checkers/odc_scan.py` (`full=True`) and a
   duplicate/complementary binary-gate check:
   - `build_prep_group_1bit`: **0 removable gates, 0 complementary binary gates, 0 NOT gates** for `b ∈ {2, 3, 4}`.
   - `build_answer_logic`: **0 removable gates, 0 complementary binary gates, 0 NOT gates** for `g ∈ {2, 3, 4}, c ∈ {1, 2}`.
   - `build_query`: **0 removable gates, 0 complementary binary gates, 0 NOT gates** for `m ∈ {2, …, 10}` (exhaustive over all `(row, z)`).
   - `build_reconstruct`: **0 removable gates, 0 complementary binary gates, 0 NOT gates** on `p = 4`.
   - `costs.py` `small_case_test()` runs 1,481 checks including exhaustive every-`(row, z)` verification on `m ≤ 6`
     and end-to-end two-server PIR simulation across `b ∈ {1, 2, 3, 4}` (explicitly exercising `u_k = 0^b` reads).
4. **No static duplicate reads (§5 kind 4):** Distinct `(k, t)` address disjoint block ranges (`B_j = R_j = g·c_{blk}`).
5. **No error-only subcircuits (§5 kind 5):** `ε_c = ε_p = 0` (perfect).

## 6. Native points and headline point at `n = 10^{14}`

`costs.py` lists 13 native points `b1g11920929p23, …, b13g916995p23` (`b = 1, …, 13`, `p = 23`, `c = 2^{23}`),
all with `C ≈ 20.31M` and `L ≈ 60.94M`, sweeping `S` from `2.00n` to `630.15n` and `W` from `200.00T` down to
`15.38T`. Headline point **`b3g3973643p23`** (`b = 3`, `g = 3,973,643`, `p = 23`, `n0 = 100,000,000,376,832`,
padded to `10^{14}`):

- **`W = 66,666,658,529,280`** (`66.67T` — **−11.11%** vs. validated `0125937` `75.00T`)
- **`S = 266,666,667,671,552`** (`2.667n` — **−28.89%** vs. validated `0125937` `3.750n`)
- **`C = 20,309,537`** (`20.31M` — strictly below `0125937` `20,309,540`)
- **`L = 60,940,887`** (`60.94M` — strictly below `0125937` `60,940,896`)
- **`P = 400,000,001,507,328`** (`4.000n` — **−38.46%** vs. validated `0125937` `6.500n`).

## 7. Relation to published work

- **Source.** Two-server linear-combination PIR over a matrix (`C = O(√n)`) is Chor–Goldreich–Kushilevitz–Sudan
  (1995), combined with Four-Russians `b`-row linear precomputation (Arlazarov et al. 1970) and our validated
  `(2^b − 1)`-slot circuit construction `fr-b-cgks` (`0125937`).
- **What is new here.** Storing the explicit zero row `Slot_k[0] = 0^c` (at zero preprocessing gate cost) upgrades
  each group's table to exact power-of-two size `2^b·c_{blk}` blocks, simultaneously eliminating the `(2b − 1)·g`
  decrementer gates AND all `g·c` activity-masking AND gates in `Answer`. This drops `W` from `(3g − 1)c + (2b − 1)g`
  to `(2g − 1)c` (a exact `33.3%` reduction at fixed `b`), so `b = 3` (`fr2p-b-cgks`) strictly dominates `b = 4`
  (`fr-b-cgks`, `0125937`) on **every single scored metric `(W, S, C, L, P)`** at `n = 10^{14}`.
