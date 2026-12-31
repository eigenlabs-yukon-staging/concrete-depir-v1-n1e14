# Generalized Four-Russians `b`-row precomputed two-server CGKS PIR

> Written against `rules.md` revision 6.4, sections 2 to 8. Partitioning an `m × c` binary matrix (`m = b·g` rows,
> `c = 2^p` columns, `b ≥ 1`, `g ≥ 2`, `p ≥ 15`) into `g` consecutive groups of `b` rows, each server precomputes
> all `2^b − 1` nonzero linear combinations of every group (`S = (2^b − 1)/b · n0`, `G_P = (2^b − 1 − b)/b · n0`).
> On a query `q_j ∈ {0, 1}^{bg}`, each server reads just **one** `c`-bit row per group using a shared-OR
> `(2b − 1)`-gate in-bounds decrementer (`0` gates for `b = 1`) that is **full-wire ODC-irredundant even under
> `act_k = 0` (`u = 0^b`) masking**, reducing server work to `W ≈ (3 / b)·n0` while holding communication at
> `C = b·g + c = O(√n0)` (`20.31M` bits at `n = 10^{14}`) and client work at `L = 60.94M` gates via an exact
> full-wire ODC-irredundant range-aware one-hot query decoder and factored-chunk reconstruction multiplexer.
> Across `b = 1, …, 13` at `n = 10^{14}`, this traces the complete `O(√n)`-communication Pareto curve from
> `b = 1` (`S = P = 1.00n`, `W = 300.0T`) through headline **`b = 4`** (`S = 3.75n`, `P = 6.50n`, **`W = 75.00T`**,
> `C = 20.31M`, `L = 60.94M`) to `b = 13` (`S = 630n`, `W = 23.08T`). Every cost below is exact and closed-form;
> `costs.py` evaluates the cost theorem (§5) and lists 13 native points for `b = 1, …, 13` at `n = 10^{14}` (§6).

Notation. `w = 32768 = 2^{15}` (one block). `[N] = {0, …, N − 1}`. `⌊x⌋` is floor. All bit arithmetic is over F₂;
`⊕` is XOR.

## 0. The theorem

**Theorem.** Let `b ≥ 1`, `g ≥ 2`, and `p ≥ 15` be integers, and put `c = 2^p`, `c_{blk} = c / w = 2^{p − 15}`,
`m = b·g`, `n0 = b·g·c`, `p_{lo} = ⌊p / 2⌋ ≥ 7`, `p_{hi} = p − p_{lo} ≥ 8`, and
`ctrl(b) = 0` if `b = 1` else `2b − 1`. There is a two-server PIR scheme for databases of `n0` bits, with perfect
correctness (`ε_c = 0`) and perfect one-server privacy (`ε_p = 0`), whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `(2^b − 1)·g·c` |
| `R_j` (read nodes) | `g·c_{blk}` |
| `B_j` (distinct blocks read) | `g·c_{blk}` |
| `U_j` (distinct stored bits used) | `g·c` |
| `G_A,j` (answer gates) | `ctrl(b)·g + (2g − 1)·c` |
| `G_P,j` (preprocessing gates) | `(2^b − 1 − b)·g·c` |
| `C_q,j`, `C_a,j` (message lengths) | `b·g`, `c` |

and, for the client,

    G_Q = D_{oh}(b·g) + b·g,
    G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,

where, with `nb = ⌈log₂(b·g)⌉`,

    D_{oh}(m) = Σ_{k=0}^{nb − 2} ( 2·⌊(m − 1 + 2^k) / 2^{k + 1}⌋ − [m − 1 + 2^k ≥ 2^{k + 1} ∧ 3·2^k ≥ m] ).

Hence the scored costs are

    W = (3g − 1)·c + ctrl(b)·g,      S = (2^b − 1)·g·c,      C = b·g + c,
    L = D_{oh}(b·g) + b·g + 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7,
    P = (2^{b + 1} − 2 − b)·g·c,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** View the `n0 = m·2^p` database bits as a binary matrix `X` of `m = b·g` rows and `c = 2^p` columns,
`X[r][col] = x_{r·2^p + col}`. Because `c = 2^p`, the binary index `i ∈ [n0]` (`ℓ = p + ⌈log₂ m⌉` wires, LSB first)
splits by pure wiring into column `col = i[0 .. p − 1] ∈ [c]` (further split by wiring into `col_{lo}` of `p_{lo}`
bits and `col_{hi}` of `p_{hi}` bits) and row `row = i[p .. ℓ − 1] ∈ [m]`.

**Stored structure (both servers identical).** Partition the `b·g` rows into `g` consecutive groups of `b` rows
`X^{(k)} = (X[bk], …, X[bk + b − 1])` (`k ∈ [g]`). For each group `k`, store `2^b − 1` contiguous `c`-bit slots
(`(2^b − 1)·c_{blk}` blocks per group, `S_j = (2^b − 1)·g·c` bits total): for each `u ∈ {1, …, 2^b − 1}`, slot
`u − 1` holds the `c`-bit linear combination

    Slot_k[u − 1] = ⊕_{r : (u >> r) & 1 = 1} X[bk + r].

For `b = 1`, each group has `1` slot (`Slot_k[0] = X[k]`, zero preprocessing).

**Query.** The client decodes `row ∈ [m]` to the one-hot vector `e_{row} ∈ {0, 1}^m`, draws `z` uniformly from
`{0, 1}^m` (`m` fair coins), sends `q_1 = z` to Server 1 and `q_2 = z ⊕ e_{row}` to Server 2, and retains
`col = (col_{lo}, col_{hi})`.

**Answer.** Server `j` receives `q_j ∈ {0, 1}^{bg}`. For each group `k ∈ [g]` with query slice
`u = (q_{j, bk}, …, q_{j, bk + b − 1}) ∈ {0, 1}^b`:
- If `b = 1`: set `act_k = u_0` (`0` gates), read the `c_{blk}` blocks of `X[k]` at hard-wired addresses
  `k·c_{blk} + t` (`t ∈ [c_{blk}]`, `0` address gates).
- If `b ≥ 2`: compute `act_k = ∨_{r=0}^{b − 1} u_r = [u ≠ 0^b]` and the `b`-bit slot offset `slot_k = addr(u)`
  mapping every nonzero `u ∈ {1, …, 2^b − 1}` to `u − 1` and `u = 0^b` to `2^{b − 1} − 1 ∈ [0, 2^b − 2]` (`2b − 1`
  gates via the shared-OR decrementer of §4.2). Read the `c_{blk}` blocks of `Slot_k[slot_k]` at block addresses
  `((2^b − 1)·k·c_{blk} + t) + slot_k·2^{p − 15}` (`t ∈ [c_{blk}]`, `0` address-addition gates).

Mask each read bit of group `k` with `act_k` and XOR the `g` masked `c`-bit rows bitwise to output `a_j` (`c` bits).

**Reconstruction.** The client computes `d = a_1 ⊕ a_2` (`c` bits) and outputs bit `col` of `d` via the
factored-chunk multiplexer of §4.4.

## 2. Correctness

Fix any database `X`, index `i = row·2^p + col`, and mask `z ∈ {0, 1}^m`. For any `q ∈ {0, 1}^{bg}` and any group
`k ∈ [g]` with `b`-bit slice `u`:
- If `u = 0^b`: `act_k = 0`, so the masked row is `0^c = ⊕_{r=0}^{b − 1} (0 ∧ X[bk + r])`.
- If `u ≠ 0^b`: `act_k = 1`, and for `b = 1` the read row is `X[k]`, while for `b ≥ 2` the read address is
  `slot_k = int(u) − 1`, returning `Slot_k[int(u) − 1] = ⊕_{r=0}^{b − 1} (u_r ∧ X[bk + r])`.

Summing over `k ∈ [g]` gives `a_j = ⊕_{r=0}^{m − 1} (q_{j, r} ∧ X[r])`. Since `q_1 = z` and `q_2 = z ⊕ e_{row}`,
`d = a_1 ⊕ a_2 = X[row]`, so bit `col` of `d` equals `X[row][col] = x_i` identically (`ε_c = 0`, perfect).

## 3. Privacy

Server 1 sees `q_1 = z`, uniform on `{0, 1}^m` independent of `i`. Server 2 sees `q_2 = z ⊕ e_{row}`, also uniform
on `{0, 1}^m` for every fixed `row ∈ [m]`. Both `DS_j` depend only on `X`. Statistical distance is `0` (`ε_p = 0`,
perfect).

## 4. Circuits and exact gate counts

### 4.1 Preprocessing: `G_P,j = (2^b − 1 − b)·g·c`

For each group `k ∈ [g]` and column `col ∈ [c]`: weight-1 masks `u = 2^r` wire `X[bk + r][col]` directly (`0`
gates); each of the `2^b − 1 − b` masks `u ∈ {1, …, 2^b − 1}` with Hamming weight `|u| ≥ 2` computes
`outs[u] = outs[u ⊕ lowbit(u)] ⊕ outs[lowbit(u)]` (`1` XOR gate each). Total: `(2^b − 1 − b)·g·c` gates (`0` for
`b = 1`). Every stored slot `u − 1` is read and returned whenever `q` has slice `u` on group `k` and `0^b` elsewhere.

### 4.2 Answer: `G_A,j = ctrl(b)·g + (2g − 1)·c`, `R_j = B_j = g·c_{blk}`, `U_j = g·c`

1. **Per-group shared-OR in-bounds decrementer and activity (`ctrl(b)·g` gates):**
   - For `b = 1`: `act_k = u_0` (`0` gates, `ctrl(1) = 0`).
   - For `b ≥ 2`: compute prefix ORs `or_0 = u_0`, `or_r = or_{r − 1} ∨ u_r` for `r = 1, …, b − 1` (`b − 1` OR gates),
     setting `act_k = or_{b − 1} = [u ≠ 0^b]`. Observe that `¬or_{r − 1} = [u_0 = … = u_{r − 1} = 0]` is the exact
     borrow into bit `r` of `u − 1`. Set:
     - `addr_0 = ¬u_0` (`1` standalone NOT gate directly feeding read addresses, exempt from NOT-absorption under §5 kind 3);
     - if `b = 2`: `addr_1 = u_0 ∧ u_1` (`1` gate; total `1 + 1 + 1 = 3 = 2b − 1`);
     - if `b ≥ 3`: `addr_1 = XNOR(u_0, u_1) = u_1 ⊕ ¬u_0` (`1` gate), `addr_r = XNOR(u_r, or_{r − 1}) = u_r ⊕ ¬or_{r − 1}`
       for `r = 2, …, b − 2` (`b − 3` gates), and `addr_{b − 1} = u_{b − 1} ∧ or_{b − 2}` (`1` gate).
     Total per group: `(b − 1) + 1 + 1 + (b − 3) + 1 = 2b − 1` gates.

   *Correctness and in-bounds property:* For every `u ∈ {1, …, 2^b − 1}`, bits `0 .. b − 2` equal `(u − 1)[0 .. b − 2]`,
   and on `u ≠ 0^b`, `or_{b − 2} = 0 ⇒ u_{b − 1} = 1`, so `u_{b − 1} ∧ or_{b − 2} = u_{b − 1} ⊕ ¬or_{b − 2} = (u − 1)_{b − 1}`
   identically, yielding `addr(u) = int(u) − 1 ∈ [0, 2^b − 2]`. At `u = 0^b`, `or_r = 0` for all `r`, so
   `addr_0 = … = addr_{b − 2} = 1` and `addr_{b − 1} = 0`, giving `addr(0^b) = 2^{b − 1} − 1 ∈ [0, 2^b − 2]`.
   *Irreducibility under `act_k = 0` masking:* Every wire of `addr(u)` is functionally irreducible even when restricted
   solely to the active domain `U^+ = {1, …, 2^b − 1}` (`addr_0 = ¬u_0` is unique among `{0, 1, u_r, ¬u_r}` and
   feeds a read address directly; for `b = 2`, `addr_1 = u_0 ∧ u_1` takes `(0, 0, 1)` on `(01, 10, 11)`; for `b ≥ 3`,
   each `or_r` (`1 ≤ r ≤ b − 2`) flips `addr_{b − 1}` on `u = 2^{b − 1} ∈ U^+` when any `u_i` (`i ≤ r`) is toggled,
   each `addr_r = XNOR(u_r, or_{r − 1})` depends strictly on both inputs on `U^+`, and `addr_{b − 1} = u_{b − 1} ∧ or_{b − 2}`
   equals `1` iff `u_{b − 1} = 1 ∧ (u_0, …, u_{b − 2}) ≠ 0`). Full-wire ODC scans confirmed **0 removable gates** on
   BOTH `{0, 1}^b` AND the masked domain `U^+` for all `b ∈ {2, 3, 4, 5}`, and on full `build_answer_logic` for
   `b ∈ {1, 2, 3, 4}`.

2. **Block reads (`0` address gates, `R_j = B_j = g·c_{blk}`, `U_j = g·c`):** Because `c_{blk} = 2^{p − 15}`, block
   `t ∈ [c_{blk}]` of group `k` has address `((2^b − 1)·k·c_{blk} + t) + slot_k·2^{p − 15}` (hard-wired base plus
   bit-shifted wires, `0` gates). Distinct groups address disjoint block ranges, so `B_j = R_j = g·c_{blk}` and
   `U_j = g·c`.

3. **Masking and XOR accumulation (`(2g − 1)·c` gates):** `g·c` AND gates (`act_k ∧ r_{k, col}`) and `(g − 1)·c`
   XOR gates across the `g` groups. Total `G_A,j = ctrl(b)·g + (2g − 1)·c`.

### 4.3 Query: `G_Q = D_{oh}(b·g) + b·g`

Given `row ∈ [m]` (`m = b·g ≥ 2`, `nb = ⌈log₂ m⌉` wires `x_0, …, x_{nb − 1}`) and `z ∈ {0, 1}^m`, the client builds
signed literals `v_0, …, v_{m − 1}` (`v_r = [row = r]`) via `decode_onehot_msb_exact(c, row, m)` and outputs
`q_{2, r} = z_r ⊕ v_r` (`m` XOR/XNOR gates absorbing every literal negation with zero standalone NOTs).

Starting from `states = [(0, ONE)]`, for `k = nb − 1` down to `0` (`step = 2^k`), each `(val, lit)` splits iff
`val + 2^k < m`, emitting `(val, lit ∧ ¬x_k)` and either `(val + 2^k, x_k)` (when `val = 0 ∧ 3·2^k ≥ m`, since
every `val' ≥ 2^{k + 1}` satisfies `val' + 2^k ≥ 3·2^k ≥ m` so `val = 0` is the unique prefix where `x_k = 1` is
reachable in `[0, m)`) or `(val + 2^k, lit ∧ x_k)`. At `k = nb − 1`, `lit = ONE` emits `0` gates; at each
`k ∈ {0, …, nb − 2}`, `cnt_k = ⌊(m − 1 + 2^k) / 2^{k + 1}⌋` prefixes split, giving exact `D_{oh}(m)` gates and
`G_Q = D_{oh}(b·g) + b·g`. Full-wire ODC scanning verified **0 removable gates** across all `m ∈ {2, …, 12}`.

### 4.4 Reconstruction: `G_R = 3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7`

Bitwise XOR `d[col] = a_{1, col} ⊕ a_{2, col}` (`c` gates), followed by the Factored-Chunk multiplexer on
`d[0 .. 2^p − 1]` (`p_{lo} = ⌊p / 2⌋ ≥ 7`, `p_{hi} = p − p_{lo} ≥ 8`, `q_c = 2^{p_{hi}}`, `chunk = 2^{p_{lo}}`):
power-of-two one-hot decoder on `col_{lo}` (`2^{p_{lo} + 1} − 4` gates), `q_c` inner products (`2c − q_c` gates),
and reference tree `M(q_c, 1)` (`3·(q_c − 1)` gates). Total: `3c + 2^{p_{hi} + 1} + 2^{p_{lo} + 1} − 7` gates.

## 5. No-padding verification (`rules.md` §5) and local ODC audit

Every listed native point satisfies all five no-padding rules: every stored slot is read on valid queries, every
query/answer bit is active and non-duplicate, all circuits are verified **0 full-wire ODC removable gates** via
`checkers/odc_scan.py --full` (`Preprocess` `b = 2, 3, 4`; `Answer` `b = 1, 2, 3, 4` plus masked-domain `U^+`
checks for `b = 2, 3, 4, 5`; `Query` `m = 2..12`), all `g·c_{blk}` reads address disjoint block ranges, and
`ε_c = ε_p = 0`. `costs.py` exposes `native_points()` and `small_case_test()` (1,679 checks including every-input
`(row, z)` verification on `m ≤ 6` and end-to-end PIR simulation across `b ∈ {1, 2, 3, 4}`).

## 6. Native points and headline point at `n = 10^{14}`

`costs.py` lists 13 native points `b1g11920929p23, …, b13g916995p23` (`b = 1, …, 13`, `p = 23`, `c = 2^{23}`),
all with `C ≈ 20.31M` and `L ≈ 60.94M`, sweeping `S` from `1.00n` to `630n` and `W` from `300T` down to `23.08T`.
Headline point **`b4g2980233p23`** (`b = 4`, `g = 2,980,233`, `p = 23`, `n0 = 100,000,025,542,656`, padded by 1):

- **`W = 75,000,031,630,015`** (`0.75n`)
- **`S = 375,000,095,784,960`** (`3.75n ≤ 4n`)
- **`C = 20,309,540`** (`20.31M`)
- **`L = 60,940,896`** (`60.94M`)
- **`P = 650,000,166,027,264`** (`6.50n`).

## 7. Relation to published work

- **Source.** Two-server linear-combination PIR over a matrix (`C = O(√n)`) is Chor–Goldreich–Kushilevitz–Sudan
  (1995), combined with Four-Russians `b`-row linear precomputation (Arlazarov et al. 1970).
- **What is new here.** Unifying plain CGKS (`b = 1`) and arbitrary-block Four-Russians CGKS (`b ≥ 2`) in exact
  concrete circuits under `rules.md` rev 6.4 using a shared-OR `(2b − 1)`-gate in-bounds decrementer (0-ODC even
  under `act_k = 0` masking), zero-gate power-of-two block addressing, exact full-wire ODC-free range-aware one-hot
  query decoding (`D_{oh}(bg)`), and factored-chunk client reconstruction (`3c + O(√c)`).
