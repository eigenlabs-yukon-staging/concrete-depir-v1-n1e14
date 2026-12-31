# Half-database full-download two-server PIR with factored-chunk reconstruction

> Written against `rules.md` revision 6.4, sections 2 to 8. Each server stores an exact disjoint half of the
> database (`S_1 = S_2 = n0 / 2`, zero preprocessing gates, zero query bits, zero server answer gates), achieving
> the **exact information-theoretic lower bound** on both per-server storage `S = n / 2` and preprocessing
> `P = n / 2` across all 16 grid sizes `n = 10^9, …, 10^24`, with `W = w·⌈(n/2)/w⌉` (10× lower than 3D-cube
> storage-1n PIR). On the client side, factoring a shared `d`-bit one-hot decoder across `q` chunks of `2^d` bits
> (`n0 = q·2^d`) cuts client reconstruction work `L` by **33.33%** compared to a standard multiplexer tree
> `M(n0, 1)` (`200.01T` vs. `300.00T` gates at `n = 10^14`), matching the `2n` lower-order circuit frontier.
> Every cost below is exact for the explicit circuits described. `costs.py` evaluates the cost theorem (§5) and
> lists exact native points for all 16 grid sizes (§6).

Notation. `w = 32768` (one block). `⌈a / b⌉` denotes ceiling division. All arithmetic on bits is over F₂;
`⊕` is XOR.

## 0. The theorem

**Theorem.** Let `q ≥ 1` and `d ≥ 2` be integers, and put `n0 = q·2^d` (even) and `h = n0 / 2 = q·2^{d − 1}`.
There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness and perfect one-server
privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `h` |
| `R_j` (read nodes) | `⌈h / w⌉` |
| `B_j` (distinct blocks read) | `⌈h / w⌉` |
| `U_j` (distinct stored bits used) | `h` |
| `G_A,j` (answer gates) | `0` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `0`, `h` |

and, for the client,

    G_Q = 0,
    G_R = (2^{d + 1} − 4) + q·(2^{d + 1} − 1) + 3·(q − 1) = 2·n0 + 2·q + 2^{d + 1} − 7.

Hence the scored costs are

    W = w·⌈h / w⌉,      S = h,      C = h,
    L = 2·n0 + 2·q + 2^{d + 1} − 7,      P = h,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** The index `i ∈ [n0]` arrives as `ℓ = ⌈log₂ n0⌉ = d + ⌈log₂ q⌉` binary wires (least significant first;
note `⌈log₂(q·2^d)⌉ = d + ⌈log₂ q⌉` for every `q ≥ 1, d ≥ 2`, with `⌈log₂ 1⌉ = 0`). Wiring splits `i` into its
low `d` bits `i_lo = i mod 2^d` and its high `⌈log₂ q⌉` bits `i_hi = ⌊i / 2^d⌋ ∈ [q]`.

**Stored structure (disjoint halves).** Server 1 stores the first half of the database `DS_1 = x[0 .. h − 1]`
(`S_1 = h` bits), and Server 2 stores the second half `DS_2 = x[h .. 2h − 1]` (`S_2 = h` bits). Each structure
occupies `⌈h / w⌉` blocks; when `w` does not divide `h`, positions `[h, ⌈h / w⌉·w)` in the final block are not
stored and read as constant zeros per `rules.md` §3.

**Query.** Using `0` coins and `0` gates, the client sends the empty string (`0` bits) to both servers and keeps
`i` (`i_lo, i_hi`) as client state.

**Answer.** Server `j ∈ {1, 2}` performs `⌈h / w⌉` reads at constant block addresses `0, 1, …, ⌈h / w⌉ − 1`
(`0` gates), takes the `h` stored bits from those blocks (dropping the unstored tail bits of the final block via
wiring when `w ∤ h`), and returns `a_j = DS_j` (`h` bits).

**Reconstruction.** Concatenating `(a_1, a_2)` recovers the full database `x[0 .. n0 − 1]` by wiring. The client
decodes `i_lo` into `2^d` one-hot wires `e_0, …, e_{2^d − 1}`, computes for each chunk `j ∈ [q]` the inner product
`y_j = ⊕_{u=0}^{2^d − 1} (e_u ∧ x[j·2^d + u])`, and selects `y_{i_hi}` via the reference multiplexer tree
`M(q, 1)` (wiring when `q = 1`).

## 2. Correctness

Fix any database `x ∈ {0, 1}^{n0}` and index `i ∈ [n0]`. Write `i = j^*·2^d + u^*` with `j^* = i_hi ∈ [q]` and
`u^* = i_lo ∈ [2^d]`. Since `a_1 = x[0 .. h − 1]` and `a_2 = x[h .. 2h − 1]`, the concatenated input vector equals
`x`. The one-hot decoder sets `e_u = [u = u^*]` for every `u ∈ [2^d]`, so for every chunk `j ∈ [q]`,
`y_j = ⊕_{u=0}^{2^d − 1} ([u = u^*] ∧ x[j·2^d + u]) = x[j·2^d + u^*]`. Finally, `M(q, 1)` selects `y_{j^*}`
(since `0 ≤ j^* < q`), outputting `x[j^*·2^d + u^*] = x_i` identically. Correctness is perfect (`ε_c = 0`).

## 3. Privacy

Server `j`'s view is `(DS_j, ∅)` (its preprocessed half of `x` and the 0-bit empty query). Neither component
depends on the client's index `i`, so for every database `x` and every pair of indices `i, i' ∈ [n0]`, server
`j`'s view is identically distributed (deterministic and identical). Privacy is perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

A gate is any function of at most two input bits (cost 1); wires, fan-out, and constants are free (`rules.md` §3).

### 4.1 Preprocessing: `G_P,1 = G_P,2 = 0`

`DS_1` and `DS_2` are direct slices of the database input wires `x[0 .. h − 1]` and `x[h .. 2h − 1]`: pure wiring,
`0` gates. Every stored bit `x[k]` is selected when `i = k`, so no stored bit is padding.

### 4.2 Answer: `G_A,1 = G_A,2 = 0`, `R_j = B_j = ⌈h / w⌉`, `U_j = h`, `C_a,j = h`

Each server performs `⌈h / w⌉` reads at distinct constant addresses `0, 1, …, ⌈h / w⌉ − 1` (each in
`[0, ⌈S_j / w⌉)`), producing `R_j = B_j = ⌈h / w⌉` with `0` gates. Only the `h` stored bits are wired to the
answer output (`U_j = C_a,j = h`), discarding any unstored zero tail in the final block without transmitting it, so
no message bit is ignored or duplicated.

### 4.3 Query: `G_Q = 0`, `C_q,1 = C_q,2 = 0`

Empty queries and pure wiring of `i` into `(i_lo, i_hi)`: `0` gates, `0` coins.

### 4.4 Reconstruction: `G_R = 2·n0 + 2·q + 2^{d + 1} − 7`

The circuit takes `x` (`n0` wires), `i_lo` (`d` wires), and `i_hi` (`⌈log₂ q⌉` wires), and has three stages:

1. **Power-of-two one-hot decoder for `i_lo` (`2^{d + 1} − 4` gates, zero standalone NOTs):**
   - Level 2 (from `i_lo[0], i_lo[1]`): four two-input gates (`¬i_0 ∧ ¬i_1`, `i_0 ∧ ¬i_1`, `¬i_0 ∧ i_1`, `i_0 ∧ i_1`),
     absorbing negations into 4-bit truth tables (`0b0001, 0b0100, 0b0010, 0b1000`): `4` gates.
   - Levels `b = 2, …, d − 1`: for each of the `2^b` wires `w` from the previous level, form `w ∧ ¬i_lo[b]`
     (`0b0100`) and `w ∧ i_lo[b]` (`0b1000`): `2^{b + 1}` gates at level `b`.
   - Total decoder gates: `4 + Σ_{b=2}^{d − 1} 2^{b + 1} = 4 + (2^{d + 1} − 8) = 2^{d + 1} − 4`.
   - All `2^d` values of `i_lo` occur on valid indices `i ∈ [q·2^d]` (for every `j ∈ [q]`), every internal prefix
     product distinguishes two reachable `i_lo` values, and there are zero standalone NOT gates.

2. **Chunk inner products (`q·(2^{d + 1} − 1) = 2·n0 − q` gates):**
   For each chunk `j ∈ [q]`, compute `e_u ∧ x[j·2^d + u]` for `u = 0, …, 2^d − 1` (`2^d` AND gates) and XOR the
   `2^d` products sequentially (`2^d − 1` XOR gates): `2^{d + 1} − 1` gates per chunk, `2·n0 − q` total. Every
   `x[j·2^d + u]` feeds only its own AND gate and is selected uniquely when `i = j·2^d + u`.

3. **Chunk selector `M(q, 1)` (`3·(q − 1)` gates):**
   Select `y_{i_hi}` from `y_0, …, y_{q − 1}` using the reference multiplexer tree `build_mux_tree` of
   `reference_circuits.py` (`0` gates if `q = 1`, `3·(q − 1)` gates for all `q ≥ 1`). Every leaf `y_j` is an
   independent function of its own disjoint chunk `x[j·2^d .. (j + 1)·2^d − 1]` and is selected on `i_hi = j`.

All three stages have disjoint gate inputs and outputs (no unintended merging), giving exact total:

    G_R = (2^{d + 1} − 4) + (2·n0 − q) + 3·(q − 1) = 2·n0 + 2·q + 2^{d + 1} − 7.

**ODC audit (`rules.md` §5):** Exhaustive full-wire single-gate ODC scanning (`checkers/odc_scan.py --full`,
testing every gate against `{0, 1, a, ¬a, b, ¬b}` and every non-descendant existing wire over ALL valid
`(i, x) ∈ [n0] × {0, 1}^{n0}`) verified **0 removable gates** on `(q, d) ∈ {(1, 2), (2, 2), (3, 2), (1, 3)}`.
Structurally, for any `q ≥ 1, d ≥ 2`, every database bit `x[k]` is independent, every decoder node is needed to
distinguish at least two values of `i_lo ∈ [2^d]`, and `M(q, 1)` is both reference-exempt and irredundant across
`[0, q)`. `costs.small_case_test()` verifies the exact closed form `G_R`, index bit-width splitting, partial-block
answer simulation, and end-to-end PIR correctness across 12 small `(q, d)` cases.

## 5. The cost theorem

Collecting §4, both servers are identical with `S_j = h`, `R_j = B_j = ⌈h / w⌉`, `U_j = h`, `G_A,j = 0`,
`G_P,j = 0`, `C_q,j = 0`, `C_a,j = h`, and the client has `G_Q = 0`, `G_R = 2·n0 + 2·q + 2^{d + 1} − 7`. Thus

    W = w·⌈h / w⌉,   S = h,   C = h,   L = 2·n0 + 2·q + 2^{d + 1} − 7,   P = h,

with perfect correctness and perfect privacy. At `n = 10^14` (`q = 5^{14} = 6,103,515,625`, `d = 14`,
`n0 = 100,000,000,000,000`, `h = 50,000,000,000,000`, exact pad `n0 = n`):

- `R = B = ⌈50,000,000,000,000 / 32768⌉ = 1,525,878,907`
- **`W = 50,000,000,024,576`**
- **`S = 50,000,000,000,000`** (exact information-theoretic floor `n / 2`)
- **`C = 50,000,000,000,000`**
- **`L = 200,012,207,064,011`** (33.33% lower than `M(10^{14}, 1) = 299,999,999,999,997`)
- **`P = 50,000,000,000,000`** (exact information-theoretic floor `n / 2`).

## 6. Native points

`costs.py` declares 16 native points `n1e9, …, n1e24` with `(q, d) = (5^k, k)` for `k = 9, …, 24`, hitting
`n0 = 10^k` and `S = P = n / 2` exactly at every grid size. No direct sums are nominated.

## 7. Relation to published work

- **Source.** Splitting the database across two non-colluding servers with zero queries is the classical
  information-theoretic storage floor (`S_1 + S_2 ≥ n ⇒ max(S_1, S_2) ≥ ⌈n / 2⌉`) for 2-server PIR.
- **What is new here.** Concrete instantiation under `rules.md` rev 6.4 with exact partial-last-block accounting
  (achieving the exact `S = P = ⌈n / 2⌉` floor without rounding storage up to a block multiple) combined with a
  factored-chunk client multiplexer (`2·n0 + 2·q + 2^{d + 1} − 7` gates, zero ODC padding) that reduces client
  work `L` by 33.33% relative to the standard multiplexer tree `M(n0, 1)`.
