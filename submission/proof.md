# 3D-Cube Two-Server PIR with Range-Aware One-Hot Decoding

> Written against `rules.md` revision 6.4, sections 2 to 8. The scheme is a two-server, zero-preprocessing
> three-dimensional cube (3-partite degree-3 binary polynomial / derivative) PIR protocol with power-of-two
> first two dimensions (`a = 2^p`, `b = 2^q`, `c >= 3`), achieving `S = P = n0` (zero preprocessing gates),
> `C = 2(a + b + c)`, and `L = O(a + b + c)` with perfect correctness and perfect one-server privacy. Every
> cost below is exact for the circuits described. `costs.py` evaluates the cost theorem (§5) and lists the
> native points (§6).

Notation. `w = 32768` (one 4 KiB block). `[m] = {0, ..., m - 1}`. All arithmetic on bits is over `F_2`; `⊕` is
XOR and `∧` is AND.

## 0. The theorem

**Theorem.** Let `p >= 2`, `q >= 2`, and `c >= 3` be integers, and set `a = 2^p`, `b = 2^q`, and `n0 = a·b·c`.
There is a two-server PIR scheme for databases of `n0` bits, with perfect correctness and perfect one-server
privacy, whose circuits have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `n0 = a·b·c` |
| `R_j` (read nodes) | `⌈n0 / w⌉` |
| `B_j` (distinct blocks read) | `⌈n0 / w⌉` |
| `U_j` (distinct stored bits used) | `n0` |
| `G_A,j` (answer gates) | `4·a·b·c + 4·b·c − a − b − c` |
| `G_P,j` (preprocessing gates) | `0` |
| `C_q,j`, `C_a,j` (message lengths) | `a + b + c`, `a + b + c` |

and, for the client,

    G_Q = 2·(a − 2) + 2·(b − 2) + Dec(c) + (a + b + c),
    G_R = 3·(a + b + c) − 1,

where `Dec(c)` is the number of gates of the range-aware MSB-to-LSB one-hot decoder `decode_onehot_msb(c)` of
§4.3, an integer computed exactly by `costs.py` (with `Dec(2^k) = 2·(2^k − 2)` for every `k >= 2`, and
`Dec(46567) = 93,197`). Hence the scored costs are

    W = w·⌈n0 / w⌉ + 4·a·b·c + 4·b·c − a − b − c,
    S = n0,
    C = 2·(a + b + c),
    L = 2·(a − 2) + 2·(b − 2) + Dec(c) + 4·(a + b + c) − 1,
    P = n0,

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Database layout (both servers identical, zero preprocessing).** Arrange the `n0 = a·b·c` database bits into a
3D array `D[x, y, z] = x_{x + a·y + a·b·z}` for `(x, y, z) ∈ [a] × [b] × [c]`. Each server stores `x` verbatim in
positions `0, ..., n0 − 1` of `DS_j` (row-major by `x`, then `y`, then `z`). Thus `S_j = n0` and `G_P,j = 0`.
Block `t ∈ {0, ..., ⌈n0 / w⌉ − 1}` holds bit positions `[t·w, (t + 1)·w)`, with positions `>= n0` in the final
block reading as constant zeros and not stored (rules §3).

**Index.** The index `i ∈ [n0]` arrives as `ℓ = ⌈log₂ n0⌉ = p + q + ⌈log₂ c⌉` unsigned binary wires (LSB first).
Because `a = 2^p` and `b = 2^q`, the coordinates `(i_x, i_y, i_z) ∈ [a] × [b] × [c]` satisfying
`i = i_x + a·i_y + a·b·i_z` are exact wire slices with zero gates:
- `i_x` is wires `0, ..., p − 1`,
- `i_y` is wires `p, ..., p + q − 1`,
- `i_z` is wires `p + q, ..., p + q + ⌈log₂ c⌉ − 1`.

**Polynomial interpretation.** Associate to `D` the 3-partite degree-3 multilinear polynomial over `F_2`:

    F(u, v, w_vec) = ⨁_{x ∈ [a]} ⨁_{y ∈ [b]} ⨁_{z ∈ [c]} D[x, y, z] · u_x · v_y · w_z,

for `u ∈ {0, 1}^a`, `v ∈ {0, 1}^b`, `w_vec ∈ {0, 1}^c`. Its first-order partial derivatives are:

    ∂_{u,x} F(u, v, w_vec) = ⨁_{y ∈ [b], z ∈ [c]} D[x, y, z] · v_y · w_z     (x ∈ [a]),
    ∂_{v,y} F(u, v, w_vec) = ⨁_{x ∈ [a], z ∈ [c]} D[x, y, z] · u_x · w_z     (y ∈ [b]),
    ∂_{w,z} F(u, v, w_vec) = ⨁_{x ∈ [a], y ∈ [b]} D[x, y, z] · u_x · v_y     (z ∈ [c]).

**Query.** The client computes the three one-hot indicator vectors `e_a = e_{i_x} ∈ {0, 1}^a`,
`e_b = e_{i_y} ∈ {0, 1}^b`, `e_c = e_{i_z} ∈ {0, 1}^c` (all unnegated wire outputs, §4.3), draws `a + b + c`
fresh uniform coins `z = (u, v, w_vec) ∈ {0, 1}^{a + b + c}`, sends `q_1 = z` to server 1 and
`q_2 = z ⊕ (e_a, e_b, e_c)` to server 2, and retains `(e_a, e_b, e_c)` as its client state.

**Answer.** Server `j` receives `q_j = (u^{(j)}, v^{(j)}, w^{(j)}) ∈ {0, 1}^{a + b + c}`. It reads every block
`t = 0, ..., ⌈n0 / w⌉ − 1` of `DS_j` once (at hard-wired constant addresses `0, ..., ⌈n0 / w⌉ − 1`), computes
the `a + b + c` partial derivatives

    A^{(j)}_X[x] = ∂_{u,x} F(q_j)   (x ∈ [a]),
    A^{(j)}_Y[y] = ∂_{v,y} F(q_j)   (y ∈ [b]),
    A^{(j)}_Z[z] = ∂_{w,z} F(q_j)   (z ∈ [c]),

and sends the `(a + b + c)`-bit answer `a_j = (A^{(j)}_X, A^{(j)}_Y, A^{(j)}_Z)`.

**Reconstruction.** From its client state `e = (e_a, e_b, e_c)` and answers `a_1, a_2`, the client computes the
bitwise XOR `d = a_1 ⊕ a_2` (`a + b + c` bits) and outputs

    y_out = ⨁_{t=0}^{a+b+c-1} (e_t ∧ d_t)
          = (A^{(1)}_X[i_x] ⊕ A^{(2)}_X[i_x]) ⊕ (A^{(1)}_Y[i_y] ⊕ A^{(2)}_Y[i_y]) ⊕ (A^{(1)}_Z[i_z] ⊕ A^{(2)}_Z[i_z]).

## 2. Correctness

Fix any database `D`, any index `i = i_x + a·i_y + a·b·i_z ∈ [n0]`, and any coin string `z = (u, v, w_vec)`.
Since `q_2 = (u ⊕ e_{i_x}, v ⊕ e_{i_y}, w_vec ⊕ e_{i_z})`, expanding each difference over `F_2` gives:

1. `A^{(1)}_X[i_x] ⊕ A^{(2)}_X[i_x] = ⨁_{y, z} D[i_x, y, z] · (v_y w_z ⊕ (v_y ⊕ [y = i_y])(w_z ⊕ [z = i_z]))`
   `= (⨁_z D[i_x, i_y, z]·w_z) ⊕ (⨁_y D[i_x, y, i_z]·v_y) ⊕ D[i_x, i_y, i_z]`.
2. `A^{(1)}_Y[i_y] ⊕ A^{(2)}_Y[i_y] = (⨁_z D[i_x, i_y, z]·w_z) ⊕ (⨁_x D[x, i_y, i_z]·u_x) ⊕ D[i_x, i_y, i_z]`.
3. `A^{(1)}_Z[i_z] ⊕ A^{(2)}_Z[i_z] = (⨁_y D[i_x, y, i_z]·v_y) ⊕ (⨁_x D[x, i_y, i_z]·u_x) ⊕ D[i_x, i_y, i_z]`.

XORing (1), (2), and (3) together over `F_2`, each of the three line-sum terms appears exactly twice and cancels
to `0`, while `D[i_x, i_y, i_z]` appears three times (`3 ≡ 1 mod 2`). Hence

    y_out = D[i_x, i_y, i_z] = x_i

for every database, every index, and every coin assignment: correctness is perfect (`ε_c = 0`).

## 3. Privacy

Server `j`'s view consists of `DS_j` (a fixed identity function of `x`) and `q_j` (servers use no coins and their
reads and answers are deterministic functions of `DS_j` and `q_j`). For every index `i`, `q_1 = z` is uniform on
`{0, 1}^{a+b+c}`, and `q_2 = z ⊕ (e_a, e_b, e_c)` is a fixed translation of a uniform vector and is therefore also
uniform on `{0, 1}^{a+b+c}`. Hence for every database and every pair of indices `i, i'`, each server's view has
the exact same distribution: privacy is perfect (`ε_p = 0`).

## 4. Circuits and exact gate counts

Every gate is a Boolean function of at most two input bits (cost 1); wires, fan-out, and constants are free
(rules §3).

### 4.1 Preprocessing: `G_P,j = 0`, `S_j = n0`

Both servers store `x` verbatim: `S_j = n0 = a·b·c` bits written with `G_P,j = 0` gates. Every bit `D[x, y, z]`
feeds active gates in `Answer_j`, so no stored bit is padding.

### 4.2 Answer: `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`, `G_A,j = 4·a·b·c + 4·b·c − a − b − c`

Each server issues `R_j = ⌈n0 / w⌉` read nodes at distinct hard-wired constant addresses `0, 1, ..., R_j − 1`
(0 address gates, `B_j = R_j`, zero static duplicate reads). All `n0` stored bit wires `D[x, y, z]` (and none of
the tail zeros at positions `>= n0` in the final block) enter the circuit, so `U_j = n0`.

The answer circuit computes the three partial-derivative vectors in five stages:
1. **Plane projections `t[y, z]`** for `(y, z) ∈ [b] × [c]`:
   `t[y, z] = ⨁_{x=0}^{a-1} (u_x ∧ D[x, y, z])`.
   Each `(y, z)` uses `a` AND gates and `a − 1` XOR gates: `b·c·(2a − 1)` gates total.
2. **Y-derivatives `A_Y[y]`** for `y ∈ [b]`:
   `A_Y[y] = ⨁_{z=0}^{c-1} (w_z ∧ t[y, z])`.
   Each `y` uses `c` AND gates and `c − 1` XOR gates: `b·(2c − 1)` gates total.
3. **Z-derivatives `A_Z[z]`** for `z ∈ [c]`:
   `A_Z[z] = ⨁_{y=0}^{b-1} (v_y ∧ t[y, z])`.
   Each `z` uses `b` AND gates and `b − 1` XOR gates: `c·(2b − 1)` gates total.
4. **Outer product `p[y, z]`** for `(y, z) ∈ [b] × [c]`:
   `p[y, z] = v_y ∧ w_z`: `b·c` gates total.
5. **X-derivatives `A_X[x]`** for `x ∈ [a]`:
   `A_X[x] = ⨁_{y ∈ [b], z ∈ [c]} (p[y, z] ∧ D[x, y, z])`.
   Each `x` uses `b·c` AND gates and `b·c − 1` XOR gates: `a·(2·b·c − 1)` gates total.

Summing stages 1–5 gives

    G_A,j = b·c·(2a − 1) + b·(2c − 1) + c·(2b − 1) + b·c + a·(2·b·c − 1)
          = 4·a·b·c + 4·b·c − a − b − c.

Every gate combines two distinct non-constant wires, no two gates share the same input pair and truth table
(`u`, `v`, `w_vec`, and `D` are disjoint input wire sets, and every `t[y, z]` and `p[y, z]` is unique), and
every gate is output-level irredundant (verified by exact `odc_scan.py` on `(2, 2, 2)` over all `2^14 = 16,384`
`(q, D)` assignments with `0` removable gates).

### 4.3 Query: `G_Q = 2·(a − 2) + 2·(b − 2) + Dec(c) + (a + b + c)`

The index slices `i_x` (`p` wires), `i_y` (`q` wires), and `i_z` (`⌈log₂ c⌉` wires) are disjoint wiring slices of
the input index `i`.

**Range-aware MSB-to-LSB one-hot decoder (`decode_onehot_msb(m)` for `m >= 3`).**
For an unsigned binary input `x ∈ [0, m)` of width `k_w = ⌈log₂ m⌉`, each `val ∈ [0, m)` is tested by the
conjunction of its exact minimal prime implicant on `[0, m)`:
- include the positive literal `x_k` for every bit `k` with `(val >> k) & 1 = 1`;
- include the negated literal `¬x_k` for every bit `k` with `(val >> k) & 1 = 0` **if and only if** `val + 2^k < m`;
  omit `¬x_k` whenever `val + 2^k >= m`.

*Correctness of the minimal prime implicant (for all `m >= 3`).* For `x = val`, every included literal holds.
Conversely, suppose `x ∈ [0, m)` satisfies all included literals of `val`. Then every 1-bit of `val` is a 1-bit
of `x`, so `x >= val`. If `x != val`, then `x` has a 1-bit at some position `k` where `val` has a 0-bit; since
`x` passed all included literals, `¬x_k` must have been omitted, so `val + 2^k >= m`. Because `x` also contains
all 1-bits of `val`, `x >= val + 2^k >= m`, contradicting `x ∈ [0, m)`. Thus the conjunction equals `[x = val]`
identically on `[0, m)`.

*No negated outputs and zero standalone NOTs.* For `m >= 3`, `val = 0` satisfies both `0 + 2^0 = 1 < m` and
`0 + 2^1 = 2 < m`, so its literal list has length `>= 2`; and every `val >= 1` has at least one positive literal
(so any length-1 list is an unnegated input wire `x_k`). Ordering each literal list from MSB (`k = k_w − 1`) down
to LSB (`k = 0`) and building left-to-right prefix conjunctions via memoized two-input gates (`lgate`, which
absorbs input negations into the 4-bit truth table of the consuming two-input gate) produces `m` unnegated wire
outputs with zero standalone NOT gates.

*Exact count for powers of two.* When `m = 2^k` (`k >= 2`), every 0-bit of every `val < 2^k` satisfies
`val + 2^j < 2^k`, so no literal is dropped and every `val` has length `k`. The memoized prefix tree contains one
two-input gate for every prefix of length `d ∈ {2, 3, ..., k}`:
`Σ_{d=2}^k 2^d = 2^{k+1} − 4 = 2·(2^k − 2)` gates.
Hence decoding `i_x` (`a = 2^p`) uses exactly `2·(a − 2)` gates, decoding `i_y` (`b = 2^q`) uses exactly
`2·(b − 2)` gates, and decoding `i_z` (`c >= 3`) uses `Dec(c)` gates (a procedure-defined count computed exactly
by `costs.py`). Because `i_x`, `i_y`, `i_z` are disjoint wire sets, no gate merges across the three decoders.

Finally, computing `q_2 = z ⊕ (e_a, e_b, e_c)` uses one XOR gate per coordinate (`a + b + c` gates). Since every
`e_t` is an unnegated wire and `z` consists of fresh independent coin wires, none of these `a + b + c` gates
merge or simplify. Total:

    G_Q = 2·(a − 2) + 2·(b − 2) + Dec(c) + (a + b + c).

*ODC verification (§5 kind 3) and branch coverage (§8.5).* Exhaustive `odc_scan.py` checks confirmed `0`
single-gate removable gates (`const=0, own_in=0, absorb_not=0`) on `decode_onehot_msb(m)` embedded in `q_2 = z ⊕ e`
for every `m ∈ {3, 4, ..., 16}` and on full `build_query(p, q, c)` for small `(p, q, c)`. Every construction
branch of `decode_onehot_msb` (`bit_one`, `bit_zero_keep`, `bit_zero_drop`, `conj_len1`, `conj_memo_hit`,
`conj_new_gate`) is covered exhaustively by `SMALL_DECODER_CASES` in `costs.small_case_test()` (100% branch
coverage asserted against all listed `PARAMS`).

### 4.4 Reconstruction: `G_R = 3·(a + b + c) − 1`

From its client state `e = (e_a, e_b, e_c)` (`m_tot = a + b + c` unnegated wires) and answers
`a_1, a_2 ∈ {0, 1}^{m_tot}`:
1. Compute `d_t = a_{1,t} ⊕ a_{2,t}` for `t = 0, ..., m_tot − 1`: `m_tot` XOR gates.
2. Mask `m_t = e_t ∧ d_t` for `t = 0, ..., m_tot − 1`: `m_tot` AND gates.
3. Accumulate `y_out = ⨁_{t=0}^{m_tot - 1} m_t`: `m_tot − 1` XOR gates.

Total: `G_R = 3·(a + b + c) − 1` gates. Every gate combines distinct non-constant inputs and is output-level
irredundant (verified by `odc_scan.py` with `0` removable gates on single-axis reconstruction for `m = 3, 4, 5, 6`).

## 5. The cost theorem

Collecting §4, for every `p >= 2`, `q >= 2`, `c >= 3` with `a = 2^p`, `b = 2^q`, `n0 = a·b·c`, both servers are
identical with `S_j = n0`, `R_j = B_j = ⌈n0 / w⌉`, `U_j = n0`, `G_A,j = 4·a·b·c + 4·b·c − a − b − c`,
`G_P,j = 0`, `C_q,j = C_a,j = a + b + c`, and the client has
`G_Q = 2·(a − 2) + 2·(b − 2) + Dec(c) + (a + b + c)` and `G_R = 3·(a + b + c) − 1`, with perfect correctness
and perfect privacy. All counts are exact for the circuits described. `costs.py` evaluates exactly these
expressions (`point(p, q, c)`).

## 6. Native points

At `n = 10^14` bits, the headline point is `(p, q, c) = (16, 15, 46567)` (`a = 65536`, `b = 32768`, `c = 46567`):
- `n0 = 100,001,871,036,416 >= 10^14` (exact multiple of `w = 32768`, `R = B = 3,051,814,912`)
- `W = 500,015,458,667,033`
- `S = 100,001,871,036,416` (`1.000019·n`, **720.6× lower** than starter)
- `C = 289,742` (**97,508× lower** than starter)
- `L = 869,280` (`G_Q = 434,668`, `G_R = 434,612`; **130,004× lower** than starter)
- `P = 100,001,871,036,416` (**8,630× lower** than starter)

`costs.py` also lists five additional native points spanning `10^9` through `10^15`. No direct sums are nominated.

## 7. Relation to published work

- **Source.** The algebraic protocol is the classic two-server `O(n^{1/3})`-communication cube / degree-3
  derivative PIR construction of Chor, Goldreich, Kushilevitz, and Sudan (FOCS 1995 / JACM 1998) and Woodruff
  and Yekhanin (CCC 2005 / IEEE TIT 2007), specialized to a 3-partite degree-3 binary polynomial so that the
  constant-term evaluation `F(q_j)` cancels identically and need not be transmitted.
- **What is new here.** Exact concrete Boolean circuits and gate counts for all four algorithms under `rules.md`
  revision 6.4, including: (i) power-of-two `(a, b)` wire-only index splitting eliminating all division circuits,
  (ii) an ODC-irredundant range-aware MSB-to-LSB one-hot decoder `decode_onehot_msb(c)` with zero standalone NOT
  gates, (iii) factored 3D server evaluation (`4abc + 4bc − a − b − c` gates), and (iv) client-state reuse of
  the one-hot indicator vectors together with server-answer pre-XORing (`3(a + b + c) − 1` reconstruction gates,
  saving over 50% compared to naive multiplexer trees).
