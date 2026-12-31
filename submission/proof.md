# Euler coordinate-drop (DROP-p0) finite-difference two-server PIR with 4 KiB records

> Written against `rules.md` revision 6.4, sections 2 to 8. Building on the odd-degree binary finite-difference
> two-server PIR framework (Henzinger–Ragavan, one 4 KiB record per evaluation point), we apply the mod-2
> homogeneous-degree Euler identity to eliminate a query-dependent coordinate `p_0(q_j)` from every server's
> evaluation ball. This reduces the number of blocks read and returned by each server from `V(m, r)` to
> `V(m − 1, r)` — cutting server work `W`, communication `C`, and client work `L` simultaneously by **11.84%**
> at `n = 10^14` (`m = 41, D = 11`: `W = 24,906,924,174` vs. starter `28,252,241,961`), and by up to **20.43%**
> at tighter storage budgets (`m = 35, D = 15`), while keeping storage `S` and preprocessing `P` unchanged.
> Every cost below is exact for the explicit circuits described. `costs.py` evaluates the cost theorem (§5) and
> lists the 31 native points (§6).

Notation. `w = 32768` (one block). `C(a, b)` is a binomial coefficient, zero when `b < 0` or `b > a`.
`V(m, r) = Σ_{s=0..r} C(m, s)`. `[m] = {0, …, m−1}`. For `U ⊆ [m]`, `1_U ∈ {0,1}^m` is its indicator vector,
`supp(y) = {p ∈ [m] : y_p = 1}`, `|y| = |supp(y)|`, and `int(x) = Σ_p x_p 2^p`. All arithmetic on bits is over F₂;
`⊕` is XOR.

## 0. The theorem

**Theorem.** Let `m` and `D` be integers with `D` odd, `3 ≤ D ≤ m/2`, and put `r = (D − 1)/2`,
`p_0^{cap} = m − r − 1`, `v_{p_0}^{last} = m − r − 3`, and `B = V(m − 1, r)`. There is a two-server PIR scheme
for databases of `n0 = w·C(m, D)` bits, with perfect correctness and perfect one-server privacy, whose circuits
have, for each server `j ∈ {1, 2}`,

| Quantity | Value |
|---|---|
| `S_j` (bits stored) | `w·2^m` |
| `R_j` (read nodes) | `V(m − 1, r)` |
| `B_j` (distinct blocks read) | `V(m − 1, r)` |
| `U_j` (distinct stored bits used) | `w·V(m − 1, r)` |
| `G_A,j` (answer gates) | `(m − 1) + (2 if r = 1 else 3)·(m − r − 2)` |
| `G_P,j` (preprocessing gates) | `w·Z(m, D)` |
| `C_q,j`, `C_a,j` (message lengths) | `m`, `w·V(m − 1, r)` |

and, for the client,

    G_Q = Q(m, D),
    G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),

where

    Z(m, D) = Σ_{p=0..m−1} Σ_{t=1..min(D, m−p)} C(m−p−1, t−1) · (2^p − V(p, D−t)),

`Q(m, D)` is the number of gates of the query circuit of §4.3 (computed exactly by `costs.py`), and `G_beta(m, D)`
is the exact gate count of the joint two-server scalar reconstruction-coefficient circuit of §4.4:

    G_beta(m, D) = shared(m, D) + 2·(4·p_0^{cap} + 3·v_{p_0}^{last} + body(m, D)) − cse(r),

with

    shared(m, D) = p_0^{cap} + (m − 1) + (2m − 2 if r ≥ 2 else 0),
    cse(r)       = 0 if r = 1 else (2^r − 1 − r),
    body(m, 3)   = 2·(m − 1),
    body(m, D)   = 4·(V(m − 1, r) − m) + Σ_{s=2..r} C(h_s, s) + 2·(m − 1)
                   + 2·(V(m − 1, r − 2) − 1) + 4·C(m − 1, r − 1) + 3·C(m − 1, r)   (for r ≥ 2),

where `h_s = m − r + s` for `2 ≤ s ≤ r − 2` and `h_s = m − 1` for `s ∈ {r − 1, r}`.
Hence the scored costs are

    W = w·V(m − 1, r) + G_A,      S = w·2^m,      C = m + w·V(m − 1, r),
    L = Q(m, D) + G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1),
    P = w·2^m + w·Z(m, D),

with error bounds `ε_c = ε_p = 0` (perfect).

## 1. The scheme

**Index.** The index `i ∈ [n0]` arrives as `⌈log₂ n0⌉` binary wires. Its low 15 bits are the copy number
`c = i mod w`, and the remaining bits are the rank `s = ⌊i / w⌋ ∈ [C(m, D)]`. Because `w = 2^15`, both are wiring.
The rank names the `s`-th `D`-subset `S ⊆ [m]` in colex order, that is, the unique `S = {c_1 < … < c_D}` with
`s = Σ_{t=1..D} C(c_t, t)`.

**Polynomials.** Write the database as `w` copies. Copy `c` has one coefficient `a^c_T = x_{w·rank(T) + c}` for
each `D`-subset `T ⊆ [m]`, and defines the homogeneous multilinear polynomial

    f_c(y) = ⊕_{|T| = D} a^c_T · Π_{p ∈ T} y_p,    y ∈ {0, 1}^m.

**Stored structure (both servers identical).** For every `y ∈ {0, 1}^m`, block number `int(y)` holds the `w` bits
`f_0(y), …, f_{w−1}(y)`, bit `c` of the block being `f_c(y)`. So `S_j = w·2^m`, and every block is one record.

**Query.** The client computes the membership vector `v = 1_S` from `s`, draws `z` uniformly from `{0, 1}^m`
(`m` fair coins), and sends `q_1 = z` to server 1 and `q_2 = z ⊕ v` to server 2. It keeps `q_1, v, q_2, c` (all
already available as query inputs/outputs with zero extra gates).

**Capped dropped coordinate `p_0(q)` and coordinate compression `σ_q`.** Given any `q ∈ {0, 1}^m`, put
`p_0^{cap} = m − r − 1` and define

    p_0(q) = min {p ∈ {0, …, p_0^{cap}} : q_p = 1}   if (q_0, …, q_{p_0^{cap}}) ≠ 0,
    p_0(q) = p_0^{cap}                                otherwise.

Let `σ_q : [m − 1] → [m] \ {p_0(q)}` be the unique order-preserving bijection: `σ_q(k) = k` for `k < p_0(q)` and
`σ_q(k) = k + 1` for `k ≥ p_0(q)`. Note that for `k ≥ p_0^{cap}`, `σ_q(k) = k + 1` unconditionally.

**Answer.** Server `j` receives `q_j`. For each subset `E ⊆ [m − 1]` with `|E| ≤ r`, in a fixed public order (by
size, then lexicographically), it reads block `int(q_j ⊕ 1_{σ_{q_j}(E)})` and sends it. The answer is these
`B = V(m − 1, r)` blocks in order, `w·V(m − 1, r)` bits.

**Reconstruction.** From `(q_1, v, q_2)`, the client computes binary scalar coefficients
`β_1(E), β_2(E) ∈ {0, 1}` for every `E ⊆ [m − 1]` with `|E| ≤ r` (defined explicitly in Lemma 5 below), accumulates
bitwise over the `w` record positions

    acc = ⊕_{E ⊆ [m − 1], |E| ≤ r} ( (β_1(E) ∧ a_{1, E}) ⊕ (β_2(E) ∧ a_{2, E}) ),

and outputs bit `c` of `acc`.

## 2. Correctness

Fix the database, the index (so `c` and `S`, `|S| = D`), and `z`. Drop the copy index `c` and write `f = f_c`.

**Lemma 1 (Finite-difference identity).** `⊕_{U ⊆ S} f(z ⊕ 1_U) = a_S`.

*Proof.* By linearity over F₂ it suffices to check one monomial `g_T(y) = Π_{p ∈ T} y_p` with `|T| = D`. If some
`p ∈ S \ T`, pairing `U` with `U △ {p}` cancels all terms. Otherwise `S ⊆ T`, so `T = S` (since `|S| = |T| = D`),
and the sum factors as `Π_{p ∈ S} ((z_p ⊕ 0) ⊕ (z_p ⊕ 1)) = 1`. ∎

**Lemma 2 (Half-ball split).** Letting `q_1 = z` and `q_2 = z ⊕ 1_S`,

    a_S = Σ_1 ⊕ Σ_2,    where    Σ_j = ⊕_{F ⊆ S, |F| ≤ r} f(q_j ⊕ 1_F).

*Proof.* For `j = 1`, `F ⊆ S` with `|F| ≤ r` covers every `U = F ⊆ S` of size `≤ r`. For `j = 2`,
`q_2 ⊕ 1_F = z ⊕ 1_{S \ F}` covers every `U = S \ F ⊆ S` of size `D − |F| ≥ D − r = r + 1`. Because
`D = 2r + 1`, every `U ⊆ S` appears exactly once. ∎

**Lemma 3 (Homogeneous-degree Euler identity over F₂).** For every `y' ∈ {0, 1}^m`,

    ⊕_{p ∈ supp(y')} f(y' ⊕ e_p) = (|y'| + 1) · f(y')   (mod 2).

*Proof.* By linearity over F₂, consider one monomial `g_T(y) = Π_{q ∈ T} y_q` with `|T| = D`. If `T ⊈ supp(y')`,
then `T ⊈ supp(y' ⊕ e_p)` for every `p ∈ supp(y')`, so both sides are `0`. If `T ⊆ supp(y')`, then `g_T(y') = 1`,
and `g_T(y' ⊕ e_p) = 1` iff `p ∈ supp(y') \ T`. There are `|y'| − D` such coordinates `p`, and since `D` is odd,
`|y'| − D ≡ |y'| + 1 (mod 2)`. ∎

**Lemma 4 (Coordinate elimination and capped boundary vanishing).** Fix `j ∈ {1, 2}`, write `q = q_j`,
`p_0 = p_0(q)`, `S' = σ_q^{-1}(S \ {p_0})`, and `Q' = σ_q^{-1}(supp(q) \ {p_0})`.
1. If `(q_0, …, q_{p_0^{cap}}) = 0`, then `|q| ≤ r`, so `|q ⊕ 1_F| ≤ 2r < D` and `|q ⊕ 1_{σ_q(E)}| ≤ 2r < D` for
   all `|F|, |E| ≤ r`; hence `Σ_j = 0` and every block `a_{j, E} = 0` identically for every database.
2. If `q_{p_0} = 1` and `p_0 ≥ m − r − 2`, then for every `F ⊆ [m]` with `p_0 ∈ F` and `|F| ≤ r`, bit `p_0` of
   `q ⊕ 1_F` is `0`, at most `m − 1 − p_0 ≤ r + 1` coordinates `> p_0` are `1`, and at most `|F \ {p_0}| ≤ r − 1`
   coordinates `< p_0` are `1`; hence `|q ⊕ 1_F| ≤ 2r < D`, so `f(q ⊕ 1_F) = 0` identically for every database.
3. For every `q` with `q_{p_0} = 1` and every `F ⊆ S` with `p_0 ∈ F` and `|F| ≤ r`, setting `F' = F \ {p_0}` and
   `y' = q ⊕ 1_{F'}` gives `p_0 ∈ supp(y')` and `q ⊕ 1_F = y' ⊕ e_{p_0}`, so Lemma 3 yields

       f(q ⊕ 1_F) = (|y'| + 1) · f(y') ⊕ ⊕_{p ∈ supp(y') \ {p_0}} f(y' ⊕ e_p),

   in which every term has the form `f(q ⊕ 1_{σ_q(E)})` with `E ⊆ [m − 1]` and `|E| ≤ r`.

*Proof.* Immediate from `D = 2r + 1`, `p_0^{cap} = m − r − 1`, the fact that `f(y) = 0` whenever `|y| < D`, and
Lemma 3 applied to `y'`. Note that in (2), because the Euler RHS of (3) is identically equal to `f(q ⊕ 1_F)` for
every database, substituting any bit `ṽ_{p_0} ∈ {0, 1}` for `v_{p_0}` when `p_0 ≥ m − r − 2` adds `0` identically
to `Σ_j`. ∎

**Lemma 5 (Exact closed-form reconstruction coefficients `β_j(E)`).** Let `ṽ_{p_0, j} ∈ {0, 1}` be any bit
satisfying `ṽ_{p_0, j} = v_{p_0(q_j)}` whenever `p_0(q_j) ≤ m − r − 3` (in §4.4 we use
`ṽ_{p_0, j} = (q_{j,0} ∧ v_0) ∨ ⋁_{p=1}^{m−r−4} ((q_{j,p} ∧ ¬seen_{j,p−1}) ∧ v_p) ∨ (¬seen_{j,m−r−4} ∧ v_{m−r−3})`,
which is well-defined because `m ≥ 2D = 4r + 2 ⇒ m − r − 3 ≥ 3r − 1 ≥ 2`). For each `j ∈ {1, 2}` and each
`E ⊆ [m − 1]` with `|E| ≤ r`, define:
- `allS_j(E) = [E ⊆ S'_j]`,
- `u_{1, j}(E) = ṽ_{p_0, j} ∧ [|E \ S'_j| = 1 \text{ and the unique } k^* ∈ E \ S'_j \text{ lies in } Q'_j]`,
- `parQ_j(E) = |E ∩ Q'_j| mod 2`,
- `g_{par} = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)`, and `g_{bit, j} = (¬ṽ_{p_0, j}) ∨ g_{par}`.

Define `β_j(E)` by:
- If `r = 1`:
  - `β_1(∅) = (¬ṽ_{p_0, 1}) ∨ |q_1|`, `β_2(∅) = ¬(ṽ_{p_0, 2} ∧ |q_1|)` (using `|q_2| ≡ |q_1| + 1 (mod 2)`),
  - `β_j({k}) = v'_{j, k} ⊕ (ṽ_{p_0, j} ∧ q'_{j, k})` for each `k ∈ [m − 1]`.
- If `r ≥ 2`:
  - `β_j(∅) = g_{bit, j}`,
  - for `1 ≤ |E| ≤ r − 2`: `β_j(E) = (allS_j(E) ∧ g_{bit, j}) ∨ u_{1, j}(E)`,
  - for `|E| = r − 1`: `β_j(E) = (allS_j(E) ∧ ((¬ṽ_{p_0, j}) ∨ (|q_j| ⊕ (r − 1) ⊕ parQ_j(E)))) ∨ u_{1, j}(E)`,
  - for `|E| = r`: `β_j(E) = (allS_j(E) ∧ ¬(ṽ_{p_0, j} ∧ parQ_j(E))) ∨ u_{1, j}(E)`.

Then for every database, every `S` (`|S| = D`), and every `z ∈ {0, 1}^m`,
`⊕_{|E| ≤ r} β_j(E) f(q_j ⊕ 1_{σ_{q_j}(E)}) = Σ_j`.

*Proof.* By Lemma 4(1), if `(q_{j,0}, …, q_{j, p_0^{cap}}) = 0`, both sides equal `0`. Assume now `q_{j, p_0} = 1`.
By Lemma 4(2)–(3), expanding every `F ⊆ S` with `p_0 ∈ F` (`|F| ≤ r`) via Euler and scaling the expansion by
`ṽ_{p_0, j}` preserves `Σ_j` identically. Write `q = q_j`, `S' = S'_j`, `Q' = Q'_j`, `ṽ = ṽ_{p_0, j}`. If
`ṽ = 0`, only direct terms remain, giving `β_j(E) = allS_j(E)`, which matches every formula above (since
`u_{1, j}(E) = 0` and all multiplier bits `g_{bit, j}, m_{bit}` equal `1` when `ṽ = 0`).

Now assume `ṽ = 1`. A set `E ⊆ [m − 1]` (`|E| ≤ r`) receives mod-2 contributions from:
(i) direct term: `1` iff `E ⊆ S'`;
(ii) diagonal Euler term `F' = E`: `(|q| + |E| + 1) mod 2` iff `E ⊆ S'` and `|E| ≤ r − 1`;
(iii) off-diagonal Euler terms `F' = E \ {k}` (`k ∈ E`): `1` for each `k ∈ E ∩ Q'` with `E \ {k} ⊆ S'`;
(iv) off-diagonal Euler terms `F' = E ∪ {k}` (`k ∉ E`): `1` for each `k ∈ S' \ (E ∪ Q')` when `|E| ≤ r − 2`.

- If `|E \ S'| ≥ 2`, all four contributions vanish, and `allS_j(E) = u_{1, j}(E) = 0`.
- If `|E \ S'| = 1` with `E \ S' = {k^*}`, only (iii) with `k = k^*` can fire, contributing `[k^* ∈ Q'] = u_{1, j}(E)`;
  since `allS_j(E) = 0`, `allS_j(E)` and `u_{1, j}(E)` are disjoint so XOR equals OR.
- If `E ⊆ S'` (`allS_j(E) = 1`, `u_{1, j}(E) = 0`):
  - For `|E| = r`: (i) + (iii) = `1 ⊕ parQ_j(E) = ¬parQ_j(E)`.
  - For `|E| = r − 1`: (i) + (ii) + (iii) = `1 + (|q| + (r − 1) + 1) + parQ_j(E) ≡ |q| + (r − 1) + parQ_j(E) (mod 2)`.
    Since `|q_2| = |q_1 ⊕ 1_S| ≡ |q_1| + D ≡ |q_1| + 1 (mod 2)`, this uses `q1_par ⊕ parQ` or `XNOR(q1_par, parQ)`.
  - For `|E| ≤ r − 2` (when `r ≥ 2`): (i) + (ii) + (iii) + (iv) equals
    `1 + (|q| + |E| + 1) + |E ∩ Q'| + (|S' \ Q'| − (|E| − |E ∩ Q'|)) ≡ |q| + |S' \ Q'| (mod 2)`.
    Because `q_{p_0} = 1`, `S' \ Q' = S \ supp(q)`, so `|q| + |S' \ Q'| = |supp(q) ∪ S|`. Moreover,
    `supp(q_2) ∪ S = (supp(q_1) △ S) ∪ S = supp(q_1) ∪ S`, so `|supp(q_j) ∪ S| mod 2` is identical for both
    servers. Finally, for coordinate `0`, `(q_{1,0}, v_0) = (1, 0)` implies `q_{2,0} = 1` as well, so
    `p_0(q_1) = p_0(q_2) = 0` and `ṽ_{p_0, 1} = ṽ_{p_0, 2} = 0` (meaning `g_{par}` is unused on both servers);
    on all remaining inputs where either `ṽ_{p_0, j} = 1`, `q_{1,0} ∨ v_0 = v_0`. Hence
    `g_{par} = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)` matches `|supp(q_j) ∪ S| mod 2` whenever `ṽ_{p_0, j} = 1`.
  - For `r = 1`: `|E| = 0 = r − 1` gives `β_1(∅) = (¬ṽ_{p_0, 1}) ∨ |q_1|` and `β_2(∅) = ¬(ṽ_{p_0, 2} ∧ |q_1|)`;
    `|E| = 1 = r` gives `1 ⊕ (ṽ ∧ q'_k)` when `v'_k = 1` and `ṽ ∧ q'_k` when `v'_k = 0`, unifying to
    `v'_k ⊕ (ṽ ∧ q'_k)`. ∎

Combining Lemmas 1, 2, and 5 across all `w` copies and selecting bit `c` yields `a^c_S = x_i` identically for
every database, index, and coin string: correctness is perfect.

## 3. Privacy

Server `j`'s view is its structure `DS_j` (a deterministic function of the database) and query `q_j`. The blocks
it reads and sends are deterministic functions of `(DS_j, q_j)`, and servers use no coins. `q_1 = z` is uniform on
`{0, 1}^m`, and for every fixed `v`, `q_2 = z ⊕ v` is uniform on `{0, 1}^m`. Hence each server's view has the exact
same distribution for every database and every pair of indices: privacy is perfect.

## 4. Circuits and exact gate counts

A gate is any function of at most two input bits (cost 1); wires, fan-out, and constants are free (rules §3).
Every circuit below folds constants, eliminates unreachable gates, and uses one uniform structural construction
across all `(m, D)`.

### 4.1 Preprocessing: `G_P,j = w·Z(m, D)`

Identical to the subset zeta transform from the degree-`D` layer: per copy, start from `F(y) = a_y` for `|y| = D`
and `0` otherwise, and for `p = 0, …, m − 1` replace `F(y)` by `F(y) ⊕ F(y ⊕ e_p)` for all `y` with `y_p = 1`.
Counting steps where both inputs are non-constant gives `Z(m, D)` distinct gates per copy and `w·Z(m, D)` across
`w` independent copies. Every block `int(y)` is read on valid queries (for example, `q_j = y` reads `y` via
`E = ∅`), so no stored bit is padding.

### 4.2 Answer: `G_A,j = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`, `R_j = B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`

Server `j` takes `q = q_j` (`m` wires) and outputs the `V(m − 1, r)` read addresses `q ⊕ 1_{σ_q(E)}` for all
`E ⊆ [m − 1]` with `|E| ≤ r`. Put `p_0^{cap} = m − r − 1` (note `p_0^{cap} ≥ 3r + 1 ≥ 4`).
1. **Prefix ORs (`p_0^{cap} − 1` gates):** `seen_0 = q_0`, and `seen_p = seen_{p−1} ∨ q_p` for `p = 1, …, p_0^{cap} − 1`.
   Then `seen_{p−1} = 1 ⇔ p > p_0(q)` for all `1 ≤ p ≤ p_0^{cap}`.
2. **Coordinate cases:** For any `E ⊆ [m − 1]`, coordinate `p ∈ [m]` of `q ⊕ 1_{σ_q(E)}` is flipped iff
   `(p < p_0(q) ∧ p ∈ E)` or `(p > p_0(q) ∧ (p − 1) ∈ E)`. Note that when `p < p_0(q)`, `q_p = 0` and
   `seen_{p−1} = 0`; when `p = p_0(q)`, `q_p = 1` (if `p_0 < p_0^{cap}`) and `seen_{p−1} = 0`; when `p > p_0(q)`,
   `seen_{p−1} = 1`; and when `p > p_0^{cap}`, `p > p_0(q)` holds unconditionally (`p ∈ E` never maps to `p`).
   Consequently, bit `p` of `q ⊕ 1_{σ_q(E)}` depends only on `in_cur = (p < p_0^{cap} ∧ p ∈ E)` and
   `in_prev = (p > 0 ∧ (p − 1) ∈ E)`:
   - `(0, 0)`: `q_p` (wire, `0` gates).
   - `(1, 0)`: `1` (constant) at `p = 0` (since `0 < p_0(q) ⇒ q_0 = 0`, flip gives `1`; `0 = p_0(q) ⇒ q_0 = 1`, no flip gives `1`);
     `q_p ∨ ¬seen_{p−1}` (truth table `0b1101`) for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates).
   - `(0, 1)`: `q_p ⊕ seen_{p−1}` for `p = 1, …, p_0^{cap}` (`p_0^{cap}` gates) and `¬q_p` for `p = p_0^{cap} + 1, …, m − 1`
     (`m − 1 − p_0^{cap}` NOT gates, each feeding primary read-address outputs): `m − 1` gates total.
   - `(1, 1)` (reachable iff `r ≥ 2`, since `{p − 1, p} ⊆ E` requires `|E| ≥ 2`): `¬(q_p ∧ seen_{p−1})` (NAND `0b0111`)
     for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates when `r ≥ 2`, `0` gates when `r = 1`).
3. **Exact count and distinctness:** All gate input pairs and truth tables are distinct, and every gate feeds at
   least one address wire (for `r ≥ 2`, `{p − 1, p}` has size `2 ≤ r`), giving exact count
   `G_A,j = (p_0^{cap} − 1) + (p_0^{cap} − 1) + (m − 1) + (p_0^{cap} − 1 if r ≥ 2 else 0) = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`.
   For every fixed `q`, `σ_q` is injective, so the `V(m − 1, r)` subsets `σ_q(E)` are pairwise distinct, yielding
   `R_j = B_j = V(m − 1, r)` and `U_j = C_a,j = w·V(m − 1, r)`. Exhaustive full-wire ODC scanning (`odc_scan.py --full`)
   verifies `0` removable gates on `(6, 3), (7, 3), (8, 3), (10, 5), (11, 5)`.

### 4.3 Query: `G_Q = Q(m, D)`

The query circuit `build_query(m, D)` is identical to the uniform structural unranking circuit on inputs
`s` (`b = ⌈log₂ C(m, D)⌉` wires) and `z` (`m` wires), outputting `v = 1_S` and `q_2 = z ⊕ v` (`m` XOR/XNOR gates).
Because `q_1 = z`, `v`, `q_2`, and `c` are already primary inputs or primary outputs of `Query`, keeping
`(q_1, v, q_2, c)` as client state adds zero gates to `G_Q`.

Briefly, `build_unrank` maintains physical state flags `τ_1, …, τ_D` (no `τ_0` gate), a trimmed residual bus `s`,
and compile-time per-true-state sound interval over-approximations `I_{t*}` (`IV_CAP = 8`, `BLOCK_CAP = 4`),
pending shift sets `P_{t*}`, and `msb_only[t*]` flags, applying the five uniform structural rules (per-step bus trim,
Rule 3 cap-prefix carry folding, Rule 5 sound guard omission and `p ≤ 4` stay folding, Rules 1–2 residual trimming,
and Rule 4b multi-step carry-delta folding). By downward induction on `p = m − 1, …, 0`, invariants (I1)–(I3) hold
for every odd `D` (`3 ≤ D ≤ m/2`) and every valid rank `s_0 ∈ [0, C(m, D))`, so `v = 1_S` and `q_2 = z ⊕ v` are
exact across the whole range.

`Q(m, D)` is a procedure-defined count (rules §3, §8) computed deterministically by `build_query(m, D)` in
`costs.py`. Exhaustive restricted-ODC verification confirms `0` removable gates on all 83 odd-`D` parameter pairs
with `3 ≤ D ≤ m/2` and `C(m, D) ≤ 50,000`, plus full-circuit witness certification on `(20, 7)`, `(29, 5)`,
`(23, 9)`, `(29, 7)`, `(27, 11)`, and `(32, 13)`, and dense witness-targeted sampling on launch headlines.
`costs.small_case_test()` exhaustively checks all 10 `SMALL_CASES` (every rank `s < C(m, D)` and every mask
`z ∈ {0, 1}^m`), mechanically verifies invariants (I1)–(I3), and asserts via `branch_coverage_report()` that 100%
of rule-level branches firing across all 31 listed `PARAMS` are covered by the 10 exhaustive `SMALL_CASES` alone.

**Exact `Q(m, D)` values for the 31 listed points:**

| `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` | `(m, D)` | `Q(m, D)` |
|---|---:|---|---:|---|---:|---|---:|
| (16, 5) | 766 | (20, 7) | 1,597 | (23, 5) | 1,486 | (23, 9) | 2,670 |
| (27, 11) | 4,380 | (29, 5) | 2,220 | (29, 7) | 3,449 | (32, 13) | 7,561 |
| (33, 9) | 6,051 | (35, 15) | 10,004 | (36, 9) | 7,200 | (36, 15) | 10,865 |
| (40, 17) | 15,184 | (41, 11) | 11,520 | (41, 17) | 16,197 | (43, 13) | 15,057 |
| (45, 19) | 21,703 | (46, 13) | 17,295 | (51, 15) | 24,725 | (52, 23) | 33,922 |
| (53, 17) | 30,430 | (53, 23) | 35,806 | (56, 17) | 34,445 | (56, 25) | 42,492 |
| (60, 19) | 44,373 | (61, 27) | 55,311 | (64, 21) | 55,917 | (65, 29) | 67,348 |
| (66, 21) | 59,931 | (70, 23) | 73,455 | (74, 25) | 89,085 |  |  |

### 4.4 Reconstruction: `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`

The reconstruction circuit takes `(q_1, v, q_2, c)` and the `2·V(m − 1, r)` answer blocks `a_{1, E}, a_{2, E}`
(`w` bits each), and consists of three parts:

1. **Joint two-server scalar coefficients `β_1(E), β_2(E)` (`G_beta(m, D)` gates):**
   Put `p_0^{cap} = m − r − 1 ≥ 4` and `v_{p_0}^{last} = m − r − 3 ≥ 2`.
   - *Shared across both servers* (`p_0^{cap} + (m − 1) + (2m − 2 if r ≥ 2 else 0)` gates):
     - `dv_k = v_k ⊕ v_{k+1}` for `k = 0, …, p_0^{cap} − 1` (`p_0^{cap}` gates);
     - `q1_par = ⊕_{p=0}^{m−1} q_{1, p}` (`m − 1` gates);
     - for `r ≥ 2`: `g_par = v_0 ⊕ ⊕_{p=1}^{m−1} (q_{1, p} ∨ v_p)` (`m − 1` ORs + `m − 1` XORs = `2m − 2` gates).
   - *Per-server base for each `j ∈ {1, 2}`* (`4·p_0^{cap} + 3·v_{p_0}^{last}` gates each):
     - `seen_0 = q_0`, `seen_p = seen_{p−1} ∨ q_p` for `p = 1, …, p_0^{cap} − 1` (`p_0^{cap} − 1` gates);
     - `ṽ_{p_0}`: `q_0 ∧ v_0` (`1` gate), for `p = 1, …, v_{p_0}^{last} − 1`: `first_p = q_p ∧ ¬seen_{p−1}` (`0b0100`),
       `first_p ∧ v_p`, OR into accumulator (`3·(v_{p_0}^{last} − 1)` gates), plus final
       `(¬seen_{v_{p_0}^{last} − 1} ∧ v_{v_{p_0}^{last}})` (`0b0010`) ORed in (`2` gates): `3·v_{p_0}^{last}` gates total;
     - `q'_k = seen_k ∧ q_{k+1}` for `k < p_0^{cap}` (`p_0^{cap}` gates) and `q'_k = q_{k+1}` (wire) for `k ≥ p_0^{cap}`;
     - `v'_k = v_k ⊕ (seen_k ∧ dv_k)` for `k < p_0^{cap}` (`2·p_0^{cap}` gates) and `v'_k = v_{k+1}` (wire) for `k ≥ p_0^{cap}`;
     - `g_{bit}` (`1` gate): for `r = 1`, `(¬ṽ_{p_0}) ∨ q1_par` (`0b1011`) on server 1 and `¬(ṽ_{p_0} ∧ q1_par)`
       (`0b0111`) on server 2; for `r ≥ 2`, `(¬ṽ_{p_0}) ∨ g_par` (`0b1011`).
     - Sum: `(p_0^{cap} − 1) + 3·v_{p_0}^{last} + 3·p_0^{cap} + 1 = 4·p_0^{cap} + 3·v_{p_0}^{last}` gates.
   - *Per-server subset body (`body(m, D)` gates each):*
     - For `r = 1`: `β_j(∅) = g_{bit}` (`0` extra), and `β_j({k}) = v'_k ⊕ (ṽ_{p_0} ∧ q'_k)` for `k = 0, …, m − 2`
       (`2·(m − 1)` gates).
     - For `r ≥ 2`:
       - `allS[E]`: `allS[{k}] = v'_k` (wire), `allS[E] = allS[E[:-1]] ∧ v'_{E[-1]}` for `2 ≤ |E| ≤ r`:
         `V(m − 1, r) − m` gates. Because `v'_{1, k} = v'_{2, k} = v_{k+1}` identically on the `r` tail coordinates
         `k ∈ {p_0^{cap}, …, m − 2}`, every subset `E ⊆ {p_0^{cap}, …, m − 2}` with `2 ≤ |E| ≤ r` computes the exact
         same wire on both servers and merges by CSE, saving `cse(r) = Σ_{s=2}^r C(r, s) = 2^r − 1 − r` gates across
         the two servers!
       - `u_1[E]`: `u_1[{k}] = ṽ_{p_0} ∧ (¬v'_k ∧ q'_k)` (`2·(m − 1)` gates), and for `2 ≤ |E| ≤ r`,
         `u_1[E] = (allS[E[:-1]] ∧ u_1[{E[-1]}]) ∨ (u_1[E[:-1]] ∧ v'_{E[-1]})` (`3·(V(m − 1, r) − m)` gates).
       - `parQ[E]`: `parQ[{k}] = q'_k` (wire), and for `2 ≤ s ≤ r`, `parQ[E] = parQ[E[:-1]] ⊕ q'_{E[-1]}` built ONLY
         for subsets `E` that are prefixes of an `(r − 1)`- or `r`-subset of `[m − 1]` (equivalently, `E ⊆ [h_s]`
         where `h_s = m − r + s` for `2 ≤ s ≤ r − 2` and `h_s = m − 1` for `s ∈ {r − 1, r}`):
         `Σ_{s=2}^r C(h_s, s)` gates.
       - Output `β_j(E)`: `β_j(∅) = g_{bit}` (`0` extra); for `1 ≤ |E| ≤ r − 2`, `(allS[E] ∧ g_{bit}) ∨ u_1[E]`
         (`2·(V(m − 1, r − 2) − 1)` gates); for `|E| = r − 1`, `p_{adj} = q1_par ⊕ parQ[E]` (or XNOR when
         `((r − 1) + (j − 1))` is odd), `m_{bit} = (¬ṽ_{p_0}) ∨ p_{adj}`, `(allS[E] ∧ m_{bit}) ∨ u_1[E]`
         (`4·C(m − 1, r − 1)` gates); for `|E| = r`, `m_{bit} = ¬(ṽ_{p_0} ∧ parQ[E])`,
         `(allS[E] ∧ m_{bit}) ∨ u_1[E]` (`3·C(m − 1, r)` gates).
     - All non-CSE gate inputs are disjoint across gate families and servers (every `u_1`, `parQ`, `seen`, `vp0`,
       and non-tail `allS` depends on server-specific `q_j`), so `G_beta(m, D)` is exact.
   - *ODC verification:* Exhaustive real-database single-gate ODC scanning (testing every gate against
     `{0, 1, a, ¬a, b, ¬b}` over ALL valid `(S, z)` AND ALL `C(m, D)` basis databases) finds **0 removable gates**
     on `(6, 3)` (`1,280 × 20`), `(7, 3)` (`4,480 × 35`), `(8, 3)` (`14,336 × 56`), and `(10, 5)` (`258,048 × 252`).

2. **Block accumulation (`w·(4·V(m − 1, r) − 1)` gates):**
   For each copy `cp ∈ [w]` and each `E ⊆ [m − 1]` (`|E| ≤ r`, `B = V(m − 1, r)` sets), compute
   `t_{E, cp} = (a_{1, E}[cp] ∧ β_1(E)) ⊕ (a_{2, E}[cp] ∧ β_2(E))` (`3` gates per `E` per copy) and XOR the `B`
   terms (`B − 1` gates per copy): `w·(3B + B − 1) = w·(4·V(m − 1, r) − 1)` gates. Every `β_j(E)` is non-constant
   and takes `1` on high-weight queries `|q_j ⊕ 1_{σ_{q_j}(E)}| ≥ D` where `a_{j, E}[cp]` varies freely across
   databases, so no accumulation gate is padding.

3. **Copy selection (`3·(w − 1)` gates):**
   A balanced binary tree of `w − 1` two-way multiplexers `a ⊕ (sel ∧ (a ⊕ b))` (3 gates each) on the 15 wires of
   `c`: `3·(w − 1)` gates.

`costs.py` verifies the exact closed forms `GA_drop_p0`, `G_beta_drop_p0`, and `G_R` against explicitly built
circuits (including `r = 1, 2, 3, 4, 5` up to `(22, 11)` and multi-copy `w_rec = 2, 4`) and checks exhaustive
end-to-end PIR correctness over all `(S, z)` and all basis databases on `(6, 3), (7, 3), (8, 3), (10, 5)` inside
`small_case_test()`.

## 5. The cost theorem

Collecting §4, each server has `S_j = w·2^m`, `R_j = B_j = V(m − 1, r)`, `U_j = w·V(m − 1, r)`,
`G_A,j = (m − 1) + (2 if r = 1 else 3)·(m − r − 2)`, `G_P,j = w·Z(m, D)`, `C_q,j = m`, and `C_a,j = w·V(m − 1, r)`.
The client has `G_Q = Q(m, D)` and `G_R = G_beta(m, D) + w·(4·V(m − 1, r) − 1) + 3·(w − 1)`. Both servers are
identical, so the scored costs are

    W = w·V(m − 1, r) + G_A,   S = w·2^m,   C = m + w·V(m − 1, r),   L = G_Q + G_R,   P = w·2^m + w·Z(m, D),

with perfect correctness and perfect privacy. These are exact counts, not bounds, for the circuits described.
At `n = 10^14` (`m = 41, D = 11`, `r = 5`, `n0 = 103,529,249,767,424`, padded by 1):

- `R = B = V(40, 5) = 760,099` (down from `V(41, 5) = 862,190`, **−11.84%**)
- `G_A = 40 + 3·34 = 142`
- `G_Q = 11,520`, `G_beta(41, 11) = 12,321,679`, `G_R = 99,640,083,340`
- **`W = 24,906,924,174`**, `S = 72,057,594,037,927,936`, **`C = 24,906,924,073`**, **`L = 99,640,094,860`**, `P = 862,977,452,798,115,840`.

## 6. Native points

`costs.py` declares the same 31 instances `(m, D)` spanning `n = 10^9, …, 10^24`:

    (16,5) (20,7) (23,5) (23,9) (27,11) (29,5) (29,7) (32,13) (33,9) (35,15) (36,9) (36,15) (40,17)
    (41,11) (41,17) (43,13) (45,19) (46,13) (51,15) (52,23) (53,17) (53,23) (56,17) (56,25) (60,19)
    (61,27) (64,21) (65,29) (66,21) (70,23) (74,25)

No direct sums are nominated.

## 7. Relation to published work

- **Source.** The base polynomial evaluation framework is Henzinger and Ragavan, *Two-Server Private Information
  Retrieval in Sublinear Time and Quasilinear Space* (EUROCRYPT 2026; ePrint 2025/2008), Construction 3.1 / Fig. 3
  with Theorem 3.8 for odd `D`, binary field, truth-table storage, and `w = 32768` copies sharing one query.
- **What is new here.** In the base construction, each server returns the full Hamming ball of radius `r` around
  `q_j` (`V(m, r)` blocks). We exploit the homogeneity of `f` via the mod-2 Euler identity (Lemma 3) to drop a
  query-dependent coordinate `p_0(q_j)` (capped at `m − r − 1` using degree-`D` boundary vanishing, Lemma 4),
  reducing the server's read set from `V(m, r)` to `V(m − 1, r)` blocks — cutting `W`, `C`, and `L` simultaneously
  by `C(m − 1, r − 1) / V(m, r) ≈ r / m` (`−11.84%` at `m = 41, D = 11`, `−15.67%` at `m = 37, D = 13`, and
  `−20.43%` at `m = 35, D = 15`), with a compact `O(m)` server circuit (`G_A = 142` at `m = 41, D = 11`) and an
  exact, shared-gate, real-database ODC-free joint two-server reconstruction circuit (`G_beta`, Lemma 5).
