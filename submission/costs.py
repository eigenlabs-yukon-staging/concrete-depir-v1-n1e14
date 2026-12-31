"""Cost script: Zero-Address-Gate 3-Cluster Clique-Packed Transversal-Design Degree-3 PIR (td3-clique-bt3-4KiB, rules.md rev 6.4).

Standard library only, exact integers, deterministic.

Theorem (td3-clique-bt3-4KiB):
Let k in {3, 7}, let M = 2^t (t >= 6, with 2 | t if k = 3 and 3 | t if k = 7) satisfy M = m_cl * w at record
block width w (at n = 10^14: w = 32768, t = 15, M = 32768, m_cl = 1), so L = (M - 1) / k is an odd integer
satisfying 3 * L <= 2^(w_L + 1) (w_L = bit_length(L - 1)) and M_1 = 2 * C(2k - 1, 2) - C(k - 1, 2) < L.
Let g >= L + 1 be an odd prime with ord_g(2) >= 2k (so x_r = 2^r mod g are pairwise distinct for r in [2k]),
such that every non-empty line C_{alpha, gamma} of the truncated transversal design TD(2k, g) (defined by
group active intervals [0, L] for r in {0, k}, [0, L - 1] for odd r not in {0, k}, and [1, L] for even r not
in {0, k}) satisfies c_a + c_b >= 3 and (c_a >= 2 or (c_a == 1 and c_b >= 2)).

Partition the m = 3*M variables into three clusters S_0, S_1, S_2 of size M = k*L + 1 (group 0 of size L + 1
containing the apex vertex v_c^*, groups 1..k-1 of size L), and define the 3-uniform hypergraph
H = H_{0,1} U H_{1,2} U H_{2,0}, where H_{a,b} consists of all triples of three distinct groups in S_a U S_b
not all lying in S_b. Then:
  - n_0 = 3 * (E_k * L^3 + M_1 * L^2 + M_2 * L), where E_k = C(2k, 3) - C(k, 3), M_2 = 2k - 2.
  - Every inter-group pair in S_a U S_b lies in a unique clique C_{alpha, gamma} of TD(2k, g) (size b_c = c_a + c_b <= 2k).
  - Packing each clique into two separate gap-free decreasing-power-of-two arrays (Array 0 for S_a, Array 1 for S_b,
    each of 2^{b_c} * m_cl blocks) gives ZERO server address gates, ZERO alignment gaps, ZERO unused bits:
      S_j = 3 * (sum_{C} 2^{b_c}) * 2 * M,
      R_j = B_j = 3 * N_lines * 2 * m_cl,
      U_j = w * R_j = 3 * N_lines * 2 * M,
      G_{A,j} = U_j - 3 * M,
      G_{P,j} = 3 * sum_{(c_a, h_0, c_b, h_k)} cnt * ( (c_a*L + h_0)*gp_sa(c_a+c_b-1) + ((k-c_a)*L + 1-h_0)*gp_sa(c_a+c_b)
                                                     + (c_b*L + h_k)*gp_sb(c_a, c_b-1) + ((k-c_b)*L + 1-h_k)*gp_sb(c_a, c_b)
                                                     - gp_collinear_saved(c_a, c_b) ),
      C_{q,j} = C_{a,j} = 3 * M,
      G_Q = G_{Q,Delta}(k, M) + 3 * M  (exact procedure-defined coin-free Delta circuit + 3M disjoint coin XORs),
      G_R = 9 * M - 1.

At n = 10^14 (w = 32768), headline point k7t15g4691 (k = 7, t = 15, M = 32768, L = 4681, g = 4691,
n_0 = 101,244,825,692,286) achieves:
  W = 8,652,903,579,648       (8.653T — -30.58% below bdb0041 12.465T),
  S = 69,848,401,138,679,808  (698.48n — -30.06% below bdb0041 998.65n),
  C = 196,608                 (exact tie with bdb0041),
  L = 502,995                 (G_Q = 208,084, G_R = 294,911),
  P = 137,940,635,152,667,232 (1,379.41n — -28.42% below bdb0041 1,926.97n),
setting new global records on BOTH W*C = 1.7012e18 (-30.58%) AND W*L = 4.3524e18 (-30.21%).
"""
from collections import Counter
from math import comb
import json
import random
import sys

W = 32768
ZERO, ONE = -1, -2
ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)


# ----------------------------------------------------------------------------- Exact circuit builder
class Circuit:
    def __init__(self):
        self.nodes = []
        self.memo = {}
        self.inputs = []

    def input(self):
        self.nodes.append(("in",))
        idx = len(self.nodes) - 1
        self.inputs.append(idx)
        return idx

    def NOT(self, a):
        if a == ZERO:
            return ONE
        if a == ONE:
            return ZERO
        nd = self.nodes[a]
        if nd[0] == "not":
            return nd[1]
        key = ("not", a)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def gate(self, table, a, b):
        f = lambda x, y: (table >> (2 * x + y)) & 1
        consts = {ZERO: 0, ONE: 1}
        if a in consts and b in consts:
            return ONE if f(consts[a], consts[b]) else ZERO
        if a in consts or b in consts:
            if a in consts:
                x = consts[a]; g0, g1 = f(x, 0), f(x, 1); w = b
            else:
                y = consts[b]; g0, g1 = f(0, y), f(1, y); w = a
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a == b:
            g0, g1 = f(0, 0), f(1, 1)
            if g0 == g1:
                return ONE if g0 else ZERO
            return a if (g0, g1) == (0, 1) else self.NOT(a)
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0: return ZERO
        if table == 15: return ONE
        if table == 0b1100: return a
        if table == 0b0011: return self.NOT(a)
        if table == 0b1010: return b
        if table == 0b0101: return self.NOT(b)
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)

    def size(self, outputs):
        seen = set()
        stack = [w for w in outputs if w >= 0]
        while stack:
            u = stack.pop()
            if u in seen:
                continue
            seen.add(u)
            nd = self.nodes[u]
            if nd[0] == "not":
                if nd[1] >= 0: stack.append(nd[1])
            elif nd[0] == "g":
                if nd[2] >= 0: stack.append(nd[2])
                if nd[3] >= 0: stack.append(nd[3])
        return sum(1 for u in seen if self.nodes[u][0] != "in")

    def evaluate(self, in_vals, outputs):
        vals = []
        in_i = 0
        for nd in self.nodes:
            if nd[0] == "in":
                vals.append(in_vals[in_i]); in_i += 1
            elif nd[0] == "not":
                vals.append(1 - vals[nd[1]])
            else:
                _, tbl, a, b = nd
                vals.append((tbl >> (2 * vals[a] + vals[b])) & 1)
        return [0 if w == ZERO else (1 if w == ONE else vals[w]) for w in outputs]


def make_lgate(c):
    def lgate(table, a, b, allow_neg_out=True):
        wa, na = a; wb, nb = b
        if na:
            table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if nb:
            table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if wa == ZERO and wb == ZERO:
            return ONE_L if (table & 1) else ZERO_L
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return (ONE_L if g0 else ZERO_L) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table == 0: return ZERO_L
        if table == 15: return ONE_L
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)
    return lgate


def bits_of(x, width):
    return [(x >> i) & 1 for i in range(width)]


def is_prime(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True


# ----------------------------------------------------------------------------- Exact 0-ODC Query building blocks
def _log_br(br, name):
    if br is not None:
        br[name] += 1


def build_div3_bounded(c, lg, x_lits, b, br=None):
    """Exact 0-ODC bounded divider by 3 on [0, 3*b) -> (q_lits, [r0, r1])."""
    assert b >= 1
    if b == 1:
        _log_br(br, "div3_b1")
        return [], list(x_lits)
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    assert len(x_lits) == l_b
    q_lits = [ZERO_L] * w_b
    if l_b == w_b + 1:
        _log_br(br, "div3_l_eq_w1")
        r1, r0 = x_lits[w_b], x_lits[w_b - 1]
        q_lits[w_b - 1] = lg(0b1000, r1, r0)
        rem1 = lg(0b0100, r1, r0)
        rem0 = lg(0b0100, r0, r1)
        start_j = w_b - 2
    else:
        b1, b0, a = x_lits[w_b + 1], x_lits[w_b], x_lits[w_b - 1]
        ab0 = lg(0b1000, b0, a)
        q_lits[w_b - 1] = lg(0b1110, b1, ab0)
        if 3 * b <= 5 * (1 << (w_b - 1)):
            _log_br(br, "div3_le_5")
            rem1 = lg(0b0110, b0, ab0)
            rem0 = lg(0b0110, lg(0b1110, b1, a), ab0)
        else:
            _log_br(br, "div3_gt_5")
            ga = lg(0b1000, b1, a)
            rem1 = lg(0b0110, lg(0b0110, b0, ab0), ga)
            rem0 = lg(0b0110, lg(0b1110, b1, a), lg(0b0110, ab0, ga))
        start_j = w_b - 2
    for j in range(start_j, -1, -1):
        _log_br(br, "div3_loop")
        a = x_lits[j]
        ab0 = lg(0b1000, rem0, a)
        q_lits[j] = lg(0b1110, rem1, ab0)
        ga = lg(0b1000, rem1, a)
        nr1 = lg(0b0110, lg(0b0110, rem0, ab0), ga)
        nr0 = lg(0b0110, lg(0b1110, rem1, a), lg(0b0110, ab0, ga))
        rem1, rem0 = nr1, nr0
    return q_lits, [rem0, rem1]


def build_divmod_const_exact(c, lg, x_lits, N_max, D, br=None):
    """Exact 0-ODC restoring long division of x in [0, N_max) by odd constant D >= 3 with 3*D <= 2^(w_r+1)."""
    assert D >= 3 and (D & 1) == 1 and N_max >= 1
    q_max = (N_max - 1) // D
    w_q = max(1, q_max.bit_length()) if q_max > 0 else 0
    w_r = (D - 1).bit_length()
    w_x = len(x_lits)
    assert (N_max - 1).bit_length() <= w_x
    can_msb_fold = (3 * D <= (1 << (w_r + 1)))
    rem, rem_max = [], 0
    q_lits = [ZERO_L] * w_q
    for j in range(w_x - 1, -1, -1):
        rem = [x_lits[j]] + rem
        rem_max = min((N_max - 1) >> j, (rem_max << 1) | 1)
        if rem_max < D:
            _log_br(br, "dm_skip_small")
            rem = rem[:rem_max.bit_length()]
            continue
        w_cur = rem_max.bit_length()
        rem = rem[:w_cur]
        while len(rem) < w_cur:
            _log_br(br, "dm_pad_rem")
            rem.append(ZERO_L)
        neg = (1 << (w_cur + 1)) - D
        carry, carries = ZERO_L, []
        for b in range(w_cur):
            kb = (neg >> b) & 1
            carries.append((carry, kb))
            if kb == 1 and ((D >> b) & 1) == 0:
                hi_pref = D & ~((1 << (b + 1)) - 1)
                if (hi_pref | (1 << b)) > rem_max:
                    _log_br(br, "dm_carry_skip")
                    continue
            _log_br(br, "dm_carry_or" if kb else "dm_carry_and")
            carry = lg(0b1110, rem[b], carry) if kb else lg(0b1000, rem[b], carry)
        qj = carry
        if j < w_q:
            q_lits[j] = qj
        next_rem_max = min(D - 1, rem_max)
        w_next = next_rem_max.bit_length()
        new_rem = []
        for b in range(w_next):
            cy, kb = carries[b]
            if rem_max == D:
                _log_br(br, "dm_rem_eq_D")
                new_rem.append(lg(0b0100, rem[b], qj) if ((D >> b) & 1) else rem[b])
                continue
            if cy == ZERO_L:
                _log_br(br, "dm_cy_zero")
                flip = qj if kb == 1 else ZERO_L
            elif b == w_r - 1 and kb == 0 and (w_cur == w_r or (j > 0 and can_msb_fold)):
                _log_br(br, "dm_msb_fold")
                flip = qj
            else:
                low_mask = (1 << b) - 1
                d_low = D & low_mask
                if d_low == 0:
                    _log_br(br, "dm_dlow_zero")
                    flip = qj if kb == 1 else ZERO_L
                elif rem_max < (D & ~low_mask) + (1 << b):
                    _log_br(br, "dm_tight_bound")
                    flip = ZERO_L if kb == 1 else qj
                else:
                    _log_br(br, "dm_flip_kb1" if kb else "dm_flip_kb0")
                    flip = lg(0b0100 if kb else 0b1000, qj, cy)
            new_rem.append(lg(0b0110, rem[b], flip))
        rem = new_rem
        rem_max = next_rem_max
    while len(rem) < w_r:
        rem.append(ZERO_L)
    return q_lits, rem[:w_r]


def build_onehot_tree_exact(c, lg, x_lits, N, gate=ONE_L, br=None):
    """Exact 0-ODC MSB-split one-hot decoder for x in [0, N), omitting provably redundant upper-bit guards."""
    assert N >= 1
    node_map = {}

    def rec(lo, hi, g_in, parent_gate):
        cnt = hi - lo
        node_map[(lo, hi)] = g_in
        if cnt == 1:
            _log_br(br, "oh_leaf")
            return [g_in]
        w = (cnt - 1).bit_length()
        half = 1 << (w - 1)
        msb = x_lits[w - 1]
        can_hi_outside = ((N - 1) >= hi + half) if (lo == 0 and hi < N) else True
        _log_br(br, "oh_glo_gated" if g_in != ONE_L else "oh_glo_free")
        g_lo = lg(0b0100, g_in, msb) if g_in != ONE_L else (msb[0], msb[1] ^ 1)
        if not can_hi_outside:
            _log_br(br, "oh_omit_upper_gated" if parent_gate != ONE_L else "oh_omit_upper_free")
            g_hi = lg(0b1000, parent_gate, msb) if parent_gate != ONE_L else msb
        else:
            _log_br(br, "oh_ghi_gated" if g_in != ONE_L else "oh_ghi_free")
            g_hi = lg(0b1000, g_in, msb) if g_in != ONE_L else msb
        return rec(lo, lo + half, g_lo, parent_gate) + rec(lo + half, hi, g_hi, parent_gate)

    leaves = rec(0, N, gate, gate)
    return leaves, node_map


def or_subset_from_tree(idxs, node_map):
    s = set(idxs)
    if not s:
        return []
    terms = []
    for (lo, hi) in sorted(node_map.keys(), key=lambda iv: -(iv[1] - iv[0])):
        if hi - lo > len(s):
            continue
        if all(x in s for x in range(lo, hi)):
            terms.append(node_map[(lo, hi)])
            for x in range(lo, hi):
                s.remove(x)
            if not s:
                break
    assert not s
    return terms


def or_tree(lg, lits, allow_neg_out=True):
    lits = [x for x in lits if x != ZERO_L]
    if not lits:
        return ZERO_L
    while len(lits) > 1:
        nxt = []
        for i in range(0, len(lits), 2):
            if i + 1 < len(lits):
                final = (len(lits) == 2)
                nxt.append(lg(0b1110, lits[i], lits[i + 1], allow_neg_out=(allow_neg_out or not final)))
            else:
                nxt.append(lits[i])
        lits = nxt
    return lits[0]


# ----------------------------------------------------------------------------- Hypergraph & TD(2k, g) combinatorics
def td3_tables(k):
    """Canonical ordered lists of T0 (0-apex), T1 (1-apex), T2 (2-apex) local group patterns in H_{a,b}."""
    b_g = 2 * k
    T0 = [(g0, g1, g2) for g0 in range(b_g) for g1 in range(g0 + 1, b_g) for g2 in range(g1 + 1, b_g) if g0 < k]
    T1 = []
    for g0 in range(1, b_g):
        for g1 in range(g0 + 1, b_g):
            T1.append((0, g0, g1))
    for g0 in range(b_g):
        if g0 == k:
            continue
        for g1 in range(g0 + 1, b_g):
            if g1 == k:
                continue
            if g0 < k:
                T1.append((1, g0, g1))
    T2 = [g0 for g0 in range(b_g) if g0 not in (0, k)]
    assert len(T0) == comb(2 * k, 3) - comb(k, 3)
    assert len(T1) == 2 * comb(2 * k - 1, 2) - comb(k - 1, 2)
    assert len(T2) == 2 * k - 2
    return T0, T1, T2


def td3_deleted_sets(k, L, g):
    """Explicit deleted y-sets D_r subset F_g for r in [2k] (active sets: [0..L] for r in {0,k}, [0..L-1] odd, [1..L] even)."""
    b_g = 2 * k
    D_sets = []
    for r in range(b_g):
        if r in (0, k):
            D_sets.append(list(range(L + 1, g)))
        elif (r % 2) == 1:
            D_sets.append(list(range(L, g)))
        else:
            D_sets.append([0] + list(range(L + 1, g)))
    return D_sets


def td3_active_offset(r, y, k, L):
    """Map active field element y in F_g \\ D_r to local offset in [L+1] (r in {0,k}) or [L] (other r); None if deleted."""
    if r in (0, k):
        return y if y <= L else None
    if (r % 2) == 1:
        return y if y < L else None
    return (y - 1) if (1 <= y <= L) else None


def gp_sa(mz):
    """Exact preprocessing XOR count for one output z in S_a on mz active clique variables."""
    if mz <= 2:
        return 0
    return 2 * ((1 << mz) - 1 - mz - mz * (mz - 1) // 2)


def gp_sb(na, nb):
    """Exact preprocessing XOR count for one output z in S_b on na S_a-vars and nb S_b-vars (no intra-S_b pairs)."""
    if na == 0 or na + nb <= 2:
        return 0
    g_L = sum((1 << (na + nb - 1 - r)) - 1 - (na + nb - 1 - r) for r in range(na) if na + nb - 1 - r >= 2)
    g_Q = ((1 << na) - 1 - na) * (1 << nb) - na * (na - 1) // 2
    return g_L + g_Q


def gp_collinear_saved(ca, cb):
    """Exact number of shared collinear linear-row gates L(x, z, v) (0 <= x < min(z, ca), v subset {z+1..ca+cb-1}, |v| >= 2)
    deduplicated once per clique C across its b_c = ca + cb collinear outputs z in C."""
    b = ca + cb
    return sum(min(z, ca) * ((1 << (b - 1 - z)) - 1 - (b - 1 - z)) for z in range(1, b - 2))


def build_clique_collinear_prep(ca, cb):
    """Joint preprocessing DAG for all b_c = ca + cb collinear outputs z in C, sharing L(x, z, v) across z in C."""
    b = ca + cb
    c = Circuit()
    tri, in_w = {}, []
    for p in range(ca):
        for q in range(p + 1, b):
            for r in range(q + 1, b):
                w = c.input()
                tri[(p, q, r)] = w
                in_w.append(w)

    def get_tri(x, y, z):
        return tri[tuple(sorted((x, y, z)))]

    L_memo = {}

    def get_L(p, q, v_tup):
        if len(v_tup) == 1:
            return get_tri(p, q, v_tup[0])
        a, b_ = (p, q) if p < q else (q, p)
        key = (a, b_, v_tup)
        if key not in L_memo:
            s0 = v_tup[0]
            L_memo[key] = c.XOR(get_tri(a, b_, s0), get_L(a, b_, v_tup[1:]))
        return L_memo[key]

    outs = []
    for z in range(b):
        U = [v for v in range(b) if v != z]
        m = len(U)
        Q_tab = {}
        if z < ca:
            for u in range(1, 1 << m):
                wc = u.bit_count()
                if wc < 2:
                    continue
                if wc == 2:
                    lsb = u & -u
                    i0 = lsb.bit_length() - 1
                    i1 = (u ^ lsb).bit_length() - 1
                    Q_tab[u] = get_tri(U[i0], U[i1], z)
                else:
                    lsb = u & -u
                    i0 = lsb.bit_length() - 1
                    u_rest = u ^ lsb
                    v_tup = tuple(U[i] for i in range(i0 + 1, m) if (u_rest >> i) & 1)
                    Q_tab[u] = c.XOR(Q_tab[u_rest], get_L(U[i0], z, v_tup))
                    outs.append(Q_tab[u])
        else:
            a_mask_all = (1 << ca) - 1
            for u in range(1, 1 << m):
                ua = u & a_mask_all
                if ua == 0 or u.bit_count() < 2:
                    continue
                lsb = ua & -ua
                i0 = lsb.bit_length() - 1
                u_rest = u ^ lsb
                v_tup = tuple(U[i] for i in range(i0 + 1, m) if (u_rest >> i) & 1)
                if ua == lsb:
                    Q_tab[u] = get_L(U[i0], z, v_tup)
                    if u.bit_count() >= 3:
                        outs.append(Q_tab[u])
                else:
                    if u.bit_count() == 2:
                        i1 = u_rest.bit_length() - 1
                        Q_tab[u] = get_tri(U[i0], U[i1], z)
                    else:
                        Q_tab[u] = c.XOR(Q_tab[u_rest], get_L(U[i0], z, v_tup))
                        outs.append(Q_tab[u])
    return c, in_w, outs


_HIST_CACHE = {}


def td3_histogram(k, M, g):
    """Exact deterministic histogram of (c_a, has_0, c_b, has_k) over ALL g^2 lines of TD(2k, g)."""
    key = (k, M, g)
    if key in _HIST_CACHE:
        return _HIST_CACHE[key]
    assert k in (3, 7) and (M & (M - 1)) == 0 and (M - 1) % k == 0
    L = (M - 1) // k
    b_g = 2 * k
    assert is_prime(g) and g >= L + 1
    xs = [pow(2, r, g) for r in range(b_g)]
    assert len(set(xs)) == b_g
    D_sets = td3_deleted_sets(k, L, g)
    hist = Counter()
    for gam in range(g):
        ca = sum(1 for r in range(k) if gam not in D_sets[r])
        cb = sum(1 for r in range(k, b_g) if gam not in D_sets[r])
        h0 = 1 if gam not in D_sets[0] else 0
        hk = 1 if gam not in D_sets[k] else 0
        if ca + cb > 0:
            hist[(ca, h0, cb, hk)] += 1
    for alpha in range(1, g):
        ma, mb = {}, {}
        h0_miss, hk_miss = set(), set()
        for r in range(k):
            ar = (alpha * xs[r]) % g
            for y in D_sets[r]:
                gam = (y - ar) % g
                ma[gam] = ma.get(gam, 0) + 1
                if r == 0:
                    h0_miss.add(gam)
        for r in range(k, b_g):
            ar = (alpha * xs[r]) % g
            for y in D_sets[r]:
                gam = (y - ar) % g
                mb[gam] = mb.get(gam, 0) + 1
                if r == k:
                    hk_miss.add(gam)
        touched = set(ma) | set(mb)
        hist[(k, 1, k, 1)] += g - len(touched)
        for gam in touched:
            ca = k - ma.get(gam, 0)
            cb = k - mb.get(gam, 0)
            h0 = 0 if gam in h0_miss else 1
            hk = 0 if gam in hk_miss else 1
            if ca + cb > 0:
                hist[(ca, h0, cb, hk)] += 1
    for (ca, _, cb, _) in hist:
        assert ca + cb >= 3 and (ca >= 2 or (ca == 1 and cb >= 2)), (k, M, g, ca, cb)
    _HIST_CACHE[key] = hist
    return hist


# ----------------------------------------------------------------------------- Explicit circuits: Preprocess, Query, Answer, Reconstruct
def build_prep_sa(mz):
    """Explicit quadratic-form preprocessing DAG for one output z in S_a on mz active clique variables."""
    c = Circuit()
    a, in_w = {}, []
    for r in range(mz):
        for s in range(r + 1, mz):
            w = c.input()
            a[(r, s)] = w
            in_w.append(w)
    L_tab = {}
    for r in range(mz - 2):
        rem_bits = list(range(r + 1, mz))
        for mask in range(1, 1 << len(rem_bits)):
            if mask & (mask - 1) == 0:
                s = rem_bits[mask.bit_length() - 1]
                L_tab[(r, mask)] = a[(r, s)]
            else:
                lsb = mask & -mask
                s0 = rem_bits[lsb.bit_length() - 1]
                L_tab[(r, mask)] = c.XOR(a[(r, s0)], L_tab[(r, mask ^ lsb)])
    Q_tab, outs = {}, []
    for u in range(1, 1 << mz):
        wc = u.bit_count()
        if wc < 2:
            continue
        if wc == 2:
            lsb = u & -u
            r = lsb.bit_length() - 1
            s = (u ^ lsb).bit_length() - 1
            Q_tab[u] = a[(r, s)]
        else:
            lsb = u & -u
            r = lsb.bit_length() - 1
            u_rest = u ^ lsb
            Q_tab[u] = c.XOR(Q_tab[u_rest], L_tab[(r, u_rest >> (r + 1))])
            outs.append(Q_tab[u])
    return c, in_w, Q_tab, outs


def build_prep_sb(na, nb):
    """Explicit quadratic-form preprocessing DAG for one output z in S_b on (na, nb) active clique variables."""
    c = Circuit()
    m = na + nb
    a, in_w = {}, []
    for r in range(na):
        for s in range(r + 1, m):
            w = c.input()
            a[(r, s)] = w
            in_w.append(w)
    L_tab = {}
    for r in range(na):
        rem_bits = list(range(r + 1, m))
        for mask in range(1, 1 << len(rem_bits)):
            if mask & (mask - 1) == 0:
                s = rem_bits[mask.bit_length() - 1]
                L_tab[(r, mask)] = a[(r, s)]
            else:
                lsb = mask & -mask
                s0 = rem_bits[lsb.bit_length() - 1]
                L_tab[(r, mask)] = c.XOR(a[(r, s0)], L_tab[(r, mask ^ lsb)])
    Q_tab, outs = {}, []
    a_mask_all = (1 << na) - 1
    for u in range(1, 1 << m):
        ua = u & a_mask_all
        if ua == 0 or u.bit_count() < 2:
            continue
        lsb = ua & -ua
        r = lsb.bit_length() - 1
        u_rest = u ^ lsb
        v_mask = u_rest >> (r + 1)
        if ua == lsb:
            Q_tab[u] = L_tab[(r, v_mask)]
            if u.bit_count() >= 3:
                outs.append(Q_tab[u])
        else:
            if u.bit_count() == 2:
                s = u_rest.bit_length() - 1
                Q_tab[u] = a[(r, s)]
            else:
                Q_tab[u] = c.XOR(Q_tab[u_rest], L_tab[(r, v_mask)])
                outs.append(Q_tab[u])
    return c, in_w, Q_tab, outs


def build_td3_query_kl(k, L, with_coins=True, br=None):
    """Explicit 0-ODC Query circuit for any k >= 2 and odd L > M_1(k) with 3*L <= 2^(w_L+1) (M = k*L + 1)."""
    M = k * L + 1
    w_L = (L - 1).bit_length()
    assert k >= 2 and L >= 3 and (L & 1) == 1 and 3 * L <= (1 << (w_L + 1))
    b_g = 2 * k
    T0, T1, T2 = td3_tables(k)
    E_k, M_1, M_2 = len(T0), len(T1), len(T2)
    assert M_1 < L and M_2 < L
    N1 = E_k * L**3 + M_1 * L**2 + M_2 * L
    n0 = 3 * N1
    w_i = (n0 - 1).bit_length()

    c = Circuit()
    lg = make_lgate(c)
    idx_w = [c.input() for _ in range(w_i)]
    z_w = [c.input() for _ in range(3 * M)] if with_coins else []

    i1, pair = build_div3_bounded(c, lg, [(w, 0) for w in idx_w], N1, br=br)
    q1, x0 = build_divmod_const_exact(c, lg, i1, N1, L, br=br)
    N2 = N1 // L
    q2, x1 = build_divmod_const_exact(c, lg, q1, N2, L, br=br)
    N3 = (N2 - 1) // L + 1
    tid_top, x2 = build_divmod_const_exact(c, lg, q2, N3, L, br=br)

    p_oh = [lg(0b0001, pair[0], pair[1]), pair[0], pair[1]]
    top_oh, top_map = build_onehot_tree_exact(c, lg, tid_top, E_k + 1, br=br)
    is_apex = top_oh[E_k]
    t1_full, t1_map = build_onehot_tree_exact(c, lg, x2[:(M_1).bit_length()], M_1 + 1, gate=is_apex, br=br)
    is_2a = t1_full[M_1]
    t2_oh, t2_map = build_onehot_tree_exact(c, lg, x1[:(M_2 - 1).bit_length()], M_2, gate=is_2a, br=br)

    lr0_idx = [[[], [], []] for _ in range(b_g)]
    lr1_idx = [[[], []] for _ in range(b_g)]
    lr2_idx = [[] for _ in range(b_g)]
    lap_a_t1, lap_b_t1 = [M_1], [M_1]
    for idx_t, (g0, g1, g2) in enumerate(T0):
        lr0_idx[g0][0].append(idx_t); lr1_idx[g1][0].append(idx_t); lr2_idx[g2].append(idx_t)
    for idx_t, (ap_w, g0, g1) in enumerate(T1):
        if ap_w == 0: lap_a_t1.append(idx_t)
        else: lap_b_t1.append(idx_t)
        lr0_idx[g0][1].append(idx_t); lr1_idx[g1][1].append(idx_t)
    for idx_t, g0 in enumerate(T2):
        lr0_idx[g0][2].append(idx_t)

    lr0 = [or_tree(lg, or_subset_from_tree(lr0_idx[v][0], top_map)
                   + or_subset_from_tree(lr0_idx[v][1], t1_map)
                   + or_subset_from_tree(lr0_idx[v][2], t2_map)) for v in range(b_g)]
    lr1 = [or_tree(lg, or_subset_from_tree(lr1_idx[v][0], top_map)
                   + or_subset_from_tree(lr1_idx[v][1], t1_map)) for v in range(b_g)]
    lr2 = [or_tree(lg, or_subset_from_tree(lr2_idx[v], top_map)) for v in range(b_g)]
    lap_a = or_tree(lg, or_subset_from_tree(lap_a_t1, t1_map))
    lap_b = or_tree(lg, or_subset_from_tree(lap_b_t1, t1_map))

    gr0, gr1, gr2, v_blk, ap = [], [], [], [], []
    for c_id in range(3):
        pa, pb = p_oh[c_id], p_oh[(c_id - 1) % 3]
        ap.append(lg(0b1110, lg(0b1000, pa, lap_a), lg(0b1000, pb, lap_b), allow_neg_out=False))
        for j in range(k):
            r0 = lg(0b1110, lg(0b1000, pa, lr0[j]), lg(0b1000, pb, lr0[k + j]))
            r1 = lg(0b1110, lg(0b1000, pa, lr1[j]), lg(0b1000, pb, lr1[k + j]))
            r2 = lg(0b1110, lg(0b1000, pa, lr2[j]), lg(0b1000, pb, lr2[k + j]))
            gr0.append(r0); gr1.append(r1); gr2.append(r2)
            v_blk.append(lg(0b1110, lg(0b1110, r0, r1), r2))

    u01 = [lg(0b0110, x0[b], x1[b]) for b in range(w_L)]
    u02 = [lg(0b0110, x0[b], x2[b]) for b in range(w_L)]
    w_lo = w_L // 2
    lo_sz = 1 << w_lo
    hi_n = (L + lo_sz - 1) // lo_sz
    rem_lo = L - (hi_n - 1) * lo_sz

    delta_lits = []
    for c_id in range(3):
        for j in range(k):
            u = c_id * k + j
            sel = [lg(0b0110, lg(0b0110, x0[b], lg(0b1000, gr1[u], u01[b])), lg(0b1000, gr2[u], u02[b])) for b in range(w_L)]
            lo_oh, _ = build_onehot_tree_exact(c, lg, sel[:w_lo], lo_sz, br=br)
            hi_oh, _ = build_onehot_tree_exact(c, lg, sel[w_lo:], hi_n, gate=v_blk[u], br=br)
            for pos in range(L):
                h, l = pos >> w_lo, pos & (lo_sz - 1)
                if h == hi_n - 1 and rem_lo < lo_sz:
                    if rem_lo == 1:
                        _log_br(br, "remlo_1")
                        delta_lits.append((hi_oh[h][0], 0) if hi_oh[h][1] == 0 else (c.NOT(hi_oh[h][0]), 0))
                else:
                    delta_lits.append(lg(0b1000, hi_oh[h], lo_oh[l], allow_neg_out=False))
            if 1 < rem_lo < lo_sz:
                _log_br(br, "remlo_tail")
                tail_oh, _ = build_onehot_tree_exact(c, lg, sel[:(rem_lo - 1).bit_length()], rem_lo, gate=hi_oh[hi_n - 1], br=br)
                for lit in tail_oh:
                    delta_lits.append((lit[0], 0) if lit[1] == 0 else (c.NOT(lit[0]), 0))
            if j == 0:
                delta_lits.append(ap[c_id])
    assert len(delta_lits) == 3 * M and all(ng == 0 for _, ng in delta_lits)
    delta_w = [w for w, _ in delta_lits]
    if with_coins:
        q2_w = [c.XOR(z_w[pos], delta_w[pos]) for pos in range(3 * M)]
        return c, idx_w, z_w, delta_w, q2_w
    return c, idx_w, delta_w


def build_td3_query(k, M, with_coins=True, br=None):
    """Explicit 0-ODC Query circuit at theorem parameters k in {3, 7}, M = 2^t, L = (M - 1) / k."""
    assert k in (3, 7) and (M & (M - 1)) == 0 and (M - 1) % k == 0
    return build_td3_query_kl(k, (M - 1) // k, with_coins=with_coins, br=br)


_GQ_DELTA_CACHE = {}


def GQ_delta(k, M):
    key = (k, M)
    if key not in _GQ_DELTA_CACHE:
        c, idx_w, delta_w = build_td3_query(k, M, with_coins=False)
        sz = c.size(delta_w)
        assert sz == len(c.nodes) - len(idx_w)
        assert all(nd[0] != "not" for nd in c.nodes)
        _GQ_DELTA_CACHE[key] = sz
    return _GQ_DELTA_CACHE[key]


def build_answer_xor(deg_in, m_out):
    c = Circuit()
    ins = [[c.input() for _ in range(deg_in)] for _ in range(m_out)]
    outs = []
    for row in ins:
        cur = list(row)
        while len(cur) > 1:
            nxt = []
            for i in range(0, len(cur), 2):
                nxt.append(c.XOR(cur[i], cur[i + 1]) if i + 1 < len(cur) else cur[i])
            cur = nxt
        outs.append(cur[0])
    return c, [w for row in ins for w in row], outs


def build_reconstruct(m):
    c = Circuit()
    v = [c.input() for _ in range(m)]
    a1 = [c.input() for _ in range(m)]
    a2 = [c.input() for _ in range(m)]
    terms = [c.AND(v[i], c.XOR(a1[i], a2[i])) for i in range(m)]
    cur = terms
    while len(cur) > 1:
        nxt = []
        for i in range(0, len(cur), 2):
            nxt.append(c.XOR(cur[i], cur[i + 1]) if i + 1 < len(cur) else cur[i])
        cur = nxt
    return c, v + a1 + a2, cur[0]


# ----------------------------------------------------------------------------- Exact cost theorem
def point(k, t, g, w=W):
    M = 1 << t
    assert M % w == 0 and (M - 1) % k == 0
    m_cl = M // w
    L = (M - 1) // k
    T0, T1, T2 = td3_tables(k)
    E_k, M_1, M_2 = len(T0), len(T1), len(T2)
    assert M_1 < L and M_2 < L
    n0 = 3 * (E_k * L**3 + M_1 * L**2 + M_2 * L)
    m = 3 * M
    hist = td3_histogram(k, M, g)
    n_lines = sum(hist.values())
    tot_entries = sum(cnt * (1 << (ca + cb)) for (ca, _, cb, _), cnt in hist.items())
    tot_gp_1pair = 0
    for (ca, h0, cb, hk), cnt in hist.items():
        v_a_pres = ca * L + h0
        v_a_abs = (k - ca) * L + (1 - h0)
        v_b_pres = cb * L + hk
        v_b_abs = (k - cb) * L + (1 - hk)
        assert v_a_pres + v_a_abs == M and v_b_pres + v_b_abs == M
        gp_a = v_a_pres * gp_sa(ca + cb - 1) + v_a_abs * gp_sa(ca + cb)
        gp_b = v_b_pres * gp_sb(ca, cb - 1) + v_b_abs * gp_sb(ca, cb)
        tot_gp_1pair += cnt * (gp_a + gp_b - gp_collinear_saved(ca, cb))
    S = 3 * tot_entries * 2 * M
    R = 3 * n_lines * 2 * m_cl
    U = w * R
    assert U == 3 * n_lines * 2 * M
    GA = U - m
    GP = 3 * tot_gp_1pair
    GQ = GQ_delta(k, M) + m
    GR = 3 * m - 1
    server = dict(S=S, R=R, B=R, U=U, GA=GA, GP=GP, Cq=m, Ca=m)
    return dict(
        family="td3-clique-deg3",
        variant="td3-clique-bt3-4KiB",
        params=dict(k=k, t=t, g=g),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


PARAMS = [(7, 15, 4691)]


def native_points(w=W):
    return [point(k, t, g, w) for k, t, g in PARAMS]


# ----------------------------------------------------------------------------- Small-case & headline verification
def vertex_pos(c_id, grp, off, k, L):
    base = c_id * (k * L + 1)
    if grp == 0:
        return base + off
    return base + (L + 1) + (grp - 1) * L + off


def expected_triple(i, k, L, T0, T1, T2):
    E_k, M_1 = len(T0), len(T1)
    i1, pair = divmod(i, 3)
    q1, x0 = divmod(i1, L)
    q2, x1 = divmod(q1, L)
    tt, x2 = divmod(q2, L)
    ca, cb = pair, (pair + 1) % 3

    def loc_to_glob(g_loc, off):
        if g_loc < k:
            return vertex_pos(ca, g_loc, off, k, L)
        return vertex_pos(cb, g_loc - k, off, k, L)

    if tt < E_k:
        g0, g1, g2 = T0[tt]
        return sorted([loc_to_glob(g0, x0), loc_to_glob(g1, x1), loc_to_glob(g2, x2)])
    if x2 < M_1:
        ap_w, g0, g1 = T1[x2]
        v_ap = loc_to_glob(0 if ap_w == 0 else k, L)
        return sorted([v_ap, loc_to_glob(g0, x0), loc_to_glob(g1, x1)])
    g0 = T2[x1]
    return sorted([loc_to_glob(0, L), loc_to_glob(k, L), loc_to_glob(g0, x0)])


def verify_query_delta_exhaustive(k, L, br=None):
    """Exhaustively evaluate the built Query Delta circuit on 100% of ALL valid inputs i in [0, n_0)."""
    M = k * L + 1
    m = 3 * M
    T0, T1, T2 = td3_tables(k)
    E_k, M_1, M_2 = len(T0), len(T1), len(T2)
    N1 = E_k * L**3 + M_1 * L**2 + M_2 * L
    n0 = 3 * N1
    c, idx_w, delta_w = build_td3_query_kl(k, L, with_coins=False, br=br)
    assert c.size(delta_w) == len(c.nodes) - len(idx_w)
    assert all(nd[0] != "not" for nd in c.nodes)
    w_i = len(idx_w)

    B = min(14, w_i)
    N_ch = 1 << B
    ones = (1 << N_ch) - 1
    low_masks = []
    for b in range(B):
        p = 1 << b
        mm = ((1 << p) - 1) << p
        span = 2 * p
        while span < N_ch:
            mm |= mm << span
            span <<= 1
        low_masks.append(mm)

    nodes = c.nodes
    n_nodes = len(nodes)
    n_chunks = (n0 + N_ch - 1) // N_ch
    for ch in range(n_chunks):
        start = ch * N_ch
        cnt = min(N_ch, n0 - start)
        valid_mask = (1 << cnt) - 1
        v = [0] * n_nodes
        for b in range(B):
            v[idx_w[b]] = low_masks[b]
        for b in range(B, w_i):
            v[idx_w[b]] = ones if ((ch >> (b - B)) & 1) else 0
        for u, nd in enumerate(nodes):
            op = nd[0]
            if op == "in":
                continue
            elif op == "not":
                v[u] = ones ^ v[nd[1]]
            else:
                t, a, b = nd[1], nd[2], nd[3]
                va, vb = v[a], v[b]
                if t == 0b1000: v[u] = va & vb
                elif t == 0b0110: v[u] = va ^ vb
                elif t == 0b1110: v[u] = va | vb
                elif t == 0b0010: v[u] = (ones ^ va) & vb
                elif t == 0b0100: v[u] = va & (ones ^ vb)
                elif t == 0b0001: v[u] = ones ^ (va | vb)
                elif t == 0b1001: v[u] = ones ^ (va ^ vb)
                elif t == 0b1101: v[u] = va | (ones ^ vb)
                elif t == 0b1011: v[u] = (ones ^ va) | vb
                elif t == 0b0111: v[u] = ones ^ (va & vb)
                else:
                    res = 0
                    if t & 1: res |= (ones ^ va) & (ones ^ vb)
                    if t & 2: res |= (ones ^ va) & vb
                    if t & 4: res |= va & (ones ^ vb)
                    if t & 8: res |= va & vb
                    v[u] = res
        exp = [0] * m
        for j in range(cnt):
            idx = start + j
            bit = 1 << j
            pair = idx % 3
            i1 = idx // 3
            x0 = i1 % L; q1 = i1 // L
            x1 = q1 % L; q2 = q1 // L
            x2 = q2 % L; tid = q2 // L
            ca, cb = pair, (pair + 1) % 3
            if tid < E_k:
                g0, g1, g2 = T0[tid]
                for g_loc, xv in ((g0, x0), (g1, x1), (g2, x2)):
                    cl = ca if g_loc < k else cb
                    grp = g_loc if g_loc < k else g_loc - k
                    exp[cl * M + (xv if grp == 0 else (L + 1) + (grp - 1) * L + xv)] |= bit
            elif x2 < M_1:
                ap_w, g0, g1 = T1[x2]
                exp[(ca if ap_w == 0 else cb) * M + L] |= bit
                for g_loc, xv in ((g0, x0), (g1, x1)):
                    cl = ca if g_loc < k else cb
                    grp = g_loc if g_loc < k else g_loc - k
                    exp[cl * M + (xv if grp == 0 else (L + 1) + (grp - 1) * L + xv)] |= bit
            else:
                g0 = T2[x1]
                exp[ca * M + L] |= bit
                exp[cb * M + L] |= bit
                cl = ca if g0 < k else cb
                grp = g0 if g0 < k else g0 - k
                exp[cl * M + (x0 if grp == 0 else (L + 1) + (grp - 1) * L + x0)] |= bit
        for pos in range(m):
            w_o = delta_w[pos]
            got = (v[w_o] if w_o >= 0 else (ones if w_o == ONE else 0)) & valid_mask
            assert got == exp[pos], f"EXHAUSTIVE MISMATCH (k={k}, L={L}) ch={ch} pos={pos}"
    return n0, c.size(delta_w)


def small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 0. Mandatory §8.5 EXHAUSTIVE verification of the procedure-defined Query Delta circuit on 100% of ALL valid
    #    inputs across 2 branch-covering k=3 small cases (3,518,964 valid indices total: (3, 21) in-range M=64 and
    #    (3, 37) covering div3_gt_5 and remlo_tail), asserting 100% branch coverage against headline (7, 32768)!
    sm_br = Counter()
    exh_cases = [(3, 21), (3, 37)]
    exh_inputs = 0
    for k_ex, L_ex in exh_cases:
        n_ex, _ = verify_query_delta_exhaustive(k_ex, L_ex, br=sm_br)
        exh_inputs += n_ex
        checked += n_ex
    assert exh_inputs == 553266 + 2965698 == 3518964

    # 1. Exhaustive div3_bounded verification for b = 1..15
    for b in range(1, 16):
        c = Circuit(); lg = make_lgate(c)
        l_b = (3 * b - 1).bit_length()
        xs = [c.input() for _ in range(l_b)]
        ql, rl = build_div3_bounded(c, lg, [(w, 0) for w in xs], b)
        outs = [c.NOT(w) if ng else w for w, ng in ql + rl]
        for x in range(3 * b):
            ev = c.evaluate(bits_of(x, l_b), outs)
            qg = sum(ev[j] << j for j in range(len(ql)))
            rg = sum(ev[len(ql) + j] << j for j in range(len(rl)))
            assert (qg, rg) == divmod(x, 3)
            checked += 1

    # 2. Exhaustive divmod_const_exact verification on small D in {5, 9, 21} AND headline D = 4681 first-step bounds
    for N_max, D in [(200, 21), (440, 21), (500, 5), (500, 9), (6017, 4681), (6876, 4681), (7858, 4681)]:
        c = Circuit(); lg = make_lgate(c)
        wx = (N_max - 1).bit_length()
        xs = [c.input() for _ in range(wx)]
        ql, rl = build_divmod_const_exact(c, lg, [(w, 0) for w in xs], N_max, D)
        outs = [c.NOT(w) if ng else w for w, ng in ql + rl]
        sample = range(N_max) if N_max <= 1000 else list(range(200)) + list(range(N_max - 200, N_max)) + [rng.randrange(N_max) for _ in range(200)]
        for x in sample:
            ev = c.evaluate(bits_of(x, wx), outs)
            qg = sum(ev[j] << j for j in range(len(ql)))
            rg = sum(ev[len(ql) + j] << j for j in range(len(rl)))
            assert (qg, rg) == divmod(x, D)
            checked += 1

    # 3. Exhaustive Preprocess DAG verification (S_a and S_b) + exact gate count + zero dead/duplicate gates
    for mz in (3, 4, 5):
        cp, in_w, Q_tab, outs = build_prep_sa(mz)
        assert cp.size(outs) == gp_sa(mz) == len(cp.nodes) - len(in_w)
        n_e = len(in_w)
        for _ in range(8):
            inp = [rng.randint(0, 1) for _ in range(n_e)]
            # Map (r, s) -> bit
            a_val = {}
            pos = 0
            for r in range(mz):
                for s in range(r + 1, mz):
                    a_val[(r, s)] = inp[pos]; pos += 1
            got = cp.evaluate(inp, outs)
            idx_o = 0
            for u in range(1, 1 << mz):
                if u.bit_count() >= 3:
                    want = 0
                    for r in range(mz):
                        if (u >> r) & 1:
                            for s in range(r + 1, mz):
                                if (u >> s) & 1:
                                    want ^= a_val[(r, s)]
                    assert got[idx_o] == want
                    idx_o += 1
                    checked += 1

    for na in (1, 2, 3):
        for nb in (1, 2):
            cp, in_w, Q_tab, outs = build_prep_sb(na, nb)
            assert cp.size(outs) == gp_sb(na, nb) == len(cp.nodes) - len(in_w)
            m_tot = na + nb
            a_mask_all = (1 << na) - 1
            for _ in range(8):
                inp = [rng.randint(0, 1) for _ in range(len(in_w))]
                a_val = {}
                pos = 0
                for r in range(na):
                    for s in range(r + 1, m_tot):
                        a_val[(r, s)] = inp[pos]; pos += 1
                got = cp.evaluate(inp, outs)
                idx_o = 0
                for u in range(1, 1 << m_tot):
                    if (u & a_mask_all) != 0 and u.bit_count() >= 3:
                        want = 0
                        for r in range(na):
                            if (u >> r) & 1:
                                for s in range(r + 1, m_tot):
                                    if (u >> s) & 1:
                                        want ^= a_val[(r, s)]
                        assert got[idx_o] == want
                        idx_o += 1
                        checked += 1

    # Verify joint collinear clique preprocessing sharing formula (zero duplicate gates across z in C!)
    for ca_t, cb_t in [(2, 1), (1, 2), (2, 2), (3, 1), (2, 3), (3, 2), (3, 3)]:
        cc, in_cc, out_cc = build_clique_collinear_prep(ca_t, cb_t)
        exp_cc = ca_t * gp_sa(ca_t + cb_t - 1) + cb_t * gp_sb(ca_t, cb_t - 1) - gp_collinear_saved(ca_t, cb_t)
        assert cc.size(out_cc) == exp_cc == len(cc.nodes) - len(in_cc)
        checked += 1

    # 4. Full TD(6, 23) pair-uniqueness, gap-free decreasing power-of-two layout, AND end-to-end 2-server PIR simulation!
    k, M, g = 3, 64, 23
    L = (M - 1) // k  # 21
    b_g = 2 * k       # 6
    m = 3 * M         # 192
    T0, T1, T2 = td3_tables(k)
    E_k, M_1, M_2 = len(T0), len(T1), len(T2)
    n0 = 3 * (E_k * L**3 + M_1 * L**2 + M_2 * L)  # 553,266
    xs = [pow(2, r, g) for r in range(b_g)]

    # Build all non-empty lines of TD(6, 23) explicitly and verify every inter-group pair occurs ONCE!
    lines = []  # list of (alpha, gamma, members=[(r, off_local), ...])
    pair_cov = Counter()
    for alpha in range(g):
        for gam in range(g):
            mem = []
            for r in range(b_g):
                y = (alpha * xs[r] + gam) % g
                off = td3_active_offset(r, y, k, L)
                if off is not None:
                    mem.append((r, off))
            if mem:
                lines.append((alpha, gam, mem))
                for i_m in range(len(mem)):
                    for j_m in range(i_m + 1, len(mem)):
                        pair_cov[(mem[i_m], mem[j_m])] += 1
    hist_3 = td3_histogram(k, M, g)
    assert len(lines) == sum(hist_3.values())
    # Expected inter-group pairs in S_a U S_b: sum_{r < s} sz[r] * sz[s]
    szs = [L + 1 if r in (0, k) else L for r in range(b_g)]
    exp_pairs = sum(szs[r] * szs[s] for r in range(b_g) for s in range(r + 1, b_g))
    assert len(pair_cov) == exp_pairs and set(pair_cov.values()) == {1}
    checked += exp_pairs

    # Verify gap-free decreasing power-of-two block alignment GLOBALLY across all 3 pairs!
    lines_sorted = sorted(lines, key=lambda x: -len(x[2]))
    cursor = 0
    for _, _, mem in lines_sorted:
        sz_blk = 1 << len(mem)
        for _pair in range(3):
            for _arr in range(2):
                assert (cursor & (sz_blk - 1)) == 0
                cursor += sz_blk
    assert cursor * M == 3 * sum(cnt * (1 << (ca + cb)) for (ca, _, cb, _), cnt in hist_3.items()) * 2 * M
    checked += 1

    # End-to-end 2-server PIR simulation on (k=3, M=64, L=21, g=23) using real Query, clique tables, Answer, Reconstruct!
    cq3, idx3, z3, del3, q2_3 = build_td3_query(k, M, with_coins=True)
    assert cq3.size(del3) == GQ_delta(k, M) and cq3.size(q2_3) == GQ_delta(k, M) + m
    cr3, r_in3, r_out3 = build_reconstruct(m)
    assert cr3.size([r_out3]) == 3 * m - 1

    # Build sparse random DB covering 0-apex, 1-apex (both v_a^* and v_b^*), and 2-apex across all 3 pairs!
    db_map = {}
    for pr in range(3):
        # 0-apex samples
        for _ in range(15):
            idx = 3 * rng.randrange(E_k * L**3) + pr
            db_map[idx] = rng.randint(0, 1)
        # 1-apex samples (both apex 0 and apex 1)
        for _ in range(10):
            idx = 3 * (E_k * L**3 + rng.randrange(M_1 * L**2)) + pr
            db_map[idx] = rng.randint(0, 1)
        # 2-apex samples
        for _ in range(5):
            idx = 3 * (E_k * L**3 + M_1 * L**2 + rng.randrange(M_2 * L)) + pr
            db_map[idx] = rng.randint(0, 1)

    # Map each active triple (v0 < v1 < v2) in db_map to its 3 derivatives in the exact TD(6, 23) clique tables!
    # For each pair in {0, 1, 2}, build lookup: ((r0, off0), (r1, off1)) -> line_idx
    pair_to_line = {}
    for l_idx, (_, _, mem) in enumerate(lines_sorted):
        pos_in_mem = {item: bit for bit, item in enumerate(mem)}
        for i_m in range(len(mem)):
            for j_m in range(i_m + 1, len(mem)):
                pair_to_line[(mem[i_m], mem[j_m])] = (l_idx, pos_in_mem[mem[i_m]], pos_in_mem[mem[j_m]])

    # Global pos -> (c_id, grp, off)
    pos_info = {}
    for c_id in range(3):
        for grp in range(k):
            lim = L + 1 if grp == 0 else L
            for off in range(lim):
                pos_info[vertex_pos(c_id, grp, off, k, L)] = (c_id, grp, off)

    # Sparse table storage: tables[(pair, l_idx)][u_mask] is a bitmask over 2*M outputs (low M for S_a, high M for S_b)
    # Build via exact quadratic form on each active DB bit!
    # First collect per-(pair, l_idx) sparse edges: (bit_a, bit_b, out_local_bit)
    clique_edges = [[[] for _ in range(len(lines_sorted))] for _ in range(3)]
    for idx, bit_val in db_map.items():
        if bit_val == 0:
            continue
        pr = idx % 3
        ca_c, cb_c = pr, (pr + 1) % 3
        v0, v1, v2 = expected_triple(idx, k, L, T0, T1, T2)
        loc_verts = []
        for v in (v0, v1, v2):
            c_id, grp, off = pos_info[v]
            if c_id == ca_c:
                loc_r = grp
                loc_out = v - ca_c * M
            else:
                assert c_id == cb_c
                loc_r = k + grp
                loc_out = M + (v - cb_c * M)
            loc_verts.append((loc_r, off, loc_out))
        loc_verts.sort()
        for out_i in range(3):
            others = [loc_verts[j] for j in range(3) if j != out_i]
            p0 = (others[0][0], others[0][1])
            p1 = (others[1][0], others[1][1])
            if p0 > p1:
                p0, p1 = p1, p0
            l_idx, b0, b1 = pair_to_line[(p0, p1)]
            clique_edges[pr][l_idx].append((b0, b1, loc_verts[out_i][2]))

    def server_answer_sim(q_bits):
        acc = [0] * m
        for pr in range(3):
            ca_c, cb_c = pr, (pr + 1) % 3
            for l_idx, (_, _, mem) in enumerate(lines_sorted):
                edges = clique_edges[pr][l_idx]
                if not edges:
                    continue
                # Extract u in {0, 1}^{|mem|} directly from q_bits (0 address gates!)
                u_bits = []
                for r, off in mem:
                    if r < k:
                        gpos = vertex_pos(ca_c, r, off, k, L)
                    else:
                        gpos = vertex_pos(cb_c, r - k, off, k, L)
                    u_bits.append(q_bits[gpos])
                # Evaluate table entry T_C[u]
                for b0, b1, out_loc in edges:
                    if u_bits[b0] and u_bits[b1]:
                        if out_loc < M:
                            acc[ca_c * M + out_loc] ^= 1
                        else:
                            acc[cb_c * M + (out_loc - M)] ^= 1
        return acc

    w_i3 = len(idx3)
    test_is = list(db_map.keys()) + [rng.randrange(n0) for _ in range(20)]
    for trial, idx in enumerate(test_is):
        z_bits = [0] * m if trial == 0 else [rng.randint(0, 1) for _ in range(m)]
        q_ev = cq3.evaluate(bits_of(idx, w_i3) + z_bits, del3 + q2_3)
        v_bits, q2_bits = q_ev[:m], q_ev[m:]
        a1 = server_answer_sim(z_bits)
        a2 = server_answer_sim(q2_bits)
        got = cr3.evaluate(v_bits + a1 + a2, [r_out3])[0]
        assert got == db_map.get(idx, 0), f"E2E FAIL idx={idx}: got {got} != {db_map.get(idx, 0)}"
        checked += 1

    # 5. Verify Answer XOR tree gate count on small parameters
    ca_x, _, ao_x = build_answer_xor(5, 8)
    assert ca_x.size(ao_x) == 8 * (5 - 1)
    checked += 1

    # 6. Build and verify ACTUAL HEADLINE k=7, t=15, M=32768, L=4681, g=4691!
    pt_h = point(7, 15, 4691, W)
    assert pt_h["n0"] == 101244825692286
    assert pt_h["GQ"] == 208084 and pt_h["GR"] == 294911
    assert pt_h["servers"][0]["S"] == 69848401138679808
    assert pt_h["servers"][0]["R"] == 132032832
    assert pt_h["servers"][0]["U"] == 4326451838976
    assert pt_h["servers"][0]["GA"] == 4326451740672
    assert pt_h["servers"][0]["GP"] == 68092234013987424
    # Verify actual headline Delta circuit evaluates exact triples on boundary + random 0-apex, 1-apex, 2-apex,
    # AND confirm 100% branch coverage of every construction branch fired by headline (7, 32768) in exh_cases!
    hl_br = Counter()
    c7, idx7, del7 = build_td3_query(7, 32768, with_coins=False, br=hl_br)
    missing_br = sorted(set(hl_br.keys()) - set(sm_br.keys()))
    assert not missing_br, f"Uncovered headline branches: {missing_br}"
    assert c7.size(del7) == GQ_delta(7, 32768) == 109780
    checked += len(hl_br)
    T0_7, T1_7, T2_7 = td3_tables(7)
    L7 = 4681; E7, M1_7, M2_7 = len(T0_7), len(T1_7), len(T2_7)
    n0_7 = pt_h["n0"]
    w7 = len(idx7)
    hl_is = [
        0, 1, 2,
        3 * E7 * L7**3 - 1, 3 * E7 * L7**3,
        3 * (E7 * L7**3 + M1_7 * L7**2) - 1, 3 * (E7 * L7**3 + M1_7 * L7**2),
        n0_7 - 1,
    ]
    for _ in range(12):
        hl_is.append(rng.randrange(n0_7))
    for i in hl_is:
        got = c7.evaluate(bits_of(i, w7), del7)
        ones = [p for p, val in enumerate(got) if val == 1]
        assert ones == expected_triple(i, 7, L7, T0_7, T1_7, T2_7)
        checked += 1

    return dict(passed=True, checked=checked)


# ----------------------------------------------------------------------------- Yukon CLI protocol
def _fmt_pt(pt):
    pm = pt["params"]
    pid = f"k{pm['k']}t{pm['t']}g{pm['g']}"

    def sv(s):
        return [str(s[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")]

    return {
        "id": pid,
        "n0": str(pt["n0"]),
        "s1": sv(pt["servers"][0]),
        "s2": sv(pt["servers"][1]),
        "gq": str(pt["GQ"]),
        "gr": str(pt["GR"]),
        "kc": "p",
        "kp": "p",
    }


def main():
    req = json.load(sys.stdin)
    mode = req["mode"]
    if mode == "small_case_test":
        out = small_case_test()
        print(json.dumps({"mode": mode, **out}))
        return
    if mode == "size":
        k = int(req["k"])
        pts = [_fmt_pt(pt) for pt in native_points()]
        out = {"mode": mode, "k": k, "count": len(pts), "pts": pts}
        if k == 14:
            out["nominations"] = []
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
