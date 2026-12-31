"""Cost script: Zero-Omission Euler Coordinate-Drop (ZO-DROP-p0) + Balanced Parity-Split Hybrid PIR at 4 KiB (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Introduces Zero-Omission Euler Coordinate-Drop
finite-difference two-server PIR (zo-drop-p0-4KiB) for odd D >= 5, D + 2 <= m <= 2*D, w = 32768:
  - Stores ONLY the V(m, k) nonzero evaluations {f(y) : |y| >= D} (k = m - D), slashing storage
    from 2^m * w (or 2^{m-1} * w) down to V(m, k) * w (e.g. S/n0 = 2.2994 at ZO(35, 21)).
  - Server Answer_j uses an exact LSB-order (zero_q, st_pos) DROP-p0 finite automaton coupled
    with an overflow-free, 0-ODC Clean5 combinadic ranker on {0, ..., V(m, k) - 1} with exact
    polynomial-time gate count GA_zo(m, D) verified with DIFF == 0 across 10 small cases.
  - Server Preprocess_j uses the Pruned Yates Subset Zeta Transform on {|y| >= D}, exact
    gate count G_P = w * D * V(m, k - 1).
  - Client Reconstruct uses the generalized two-server DROP-p0 + threshold-popcount zero-omission
    coefficient circuit G_beta_zo(m, D) + w * (4 * V(m - 1, r) - 1) + 3 * (w - 1).
  - Combined with Balanced Parity-Split (Theorem B) and its rules.md §5.3 direct-sum composite
    PS_mix(a3, a1) = a3 * P3 + a1 * P1 (Theorem C), the headline direct sum
    1 * ZO(35, 21) + 1 * PS_mix(100796748, 63508963) achieves:
      W = 15,823,920,604,225 (15.824T, -23.91% below 32a029b 20.796T, 3.160x below Half-DB!),
      S = 199,999,999,934,464 (1.999999999n <= 2.0n!),
      C = 15,528,551,743,527,  L = 62,429,589,479,547,  P = 2,290,855,767,801,856.
"""
from itertools import combinations
from math import comb
import json
import random
import sys

W = 32768
P_W = 15


def V(m, r):
    return sum(comb(m, s) for s in range(min(m, r) + 1)) if r >= 0 else 0


def P_anti(L, r):
    """Unordered antipodal pairs {z, ~z} of length L with wt(z) <= r and wt(~z) <= r."""
    if L > 2 * r:
        return 0
    cnt = sum(comb(L, w) for w in range(max(0, L - r), min(L, r) + 1))
    assert cnt % 2 == 0
    return cnt // 2


def Z_zo(m, D):
    """Exact 1-bit preprocessing XOR count of the Pruned Yates Subset Zeta Transform on {|y| >= D}."""
    return D * V(m, m - D - 1)


def G_beta_drop_p0(m, D):
    """Exact gate count of the DROP-p0 scalar subcircuit (r >= 2, m >= D + 2)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    vp0_last = m - r - 3
    shared = p0_cap + (m - r + 1) + (2 * m - 2) + r
    per_base = 4 * p0_cap + 3 * vp0_last
    parq_s0 = sum(comb(m - r + s if s < r - 1 else m - 1, s) for s in range(2, r + 1))
    parq_s1_skip = sum(comb((m - r + s if s < r - 1 else m - 1) - p0_cap, s) for s in range(2, r + 1))
    u1_single = p0_cap + (m - 1)
    body_common = (
        4 * (V(m - 1, r) - m)
        + u1_single
        + 2 * (V(m - 1, r - 2) - 1)
        + 4 * comb(m - 1, r - 1)
        + 3 * comb(m - 1, r)
    )
    cse_allS = (1 << r) - 1 - r
    return shared + 2 * (per_base + body_common) + 2 * parq_s0 - parq_s1_skip - cse_allS - (r + 1)


def G_beta_zo_drop_p0(m, D):
    """Exact joint two-server scalar ZO + DROP-p0 reconstruction-coefficient gate count."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    g_drop = G_beta_drop_p0(m, D)
    hi_pop = min(m, D + r)
    g_thresh_1_new = 0
    for i in range(1, m + 1):
        for t in range(max(1, (D - r) - (m - i)), min(i, hi_pop) + 1):
            if t == 1:
                continue
            elif t == i:
                g_thresh_1_new += 1
            else:
                g_thresh_1_new += 2
    g_gecnt_1 = (
        (comb(m - 1, 2) - 1)
        + ((comb(m - 2, 2) - 1) if r >= 3 else 0)
        + sum((comb(m - 1, s) - 1) * (2 * s - 2) for s in range(3, r + 1))
    )
    hi_2 = (m - 1) if r <= 3 else (m - r + 2)
    new_par_s0 = comb(m - 1, 2) - comb(hi_2, 2)
    new_par_s1 = comb(m - 1, 2) - (comb(hi_2, 2) - comb(hi_2 - p0_cap, 2))
    g_comb_base = 1 + (m - 1) * (3 if D + 1 <= m else 2)
    if r >= 2:
        g_comb_base += comb(m - 1, 2) * (5 if D + 2 <= m else 4)
    for s in range(3, r + 1):
        n_terms = sum(1 for k_i in range(s) if D - s + 2 * k_i <= m)
        has_top = 1 if (D + s <= m) else 0
        g_comb_base += comb(m - 1, s) * (2 * n_terms + has_top)
    return g_drop + 2 * g_thresh_1_new + 2 * g_gecnt_1 + 2 * g_comb_base + new_par_s0 + new_par_s1 - 2 * p0_cap

# ----------------------------------------------------------------------------- circuit builder, counted exactly
ZERO, ONE = -1, -2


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
        node = self.nodes[a]
        if node[0] == "not":
            return node[1]
        key = ("not", a)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def gate(self, table, a, b):
        """table: 4-bit integer, bit (2*x + y) is f(x, y)."""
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
        na, nb = self.nodes[a], self.nodes[b]
        if (na[0] == "not" and na[1] == b) or (nb[0] == "not" and nb[1] == a):
            if na[0] == "not" and na[1] == b:
                w, g0, g1 = b, f(1, 0), f(0, 1)
            else:
                w, g0, g1 = a, f(0, 1), f(1, 0)
            if g0 == g1:
                return ONE if g0 else ZERO
            return w if (g0, g1) == (0, 1) else self.NOT(w)
        if a > b:
            a, b = b, a
            table = sum(((table >> (2 * y + x)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if table in (0b1100, 0b0011, 0b1010, 0b0101):
            if table == 0b1100: return a
            if table == 0b0011: return self.NOT(a)
            if table == 0b1010: return b
            return self.NOT(b)
        if table == 0: return ZERO
        if table == 0b1111: return ONE
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def NOR(self, a, b): return self.gate(0b0001, a, b)
    def ANDN(self, a, b): return self.gate(0b0100, a, b)  # a & ~b
    def NAND(self, a, b): return self.gate(0b0111, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def XNOR(self, a, b): return self.gate(0b1001, a, b)
    def MUX(self, s, a, b): return self.XOR(a, self.AND(s, self.XOR(a, b)))

    def size(self, outputs):
        seen, stack = set(), [o for o in outputs if o >= 0]
        while stack:
            v = stack.pop()
            if v in seen:
                continue
            seen.add(v)
            node = self.nodes[v]
            if node[0] == "g":
                stack += [u for u in node[2:] if u >= 0]
            elif node[0] == "not":
                if node[1] >= 0:
                    stack.append(node[1])
        return sum(1 for v in seen if self.nodes[v][0] != "in")

    def evaluate(self, values, outputs):
        val = {ZERO: 0, ONE: 1}
        for idx, v in zip(self.inputs, values):
            val[idx] = v
        for i, node in enumerate(self.nodes):
            if node[0] == "g":
                val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not":
                val[i] = 1 - val[node[1]]
        return [val[o] for o in outputs]

    def evaluate_bitvec(self, input_masks, n_vecs, outputs):
        all1 = (1 << n_vecs) - 1
        val = [0] * len(self.nodes)
        for idx, mask in zip(self.inputs, input_masks):
            val[idx] = mask
        for i, node in enumerate(self.nodes):
            op = node[0]
            if op == "in":
                continue
            if op == "not":
                val[i] = all1 ^ val[node[1]]
            else:
                t, a, b = node[1], node[2], node[3]
                va, vb = val[a], val[b]
                out = 0
                if t & 1: out |= (all1 ^ va) & (all1 ^ vb)
                if t & 2: out |= (all1 ^ va) & vb
                if t & 4: out |= va & (all1 ^ vb)
                if t & 8: out |= va & vb
                val[i] = out
        return [0 if o == ZERO else (all1 if o == ONE else val[o]) for o in outputs]


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]





def from_bits(bits):
    return sum(b << p for p, b in enumerate(bits))


def add_constant(c, x, const, width):
    """x (list of wires, LSB first) + const mod 2^width; returns (sum wires, carry out wire)."""
    carry, out = ZERO, []
    for p in range(width):
        k = (const >> p) & 1
        xp = x[p] if p < len(x) else ZERO
        if k == 0:
            out.append(c.XOR(xp, carry)); carry = c.AND(xp, carry)
        else:
            out.append(c.XNOR(xp, carry)); carry = c.OR(xp, carry)
    return out, carry


def divmod_constant(c, x, m):
    """Range-aware carry-delta restoring long division of x (wires, LSB first) by constant m >= 1.

    Output-level single-gate ODC-irredundant under {0, 1, a, ~a, b, ~b} (and zero absorbable NOTs)
    BY CONSTRUCTION over the full 2^len(x) domain for every len(x) >= 1 and m >= 1:
      - Strips trailing 2^k factor of m (wire-only).
      - For odd m_odd >= 3 with d = (m_odd - 1).bit_length(), each active step j uses the carry chain
        for xv + (2^w - m_odd) to produce ge = [xv >= m_odd] = q[j] and updates the remainder via
        the algebraic cancellation MUX(ge, xv[p], xv[p] ^ neg[p] ^ c_{p-1}) = xv[p] ^ (ge & (neg[p] ^ c_{p-1})),
        simplifying to xv[p] ^ ge at p = 0, at p >= (xmax - m_odd).bit_length() on the first active step,
        and at p = d - 1 on non-final steps (j > 0) whenever 3 * m_odd <= 2^(d + 1).
    Returns (quotient wires, remainder wires), quotient of len(x) bits, remainder of bit_length(m - 1) bits.
    Exact closed form D(n, m) for l = index_width(n), k = v_2(m), m_odd = m >> k, lh = l - k,
    d = (m_odd - 1).bit_length():
      0 if (m_odd == 1 or lh < d) else
      (2*d - 1 + max(0, ((1 << d) - 1 - m_odd).bit_length() - 1))
      + (lh - d) * (3*d - 1) - max(0, lh - d - 1) * int(3 * m_odd <= (1 << (d + 1))).
    """
    l = len(x)
    k = (m & -m).bit_length() - 1
    m_odd = m >> k
    if m_odd == 1:                                            # power of two: wiring only
        return x[k:] + [ZERO] * k, x[:k]
    if l <= k:
        return [ZERO] * l, x + [ZERO] * (k - l)
    x_hi = x[k:]
    lh = len(x_hi)
    d = (m_odd - 1).bit_length()
    small_m = (3 * m_odd <= (1 << (d + 1)))
    r, rmax = [], 0                                           # partial remainder wires and upper bound
    q_hi = [ZERO] * lh
    for j in range(lh - 1, -1, -1):
        xv = [x_hi[j]] + r                                    # 2R + x_j
        xmax = 2 * rmax + 1
        if xmax < m_odd:                                      # cannot reach m_odd yet: q_j = 0
            r, rmax = xv, xmax
            continue
        w_diff = (xmax - m_odd).bit_length()
        w_xv = len(xv)
        neg_w = (1 << w_xv) - m_odd                           # carry out of bit w_xv - 1 is [xv >= m_odd]
        carry = ZERO
        carries = [ZERO] * w_xv
        for p in range(w_xv):
            carries[p] = carry
            kb = (neg_w >> p) & 1
            xp = xv[p]
            carry = c.AND(xp, carry) if kb == 0 else c.OR(xp, carry)
        ge = carry
        q_hi[j] = ge
        new_r = []
        for p in range(d):
            if p == 0 or p >= w_diff or (j > 0 and p == d - 1 and small_m):
                new_r.append(c.XOR(xv[p], ge))
            else:
                kb = (neg_w >> p) & 1
                cp = carries[p]
                # ge & (~cp) is table 0b0100; ge & cp is table 0b1000
                delta = c.gate(0b0100 if kb else 0b1000, ge, cp)
                new_r.append(c.XOR(xv[p], delta))
        r = new_r
        rmax = m_odd - 1
    r = r + [ZERO] * (d - len(r))
    return q_hi + [ZERO] * k, x[:k] + r[:d]


def index_width(n):
    return max(1, (n - 1).bit_length())


def ref_D(n, m):
    """Gates to compute floor(i / m) and i mod m for i < 2^index_width(n)."""
    c = Circuit()
    x = [c.input() for _ in range(index_width(n))]
    q, r = divmod_constant(c, x, m)
    return c.size(q + r)


def ref_E(n, m):
    """Gates to compute (i - m) mod 2^l and [i >= m] for i < 2^l, l = index_width(n)."""
    c = Circuit()
    l = index_width(n)
    x = [c.input() for _ in range(l)]
    out, ge = add_constant(c, x, (1 << l) - (m % (1 << l)), l)
    if m >= (1 << l):
        ge = ZERO
    elif m == 0:
        ge = ONE
    return c.size(out + [ge])


def ref_M(k, l):
    """Gates to select one of k strings of l bits by a binary index: a tree of k - 1 multiplexers per bit."""
    return 3 * (k - 1) * l


def build_mux_tree(c, strings, t):
    """Reference construction for M: select strings[t] using index wires t (LSB first)."""
    items = list(strings)
    level = 0
    while len(items) > 1:
        nxt = []
        for a in range(0, len(items) - 1, 2):
            nxt.append([c.MUX(t[level], u, v) for u, v in zip(items[a], items[a + 1])])
        if len(items) % 2:
            nxt.append(items[-1])
        items, level = nxt, level + 1

def _add_threshold_popcount_opt(c, bits, lo, hi, last_t1_override):
    m = len(bits)
    i_last_t1 = m - lo + 1
    dp = {}
    for i in range(1, m + 1):
        b = bits[i - 1]
        for t in range(max(1, lo - (m - i)), min(i, hi) + 1):
            if t == 1:
                if i == 1:
                    dp[(1, 1)] = b
                elif i == i_last_t1:
                    dp[(i, 1)] = last_t1_override
                else:
                    dp[(i, 1)] = c.OR(dp[(i - 1, 1)], b)
            elif t == i:
                dp[(i, i)] = c.AND(dp[(i - 1, i - 1)], b)
            else:
                prev_t1 = dp[(i - 1, t - 1)]
                if isinstance(prev_t1, tuple):
                    w_o, neg_o = prev_t1
                    term = c.gate(0b0010, w_o, b) if neg_o else c.AND(w_o, b)
                else:
                    term = c.AND(prev_t1, b)
                dp[(i, t)] = c.OR(dp[(i - 1, t)], term)
    return {t: dp[(m, t)] for t in range(lo, hi + 1)}, dp



# ----------------------------------------------------------------------------- query circuit (no Rule 5b: m - D' = D >= 5)
IV_CAP = 8
BLOCK_CAP = 4


def _max_masked_on_interval(a, b, clear_mask):
    if clear_mask == 0:
        return b
    best = b & ~clear_mask
    for k in range(b.bit_length() - 1, -1, -1):
        if (b >> k) & 1:
            cand = (b & ~((1 << (k + 1)) - 1)) | ((1 << k) - 1)
            if cand >= a:
                v = cand & ~clear_mask
                if v > best:
                    best = v
    return best


def _check_multistep_r4b(p, t, j, const, cap_t):
    low = const & ((1 << j) - 1)
    if low == 0:
        return False
    s_min = (const & ~((1 << j) - 1)) + (1 << j)
    if s_min + (1 << j) < cap_t:
        return False
    lo = s_min - const
    hi = min(cap_t - 1, s_min + low - 1) - const
    if hi >= (1 << j):
        return False
    pp, tt = p - 1, t - 1
    while tt >= 1 and pp >= 0:
        c_next = comb(pp, tt)
        if lo < c_next or hi >= (1 << j):
            return False
        if tt == 1:
            return True
        rc_next = comb(pp, tt - 1)
        rw_next = max(1, (rc_next - 1).bit_length()) if rc_next > 1 else 0
        if rw_next <= j:
            return True
        lo -= c_next
        hi -= c_next
        pp -= 1
        tt -= 1
    return False


def build_unrank(c, s_wires, m, Dp, _trace_out=None, _branch_counts=None):
    assert m - Dp >= 5 and Dp >= 1
    ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)

    def _hit(name):
        if _branch_counts is not None:
            _branch_counts[name] = _branch_counts.get(name, 0) + 1

    def merge_iv_c(iv):
        if not iv:
            return []
        iv = sorted(iv)
        out = [list(iv[0])]
        for a, b in iv[1:]:
            if a <= out[-1][1] + 1:
                if b > out[-1][1]:
                    out[-1][1] = b
            else:
                out.append([a, b])
        res = [(a, b) for a, b in out]
        if len(res) > IV_CAP:
            _hit("iv_hull_collapse")
            return [(res[0][0], res[-1][1])]
        return res

    def mod_iv_c(iv, mod):
        out = []
        for a, b in iv:
            if b - a + 1 >= mod:
                return [(0, mod - 1)]
            ra, rb = a % mod, b % mod
            if ra <= rb:
                out.append((ra, rb))
            else:
                out.append((ra, mod - 1))
                out.append((0, rb))
        return merge_iv_c(out)

    def split_blocks_c(iv, width, fn):
        out = []
        step = 1 << width
        for a, b in iv:
            k, ke = a >> width, b >> width
            if ke - k > BLOCK_CAP:
                _hit("block_hull_collapse")
                out.append((k << width, ((ke + 1) << width) - 1))
                continue
            while k <= ke:
                off = k << width
                out.extend(fn(off, max(a - off, 0), min(b - off, step - 1)))
                k += 1
        return merge_iv_c(out)

    def lgate(table, a, b, allow_neg_out=True):
        wa, na = a; wb, nb = b
        if na: table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if nb: table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
        if wa == ZERO and wb == ZERO: return ONE_L if (table & 1) else ZERO_L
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
        if allow_neg_out and (table & 1): return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    T = {Dp: ONE_L}
    bus_iv = {Dp: [(0, comb(m, Dp) - 1)]}
    pending_shifts = {Dp: frozenset()}
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * m

    for p in range(m - 1, -1, -1):
        max_cap = max(comb(p + 1, t) for t in T)
        w_s = max(1, (max_cap - 1).bit_length()) if max_cap > 1 else 0
        s = s[:w_s]
        bus_iv = (
            {t: mod_iv_c(iv, 1 << w_s) for t, iv in bus_iv.items() if t == 0 or t in T}
            if w_s > 0
            else {t: [(0, 0)] for t in bus_iv if t == 0 or t in T}
        )
        if _trace_out is not None:
            _trace_out.append((p, dict(T), list(s), {k: list(v) for k, v in bus_iv.items()},
                               dict(pending_shifts), w_s))
        incs, new_s_terms = {}, []
        for t, Tt in T.items():
            if Tt == ZERO_L: continue
            const = comb(p, t)
            if const == 0:
                _hit("const_zero")
                incs[t] = Tt
                continue
            cap_t = comb(p + 1, t)
            if const >= cap_t: continue
            w_t = min(len(s), max(1, (cap_t - 1).bit_length()))
            rem_cap = comb(p, t - 1)
            rem_w = max(1, (rem_cap - 1).bit_length()) if rem_cap > 1 else 0
            neg = (1 << (w_t + 1)) - const
            has_pend_t = bool(pending_shifts.get(t))
            carry, carries, skipped_mask = ZERO_L, [], 0
            for j in range(w_t):
                kb = (neg >> j) & 1
                carries.append((carry, kb))
                if not has_pend_t and kb == 1 and ((const >> j) & 1) == 0 and j >= rem_w:
                    hi_prefix = const & ~((1 << (j + 1)) - 1)
                    if (hi_prefix | (1 << j)) >= cap_t:
                        skipped_mask |= 1 << j
                        _hit("rule3_cap_prefix_skip")
                        continue
                _hit("carry_kb1" if kb else "carry_kb0")
                carry = lgate(0b1110, s[j], carry) if kb else lgate(0b1000, s[j], carry)

            can_omit = True
            mod_wt = 1 << w_t
            for t2, iv_raw in bus_iv.items():
                if t2 == t: continue
                iv2 = mod_iv_c(iv_raw, mod_wt)
                if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const: continue
                if t == 1 and t2 > 0:
                    const2 = comb(p, t2)
                    if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb(p + 1, t2) - 1).bit_length())) >= w_t):
                        _hit("rule5_t1_dom")
                        continue
                can_omit = False
                break
            _hit("rule5_unguarded" if can_omit else "rule5_guarded")
            inc = carry if can_omit else lgate(0b1000, Tt, carry)
            incs[t] = inc
            if t == 1: _hit("rule1_skip_t1")
            else:
                _hit("rule2_trim_rem_w")
                new_s_terms.append((t, const, cap_t, inc, carries, w_t, rem_w))
        if not incs: continue
        inc_list = list(incs.values())
        inc_any = ZERO_L
        for idx_i, inc in enumerate(inc_list):
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=(idx_i < len(inc_list) - 1))
        member_lits[p] = inc_any

        r4_fold = set()
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            pend_cur = pending_shifts.get(t, frozenset())
            for j in range(min(w_t, rem_w)):
                if any(not ((j1 >= rem_w and j < j1) or (j1 == j and carries[j][1] == 1)) for j1 in pend_cur):
                    _hit("rule4b_pend_skip")
                    continue
                if carries[j][0] != ZERO_L and _check_multistep_r4b(p, t, j, const, cap_t):
                    r4_fold.add((t, j))
                    rc1 = comb(p - 1, t - 2)
                    rw1 = max(1, (rc1 - 1).bit_length()) if rc1 > 1 else 0
                    kb_j = carries[j][1]
                    _hit(f"rule4b_{'1step' if (t - 1 == 1 or rw1 <= j) else 'multistep'}_kb{kb_j}")

        newT, new_bus_iv, new_pend = {}, {}, {}
        if 0 in bus_iv or 1 in incs:
            iv0 = list(bus_iv.get(0, []))
            if 1 in incs and 1 in bus_iv:
                w_1 = max(1, (comb(p + 1, 1) - 1).bit_length()) if comb(p + 1, 1) > 1 else 0
                iv0.extend(split_blocks_c(
                    bus_iv[1], w_1,
                    lambda off, lo, hi, pv=p: [(off + pv, off + pv)] if lo <= pv <= hi else [],
                ))
            if iv0:
                new_bus_iv[0] = merge_iv_c(iv0)
                new_pend[0] = frozenset()

        for t in (set(T) | {t - 1 for t in incs}) - {0}:
            stay = T.get(t, ZERO_L)
            is_final_m0 = (p == 1 and t == 1)
            inc_above = incs.get(t + 1, ZERO_L)
            if t in incs:
                stay = lgate(0b0100, stay, incs[t], allow_neg_out=not (is_final_m0 and inc_above == ZERO_L))
            newT[t] = lgate(0b1110, stay, inc_above, allow_neg_out=not is_final_m0)

            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                has_true_stay = (t in bus_iv and comb(p, t) > 0)
                if has_true_stay:
                    const_s, cap_s = comb(p, t), comb(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                has_true_above = ((t + 1) in bus_iv and (t + 1) in incs)
                if has_true_above:
                    const_ab, cap_ab, rem_ab = comb(p, t + 1), comb(p + 1, t + 1), comb(p, t)
                    rem_w_ab = max(1, (rem_ab - 1).bit_length()) if rem_ab > 1 else 0
                    w_ab = max(1, (cap_ab - 1).bit_length()) if cap_ab > 1 else 0
                    shifts_in = {j for tt, j in r4_fold if tt == t + 1 and j < rem_w_ab}
                    shifts_in |= {j for j in pending_shifts.get(t + 1, ()) if j < rem_w_ab}
                    pend_t |= shifts_in
                    hi_cap = ((1 << w_ab) - 1) if pending_shifts.get(t + 1) else (cap_ab - 1)
                    step_r = 1 << rem_w_ab

                    def _shift_blk(off_r, rlo, rhi, cab=const_ab, sr=step_r, sh=shifts_in):
                        ylo, yhi = (rlo - cab) & (sr - 1), (rhi - cab) & (sr - 1)
                        if (rhi - rlo) >= sr or ylo > yhi:
                            return [(off_r, off_r + sr - 1)]
                        res_r = [(off_r + ylo, off_r + yhi)]
                        for sj in sh:
                            res_r.append((off_r + min(sr - 1, ylo + (1 << sj)),
                                          off_r + min(sr - 1, yhi + (1 << sj))))
                        return res_r

                    def _sub_top(off, lo, hi, cab=const_ab, hcap=hi_cap, rw=rem_w_ab, sfn=_shift_blk):
                        slo, shi = max(lo, cab), min(hi, hcap)
                        if slo > shi:
                            return []
                        return [(off + a_r, off + b_r) for a_r, b_r in split_blocks_c([(slo, shi)], rw, sfn)]

                    iv_list.extend(split_blocks_c(bus_iv[t + 1], w_ab, _sub_top))
                new_bus_iv[t] = merge_iv_c(iv_list)
                new_pend[t] = frozenset(pend_t)

        T = {t: v for t, v in newT.items() if v != ZERO_L}
        bus_iv, pending_shifts = new_bus_iv, new_pend
        if not T or p == 0: continue
        next_cap = max(comb(p, t) for t in T)
        next_w = max(1, (next_cap - 1).bit_length()) if next_cap > 1 else 0
        s = s[:next_w]
        for t, const, cap_t, inc, carries, w_t, rem_w in new_s_terms:
            ns = list(s)
            for j in range(min(next_w, w_t, rem_w)):
                cy, kb = carries[j]
                if (t, j) in r4_fold:
                    if kb == 0: ns[j] = lgate(0b0110, ns[j], inc)
                    continue
                _hit("rule4_normal_kb1" if kb else "rule4_normal_kb0")
                flip = lgate(0b0100 if kb else 0b1000, inc, cy)
                ns[j] = lgate(0b0110, ns[j], flip)
            s = ns
    return member_lits


def build_unrank_circuit(m, Dp):
    """Coin-free procedure-defined complement-unranking circuit (§4.3): inputs s (ceil(log2 C(m, Dp)) wires),
    outputs signed literals vp_lits = [(w_p, neg_p)] representing v' = 1_{S'}."""
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    vp_lits = build_unrank(c, s, m, Dp)
    return c, s, vp_lits


_U = {}


def U(m, Dp):
    """Exact procedure-defined gate count of coin-free build_unrank_circuit(m, Dp) (§4.3)."""
    if (m, Dp) not in _U:
        c, _, vp_lits = build_unrank_circuit(m, Dp)
        _U[(m, Dp)] = c.size([w for w, _ in vp_lits])
    return _U[(m, Dp)]


def build_ap_query(m, D):
    """Full Query circuit (§4.3): coin-free build_unrank(m, D - 1) plus m exact XNOR/XOR gates for q2 = z XOR (~v')."""
    Dp = D - 1
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s = [c.input() for _ in range(width)]
    z = [c.input() for _ in range(m)]
    vp_lits = build_unrank(c, s, m, Dp)
    q2 = [
        c.XOR(zj, w) if neg else c.XNOR(zj, w)
        for zj, (w, neg) in zip(z, vp_lits)
    ]
    vp_wires = [w for w, _ in vp_lits]
    return c, s, z, vp_lits, vp_wires, q2


def Q(m, D):
    return U(m, D - 1) + m



def unrank_reference(s, m, Dp):
    out = [0] * m
    t = Dp
    for p in range(m - 1, -1, -1):
        if t == 0: break
        c_pt = comb(p, t)
        if s >= c_pt:
            out[p] = 1; s -= c_pt; t -= 1
    assert t == 0 and s == 0
    return out




# ----------------------------------------------------------------------------- ZO-DROP-p0 circuits (§4)
ZERO_L, ONE_L = (ZERO, 0), (ZERO, 1)


def _make_lgate(c):
    def lgate(table, a, b_l, allow_neg_out=True):
        wa, na = a
        wb, nb_ = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v_)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if nb_:
            table = sum(((table >> (2 * u + (1 - v_))) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if wa == ZERO and wb == ZERO:
            return (ZERO, 1) if (table & 1) else (ZERO, 0)
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa >= 0 and wb >= 0 and c.nodes[wa][0] == "g" and c.nodes[wb][0] == "g":
            _, ta, pa, qa = c.nodes[wa]
            _, tb, pb, qb = c.nodes[wb]
            if (pa, qa) == (pb, qb):
                comb_t = 0
                for x in (0, 1):
                    for y in (0, 1):
                        va = (ta >> (2 * x + y)) & 1
                        vb = (tb >> (2 * x + y)) & 1
                        comb_t |= ((table >> (2 * va + vb)) & 1) << (2 * x + y)
                return lgate(comb_t, (pa, 0), (qa, 0), allow_neg_out=allow_neg_out)
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * v_ + u)) & 1) << (2 * u + v_) for u in (0, 1) for v_ in (0, 1))
        if table == 0:
            return (ZERO, 0)
        if table == 15:
            return (ZERO, 1)
        if table == 0b1100:
            return (wa, 0)
        if table == 0b0011:
            return (wa, 1)
        if table == 0b1010:
            return (wb, 0)
        if table == 0b0101:
            return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)
    return lgate


def rank_lsb_reference(v_int, m, k):
    """LSB-order combinadic rank of v_int (|v_int| <= k) in {0, ..., V(m, k) - 1}."""
    rem, ans = k, 0
    for p in range(m):
        if (v_int >> p) & 1:
            ans += V(m - 1 - p, rem)
            rem -= 1
    return ans


def drop_p0_shift_y(q_int, E_mask, m, D):
    """Exact DROP-p0 shifted evaluation point y_E = q ^ shift_{p_0(q)}(E)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    p0 = p0_cap
    for p in range(p0_cap):
        if (q_int >> p) & 1:
            p0 = p
            break
    y = q_int
    for e in range(m - 1):
        if (E_mask >> e) & 1:
            y ^= 1 << (e if e < p0 else e + 1)
    return y


def build_zo_preprocess_1bit(m, D):
    """Pruned Yates Subset Zeta Transform outputting {f(y) : |y| >= D} in rank_lsb(~y) order."""
    k = m - D
    full_mask = (1 << m) - 1
    c = Circuit()
    table = {}
    in_wires = []
    for y in range(1 << m):
        wc = y.bit_count()
        if wc == D:
            w = c.input()
            table[y] = w
            in_wires.append((y, w))
        elif wc > D:
            table[y] = ZERO
    for i in range(m):
        bit = 1 << i
        for y in range(1 << m):
            if (y & bit) and y.bit_count() > D:
                a, b = table[y], table[y ^ bit]
                if a == ZERO:
                    table[y] = b
                elif b != ZERO:
                    table[y] = c.XOR(a, b)
    outs = [None] * V(m, k)
    for y in range(1 << m):
        if y.bit_count() >= D:
            outs[rank_lsb_reference(y ^ full_mask, m, k)] = table[y]
    return c, in_wires, outs


def _bit_bounds_zr(m, k, j, bit, zr):
    max_pj = (m - 1 - j) if j < zr else (m - 2 - j)
    mod, half = 1 << (bit + 1), 1 << bit
    can_both_1, u1_imp_u2, can_cout, cin_imp, cin_disj = False, True, False, True, True
    for pj in range(max_pj + 1):
        aj, tail_max = V(pj, k - j), V(pj, k - j - 1) - 1
        aj_bit, tail_can = (aj >> bit) & 1, tail_max >= half
        if aj_bit == 1 and tail_can:
            can_both_1 = True
        if tail_can and aj_bit == 0:
            u1_imp_u2 = False
        if (aj % mod) + min(mod - 1, tail_max) >= mod:
            can_cout = True
        if bit > 0 and (aj % half) + min(half - 1, tail_max) >= half:
            if tail_can:
                cin_imp = cin_disj = False
            elif aj_bit == 0:
                cin_imp = False
            else:
                cin_disj = False
    return can_both_1, u1_imp_u2, can_cout, cin_imp, cin_disj


def build_zo_answer(m, D):
    """Exact LSB (zero_q, st_pos) DROP-p0 + Clean5 in-bounds ranker Answer_j circuit (§4.2)."""
    k, r = m - D, (D - 1) // 2
    p0_cap = m - r - 1
    assert p0_cap == k + r
    c = Circuit()
    q = [c.input() for _ in range(m)]
    lgate = _make_lgate(c)
    zero_q = [ONE_L]
    first_q = []
    for p in range(p0_cap):
        qp = (q[p], 0)
        first_q.append(None if p == 1 else lgate(0b1000, zero_q[p], qp, allow_neg_out=True))
        zero_q.append(lgate(0b0100, zero_q[p], qp, allow_neg_out=True))
    w_by_j = [V(m - 1 - j, k - j).bit_length() for j in range(k)]
    nodes = [(0, 0, 0, 0, -1, {}, [[ZERO_L] * w_by_j[j] for j in range(k)])]
    for p in range(m):
        pos = m - 1 - p
        is_last = (p == m - 1)
        nxt = []
        if p < p0_cap:
            for E_mask, e_wt, prev_ep, w_zero, z_run, st_pos, A_cur in nodes:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                base_st = {}
                for j in range(k):
                    parts = []
                    if j in skip_pos:
                        parts.append(skip_pos[j])
                    if (j - 1) in take_pos:
                        parts.append(take_pos[j - 1])
                    if j == w_zero:
                        if p == 1:
                            base_st[j] = lgate(0b0110, (q[0], 0), (q[1], 0))
                            continue
                        parts.append(first_q[p])
                    if len(parts) == 1:
                        base_st[j] = parts[0]
                    elif len(parts) == 2:
                        base_st[j] = lgate(0b0110, parts[0], parts[1])
                    elif len(parts) == 3:
                        base_st[j] = lgate(0b0110, lgate(0b0110, parts[0], parts[1]), parts[2])
                has1 = (e_wt < r)
                for ep in ((0, 1) if has1 else (0,)):
                    nE = E_mask | (ep << p)
                    nz_run = p if (z_run == -1 and ep == 1) else z_run
                    nA = [list(row) for row in A_cur]
                    for j in range(k):
                        tk_parts = []
                        if j in take_pos:
                            tk_parts.append(take_pos[j])
                        if ep == 0 and j == w_zero:
                            tk_parts.append(zero_q[p + 1])
                        if not tk_parts:
                            continue
                        tk = tk_parts[0] if len(tk_parts) == 1 else lgate(0b0110, tk_parts[0], tk_parts[1])
                        val_pos = V(pos, k - j)
                        for bit in range(w_by_j[j]):
                            if (val_pos >> bit) & 1:
                                nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                    nxt.append((nE, e_wt + ep, ep, w_zero + (1 - ep), nz_run, base_st, nA))
        elif p == p0_cap:
            for E_mask, e_wt, prev_ep, w_zero, z_run, st_pos, A_cur in nodes:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {} if is_last else {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                nA = [list(row) for row in A_cur]
                for j, tk in take_pos.items():
                    val_pos = V(pos, k - j)
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                new_st = {}
                if not is_last:
                    for j in range(k):
                        parts = []
                        if j in skip_pos:
                            parts.append(skip_pos[j])
                        if (j - 1) in take_pos:
                            parts.append(take_pos[j - 1])
                        if len(parts) == 1:
                            new_st[j] = parts[0]
                        elif len(parts) == 2:
                            new_st[j] = lgate(0b0110, parts[0], parts[1])
                nxt.append((E_mask, e_wt, 0, w_zero, p0_cap if z_run == -1 else z_run, new_st, nA))
        else:
            e = p - 1
            vp0, vp1 = (q[p], 1), (q[p], 0)
            for E_mask, e_wt, _, w_zero, z_run, st_pos, A_cur in nodes:
                has1 = (e_wt < r)
                a_map = {j: lgate(0b1000, sw, vp0) for j, sw in st_pos.items()}
                b_map = {j: lgate(0b1000, sw, vp1) for j, sw in st_pos.items()} if (not is_last or has1) else {}
                for ep in ((0, 1) if has1 else (0,)):
                    nE = E_mask | (ep << e)
                    take_map = a_map if ep == 0 else b_map
                    skip_map = b_map if ep == 0 else a_map
                    nA = [list(row) for row in A_cur]
                    for j, tk in take_map.items():
                        val_pos = V(pos, k - j)
                        for bit in range(w_by_j[j]):
                            if (val_pos >> bit) & 1:
                                nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                    new_st = {}
                    if not is_last:
                        for j in range(k):
                            parts = []
                            if j in skip_map:
                                parts.append(skip_map[j])
                            if (j - 1) in take_map:
                                parts.append(take_map[j - 1])
                            if len(parts) == 1:
                                new_st[j] = parts[0]
                            elif len(parts) == 2:
                                new_st[j] = lgate(0b0110, parts[0], parts[1])
                    nxt.append((nE, e_wt + ep, 0, w_zero, z_run, new_st, nA))
        nodes = nxt

    addrs_by_E = {}
    flat_outs = []
    for E_mask, e_wt, _, _, z_run, _, A in nodes:
        cur_bits = A[k - 1]
        for j in range(k - 2, -1, -1):
            b_bits = A[j]
            new_w = (V(m - j, k - j) - 1).bit_length()
            out, carry = [], ZERO_L
            for bit in range(new_w):
                u1 = cur_bits[bit] if bit < len(cur_bits) else ZERO_L
                u2 = b_bits[bit] if bit < len(b_bits) else ZERO_L
                can_both_1, u1_imp_u2, can_cout, cin_imp, cin_disj = _bit_bounds_zr(m, k, j, bit, z_run)
                no_cout = (bit == new_w - 1) or (not can_cout)
                if u1 == ZERO_L and u2 == ZERO_L:
                    s12, c12 = ZERO_L, ZERO_L
                elif u1 == ZERO_L:
                    s12, c12 = u2, ZERO_L
                elif u2 == ZERO_L:
                    s12, c12 = u1, ZERO_L
                else:
                    if not can_both_1:
                        s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        c12 = ZERO_L
                    elif u1_imp_u2:
                        s12 = lgate(0b0100, u2, u1, allow_neg_out=False)
                        c12 = ZERO_L if no_cout else u1
                    else:
                        s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        c12 = ZERO_L if no_cout else lgate(0b1000, u1, u2, allow_neg_out=False)
                if carry == ZERO_L:
                    out.append(s12)
                    carry = c12
                elif s12 == ZERO_L:
                    out.append(carry)
                    carry = c12
                else:
                    out.append(lgate(0b0110, s12, carry, allow_neg_out=False))
                    if no_cout:
                        carry = ZERO_L
                    else:
                        c3 = ZERO_L if cin_disj else (carry if cin_imp else lgate(0b1000, carry, s12, allow_neg_out=False))
                        carry = c12 if c3 == ZERO_L else (c3 if c12 == ZERO_L else lgate(0b0110, c12, c3, allow_neg_out=False))
            cur_bits = out
        addr_w = [c.NOT(w) if ng else w for w, ng in cur_bits]
        addrs_by_E[E_mask] = addr_w
        flat_outs.extend(addr_w)
    return c, q, addrs_by_E, flat_outs


def _count_E_case(L, r, j, has_top):
    if has_top:
        return V(max(0, L - (j + 1)), r)
    return V(L, r) - V(max(0, L - (j + 1)), r)


def _count_E_exact_wt_case(L, w, j, has_top):
    if w < 0 or w > L:
        return 0
    rem = max(0, L - (j + 1))
    n_zero = comb(rem, w) if 0 <= w <= rem else 0
    return n_zero if has_top else (comb(L, w) - n_zero)


def _exact_low_mp_count(m, D, low_jbits, low_nots):
    if not low_jbits and not low_nots:
        return 0
    k, r = m - D, (D - 1) // 2
    p0_cap = m - r - 1
    w_by_j = [V(m - 1 - j, k - j).bit_length() for j in range(k)]
    all_entries = list(low_jbits.values()) + list(low_nots.values())
    zr_min = min(zr for s in all_entries for zr, _ in s)
    p_hi = max(mp for s in all_entries for _, mp in s)
    c = Circuit()
    q = [c.input() for _ in range(m)]
    lgate = _make_lgate(c)
    zero_q = [ONE_L]
    first_q = []
    for p in range(p_hi + 1):
        qp = (q[p], 0)
        first_q.append(None if p == 1 else lgate(0b1000, zero_q[p], qp, allow_neg_out=True))
        zero_q.append(lgate(0b0100, zero_q[p], qp, allow_neg_out=True))
    init_A = {jj: [ZERO_L] * w_by_j[jj] for jj in range(k)}
    nodes = [(0, 0, 0, 0, -1, {}, init_A)]
    for p in range(p_hi + 1):
        pos = m - 1 - p
        nxt = []
        for E_mask, e_wt, prev_ep, w_zero, z_run, st_pos, A_cur in nodes:
            vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
            take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
            skip_pos = {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
            base_st = {}
            for j in range(k):
                parts = []
                if j in skip_pos:
                    parts.append(skip_pos[j])
                if (j - 1) in take_pos:
                    parts.append(take_pos[j - 1])
                if j == w_zero:
                    if p == 1:
                        base_st[j] = lgate(0b0110, (q[0], 0), (q[1], 0))
                        continue
                    parts.append(first_q[p])
                if len(parts) == 1:
                    base_st[j] = parts[0]
                elif len(parts) == 2:
                    base_st[j] = lgate(0b0110, parts[0], parts[1])
                elif len(parts) == 3:
                    base_st[j] = lgate(0b0110, lgate(0b0110, parts[0], parts[1]), parts[2])
            has1 = (e_wt < r) and (p >= zr_min)
            for ep in ((0, 1) if has1 else (0,)):
                nE = E_mask | (ep << p)
                nz_run = p if (z_run == -1 and ep == 1) else z_run
                nA = {jj: list(A_cur[jj]) for jj in range(k)}
                for j in range(k):
                    tk_parts = []
                    if j in take_pos:
                        tk_parts.append(take_pos[j])
                    if ep == 0 and j == w_zero:
                        tk_parts.append(zero_q[p + 1])
                    if not tk_parts:
                        continue
                    tk = tk_parts[0] if len(tk_parts) == 1 else lgate(0b0110, tk_parts[0], tk_parts[1])
                    val_pos = V(pos, k - j)
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            nA[j][bit] = tk if nA[j][bit] == ZERO_L else lgate(0b0110, nA[j][bit], tk, allow_neg_out=False)
                nxt.append((nE, e_wt + ep, ep, w_zero + (1 - ep), nz_run, base_st, nA))
        nodes = nxt
    b_add = len(c.nodes)
    for E_mask, e_wt, _, _, z_run, _, A in nodes:
        zrs_here = [z_run] if z_run != -1 else list(range(p_hi + 1, p0_cap + 1))
        for zr in zrs_here:
            active_jbs = [(j_a, b_a) for (j_a, b_a), s in low_jbits.items() if any(z == zr for z, _ in s)]
            active_nots = [b_a for b_a, s in low_nots.items() if any(z == zr for z, _ in s)]
            if not active_jbs and not active_nots:
                continue
            cur_bits = list(A[k - 1])
            for j in range(k - 2, -1, -1):
                b_bits = A[j]
                new_w = (V(m - j, k - j) - 1).bit_length()
                out = [ZERO_L] * new_w
                for bit in range(new_w):
                    u1 = cur_bits[bit] if bit < len(cur_bits) else ZERO_L
                    u2 = b_bits[bit] if bit < len(b_bits) else ZERO_L
                    if (j, bit) not in low_jbits:
                        if u1 == ZERO_L:
                            out[bit] = u2
                        elif u2 == ZERO_L:
                            out[bit] = u1
                        continue
                    can_both_1, u1_imp_u2, can_cout, _, _ = _bit_bounds_zr(m, k, j, bit, zr)
                    if u1 == ZERO_L and u2 == ZERO_L:
                        s12 = ZERO_L
                    elif u1 == ZERO_L:
                        s12 = u2
                    elif u2 == ZERO_L:
                        s12 = u1
                    else:
                        if not can_both_1:
                            s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        elif u1_imp_u2:
                            s12 = lgate(0b0100, u2, u1, allow_neg_out=False)
                        else:
                            s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        if can_both_1 and not u1_imp_u2 and not ((bit == new_w - 1) or (not can_cout)):
                            _ = lgate(0b1000, u1, u2, allow_neg_out=False)
                    out[bit] = s12
                cur_bits = out
            for b_a in active_nots:
                w, ng = cur_bits[b_a]
                if ng:
                    c.NOT(w)
    return len(c.nodes) - b_add


_GA_ZO_CACHE = {}


def GA_zo(m, D):
    """Exact gate count G_{A,j} of build_zo_answer(m, D) in polynomial time (§4.2)."""
    key = (m, D)
    if key in _GA_ZO_CACHE:
        return _GA_ZO_CACHE[key]
    k, r = m - D, (D - 1) // 2
    p0_cap = m - r - 1
    g_zq = 2 * p0_cap - 3
    g_ts = 0
    for p in range(m):
        is_last = (p == m - 1)
        if p == 0:
            pass
        elif p == 1:
            g_ts += 2
        elif p == 2:
            N = V(1, r)
            P = P_anti(1, r)
            n_st = min(2, k)
            n_pair = max(0, min(2, k) - max(0, 2 - k))
            g_ts += (N * n_st - P * n_pair) * 2
        elif p == 3:
            N = V(2, r)
            P = P_anti(2, r)
            g = ((2 * N - 2 * P) if k >= 3 else N) * 2
            if k >= 2:
                g += (1 if r == 0 else 2) * 2
            g_ts += g
        elif is_last:
            g_ts += V(m - 1, r) * min(m - 1, k)
        else:
            d = p - 1
            N = V(d, r)
            P = P_anti(d, r)
            n_st = min(d + 1, k)
            n_pair = max(0, min(n_st - 1, d) - max(0, d - (n_st - 1)) + 1)
            g_ts += (N * n_st - P * n_pair) * 2
    g_st = 0
    for p in range(m):
        is_last = (p == m - 1)
        if p == 0 or is_last:
            pass
        elif p == 1:
            g_st += (1 if k >= 2 else 0)
        elif p < p0_cap:
            for w in range(min(p, r) + 1):
                cnt = comb(p, w)
                n_sec = comb(p - 1, w - 1) if (p - w <= r and w >= 1) else 0
                n_fst = cnt - n_sec
                w_zero = p - w
                c_all = sum((1 if 1 <= j <= p - 1 else 0) + (1 if j == w_zero else 0) for j in range(min(p + 1, k)))
                c_unp = sum((1 if 1 <= j <= p - 1 else 0) + (1 if j == w_zero else 0) for j in range(min(p + 1, k)) if (p - j) >= k)
                g_st += n_fst * c_all + n_sec * c_unp
        else:
            L = p
            N = V(L, r)
            P = P_anti(L, r)
            n_mid = min(p - 1, k - 1)
            n_mp = max(0, min(n_mid, L - 1) - max(1, L - n_mid) + 1)
            g_st += N * n_mid - P * n_mp
    g_tk = 0
    for p in range(2, p0_cap):
        raw = sum(comb(p, w) for w in range(max(1, p - k + 1), min(p, r) + 1))
        L = p - 1
        lo = max(0, L - (r - 1), L - (k - 1))
        hi = min(L, r - 1, k - 1)
        n_pairs = sum(comb(L, wh) for wh in range(lo, hi + 1)) // 2 if lo <= hi else 0
        g_tk += raw - n_pairs
    w_by_j = [V(m - 1 - j, k - j).bit_length() for j in range(k)]
    g_A = 0
    for j in range(k):
        rem = k - j
        for has_top in (True, False):
            seen_prefixes = set()
            p_start = j if has_top else (j + 1)
            pref = [0] * w_by_j[j]
            for p in range(p_start, m):
                val_pos = V(m - 1 - p, rem)
                new_g = 0
                for bit in range(w_by_j[j]):
                    if (val_pos >> bit) & 1:
                        pm = pref[bit]
                        nm = pm | (1 << p)
                        pref[bit] = nm
                        if pm != 0 and nm not in seen_prefixes:
                            seen_prefixes.add(nm)
                            new_g += 1
                if new_g == 0:
                    continue
                if p < p0_cap:
                    n_base = _count_E_case(p, r, j, has_top)
                    w_need = p - j
                    n_extra = _count_E_exact_wt_case(p, w_need, j, has_top) if (0 <= w_need < r) else 0
                    g_A += new_g * (n_base + n_extra)
                else:
                    g_A += new_g * _count_E_case(p, r, j, has_top)
    g_add_hi = 0
    low_jbits = {}
    low_nots = {}
    for zr in range(p0_cap + 1):
        E_mask = (1 << zr) if zr < p0_cap else 0
        c = Circuit()
        q = [c.input() for _ in range(m)]
        lgate = _make_lgate(c)
        max_e = {q[p]: -1 for p in range(m)}
        max_p = {q[p]: p for p in range(m)}

        def set_me(b0, e_val):
            for wid in range(b0, len(c.nodes)):
                nd = c.nodes[wid]
                if nd[0] == "g":
                    max_e[wid] = max(e_val, max_e[nd[2]], max_e[nd[3]])
                    max_p[wid] = max(max_p[nd[2]], max_p[nd[3]])
                elif nd[0] == "not":
                    max_e[wid] = max(e_val, max_e[nd[1]])
                    max_p[wid] = max_p[nd[1]]

        zero_q = [ONE_L]
        first_q = []
        for p in range(p0_cap):
            qp = (q[p], 0)
            b0 = len(c.nodes)
            first_q.append(None if p == 1 else lgate(0b1000, zero_q[p], qp, allow_neg_out=True))
            zero_q.append(lgate(0b0100, zero_q[p], qp, allow_neg_out=True))
            set_me(b0, -1)
        st_pos = {}
        A = [[ZERO_L] * w_by_j[j] for j in range(k)]
        w_zero = 0
        prev_ep = 0
        for p in range(m):
            pos = m - 1 - p
            is_last = (p == m - 1)
            if p < p0_cap:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                b0 = len(c.nodes)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                base_st = {}
                for j in range(k):
                    parts = []
                    if j in skip_pos:
                        parts.append(skip_pos[j])
                    if (j - 1) in take_pos:
                        parts.append(take_pos[j - 1])
                    if j == w_zero:
                        if p == 1:
                            base_st[j] = lgate(0b0110, (q[0], 0), (q[1], 0))
                            continue
                        parts.append(first_q[p])
                    if len(parts) == 1:
                        base_st[j] = parts[0]
                    elif len(parts) == 2:
                        base_st[j] = lgate(0b0110, parts[0], parts[1])
                    elif len(parts) == 3:
                        base_st[j] = lgate(0b0110, lgate(0b0110, parts[0], parts[1]), parts[2])
                set_me(b0, p - 1)
                ep = (E_mask >> p) & 1
                for j in range(k):
                    tk_parts = []
                    if j in take_pos:
                        tk_parts.append(take_pos[j])
                    if ep == 0 and j == w_zero:
                        tk_parts.append(zero_q[p + 1])
                    if not tk_parts:
                        continue
                    b1 = len(c.nodes)
                    tk = tk_parts[0] if len(tk_parts) == 1 else lgate(0b0110, tk_parts[0], tk_parts[1])
                    set_me(b1, p if (ep == 0 and j == w_zero) else p - 1)
                    b2 = len(c.nodes)
                    val_pos = V(pos, k - j)
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            A[j][bit] = tk if A[j][bit] == ZERO_L else lgate(0b0110, A[j][bit], tk, allow_neg_out=False)
                    set_me(b2, p if (ep == 0 and j == w_zero) else p - 1)
                st_pos = base_st
                prev_ep = ep
                w_zero += (1 - ep)
            elif p == p0_cap:
                vp_pos = (q[p], 1) if prev_ep == 0 else (q[p], 0)
                b0 = len(c.nodes)
                take_pos = {j: lgate(0b1000, sw, vp_pos) for j, sw in st_pos.items()}
                skip_pos = {} if is_last else {j: lgate(0b0100, sw, vp_pos) for j, sw in st_pos.items()}
                set_me(b0, p - 1)
                b2 = len(c.nodes)
                for j, tk in take_pos.items():
                    val_pos = V(pos, k - j)
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            A[j][bit] = tk if A[j][bit] == ZERO_L else lgate(0b0110, A[j][bit], tk, allow_neg_out=False)
                set_me(b2, p - 1)
                b1 = len(c.nodes)
                st_pos = {}
                if not is_last:
                    for j in range(k):
                        parts = []
                        if j in skip_pos:
                            parts.append(skip_pos[j])
                        if (j - 1) in take_pos:
                            parts.append(take_pos[j - 1])
                        if len(parts) == 1:
                            st_pos[j] = parts[0]
                        elif len(parts) == 2:
                            st_pos[j] = lgate(0b0110, parts[0], parts[1])
                set_me(b1, p - 1)
            else:
                e = p - 1
                ep = (E_mask >> e) & 1
                vp = (q[p], 1) if ep == 0 else (q[p], 0)
                b0 = len(c.nodes)
                take_map = {j: lgate(0b1000, sw, vp) for j, sw in st_pos.items()}
                skip_map = {} if is_last else {j: lgate(0b0100, sw, vp) for j, sw in st_pos.items()}
                set_me(b0, e)
                b2 = len(c.nodes)
                for j, tk in take_map.items():
                    val_pos = V(pos, k - j)
                    for bit in range(w_by_j[j]):
                        if (val_pos >> bit) & 1:
                            A[j][bit] = tk if A[j][bit] == ZERO_L else lgate(0b0110, A[j][bit], tk, allow_neg_out=False)
                set_me(b2, e)
                b1 = len(c.nodes)
                st_pos = {}
                if not is_last:
                    for j in range(k):
                        parts = []
                        if j in skip_map:
                            parts.append(skip_map[j])
                        if (j - 1) in take_map:
                            parts.append(take_map[j - 1])
                        if len(parts) == 1:
                            st_pos[j] = parts[0]
                        elif len(parts) == 2:
                            st_pos[j] = lgate(0b0110, parts[0], parts[1])
                set_me(b1, e)
        cur_bits = A[k - 1]
        for j in range(k - 2, -1, -1):
            b_bits = A[j]
            new_w = (V(m - j, k - j) - 1).bit_length()
            out, carry = [], ZERO_L
            for bit in range(new_w):
                b_bit = len(c.nodes)
                u1 = cur_bits[bit] if bit < len(cur_bits) else ZERO_L
                u2 = b_bits[bit] if bit < len(b_bits) else ZERO_L
                can_both_1, u1_imp_u2, can_cout, cin_imp, cin_disj = _bit_bounds_zr(m, k, j, bit, zr)
                no_cout = (bit == new_w - 1) or (not can_cout)
                if u1 == ZERO_L and u2 == ZERO_L:
                    s12, c12 = ZERO_L, ZERO_L
                elif u1 == ZERO_L:
                    s12, c12 = u2, ZERO_L
                elif u2 == ZERO_L:
                    s12, c12 = u1, ZERO_L
                else:
                    if not can_both_1:
                        s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        c12 = ZERO_L
                    elif u1_imp_u2:
                        s12 = lgate(0b0100, u2, u1, allow_neg_out=False)
                        c12 = ZERO_L if no_cout else u1
                    else:
                        s12 = lgate(0b0110, u1, u2, allow_neg_out=False)
                        c12 = ZERO_L if no_cout else lgate(0b1000, u1, u2, allow_neg_out=False)
                if carry == ZERO_L:
                    out.append(s12)
                    carry = c12
                elif s12 == ZERO_L:
                    out.append(carry)
                    carry = c12
                else:
                    out.append(lgate(0b0110, s12, carry, allow_neg_out=False))
                    if no_cout:
                        carry = ZERO_L
                    else:
                        c3 = ZERO_L if cin_disj else (carry if cin_imp else lgate(0b1000, carry, s12, allow_neg_out=False))
                        carry = c12 if c3 == ZERO_L else (c3 if c12 == ZERO_L else lgate(0b0110, c12, c3, allow_neg_out=False))
                set_me(b_bit, -1)
                for w in range(b_bit, len(c.nodes)):
                    if max_p[w] < p0_cap:
                        low_jbits.setdefault((j, bit), set()).add((zr, max_p[w]))
                    else:
                        me = max_e[w]
                        if zr < p0_cap:
                            g_add_hi += V(me - zr, r - 1)
                        else:
                            g_add_hi += V(me - p0_cap + 1, r)
            cur_bits = out
        for bit, (w, ng) in enumerate(cur_bits):
            if ng:
                b_not = len(c.nodes)
                nw = c.NOT(w)
                set_me(b_not, -1)
                if nw >= b_not:
                    if max_p[nw] < p0_cap:
                        low_nots.setdefault(bit, set()).add((zr, max_p[nw]))
                    else:
                        me = max_e[nw]
                        if zr < p0_cap:
                            g_add_hi += V(me - zr, r - 1)
                        else:
                            g_add_hi += V(me - p0_cap + 1, r)
    g_add_lo = _exact_low_mp_count(m, D, low_jbits, low_nots)
    ans = g_zq + g_ts + g_st + g_tk + g_A + g_add_hi + g_add_lo
    _GA_ZO_CACHE[key] = ans
    return ans


def add_zo_drop_p0_betas_both(c, q1, vp, q2, m, D):
    """Joint two-server ZO + DROP-p0 scalar reconstruction-coefficient circuit (§4.4)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    vp0_last = m - r - 3
    subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]
    dv = [c.XOR(vp[k_i], vp[k_i + 1]) for k_i in range(p0_cap)]
    q1_pref = q1[0]
    q1_pref_mr1 = None
    for p in range(1, m - r + 1):
        q1_pref = c.XOR(q1_pref, q1[p])
        if p == m - r - 1:
            q1_pref_mr1 = q1_pref
    g_par = c.XNOR(vp[0], c.gate(0b1101, q1[1], vp[1]))
    for p in range(2, m):
        g_par = c.XOR(g_par, c.gate(0b1101, q1[p], vp[p]))
    tail_nvq_qq = {k_i: c.AND(vp[k_i + 1], q1[k_i + 1]) for k_i in range(p0_cap, m - 1)}
    E_tail = tuple(range(m - r, m - 1))
    E_full = tuple(range(p0_cap, m - 1))
    s0_padj_tail = {}
    s0_parq_full = None
    q1_par = None
    betas_both = []
    for srv_idx, q in enumerate((q1, q2)):
        seen = [q[0]]
        for p in range(1, p0_cap):
            seen.append(c.OR(seen[-1], q[p]))
        vp0 = c.gate(0b0100, q[0], vp[0])
        for p in range(1, vp0_last):
            first_p = c.gate(0b0100, q[p], seen[p - 1])
            vp0 = c.OR(vp0, c.gate(0b0100, first_p, vp[p]))
        vp0 = c.OR(vp0, c.gate(0b0001, seen[vp0_last - 1], vp[vp0_last]))
        qq = [c.AND(seen[k_i], q[k_i + 1]) for k_i in range(p0_cap)] + [q[k_i + 1] for k_i in range(p0_cap, m - 1)]
        vq = [(c.XNOR(vp[k_i], c.AND(seen[k_i], dv[k_i])), 0) for k_i in range(p0_cap)] + [(vp[k_i + 1], 1) for k_i in range(p0_cap, m - 1)]

        def l_and(la, lb):
            wa, na = la
            wb, nb = lb
            t = 0b0001 if (na and nb) else (0b0010 if na else (0b0100 if nb else 0b1000))
            return (c.gate(t, wa, wb), 0)

        beta = {}
        g_bit = c.gate(0b1011, vp0, g_par)
        allS = {(): (ONE, 0)}
        for k_i in range(m - 1):
            allS[(k_i,)] = vq[k_i]
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                allS[E] = l_and(allS[E[:-1]], vq[E[-1]])
        u1 = {}
        for k_i in range(m - 1):
            t1 = tail_nvq_qq[k_i] if k_i >= p0_cap else c.gate(0b0010, vq[k_i][0], qq[k_i])
            u1[(k_i,)] = c.AND(vp0, t1)
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                t_a = c.gate(0b0010, allS[E[:-1]][0], u1[(E[-1],)]) if allS[E[:-1]][1] else c.AND(allS[E[:-1]][0], u1[(E[-1],)])
                t_b = c.gate(0b0100, u1[E[:-1]], vq[E[-1]][0]) if vq[E[-1]][1] else c.AND(u1[E[:-1]], vq[E[-1]][0])
                u1[E] = c.OR(t_a, t_b)
        parQ = {(): ZERO}
        for k_i in range(m - 1):
            parQ[(k_i,)] = qq[k_i]
        for s in range(2, r + 1):
            hi = (m - 1) if s >= r - 1 else (m - r + s)
            for E in combinations(range(hi), s):
                if srv_idx == 1 and E[0] >= p0_cap:
                    continue
                parQ[E] = c.XOR(parQ[E[:-1]], qq[E[-1]])
        if srv_idx == 0:
            q1_par = c.XOR(q1_pref, parQ[E_tail])
            s0_parq_full = parQ[E_full]

        def mask_and(al, bw):
            return c.gate(0b0010, al[0], bw) if al[1] else c.AND(al[0], bw)

        beta[()] = g_bit
        for s in range(1, r - 1):
            for E in combinations(range(m - 1), s):
                beta[E] = c.OR(mask_and(allS[E], g_bit), u1[E])
        use_xnor = (((r - 1) & 1) ^ srv_idx) == 1
        for E in combinations(range(m - 1), r - 1):
            if E == E_tail:
                neg_pref = ((r - 1) & 1) == 1 if srv_idx == 0 else True
                m_bit = c.gate(0b0111 if neg_pref else 0b1011, vp0, q1_pref)
            elif E[0] >= p0_cap:
                if srv_idx == 0:
                    p_adj = c.XNOR(q1_par, parQ[E]) if use_xnor else c.XOR(q1_par, parQ[E])
                    s0_padj_tail[E] = p_adj
                    m_bit = c.gate(0b1011, vp0, p_adj)
                else:
                    m_bit = c.gate(0b0111 if (r & 1) else 0b1011, vp0, s0_padj_tail[E])
            else:
                p_adj = c.XNOR(q1_par, parQ[E]) if use_xnor else c.XOR(q1_par, parQ[E])
                m_bit = c.gate(0b1011, vp0, p_adj)
            beta[E] = c.OR(mask_and(allS[E], m_bit), u1[E])
        for E in combinations(range(m - 1), r):
            if srv_idx == 1 and E == E_full:
                m_bit = c.gate(0b1011 if (r & 1) else 0b0111, vp0, s0_parq_full)
            else:
                m_bit = c.gate(0b0111, vp0, parQ[E])
            beta[E] = c.OR(mask_and(allS[E], m_bit), u1[E])
        betas_both.append([beta[E] for E in subsets])

    overrides = [(q1_pref_mr1, 0), (q1_par, 1 ^ (r & 1))]
    tbetas = []
    for srv_idx, (q, b_drop) in enumerate(((q1, betas_both[0]), (q2, betas_both[1]))):
        ge, dp = _add_threshold_popcount_opt(c, q, D - r, min(m, D + r), overrides[srv_idx])
        seen = [q[0]]
        for p in range(1, p0_cap):
            seen.append(c.OR(seen[-1], q[p]))
        qq = [c.AND(seen[k_i], q[k_i + 1]) for k_i in range(p0_cap)] + [q[k_i + 1] for k_i in range(p0_cap, m - 1)]
        ge_cnt = {}
        for s in range(1, r + 1):
            for E in combinations(range(m - 1), s):
                if s == 1:
                    ge_cnt[E] = {1: qq[E[0]]}
                elif E == tuple(range(s)):
                    ge_cnt[E] = {k_i: dp[(s + 1, k_i + 1)] for k_i in range(1, s + 1) if (s + 1, k_i + 1) in dp}
                elif s == 2:
                    a, b_e = E
                    ge_cnt[E] = {1: c.OR(qq[a], qq[b_e])}
                    if r >= 3 and b_e < m - 2:
                        ge_cnt[E][2] = c.AND(qq[a], qq[b_e])
                else:
                    prev = E[:-1]
                    k0 = E[-1]
                    pg = ge_cnt[prev]
                    d = {1: c.OR(pg[1], qq[k0])}
                    for k_i in range(2, s):
                        d[k_i] = c.OR(pg[k_i], c.AND(pg[k_i - 1], qq[k0]))
                    d[s] = c.AND(pg[s - 1], qq[k0])
                    ge_cnt[E] = d
        tb = []
        for idx_e, E in enumerate(subsets):
            s = len(E)
            if s == 0:
                ge_E = ge[D]
            elif s == 1:
                ge_E = c.OR(ge.get(D + 1, ZERO), c.gate(0b0010, qq[E[0]], ge[D - 1]))
            elif s == 2:
                a, b_e = E
                par_ab = c.XOR(qq[a], qq[b_e])
                ge_E = c.OR(c.OR(ge.get(D + 2, ZERO), c.AND(par_ab, ge[D])), c.gate(0b0010, ge_cnt[E][1], ge[D - 2]))
            else:
                ge_E = ge.get(D + s, ZERO)
                for k_i in range(s):
                    t_thresh = D - s + 2 * k_i
                    if t_thresh <= m:
                        ge_E = c.OR(ge_E, c.gate(0b0010, ge_cnt[E][k_i + 1], ge[t_thresh]))
            tb.append(c.AND(b_drop[idx_e], ge_E))
        tbetas.append(tb)
    return tbetas[0], tbetas[1]


def build_zo_reconstruct(m, D, w_rec):
    """Full ZO-DROP-p0 reconstruction circuit (§4.4) for power-of-two w_rec >= 2."""
    r = (D - 1) // 2
    B = V(m - 1, r)
    assert w_rec >= 2 and (w_rec & (w_rec - 1)) == 0
    c_bits = (w_rec - 1).bit_length()
    c = Circuit()
    q1_w = [c.input() for _ in range(m)]
    vp_w = [c.input() for _ in range(m)]
    q2_w = [c.input() for _ in range(m)]
    c_w = [c.input() for _ in range(c_bits)]
    a1 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    a2 = [[c.input() for _ in range(w_rec)] for _ in range(B)]
    b1, b2 = add_zo_drop_p0_betas_both(c, q1_w, vp_w, q2_w, m, D)
    acc = [ZERO] * w_rec
    for idx_e in range(B):
        be1, be2 = b1[idx_e], b2[idx_e]
        for cp in range(w_rec):
            term = c.XOR(c.AND(a1[idx_e][cp], be1), c.AND(a2[idx_e][cp], be2))
            acc[cp] = c.XOR(acc[cp], term)
    items = list(acc)
    for lvl in range(c_bits):
        items = [c.MUX(c_w[lvl], items[2 * j], items[2 * j + 1]) for j in range(len(items) // 2)]
    return c, q1_w, vp_w, q2_w, c_w, a1, a2, items[0]


def build_zo_query(m, D):
    """Full ZO-DROP-p0 Query circuit (§4.3) for odd D >= 5, D + 2 <= m <= 2*D (complement weight Dp = m - D)."""
    Dp = m - D
    assert 2 <= Dp <= m // 2
    c, s_wires, vp_lits = build_unrank_circuit(m, Dp)
    q1 = [c.input() for _ in range(m)]
    q2 = [c.XOR(q1[j], w) if neg else c.XNOR(q1[j], w) for j, (w, neg) in enumerate(vp_lits)]
    return c, s_wires, q1, vp_lits, q2


def Q_zo(m, D):
    return U(m, m - D) + m


# --- Balanced Parity-Split ---
W = 32768
P_W = 15  # W = 2^15


def D_oh_minus(k):
    """Exact gate count of the range-aware MSB-to-LSB prefix one-hot decoder for [0, k) dropping val = k - 1 (§4.3)."""
    assert k >= 3
    nb = (k - 1).bit_length()
    tot = 0
    for j in range(nb - 1):
        step = 1 << j
        c_L = (k - 1 + step) // (2 * step)
        c_R = (k - 2 + step) // (2 * step)
        sub = 1 if (k - 2 >= step and 3 * step >= k) else 0
        tot += c_L + c_R - sub
    return tot


def GQ_ps(k):
    return 0 if k == 1 else (D_oh_minus(k) + 2 * (k - 1))


def GR_ps(k, p_rec=P_W):
    w_rec = 1 << p_rec
    if k == 1:
        p = p_rec + 1
        p_lo = p // 2
        p_hi = p - p_lo
        return 2 * (2 * w_rec) + (1 << (p_hi + 1)) + (1 << (p_lo + 1)) - 7
    p_lo = p_rec // 2
    p_hi = p_rec - p_lo
    return 2 * (k - 2) + (1 << (p_lo + 1)) - 4 + 4 * (2 * w_rec + (1 << (p_hi + 1)) - 3) + 7


# ----------------------------------------------------------------------------- circuit builder, counted exactly
ZERO, ONE = -1, -2

# ----------------------------------------------------------------------------- Explicit circuits (§4.1 - §4.4)
def build_prep_even_1bit(c, X):
    """All 2^(k-1) - 1 nonzero even-weight XORs of k input bits X[0..k-1] in 2^(k-1) - 1 XOR gates (§4.1)."""
    k = len(X)
    b = k - 1
    Y = [c.XOR(X[j], X[k - 1]) for j in range(b)]
    outs = {}
    for u in range(1, 1 << b):
        if (u & (u - 1)) == 0:
            outs[u] = Y[u.bit_length() - 1]
        else:
            lb = u & -u
            outs[u] = c.XOR(outs[u ^ lb], outs[lb])
    return [outs[u] for u in range(1, 1 << b)]


def build_prep_odd_1bit(c, X):
    """All 2^(k-1) odd-weight XORs of k input bits X[0..k-1] in 2^(k-1) - 2 XOR gates (§4.1)."""
    k = len(X)
    b = k - 1
    Z = [c.XOR(X[j], X[k - 1]) for j in range(b - 1)]
    outs = {0: X[k - 1]}
    for j in range(b):
        outs[1 << j] = X[j]
    for u in range(1, 1 << b):
        if u in outs:
            continue
        lb = u & -u
        j = lb.bit_length() - 1
        outs[u] = c.XOR(outs[u ^ lb], Z[j])
    return [outs[u] for u in range(1 << b)]


def build_answer_even_addr(k):
    """In-bounds even-half block address decrementer for b = k - 1 >= 2 in exactly 2k - 4 gates (§4.2).
    Maps u in {1..2^b - 1} to u - 1, and u = 0 to 2^(b - 1) - 1 (in bounds)."""
    assert k >= 3
    b = k - 1
    c = Circuit()
    u = [c.input() for _ in range(b)]
    addr = [None] * b
    addr[0] = c.NOT(u[0])
    if b == 2:
        addr[1] = c.AND(u[0], u[1])
        return c, u, addr
    addr[1] = c.XNOR(u[0], u[1])
    z = c.NOR(u[0], u[1])
    for j in range(2, b - 1):
        addr[j] = c.XOR(u[j], z)
        z = c.ANDN(z, u[j])
    addr[b - 1] = c.ANDN(u[b - 1], z)
    return c, u, addr


def build_ps_query(k):
    """Balanced Parity-Split Query circuit for k >= 3 (§4.3).
    Inputs: pos (ceil(log2 k) wires), z0 (k - 1 wires), z1 (k - 1 wires).
    Outputs: q1_even = z1 XOR e*_{pos}, q2_even = z0 XOR e*_{pos} (each k - 1 wires)."""
    assert k >= 3
    b = k - 1
    nb = (k - 1).bit_length()
    c = Circuit()
    pos = [c.input() for _ in range(nb)]
    z0 = [c.input() for _ in range(b)]
    z1 = [c.input() for _ in range(b)]

    def lgate(table, a, b_l, allow_neg_out=True):
        wa, na = a
        wb, nb_ = b_l
        if na:
            table = sum(((table >> (2 * (1 - u) + v)) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if nb_:
            table = sum(((table >> (2 * u + (1 - v))) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if wa == ZERO and wb == ZERO:
            return (ZERO, 1) if (table & 1) else (ZERO, 0)
        if wa == ZERO:
            g0, g1 = table & 1, (table >> 1) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wb, 0) if (g0, g1) == (0, 1) else (wb, 1))
        if wb == ZERO:
            g0, g1 = table & 1, (table >> 2) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa == wb:
            g0, g1 = table & 1, (table >> 3) & 1
            return ((ZERO, 1) if g0 else (ZERO, 0)) if g0 == g1 else ((wa, 0) if (g0, g1) == (0, 1) else (wa, 1))
        if wa > wb:
            wa, wb = wb, wa
            table = sum(((table >> (2 * v + u)) & 1) << (2 * u + v) for u in (0, 1) for v in (0, 1))
        if table == 0:
            return (ZERO, 0)
        if table == 15:
            return (ZERO, 1)
        if table == 0b1100:
            return (wa, 0)
        if table == 0b0011:
            return (wa, 1)
        if table == 0b1010:
            return (wb, 0)
        if table == 0b0101:
            return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    states = [(0, (ZERO, 1))]
    for bit in range(nb - 1, -1, -1):
        xk = (pos[bit], 0)
        step = 1 << bit
        nxt = []
        for val, lit in states:
            if val + step >= k:
                nxt.append((val, lit))
            else:
                nxt.append((val, lgate(0b0100, lit, xk, allow_neg_out=True)))
                if val + step < k - 1:
                    if val == 0 and 3 * step >= k:
                        nxt.append((val + step, xk))
                    else:
                        nxt.append((val + step, lgate(0b1000, lit, xk, allow_neg_out=True)))
        states = nxt
    e_lits = [lit for val, lit in states if val < k - 1]
    assert len(e_lits) == b
    q1e, q2e = [], []
    for j in range(b):
        w1, n1 = lgate(0b0110, (z1[j], 0), e_lits[j], allow_neg_out=False)
        w2, n2 = lgate(0b0110, (z0[j], 0), e_lits[j], allow_neg_out=False)
        assert n1 == 0 and n2 == 0
        q1e.append(w1)
        q2e.append(w2)
    return c, pos, z0, z1, q1e, q2e


def _build_mux_tree_1bit(c, items, sel):
    cur = list(items)
    for s in sel:
        cur = [c.MUX(s, cur[2 * j], cur[2 * j + 1]) for j in range(len(cur) // 2)]
    return cur[0]


def _decode_pow2_onehot(c, bits):
    assert len(bits) >= 2
    e = [
        c.NOR(bits[0], bits[1]),
        c.ANDN(bits[0], bits[1]),
        c.gate(0b0010, bits[0], bits[1]),
        c.AND(bits[0], bits[1]),
    ]
    for bit in range(2, len(bits)):
        e = [c.ANDN(w, bits[bit]) for w in e] + [c.AND(w, bits[bit]) for w in e]
    return e


def build_reconstruct_p1(p_rec):
    """Factored-Chunk MUX reconstruction for k = 1 (Half-DB, 2 * 2^p_rec bits, p_rec >= 3) (§4.4)."""
    assert p_rec >= 3
    p = p_rec + 1
    p_lo = p // 2
    p_hi = p - p_lo
    q_c = 1 << p_hi
    chunk_sz = 1 << p_lo
    c = Circuit()
    col_lo = [c.input() for _ in range(p_lo)]
    col_hi = [c.input() for _ in range(p_hi)]
    data = [c.input() for _ in range(1 << p)]
    e = _decode_pow2_onehot(c, col_lo)
    ys = []
    for j in range(q_c):
        acc = c.AND(e[0], data[j * chunk_sz])
        for u in range(1, chunk_sz):
            acc = c.XOR(acc, c.AND(e[u], data[j * chunk_sz + u]))
        ys.append(acc)
    out = _build_mux_tree_1bit(c, ys, col_hi)
    return c, col_lo + col_hi, data, out


def build_ps_reconstruct(k, p_rec):
    """Factored-Chunk MUX + parity-split combiner reconstruction for k >= 3, w_rec = 2^p_rec (p_rec >= 4) (§4.4)."""
    assert k >= 3 and p_rec >= 4
    w_rec = 1 << p_rec
    p_lo = p_rec // 2
    p_hi = p_rec - p_lo
    q_c = 1 << p_hi
    chunk_sz = 1 << p_lo
    b = k - 1
    c = Circuit()
    h = c.input()
    col_lo = [c.input() for _ in range(p_lo)]
    col_hi = [c.input() for _ in range(p_hi)]
    q1e = [c.input() for _ in range(b)]
    q2e = [c.input() for _ in range(b)]
    a10 = [c.input() for _ in range(w_rec)]
    a11 = [c.input() for _ in range(w_rec)]
    a20 = [c.input() for _ in range(w_rec)]
    a21 = [c.input() for _ in range(w_rec)]

    nz0 = q2e[0]
    for j in range(1, b):
        nz0 = c.OR(nz0, q2e[j])
    nz1 = q1e[0]
    for j in range(1, b):
        nz1 = c.OR(nz1, q1e[j])

    e = _decode_pow2_onehot(c, col_lo)

    def select_bit(blk):
        ys = []
        for j in range(q_c):
            acc = c.AND(e[0], blk[j * chunk_sz])
            for u in range(1, chunk_sz):
                acc = c.XOR(acc, c.AND(e[u], blk[j * chunk_sz + u]))
            ys.append(acc)
        return _build_mux_tree_1bit(c, ys, col_hi)

    b10 = select_bit(a10)
    b11 = select_bit(a11)
    b20 = select_bit(a20)
    b21 = select_bit(a21)
    r0 = c.XOR(b10, c.AND(nz0, b20))
    r1 = c.XOR(b21, c.AND(nz1, b11))
    out = c.MUX(h, r0, r1)
    return c, [h] + col_lo + col_hi + q1e + q2e, a10 + a11 + a20 + a21, out


# ----------------------------------------------------------------------------- Native points and direct sums
K_PARAMS = [1, 3, 4, 5, 6]


def ps_point(k, w=W):
    if k != 1 and k < 3:
        raise ValueError("requires k == 1 or integer k >= 3")
    if k == 1:
        server = dict(S=w, R=1, B=1, U=w, GA=0, GP=0, Cq=0, Ca=w)
        return dict(
            family="parity-split",
            variant="parity-split-4KiB",
            params=dict(k=1, w=w),
            source_stated=True,
            n0=2 * w,
            servers=[dict(server), dict(server)],
            GQ=0,
            GR=GR_ps(1, P_W),
            kc="perfect",
            kp="perfect",
        )
    server = dict(
        S=((1 << k) - 1) * w,
        R=2,
        B=2,
        U=2 * w,
        GA=2 * k - 4,
        GP=((1 << k) - 3) * w,
        Cq=2 * (k - 1),
        Ca=2 * w,
    )
    return dict(
        family="parity-split",
        variant="parity-split-4KiB",
        params=dict(k=k, w=w),
        source_stated=True,
        n0=2 * k * w,
        servers=[dict(server), dict(server)],
        GQ=GQ_ps(k),
        GR=GR_ps(k, P_W),
        kc="perfect",
        kp="perfect",
    )

# ----------------------------------------------------------------------------- Small-case verification
def ps_small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 1. Preprocess exact gate counts and functional verification for k = 3..6
    for k in (3, 4, 5, 6):
        b = k - 1
        ce = Circuit()
        Xe = [ce.input() for _ in range(k)]
        oe = build_prep_even_1bit(ce, Xe)
        assert ce.size(oe) == (1 << b) - 1
        co = Circuit()
        Xo = [co.input() for _ in range(k)]
        oo = build_prep_odd_1bit(co, Xo)
        assert co.size(oo) == (1 << b) - 2
        for x_int in range(1 << k):
            xb = bits_of(x_int, k)
            ge = ce.evaluate(xb, oe)
            go = co.evaluate(xb, oo)
            for u in range(1, 1 << b):
                par = u.bit_count() & 1
                want = (xb[k - 1] if par else 0)
                for j in range(b):
                    if (u >> j) & 1:
                        want ^= xb[j]
                assert ge[u - 1] == want
            for u in range(1 << b):
                par = u.bit_count() & 1
                want = (xb[k - 1] if (1 ^ par) else 0)
                for j in range(b):
                    if (u >> j) & 1:
                        want ^= xb[j]
                assert go[u] == want
            checked += 1

    # 2. Answer even-address decrementer exact 2k - 4 gates and exhaustive functional check for k = 3..8
    for k in range(3, 9):
        b = k - 1
        ca, u_w, addr_w = build_answer_even_addr(k)
        assert ca.size(addr_w) == 2 * k - 4
        for u_int in range(1 << b):
            got_bits = ca.evaluate(bits_of(u_int, b), addr_w)
            got = sum(bit << j for j, bit in enumerate(got_bits))
            want = (u_int - 1) if u_int > 0 else ((1 << (b - 1)) - 1)
            assert got == want and 0 <= got <= (1 << b) - 2
            checked += 1

    # 3. Query exact closed-form GQ_ps(k): EVERY (pos, z0, z1) pair for k in {3, 4, 5}, plus all pos for k = 6..16
    for k in range(3, 17):
        b = k - 1
        nb = (k - 1).bit_length()
        cq, pos_w, z0_w, z1_w, q1e_w, q2e_w = build_ps_query(k)
        assert cq.size(q1e_w + q2e_w) == GQ_ps(k), f"GQ mismatch at k={k}"
        if k <= 5:
            for pv in range(k):
                e_star = [1 if j == pv else 0 for j in range(b)]
                pb = bits_of(pv, nb)
                for z0_i in range(1 << b):
                    z0 = bits_of(z0_i, b)
                    for z1_i in range(1 << b):
                        z1 = bits_of(z1_i, b)
                        out = cq.evaluate(pb + z0 + z1, q1e_w + q2e_w)
                        assert out[:b] == [z1[j] ^ e_star[j] for j in range(b)]
                        assert out[b:] == [z0[j] ^ e_star[j] for j in range(b)]
                        checked += 1
        else:
            for pv in range(k):
                e_star = [1 if j == pv else 0 for j in range(b)]
                z0 = [rng.randint(0, 1) for _ in range(b)]
                z1 = [rng.randint(0, 1) for _ in range(b)]
                out = cq.evaluate(bits_of(pv, nb) + z0 + z1, q1e_w + q2e_w)
                assert out[:b] == [z1[j] ^ e_star[j] for j in range(b)]
                assert out[b:] == [z0[j] ^ e_star[j] for j in range(b)]
                checked += 1

    # 4. Reconstruct exact closed-form GR_ps and end-to-end two-server PIR simulation!
    # 4a. k = 1 (Half-DB base case) with p_rec = 4 (w_rec = 16)
    c1, idx1, data1, out1 = build_reconstruct_p1(4)
    assert c1.size([out1]) == GR_ps(1, 4)
    db1 = [rng.randint(0, 1) for _ in range(32)]
    for i in range(32):
        assert c1.evaluate(bits_of(i, 5) + db1, [out1])[0] == db1[i]
        checked += 1

    # 4b. k in {3, 4, 5} with p_rec = 4 (w_rec = 16)
    for k in (3, 4, 5):
        b = k - 1
        nb = (k - 1).bit_length()
        w_rec = 16
        cr, ctrl_w, data_w, out_r = build_ps_reconstruct(k, 4)
        assert cr.size([out_r]) == GR_ps(k, 4)
        cq, _, _, _, q1e_w, q2e_w = build_ps_query(k)
        ca, _, addr_w = build_answer_even_addr(k)
        ce = Circuit(); Xe = [ce.input() for _ in range(k)]; oe = build_prep_even_1bit(ce, Xe)
        co = Circuit(); Xo = [co.input() for _ in range(k)]; oo = build_prep_odd_1bit(co, Xo)

        # Build random DB: 2 halves x k blocks x w_rec bits
        db = [[[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(k)] for _ in range(2)]
        # Preprocess bit-by-bit via circuits
        S1_h0 = [[0] * w_rec for _ in range(1 << b)]
        S1_h1 = [[0] * w_rec for _ in range((1 << b) - 1)]
        S2_h0 = [[0] * w_rec for _ in range((1 << b) - 1)]
        S2_h1 = [[0] * w_rec for _ in range(1 << b)]
        for cp in range(w_rec):
            v0_o = co.evaluate([db[0][j][cp] for j in range(k)], oo)
            v0_e = ce.evaluate([db[0][j][cp] for j in range(k)], oe)
            v1_e = ce.evaluate([db[1][j][cp] for j in range(k)], oe)
            v1_o = co.evaluate([db[1][j][cp] for j in range(k)], oo)
            for u in range(1 << b):
                S1_h0[u][cp] = v0_o[u]
                S2_h1[u][cp] = v1_o[u]
            for u in range((1 << b) - 1):
                S1_h1[u][cp] = v1_e[u]
                S2_h0[u][cp] = v0_e[u]

        for pos in range(k):
            for h in (0, 1):
                z0 = [rng.randint(0, 1) for _ in range(b)]
                z1 = [rng.randint(0, 1) for _ in range(b)]
                q_out = cq.evaluate(bits_of(pos, nb) + z0 + z1, q1e_w + q2e_w)
                q1e, q2e = q_out[:b], q_out[b:]
                u1o = sum(bit << j for j, bit in enumerate(z0))
                u2o = sum(bit << j for j, bit in enumerate(z1))
                u1e = sum(bit << j for j, bit in enumerate(ca.evaluate(q1e, addr_w)))
                u2e = sum(bit << j for j, bit in enumerate(ca.evaluate(q2e, addr_w)))
                a10, a11 = S1_h0[u1o], S1_h1[u1e]
                a20, a21 = S2_h0[u2e], S2_h1[u2o]
                for cp in range(w_rec):
                    got = cr.evaluate([h] + bits_of(cp, 4) + q1e + q2e + a10 + a11 + a20 + a21, [out_r])[0]
                    assert got == db[h][pos][cp], f"E2E mismatch k={k},pos={pos},h={h},cp={cp}"
                    checked += 1

    return {"mode": "small_case_test", "passed": True, "checked": checked}


# --- Antipodal-Folded DROP-p0 tests ---
SMALL_D = [5, 7, 9, 11]




# ----------------------------------------------------------------------------- Native points and direct sums
ZO_PARAMS = [(35, 21), (32, 19), (34, 17), (32, 17), (30, 15)]


def zo_point(m, D, w=W):
    assert D >= 5 and D % 2 == 1 and D + 2 <= m <= 2 * D
    k, r = m - D, (D - 1) // 2
    B = V(m - 1, r)
    ga = GA_zo(m, D)
    server = dict(
        S=V(m, k) * w,
        R=B,
        B=B,
        U=w * B,
        GA=ga,
        GP=w * Z_zo(m, D),
        Cq=m,
        Ca=w * B,
    )
    return dict(
        family="fd-table",
        variant="zo-drop-p0-4KiB",
        params=dict(m=m, D=D, w=w),
        source_stated=True,
        n0=w * comb(m, D),
        servers=[dict(server), dict(server)],
        GQ=Q_zo(m, D),
        GR=G_beta_zo_drop_p0(m, D) + w * (4 * B - 1) + 3 * (w - 1),
        kc="perfect",
        kp="perfect",
    )


def _sel_cost(pt, copies):
    if copies == 1:
        return pt["GR"]
    ca1 = pt["servers"][0]["Ca"]
    ca2 = pt["servers"][1]["Ca"]
    opt1 = pt["GR"] + ref_M(copies, ca1) + ref_M(copies, ca2)
    opt2 = copies * pt["GR"] + ref_M(copies, 1)
    return opt1 if opt1 < opt2 else opt2


def ps_mix_point(a3, a1, w=W):
    """Direct sum a3 * P3 + a1 * P1 (Theorem C, via rules.md §5.3 canonical D, E, M)."""
    assert a3 >= 1 and a1 >= 1
    p3 = ps_point(3, w=w)
    p1 = ps_point(1, w=w)
    n_tot = a3 * p3["n0"] + a1 * p1["n0"]
    s3 = p3["servers"][0]
    s1 = p1["servers"][0]
    server = dict(
        S=a3 * s3["S"] + a1 * s1["S"],
        R=a3 * s3["R"] + a1 * s1["R"],
        B=a3 * s3["B"] + a1 * s1["B"],
        U=a3 * s3["U"] + a1 * s1["U"],
        GA=a3 * s3["GA"] + a1 * s1["GA"],
        GP=a3 * s3["GP"] + a1 * s1["GP"],
        Cq=s3["Cq"] + s1["Cq"],
        Ca=a3 * s3["Ca"] + a1 * s1["Ca"],
    )
    gq = p3["GQ"] + p1["GQ"] + ref_D(n_tot, p3["n0"]) + ref_E(n_tot, a3 * p3["n0"]) + ref_D(n_tot, p1["n0"])
    gr = _sel_cost(p3, a3) + _sel_cost(p1, a1) + 3
    return dict(
        family="parity-split",
        variant="parity-split-mix-4KiB",
        params=dict(a3=a3, a1=a1, w=w),
        source_stated=True,
        n0=n_tot,
        servers=[dict(server), dict(server)],
        GQ=gq,
        GR=gr,
        kc="perfect",
        kp="perfect",
    )


def zo_small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 1. Exact Z_zo preprocessing on (7,5), (8,5), (9,5), (10,5), (9,7)
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (9, 7)]:
        c, in_wires, outs = build_zo_preprocess_1bit(m, D)
        assert c.size(outs) == Z_zo(m, D), f"Z_zo mismatch at ({m},{D})"
        inp = [rng.randint(0, 1) for _ in in_wires]
        ev = c.evaluate(inp, outs)
        x_map = {y: val for (y, _), val in zip(in_wires, inp)}
        full_mask = (1 << m) - 1
        for y in range(1 << m):
            if y.bit_count() >= D:
                want = 0
                for sy, xv in x_map.items():
                    if (sy & y) == sy:
                        want ^= xv
                assert ev[rank_lsb_reference(y ^ full_mask, m, m - D)] == want
                checked += 1

    # 2. Exact GA_zo == build_zo_answer (DIFF == 0, dead == 0) + functional check!
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (9, 7), (10, 7), (11, 7)]:
        k, r = m - D, (D - 1) // 2
        c, q_w, addrs_by_E, flat_outs = build_zo_answer(m, D)
        got = c.size(flat_outs)
        want = GA_zo(m, D)
        assert got == want, f"GA_zo({m},{D}): got={got} want={want}"
        assert len(c.nodes) - m == got, f"Dead gates in build_zo_answer({m},{D})"
        if m <= 9:
            nbits = (V(m, k) - 1).bit_length()
            full_mask = (1 << m) - 1
            for q_int in range(1 << m):
                vals = c.evaluate(bits_of(q_int, m), flat_outs)
                for ie, (E_mask, _) in enumerate(addrs_by_E.items()):
                    rk = sum(vals[ie * nbits + b] << b for b in range(nbits))
                    assert 0 <= rk < V(m, k)
                    vE = drop_p0_shift_y(q_int, E_mask, m, D) ^ full_mask
                    if vE.bit_count() <= k:
                        assert rk == rank_lsb_reference(vE, m, k)
                    checked += 1

    # 3. Exact G_beta_zo_drop_p0 + build_zo_reconstruct on 7 small cases
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (9, 7), (10, 7), (11, 7)]:
        r = (D - 1) // 2
        B = V(m - 1, r)
        cb = Circuit()
        q1_w = [cb.input() for _ in range(m)]
        vp_w = [cb.input() for _ in range(m)]
        q2_w = [cb.input() for _ in range(m)]
        b1, b2 = add_zo_drop_p0_betas_both(cb, q1_w, vp_w, q2_w, m, D)
        assert cb.size(b1 + b2) == G_beta_zo_drop_p0(m, D)
        assert len(cb.nodes) - 3 * m == G_beta_zo_drop_p0(m, D)
        w_rec = 4
        cr, _, _, _, _, _, _, out_r = build_zo_reconstruct(m, D, w_rec)
        assert cr.size([out_r]) == G_beta_zo_drop_p0(m, D) + w_rec * (4 * B - 1) + 3 * (w_rec - 1)
        checked += 1

    # 4. Exact Query build_zo_query == Q_zo(m, D) on small cases AND all target ZO_PARAMS!
    for m, D in [(7, 5), (8, 5), (9, 5), (10, 5), (9, 7), (10, 7), (11, 7)] + ZO_PARAMS:
        Dp = m - D
        cq, s_w, q1_w, vp_lits, q2_w = build_zo_query(m, D)
        assert cq.size(q2_w) == Q_zo(m, D)
        n_tot = comb(m, Dp)
        sample_s = range(n_tot) if n_tot <= 256 else [rng.randrange(n_tot) for _ in range(64)]
        for s_int in sample_s:
            q1_int = rng.randrange(1 << m)
            out_q2 = cq.evaluate(bits_of(s_int, len(s_w)) + bits_of(q1_int, m), q2_w)
            vp_ref = unrank_reference(s_int, m, Dp)
            want_q2 = [((q1_int >> j) & 1) ^ (1 ^ vp_ref[j]) for j in range(m)]
            assert out_q2 == want_q2
            checked += 1

    # 5. End-to-end two-server ZO-DROP-p0 PIR simulation with w_rec = 4 on (7, 5), (8, 5), (9, 5), (9, 7)!
    for m, D in [(7, 5), (8, 5), (9, 5), (9, 7)]:
        k, r = m - D, (D - 1) // 2
        w_rec = 4
        subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]
        E_masks = [sum(1 << e for e in E) for E in subsets]
        cp, in_wires, p_outs = build_zo_preprocess_1bit(m, D)
        ca, _, addrs_by_E, _ = build_zo_answer(m, D)
        cq, s_w, _, _, q2_w = build_zo_query(m, D)
        cr, _, _, _, _, _, _, out_r = build_zo_reconstruct(m, D, w_rec)
        # Random DB of comb(m, D) blocks x w_rec bits
        n_blk = comb(m, D)
        db = [[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(n_blk)]
        # Map mask y (|y|=D) -> index in db (same order as in_wires)
        mask_to_db = {y: db[idx] for idx, (y, _) in enumerate(in_wires)}
        # Preprocess bit-by-bit into ranked table of size V(m, k) x w_rec
        T_zo = [[0] * w_rec for _ in range(V(m, k))]
        for bit_c in range(w_rec):
            col = cp.evaluate([db[idx][bit_c] for idx in range(n_blk)], p_outs)
            for rk_i, val in enumerate(col):
                T_zo[rk_i][bit_c] = val
        # Simulate 32 random (s_idx, c_idx, q1) queries end-to-end through Query -> Answer -> Reconstruct!
        flat_E_outs = [w for em in E_masks for w in addrs_by_E[em]]
        nbits = (V(m, k) - 1).bit_length()
        for _ in range(32):
            s_idx = rng.randrange(n_blk)
            c_idx = rng.randrange(w_rec)
            q1_int = rng.randrange(1 << m)
            vp_bits = unrank_reference(s_idx, m, k)
            v_mask = sum((1 ^ vp_bits[j]) << j for j in range(m))
            q2_bits = cq.evaluate(bits_of(s_idx, len(s_w)) + bits_of(q1_int, m), q2_w)
            q2_int = sum(b << j for j, b in enumerate(q2_bits))
            ans1_bits = ca.evaluate(bits_of(q1_int, m), flat_E_outs)
            ans2_bits = ca.evaluate(bits_of(q2_int, m), flat_E_outs)
            a1_flat, a2_flat = [], []
            for ie in range(len(E_masks)):
                rk1 = sum(ans1_bits[ie * nbits + b] << b for b in range(nbits))
                rk2 = sum(ans2_bits[ie * nbits + b] << b for b in range(nbits))
                a1_flat.extend(T_zo[rk1])
                a2_flat.extend(T_zo[rk2])
            rec_in = bits_of(q1_int, m) + vp_bits + q2_bits + bits_of(c_idx, 2) + a1_flat + a2_flat
            got_bit = cr.evaluate(rec_in, [out_r])[0]
            assert got_bit == mask_to_db[v_mask][c_idx]
            checked += 1

    # 6. Verify PS_mix reference D, E, M circuit exactness on small example (a3=2, a1=3, w_rec=16)
    p3_s = ps_point(3, w=16)
    p1_s = ps_point(1, w=16)
    n_mix = 2 * p3_s["n0"] + 3 * p1_s["n0"]
    l_mix = index_width(n_mix)
    cd = Circuit(); xd = [cd.input() for _ in range(l_mix)]; qd, rd = divmod_constant(cd, xd, p3_s["n0"])
    assert cd.size(qd + rd) == ref_D(n_mix, p3_s["n0"])
    ce = Circuit(); xe = [ce.input() for _ in range(l_mix)]
    oe, ge = add_constant(ce, xe, (1 << l_mix) - (2 * p3_s["n0"]), l_mix)
    assert ce.size(oe + [ge]) == ref_E(n_mix, 2 * p3_s["n0"])
    for idx_i in range(n_mix):
        qv = from_bits(cd.evaluate(bits_of(idx_i, l_mix), qd))
        rv = from_bits(cd.evaluate(bits_of(idx_i, l_mix), rd))
        assert qv == idx_i // p3_s["n0"] and rv == idx_i % p3_s["n0"]
        ge_v = ce.evaluate(bits_of(idx_i, l_mix), [ge])[0]
        diff_v = from_bits(ce.evaluate(bits_of(idx_i, l_mix), oe))
        assert ge_v == (1 if idx_i >= 2 * p3_s["n0"] else 0)
        if ge_v:
            assert diff_v == idx_i - 2 * p3_s["n0"]
        checked += 1
    return checked


def native_points(grid_sizes=None, cap=None, w=W):
    pts = [zo_point(m, D, w=w) for (m, D) in ZO_PARAMS]
    pts += [ps_point(k, w=w) for k in K_PARAMS]
    pts.append(ps_mix_point(100796748, 63508963, w=w))
    return pts


def direct_sums(grid_size=None, pts=None):
    if grid_size == 10 ** 14:
        return [
            ("ZO35D21", 1, "PSmix_100796748_63508963", 1),
            ("P3", 161252703, "ZO32D19", 6),
            ("P1", 381469727, "P3", 381469727),
            ("P1", 152587891, "P3", 457763672),
            ("ZO34D17", 1, "ZO30D15", 5),
        ]
    return []


def small_case_test():
    c_ps = ps_small_case_test()
    c_zo = zo_small_case_test()
    return {
        "ok": True,
        "parity_split_checked": c_ps["checked"],
        "zo_drop_p0_checked": c_zo,
        "checked": c_ps["checked"] + c_zo,
        "note": "Exact Z_zo, GA_zo (DIFF=0, dead=0 on 7 cases), G_beta_zo_drop_p0, build_zo_query (all targets + 7 small cases), end-to-end 2-server PIR on (7,5),(8,5),(9,5),(9,7), PS_mix D/E/M, and full parity-split-4KiB verified.",
    }


def _pt_id(p):
    if p["variant"] == "zo-drop-p0-4KiB":
        return f"ZO{p['params']['m']}D{p['params']['D']}"
    if p["variant"] == "parity-split-mix-4KiB":
        return f"PSmix_{p['params']['a3']}_{p['params']['a1']}"
    return f"P{p['params']['k']}"


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        print(json.dumps(small_case_test()))
    elif mode == "size":
        k_exp = int(req["k"])
        n = 10 ** k_exp
        pts = native_points([n])
        for p in pts:
            p["id"] = _pt_id(p)
        print(json.dumps({"size": n, "points": pts, "direct_sums": direct_sums(n, pts)}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
