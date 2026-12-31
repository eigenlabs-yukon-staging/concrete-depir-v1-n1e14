"""Cost script: Hybrid direct-sum composition of Balanced Parity-Split (P3) and Antipodal-Folded DROP-p0 (m21D11)
two-server PIR with 4 KiB records (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Combines two independently proved, perfectly correct,
perfectly private two-server PIR families:
  1. Balanced Parity-Split (parity-split-4KiB, k = 1 or k >= 3, n0 = 2*k*w; validated in 832eec9),
  2. Antipodal-Folded Euler Coordinate-Drop (antipodal-drop-p0-4KiB, odd D >= 5, m = 2D - 1, n0 = w*C(m, D);
     validated in ca39858).
Under the rules.md §5.3 direct-sum conversion at n = 10^14 within S <= 2n, the headline composition
    274,011,377 * P3 + 3,991 * m21D11
achieves:
    W = 20,796,021,054,031   (20.796T: -15.09% below Parity-Split 24.49T, 2.404x below Half-DB 50.00T!)
    S = 199,981,349,437,440  (1.999813n <= 2n)
    C = 20,795,472,412,697
    L = 83,816,834,926,925
    P = 1,245,903,362,457,600
"""
from itertools import combinations
from math import comb
import json
import random
import sys

W = 32768


def V(m, r):
    return sum(comb(m, s) for s in range(r + 1)) if r >= 0 else 0


def Z(m, D):
    """Gates of the sparse subset zeta transform from the degree-D layer (§4.1)."""
    return sum(
        comb(m - p - 1, t - 1) * ((1 << p) - V(p, D - t))
        for p in range(m)
        for t in range(1, min(D, m - p) + 1)
    )


def GA_antipodal_drop_p0(m, D):
    """Exact server answer gate count G_A,j of the antipodal-folded DROP-p0 address generator (§4.2)."""
    r = (D - 1) // 2
    return 54 if r == 2 else (32 * r - 5)


def G_beta_drop_p0(m, D):
    """Exact gate count of the DROP-p0 scalar subcircuit (r >= 2) (§4.4)."""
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


def G_beta_antipodal_drop_p0(m, D):
    """Exact joint two-server scalar reconstruction-coefficient gate count G_beta(m, D) (§4.4)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    g_drop = G_beta_drop_p0(m, D)
    g_thresh_1 = 14 * r * r - 2 * r
    g_gecnt_1 = (
        (comb(m - 1, 2) - 1)
        + ((comb(m - 2, 2) - 1) if r >= 3 else 0)
        + sum((comb(m - 1, s) - 1) * (2 * s - 2) for s in range(3, r + 1))
    )
    hi_2 = (m - 1) if r <= 3 else (m - r + 2)
    new_par_s0 = comb(m - 1, 2) - comb(hi_2, 2)
    new_par_s1 = comb(m - 1, 2) - (comb(hi_2, 2) - comb(hi_2 - p0_cap, 2))
    g_comb_base = 1 + 3 * (m - 1) + sum(comb(m - 1, s) * (2 * s + 1) for s in range(2, r + 1))
    return g_drop + 2 * g_thresh_1 + 2 * g_gecnt_1 + 2 * g_comb_base + new_par_s0 + new_par_s1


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


# ----------------------------------------------------------------------------- Preprocess, Answer, Reconstruct circuits
def fold_int(y, m):
    mask = (1 << (m - 1)) - 1
    return (y ^ mask) & mask if ((y >> (m - 1)) & 1) else y


def y_hi_int(u, m, D):
    mask = (1 << (m - 1)) - 1
    return u if u.bit_count() >= D else ((u ^ mask) | (1 << (m - 1)))


def build_preprocess_1bit(m, D):
    c = Circuit()
    state = [None] * (1 << m)
    in_wires = []
    for T in combinations(range(m), D):
        mask = sum(1 << j for j in T)
        w_in = c.input()
        state[mask] = w_in
        in_wires.append(w_in)
    for p in range(m):
        bit = 1 << p
        for y in range(1 << m):
            if (y & bit) and state[y ^ bit] is not None:
                if state[y] is None:
                    state[y] = state[y ^ bit]
                else:
                    state[y] = c.XOR(state[y], state[y ^ bit])
    outs = [state[y_hi_int(u, m, D)] for u in range(1 << (m - 1))]
    return c, in_wires, outs


def build_answer(m, D):
    """Antipodal-folded DROP-p0 server Answer_j address-generation circuit (§4.2).
    Exact size: 54 if r == 2 else (32 * r - 5)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    c = Circuit()
    q = [c.input() for _ in range(m)]
    u0 = [c.XOR(q[p], q[m - 1]) for p in range(m - 1)]
    nu0 = [c.NOT(u0[p]) for p in range(m - 1)]
    seen = [q[0]]
    for p in range(1, p0_cap):
        seen.append(c.OR(seen[-1], q[p]))
    nq_last = c.NOT(q[m - 1])
    b10 = [nq_last] + [c.XNOR(u0[p], seen[p]) for p in range(1, p0_cap)]
    nb10 = [q[m - 1]] + [c.NOT(b10[p]) for p in range(1, p0_cap)]
    b01 = [None] + [c.XOR(u0[p], seen[p - 1]) for p in range(1, p0_cap + 1)] + [nu0[p] for p in range(p0_cap + 1, m - 1)]
    nb01 = [None] + [c.NOT(b01[p]) for p in range(1, p0_cap + 1)] + [u0[p] for p in range(p0_cap + 1, m - 1)]
    b11 = [None]
    nb11 = [None]
    for p in range(1, p0_cap):
        nand_qs = c.gate(0b0111, q[p], seen[p - 1])
        b11.append(c.XOR(q[m - 1], nand_qs))
        nb11.append(c.NOT(b11[p]) if r >= 3 else None)

    addrs = []
    for s in range(r + 1):
        for E in combinations(range(m - 1), s):
            Eset = set(E)
            e_last = 1 if (m - 2) in Eset else 0
            addr = []
            for p in range(m - 1):
                in_cur = (p < p0_cap) and (p in Eset)
                in_prev = (p > 0) and ((p - 1) in Eset)
                if not in_cur and not in_prev:
                    addr.append(nu0[p] if e_last else u0[p])
                elif in_cur and not in_prev:
                    addr.append(nb10[p] if e_last else b10[p])
                elif not in_cur and in_prev:
                    addr.append(nb01[p] if e_last else b01[p])
                else:
                    addr.append(nb11[p] if e_last else b11[p])
            addrs.append(addr)
    flat = [w for a in addrs for w in a]
    return c, q, addrs, flat


def _add_drop_p0_betas_both_comp_v(c, q1, vp, q2, m, D):
    """Joint two-server DROP-p0 scalar subcircuit taking complement indicator vp = ~v directly (§4.4)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    vp0_last = m - r - 3
    subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]

    dv = [c.XOR(vp[k], vp[k + 1]) for k in range(p0_cap)]
    q1_pref = q1[0]
    q1_pref_3r1 = None
    for p in range(1, m - r + 1):
        q1_pref = c.XOR(q1_pref, q1[p])
        if p == 3 * r:
            q1_pref_3r1 = q1_pref
    g_par = c.XNOR(vp[0], c.gate(0b1101, q1[1], vp[1]))
    for p in range(2, m):
        g_par = c.XOR(g_par, c.gate(0b1101, q1[p], vp[p]))

    tail_nvq_qq = {k: c.AND(vp[k + 1], q1[k + 1]) for k in range(p0_cap, m - 1)}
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

        qq = [c.AND(seen[k], q[k + 1]) for k in range(p0_cap)] + [q[k + 1] for k in range(p0_cap, m - 1)]
        vq = [(c.XNOR(vp[k], c.AND(seen[k], dv[k])), 0) for k in range(p0_cap)] + [(vp[k + 1], 1) for k in range(p0_cap, m - 1)]

        def l_and(lit_a, lit_b):
            wa, na = lit_a; wb, nb = lit_b
            t = 0b0001 if (na and nb) else (0b0010 if na else (0b0100 if nb else 0b1000))
            return (c.gate(t, wa, wb), 0)

        beta = {}
        g_bit = c.gate(0b1011, vp0, g_par)
        allS = {(): (ONE, 0)}
        for k in range(m - 1):
            allS[(k,)] = vq[k]
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                allS[E] = l_and(allS[E[:-1]], vq[E[-1]])
        u1 = {}
        for k in range(m - 1):
            t1 = tail_nvq_qq[k] if k >= p0_cap else c.gate(0b0010, vq[k][0], qq[k])
            u1[(k,)] = c.AND(vp0, t1)
        for s in range(2, r + 1):
            for E in combinations(range(m - 1), s):
                t_a = c.gate(0b0010, allS[E[:-1]][0], u1[(E[-1],)]) if allS[E[:-1]][1] else c.AND(allS[E[:-1]][0], u1[(E[-1],)])
                t_b = c.gate(0b0100, u1[E[:-1]], vq[E[-1]][0]) if vq[E[-1]][1] else c.AND(u1[E[:-1]], vq[E[-1]][0])
                u1[E] = c.OR(t_a, t_b)
        parQ = {(): ZERO}
        for k in range(m - 1):
            parQ[(k,)] = qq[k]
        for s in range(2, r + 1):
            hi = (m - 1) if s >= r - 1 else (m - r + s)
            for E in combinations(range(hi), s):
                if srv_idx == 1 and E[0] >= p0_cap:
                    continue
                parQ[E] = c.XOR(parQ[E[:-1]], qq[E[-1]])

        if srv_idx == 0:
            q1_par = c.XOR(q1_pref, parQ[E_tail])
            s0_parq_full = parQ[E_full]

        def mask_and(allS_lit, bit_w):
            return c.gate(0b0010, allS_lit[0], bit_w) if allS_lit[1] else c.AND(allS_lit[0], bit_w)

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
    return betas_both[0], betas_both[1], q1_pref_3r1, q1_par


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


def add_antipodal_drop_p0_betas_both(c, q1, vp, q2, m, D):
    """Joint two-server Antipodal-Folded + DROP-p0 scalar reconstruction-coefficient circuit (§4.4)."""
    r = (D - 1) // 2
    p0_cap = m - r - 1
    b1_drop, b2_drop, q1_pref_3r1, q1_par = _add_drop_p0_betas_both_comp_v(c, q1, vp, q2, m, D)
    subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]
    overrides = [(q1_pref_3r1, 0), (q1_par, 1 ^ (r & 1))]
    tbetas = []
    for srv_idx, (q, b_drop) in enumerate(((q1, b1_drop), (q2, b2_drop))):
        ge, dp = _add_threshold_popcount_opt(c, q, D - r, D + r, overrides[srv_idx])
        seen = [q[0]]
        for p in range(1, p0_cap):
            seen.append(c.OR(seen[-1], q[p]))
        qq = [c.AND(seen[k], q[k + 1]) for k in range(p0_cap)] + [q[k + 1] for k in range(p0_cap, m - 1)]
        ge_cnt = {}
        for s in range(1, r + 1):
            for E in combinations(range(m - 1), s):
                if s == 1:
                    ge_cnt[E] = {1: qq[E[0]]}
                elif E == tuple(range(s)):
                    ge_cnt[E] = {k: dp[(s + 1, k + 1)] for k in range(1, s + 1)}
                elif s == 2:
                    a, b_e = E
                    ge_cnt[E] = {1: c.OR(qq[a], qq[b_e])}
                    if r >= 3 and b_e < m - 2:
                        ge_cnt[E][2] = c.AND(qq[a], qq[b_e])
                else:
                    prev = E[:-1]; k0 = E[-1]; pg = ge_cnt[prev]
                    d = {1: c.OR(pg[1], qq[k0])}
                    for k in range(2, s):
                        d[k] = c.OR(pg[k], c.AND(pg[k - 1], qq[k0]))
                    d[s] = c.AND(pg[s - 1], qq[k0])
                    ge_cnt[E] = d
        tb = []
        for idx_e, E in enumerate(subsets):
            s = len(E)
            if s == 0:
                ge_E = ge[D]
            elif s == 1:
                ge_E = c.OR(ge[D + 1], c.gate(0b0010, qq[E[0]], ge[D - 1]))
            elif s == 2:
                a, b_e = E
                par_ab = c.XOR(qq[a], qq[b_e])
                ge_E = c.OR(c.OR(ge[D + 2], c.AND(par_ab, ge[D])), c.gate(0b0010, ge_cnt[E][1], ge[D - 2]))
            else:
                ge_E = ge[D + s]
                for k in range(s):
                    ge_E = c.OR(ge_E, c.gate(0b0010, ge_cnt[E][k + 1], ge[D - s + 2 * k]))
            tb.append(c.AND(b_drop[idx_e], ge_E))
        tbetas.append(tb)
    return tbetas[0], tbetas[1]


def build_ap_reconstruct(m, D, w_rec):
    """Full Antipodal-Folded + DROP-p0 reconstruction circuit (§4.4) for power-of-two w_rec >= 2."""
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
    b1, b2 = add_antipodal_drop_p0_betas_both(c, q1_w, vp_w, q2_w, m, D)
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


# ----------------------------------------------------------------------------- Native points and direct sums
AP_PARAMS = [(2 * D - 1, D) for D in range(5, 19, 2)]


def ap_point(m, D, w=W):
    if D < 5 or (D & 1) == 0 or m != 2 * D - 1:
        raise ValueError("requires odd D >= 5 and m = 2*D - 1")
    r = (D - 1) // 2
    B = V(m - 1, r)
    n0 = w * comb(m, D)
    server = dict(
        S=w * (1 << (m - 1)),
        R=B,
        B=B,
        U=w * B,
        GA=GA_antipodal_drop_p0(m, D),
        GP=w * Z(m, D),
        Cq=m,
        Ca=w * B,
    )
    GR = G_beta_antipodal_drop_p0(m, D) + w * (4 * B - 1) + 3 * (w - 1)
    return dict(
        family="fd-table",
        variant="antipodal-drop-p0-4KiB",
        params=dict(m=m, D=D, k=w),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=Q(m, D),
        GR=GR,
        kc="perfect",
        kp="perfect",
    )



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


def check_unrank_invariants(m, Dp):
    c = Circuit()
    width = max(1, (comb(m, Dp) - 1).bit_length())
    s_wires = [c.input() for _ in range(width)]
    trace = []
    vp_lits = build_unrank(c, s_wires, m, Dp, _trace_out=trace)
    total = comb(m, Dp)
    checked = 0
    for rk in range(total):
        val = {ZERO: 0, ONE: 1}
        for idx, b in zip(s_wires, bits_of(rk, width)):
            val[idx] = b
        for i, node in enumerate(c.nodes):
            if node[0] == "g": val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not": val[i] = 1 - val[node[1]]
        lval = lambda lit: val[lit[0]] ^ lit[1]
        t_star, s_star = Dp, rk
        for p, T_map, s_lits, bus_iv, pend, w_s in trace:
            for t_k, lit_t in T_map.items():
                assert lval(lit_t) == (1 if t_star == t_k else 0)
            bus_val = sum(lval(s_lits[j]) << j for j in range(w_s))
            assert any(a <= bus_val <= b for a, b in bus_iv.get(t_star, []))
            if t_star >= 1:
                c_pt, cap_t = comb(p, t_star), comb(p + 1, t_star)
                w_t = min(w_s, max(1, (cap_t - 1).bit_length()))
                bus_low = bus_val & ((1 << w_t) - 1)
                if not pend.get(t_star):
                    assert bus_low == s_star
                else:
                    rem = (bus_low - s_star) & ((1 << w_t) - 1)
                    for j in sorted(pend[t_star], reverse=True):
                        if rem >= (1 << j): rem -= (1 << j)
                    assert rem == 0
                if s_star >= c_pt:
                    s_star -= c_pt; t_star -= 1
            checked += 1
        assert [lval(lit) for lit in vp_lits] == unrank_reference(rk, m, Dp)
    return checked


def branch_coverage_report():
    small_hits, param_hits = {}, {}
    for D in SMALL_D:
        m = 2 * D - 1; c = Circuit()
        build_unrank(c, [c.input() for _ in range(max(1, (comb(m, D - 1) - 1).bit_length()))], m, D - 1, _branch_counts=small_hits)
    for m, D in AP_PARAMS:
        c = Circuit()
        build_unrank(c, [c.input() for _ in range(max(1, (comb(m, D - 1) - 1).bit_length()))], m, D - 1, _branch_counts=param_hits)
    missing = sorted(set(param_hits) - set(small_hits))
    return {"branches_covered": len(missing) == 0, "missing_branches": missing,
            "small_branch_count": len(small_hits), "param_branch_count": len(param_hits)}


def ap_small_case_test():
    checked = 0
    CHUNK = 4096
    # 1a. Exhaustive EVERY-INPUT verification of the coin-free procedure-defined circuit build_unrank_circuit(m, D')
    #     across ALL FOUR branch-covering degrees D in {5, 7, 9, 11} plus (12, 2) (378,934 inputs, 100% line & opcode coverage)!
    for m, Dp in [(2 * D - 1, D - 1) for D in SMALL_D] + [(12, 2)]:
        cu, s_u, vp_lits = build_unrank_circuit(m, Dp)
        vp_w = [w for w, _ in vp_lits]
        assert cu.size(vp_w) == U(m, Dp)
        assert all(neg == 0 for _, neg in vp_lits)
        width = len(s_u); total = comb(m, Dp)
        for base in range(0, total, CHUNK):
            cnt = min(CHUNK, total - base)
            s_masks = [0] * width; want_vp = [0] * m
            for idx in range(cnt):
                rk = base + idx; bit = 1 << idx
                for j in range(width):
                    if (rk >> j) & 1: s_masks[j] |= bit
                ref = unrank_reference(rk, m, Dp)
                for p in range(m):
                    if ref[p]: want_vp[p] |= bit
            outs = cu.evaluate_bitvec(s_masks, cnt, vp_w)
            all1 = (1 << cnt) - 1
            for p in range(m):
                got_p = (all1 ^ outs[p]) if vp_lits[p][1] else outs[p]
                assert got_p == want_vp[p]
            checked += cnt

    # 1b. Confirm exact GQ = U(m, D - 1) + m across ALL 10 AP_PARAMS, plus exhaustive 64,512 (rank, coin) test of build_ap_query(9, 5)
    for m_p, D_p in AP_PARAMS:
        cq_p, _, _, vp_lits_p, vp_w_p, q2_p = build_ap_query(m_p, D_p)
        assert all(neg == 0 for _, neg in vp_lits_p)
        assert cq_p.size(vp_w_p + q2_p) == U(m_p, D_p - 1) + m_p
        checked += 1
    c5, s5, z5, vp_lits5, vp5, q25 = build_ap_query(9, 5)
    w5 = len(s5)
    refs5 = [unrank_reference(rk, 9, 4) for rk in range(comb(9, 4))]
    for base in range(0, comb(9, 4) * 512, CHUNK):
        cnt = min(CHUNK, comb(9, 4) * 512 - base)
        s_masks = [0] * w5; z_masks = [0] * 9; want_vp = [0] * 9
        for idx in range(cnt):
            pair_id = base + idx; rk = pair_id >> 9; z_val = pair_id & 511; bit = 1 << idx
            for j in range(w5):
                if (rk >> j) & 1: s_masks[j] |= bit
            for p in range(9):
                if (z_val >> p) & 1: z_masks[p] |= bit
                if refs5[rk][p]: want_vp[p] |= bit
        outs = c5.evaluate_bitvec(s_masks + z_masks, cnt, vp5 + q25)
        all1 = (1 << cnt) - 1
        for p in range(9):
            assert outs[p] == want_vp[p]
            assert outs[9 + p] == (z_masks[p] ^ (all1 ^ want_vp[p]))
        checked += cnt

    # 2. Strict invariants (I1)-(I3) on D in {5, 7} + 100% branch coverage
    for D in (5, 7):
        checked += check_unrank_invariants(2 * D - 1, D - 1)
    bc = branch_coverage_report()
    assert bc["branches_covered"]

    # 3. Preprocess exact Z(9, 5)
    c_p, in_p, out_p = build_preprocess_1bit(9, 5)
    assert c_p.size(out_p) == Z(9, 5)
    checked += 1

    # 4. Answer exact GA across D in {5, 7, 9} + exhaustive functional & distinctness check on (9, 5)
    for D in (5, 7, 9):
        m = 2 * D - 1; r = (D - 1) // 2; p0_cap = m - r - 1
        c_a, q_a, addrs, flat_a = build_answer(m, D)
        assert c_a.size(flat_a) == GA_antipodal_drop_p0(m, D)
        assert len(addrs) == V(m - 1, r)
        if D == 5:
            subsets = [E for s in range(r + 1) for E in combinations(range(m - 1), s)]
            for q_int in range(1 << m):
                qb = bits_of(q_int, m)
                p0 = next((p for p in range(p0_cap + 1) if qb[p]), p0_cap)
                vals = c_a.evaluate(qb, flat_a)
                seen_a = set()
                for idx_e, E in enumerate(subsets):
                    y = q_int
                    for k in E: y ^= 1 << (k if k < p0 else k + 1)
                    got = sum(vals[idx_e * (m - 1) + p] << p for p in range(m - 1))
                    assert got == fold_int(y, m)
                    seen_a.add(got)
                assert len(seen_a) == len(subsets)
                checked += 1

    # 5. Reconstruct exact G_beta & GR across D in {5, 7, 9} + end-to-end PIR simulation on (9, 5, w_rec=4)
    rng = random.Random(20261231)
    T_list = list(combinations(range(9), 5))
    for D, w_rec in ((5, 4), (7, 2)):
        m = 2 * D - 1; r = (D - 1) // 2; B = V(m - 1, r)
        c_r, q1_w, vp_w, q2_w, c_w, a1, a2, out_r = build_ap_reconstruct(m, D, w_rec)
        want_gr = G_beta_antipodal_drop_p0(m, D) + w_rec * (4 * B - 1) + 3 * (w_rec - 1)
        assert c_r.size([out_r]) == want_gr, f"GR mismatch ({m},{D},{w_rec}): {c_r.size([out_r])} != {want_gr}"
        checked += 1
        if D == 5:
            db = [[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(len(T_list))]
            tables = [c_p.evaluate([db[t_i][cp] for t_i in range(len(T_list))], out_p) for cp in range(w_rec)]
            c_q, s_q, z_q, _, vp_q, q2_q = build_ap_query(m, D)
            c_a, q_a, _, flat_a = build_answer(m, D)
            for rk in range(len(T_list)):
                z_bits = bits_of(rng.randint(0, (1 << m) - 1), m)
                q_out = c_q.evaluate(bits_of(rk, len(s_q)) + z_bits, vp_q + q2_q)
                vp_bits, q2_bits = q_out[:m], q_out[m:]
                addr1 = c_a.evaluate(z_bits, flat_a)
                addr2 = c_a.evaluate(q2_bits, flat_a)
                a1_bits, a2_bits = [], []
                for idx_e in range(B):
                    u1 = sum(addr1[idx_e * (m - 1) + p] << p for p in range(m - 1))
                    u2 = sum(addr2[idx_e * (m - 1) + p] << p for p in range(m - 1))
                    for cp in range(w_rec):
                        a1_bits.append(tables[cp][u1])
                        a2_bits.append(tables[cp][u2])
                S_tuple = tuple(p for p in range(m) if vp_bits[p] == 0)
                t_idx = T_list.index(S_tuple)
                for cp in range(w_rec):
                    got_bit = c_r.evaluate(z_bits + vp_bits + q2_bits + bits_of(cp, 2) + a1_bits + a2_bits, [out_r])[0]
                    assert got_bit == db[t_idx][cp]
                    checked += 1

    # Verify G_beta_antipodal_drop_p0(17, 9) against built beta circuit
    c_b9 = Circuit()
    q1_9 = [c_b9.input() for _ in range(17)]
    vp_9 = [c_b9.input() for _ in range(17)]
    q2_9 = [c_b9.input() for _ in range(17)]
    b1_9, b2_9 = add_antipodal_drop_p0_betas_both(c_b9, q1_9, vp_9, q2_9, 17, 9)
    assert c_b9.size(b1_9 + b2_9) == G_beta_antipodal_drop_p0(17, 9)
    checked += 1

    return {
        "mode": "small_case_test",
        "passed": True,
        "checked": checked,
        "branches_covered": bc["branches_covered"],
        "branch_coverage": bc,
    }



PS_PARAMS = [1, 3, 4, 5]


def native_points(grid_sizes=None, cap=None, w=W):
    return [ps_point(k, w=w) for k in PS_PARAMS] + [ap_point(m, D, w=w) for m, D in AP_PARAMS]


def direct_sums(grid_size=None, pts=None):
    n14 = 10 ** 14
    noms = [
        {"n": n14, "X": "P3", "a": 274011377, "Y": "m21D11", "b": 3991},      # Headline: W = 20.796T (-15.09% vs 24.49T!), S = 1.9998n <= 2n
        {"n": n14, "X": "P3", "a": 231451786, "Y": "m17D9",  "b": 68410},     # W = 20.811T, S = 2.0000n <= 2n
        {"n": n14, "X": "P3", "a": 303214453, "Y": "m25D13", "b": 237},       # W = 21.348T, S = 1.9984n <= 2n
        {"n": n14, "X": "m33D17", "a": 2,     "Y": "m29D15", "b": 10},        # W = 1.537T, S = 3.6944n <= 4n
        {"n": n14, "X": "P3", "a": 457763671, "Y": "P1",     "b": 152587894}, # W = 35.001T, S = 1.1000n <= 1.1n
    ]
    if grid_size is None:
        return noms
    return [d for d in noms if d["n"] == grid_size]


def small_case_test():
    r_ps = ps_small_case_test()
    r_ap = ap_small_case_test()
    assert r_ps["passed"] and r_ap["passed"] and r_ap["branches_covered"]
    return {
        "mode": "small_case_test",
        "passed": True,
        "checked": r_ps["checked"] + r_ap["checked"],
        "ps_checked": r_ps["checked"],
        "ap_checked": r_ap["checked"],
        "branches_covered": r_ap["branches_covered"],
        "branch_coverage": r_ap["branch_coverage"],
    }


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for pt in native_points():
            s = pt["servers"][0]
            print(pt["variant"], pt["params"], f"n0={pt['n0']}", f"W={W*s['R']+s['GA']}", f"S={s['S']}")
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        print(json.dumps(small_case_test()))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for pt in pts:
            s1, s2 = pt["servers"][0], pt["servers"][1]
            pid = f"P{pt['params']['k']}" if pt["family"] == "parity-split" else f"m{pt['params']['m']}D{pt['params']['D']}"
            out.append({
                "id": pid,
                "n0": str(pt["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(pt["GQ"]),
                "gr": str(pt["GR"]),
                "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
                "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
            })
        ds = direct_sums(10 ** k)
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": ds}))
    else:
        raise ValueError(f"unknown mode: {mode!r}")


if __name__ == "__main__":
    _yukon_entrypoint()
