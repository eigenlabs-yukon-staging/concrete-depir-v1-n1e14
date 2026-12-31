"""Cost script: Zero-address-gate 2D-tile Four-Russians block-triangular degree-3 two-server PIR (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Combines block-triangular homogeneous degree-3
multilinear PIR (K >= 8 chunks of L = 2^t variables, M = 2^d independent copies, n0 = M * C(K, 3) * L^3)
with 2D-tile Four-Russians pair-contraction precomputation in a gap-free hierarchical power-of-two layout
(Regions HH, HL/LH, LL) so every server read address is pure bit-concatenation (0 address gates!).
At n = 10^14, headline point K34t11d1b7q278 (K=34, L=2048, M=2, b=7, q1=278, q0=17, m_blk=4) achieves:
    W = 12,798,138,638,336  (12.80T: 39.26x lower W than on-the-fly BT3 502.4T!)
    S = 98,887,632,502,652,928  (988.88n <= 1000n)
    C = 208,896  (Cq = 69,632, Ca = 139,264)
    L = 629,177  (GQ = 211,384, GR = 417,793)
    P = 190,712,607,819,300,864  (joint 3D-tile shared 1D-axis preprocessing, 0 duplicate gates!)
    W*C = 2.673e18 (31.95x lower than BT3 8.541e19!),  W*L = 8.052e18 (32.77x lower than BT3 2.639e20!).

Parameters: integers K >= 8, t >= 1 (L = 2^t), d >= 0 (M = 2^d), b >= 2, q1 >= 1, q0 >= 0
            (with q0 = 0 when b = 2) satisfying q1*b + q0*(b - 1) = L and (K - 2)*L*M = m_blk * w
            with m_blk = 2^s (s >= 0, w = 32768).
    T1 = q1 + q0,  E1 = q1*2^b + q0*2^(b - 1),  E1_nz = q1*(2^b - 1) + q0*(2^(b - 1) - 1),  m = K*L
    n0 = M * C(K, 3) * L^3
    per server (both identical):
      S  = 3 * C(K, 3) * L * M * E1^2
      R  = B = C(K, 2) * T1^2 * m_blk
      U  = w * R = 3 * C(K, 3) * L * M * T1^2
      GA = U - M * m = K * L * M * (C(K - 1, 2) * T1^2 - 1)
      GP = 3 * C(K, 3) * L * M * E1_nz * (E1_nz - L)
      Cq = m,   Ca = M * m
    client:
      GQ = U3(K) + (4*K - 9)*t + K*(3*L - 2)
      GR = 3 * M * m + 2 * M - 3
    errors: perfect correctness, perfect privacy.
"""
from itertools import combinations
from math import comb
import json
import random
import sys

W = 32768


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
    def XOR(self, a, b): return self.gate(0b0110, a, b)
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


# ----------------------------------------------------------------------------- coin-free 3-subset unranking (K >= 8)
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


def build_unrank_with_roles(c, s_wires, K, D=3, _trace_out=None, _branch_counts=None):
    """Coin-free structural colex 3-subset unranking (K >= 8, D = 3; no Rule 5b since K - 3 >= 5).
    Returns (member_lits, b2_lits, b3_lits, lgate)."""
    assert K >= 8 and D == 3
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

    T = {D: ONE_L}
    bus_iv = {D: [(0, comb(K, D) - 1)]}
    pending_shifts = {D: frozenset()}
    s = [(w, 0) for w in s_wires]
    member_lits = [ZERO_L] * K
    b2_lits = [ZERO_L] * K
    b3_lits = [ZERO_L] * K

    for p in range(K - 1, -1, -1):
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
        if 2 in incs: b2_lits[p] = incs[2]
        if 3 in incs: b3_lits[p] = incs[3]
        inc_any = ZERO_L
        for inc in incs.values():
            inc_any = lgate(0b1110, inc_any, inc, allow_neg_out=True)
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
            inc_above = incs.get(t + 1, ZERO_L)
            if t in incs:
                stay = lgate(0b0100, stay, incs[t], allow_neg_out=True)
            newT[t] = lgate(0b1110, stay, inc_above, allow_neg_out=True)
            if newT[t] != ZERO_L:
                iv_list, pend_t = [], set()
                if t in bus_iv and comb(p, t) > 0:
                    const_s, cap_s = comb(p, t), comb(p + 1, t)
                    w_s_t = max(1, (cap_s - 1).bit_length()) if cap_s > 1 else 0
                    iv_list.extend(split_blocks_c(
                        bus_iv[t], w_s_t,
                        lambda off, lo, hi, cs=const_s: [(off + lo, off + min(hi, cs - 1))] if lo <= cs - 1 else [],
                    ))
                if (t + 1) in bus_iv and (t + 1) in incs:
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
    return member_lits, b2_lits, b3_lits, lgate


def build_unrank3_circuit(K):
    """Coin-free procedure-defined 3-subset unranking circuit with role outputs (§4.3)."""
    c = Circuit()
    rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
    v_blk, b2, b3, _ = build_unrank_with_roles(c, rk, K, 3)
    outs_lits = list(v_blk) + list(b2[1:K - 2]) + list(b3[2:K - 1])
    outs = [w for w, _ in outs_lits]
    return c, rk, v_blk, b2, b3, outs_lits, outs


_U3 = {}


def U3(K):
    """Exact procedure-defined gate count of coin-free build_unrank3_circuit(K) (§4.3)."""
    if K not in _U3:
        c, _, _, _, _, _, outs = build_unrank3_circuit(K)
        _U3[K] = c.size(outs)
    return _U3[K]


# ----------------------------------------------------------------------------- Query, Preprocess, Answer, Reconstruct
def build_query(K, t):
    """Full Query circuit (§4.3) for K >= 8, t >= 1 (L = 2^t, m = K * L).
    Exact gate count: U3(K) + (4*K - 9)*t + K*(3*L - 2)."""
    L = 1 << t
    m = K * L
    c = Circuit()
    u1 = [c.input() for _ in range(t)]
    u2 = [c.input() for _ in range(t)]
    u3 = [c.input() for _ in range(t)]
    rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
    z = [c.input() for _ in range(m)]

    v_blk, b2, b3, lgate = build_unrank_with_roles(c, rk, K, 3)
    u1L, u2L, u3L = [(w, 0) for w in u1], [(w, 0) for w in u2], [(w, 0) for w in u3]
    u12 = [lgate(0b0110, u1L[j], u2L[j]) for j in range(t)]
    u13 = [lgate(0b0110, u1L[j], u3L[j]) for j in range(t)]
    u23 = [lgate(0b0110, u2L[j], u3L[j]) for j in range(t)]

    v_wires = []
    for p in range(K):
        if p == 0:
            sel = u1L
        elif p == 1:
            sel = [lgate(0b0110, u1L[j], lgate(0b1000, b2[p], u12[j])) for j in range(t)]
        elif p == K - 2:
            sel = [lgate(0b0110, u2L[j], lgate(0b1000, b3[p], u23[j])) for j in range(t)]
        elif p == K - 1:
            sel = u3L
        else:
            sel = [
                lgate(0b0110,
                      lgate(0b0110, u1L[j], lgate(0b1000, b2[p], u12[j])),
                      lgate(0b1000, b3[p], u13[j]))
                for j in range(t)
            ]
        cur = [v_blk[p]]
        for bit in range(t):
            is_last = (bit == t - 1)
            cur = (
                [lgate(0b0100, w, sel[bit], allow_neg_out=not is_last) for w in cur]
                + [lgate(0b1000, w, sel[bit], allow_neg_out=not is_last) for w in cur]
            )
        for w_id, neg in cur:
            assert neg == 0
            v_wires.append(w_id)

    q2 = [c.XOR(zj, vj) for zj, vj in zip(z, v_wires)]
    return c, u1 + u2 + u3 + rk, z, v_wires, q2


def build_3d_tile_preprocess(ba, bb, bc):
    """Joint 3D-tile shared-axis preprocessing circuit for one (ba, bb, bc) sub-tensor (§4.1).
    Computes all three 2D pair-contraction tables P_ab[u, v, r], P_ac[u, q, w], P_bc[p, v, w]
    simultaneously, sharing all 1D axis subset-XOR tables R1, R2, R3 across pairs with zero duplicate gates.
    Exact gate count: da*bb*bc + ba*db*bc + ba*bb*dc + da*db*bc + da*bb*dc + ba*db*dc
                      where dx = 2^bx - 1 - bx."""
    c = Circuit()
    A = [[[c.input() for _ in range(bc)] for _ in range(bb)] for _ in range(ba)]
    # 1D axis subset-XOR tables (each computed ONCE and shared across both consuming pairs!)
    R1 = [[[ZERO] * bc for _ in range(bb)] for _ in range(1 << ba)]
    for q in range(bb):
        for r in range(bc):
            for u in range(1, 1 << ba):
                lsb = (u & -u).bit_length() - 1
                prev = u ^ (1 << lsb)
                R1[u][q][r] = A[lsb][q][r] if prev == 0 else c.XOR(R1[prev][q][r], A[lsb][q][r])
    R2 = [[[ZERO] * bc for _ in range(1 << bb)] for _ in range(ba)]
    for p in range(ba):
        for r in range(bc):
            for v in range(1, 1 << bb):
                lsb = (v & -v).bit_length() - 1
                prev = v ^ (1 << lsb)
                R2[p][v][r] = A[p][lsb][r] if prev == 0 else c.XOR(R2[p][prev][r], A[p][lsb][r])
    R3 = [[[ZERO] * (1 << bc) for _ in range(bb)] for _ in range(ba)]
    for p in range(ba):
        for q in range(bb):
            for w in range(1, 1 << bc):
                lsb = (w & -w).bit_length() - 1
                prev = w ^ (1 << lsb)
                R3[p][q][w] = A[p][q][lsb] if prev == 0 else c.XOR(R3[p][q][prev], A[p][q][lsb])

    # Pair (a, b) -> target c: P_ab[u][v][r]
    P_ab = [[[ZERO] * bc for _ in range(1 << bb)] for _ in range(1 << ba)]
    for r in range(bc):
        for u in range(1, 1 << ba):
            u_single = (u & (u - 1)) == 0
            p0 = (u & -u).bit_length() - 1
            for v in range(1, 1 << bb):
                if u_single:
                    P_ab[u][v][r] = R2[p0][v][r]
                elif (v & (v - 1)) == 0:
                    q0 = (v & -v).bit_length() - 1
                    P_ab[u][v][r] = R1[u][q0][r]
                else:
                    q0 = (v & -v).bit_length() - 1
                    P_ab[u][v][r] = c.XOR(P_ab[u][v ^ (1 << q0)][r], R1[u][q0][r])

    # Pair (a, c) -> target b: P_ac[u][q][w]
    P_ac = [[[ZERO] * (1 << bc) for _ in range(bb)] for _ in range(1 << ba)]
    for q in range(bb):
        for u in range(1, 1 << ba):
            u_single = (u & (u - 1)) == 0
            p0 = (u & -u).bit_length() - 1
            for w in range(1, 1 << bc):
                if u_single:
                    P_ac[u][q][w] = R3[p0][q][w]
                elif (w & (w - 1)) == 0:
                    r0 = (w & -w).bit_length() - 1
                    P_ac[u][q][w] = R1[u][q][r0]
                else:
                    r0 = (w & -w).bit_length() - 1
                    P_ac[u][q][w] = c.XOR(P_ac[u][q][w ^ (1 << r0)], R1[u][q][r0])

    # Pair (b, c) -> target a: P_bc[p][v][w]
    P_bc = [[[ZERO] * (1 << bc) for _ in range(1 << bb)] for _ in range(ba)]
    for p in range(ba):
        for v in range(1, 1 << bb):
            v_single = (v & (v - 1)) == 0
            q0 = (v & -v).bit_length() - 1
            for w in range(1, 1 << bc):
                if v_single:
                    P_bc[p][v][w] = R3[p][q0][w]
                elif (w & (w - 1)) == 0:
                    r0 = (w & -w).bit_length() - 1
                    P_bc[p][v][w] = R2[p][v][r0]
                else:
                    r0 = (w & -w).bit_length() - 1
                    P_bc[p][v][w] = c.XOR(P_bc[p][v][w ^ (1 << r0)], R2[p][v][r0])

    flat_in = [A[p][q][r] for p in range(ba) for q in range(bb) for r in range(bc)]
    flat_out = (
        [P_ab[u][v][r] for u in range(1 << ba) for v in range(1 << bb) for r in range(bc)]
        + [P_ac[u][q][w] for u in range(1 << ba) for q in range(bb) for w in range(1 << bc)]
        + [P_bc[p][v][w] for p in range(ba) for v in range(1 << bb) for w in range(1 << bc)]
    )
    return c, flat_in, (P_ab, P_ac, P_bc), flat_out


def tile_groups(L, b, q1, q0):
    """Partition [L] into q1 groups of size b followed by q0 groups of size b - 1."""
    assert q1 >= 1 and q0 >= 0 and (b >= 3 or q0 == 0) and q1 * b + q0 * (b - 1) == L
    groups = []
    off = 0
    for _ in range(q1):
        groups.append((off, b))
        off += b
    for _ in range(q0):
        groups.append((off, b - 1))
        off += b - 1
    assert off == L
    return groups


def hierarchical_tile_layout(K, L, b, q1, q0, m_blk):
    """Gap-free hierarchical power-of-two block layout across Regions HH, HL/LH, LL (§4.1 & §4.2).
    Returns (tile_base_blocks, total_blocks), where every tile's base is a multiple of 2^(ba + bb) * m_blk."""
    assert m_blk >= 1 and (m_blk & (m_blk - 1)) == 0
    groups = tile_groups(L, b, q1, q0)
    T1 = len(groups)
    pairs = list(combinations(range(K), 2))
    regions = {2 * b: [], 2 * b - 1: [], 2 * b - 2: []}
    for a, b_ch in pairs:
        for ga in range(T1):
            for gb in range(T1):
                sz = groups[ga][1] + groups[gb][1]
                regions[sz].append((a, b_ch, ga, gb))
    tile_base = {}
    cur = 0
    for sz in (2 * b, 2 * b - 1, 2 * b - 2):
        stride = (1 << sz) * m_blk
        for key in regions[sz]:
            assert cur % stride == 0
            tile_base[key] = cur
            cur += stride
    return tile_base, cur


def build_reconstruct(m, M):
    """Full Reconstruction circuit (§4.4) for m = K * L variables and M = 2^d copies.
    Exact gate count: 3 * M * m + 2 * M - 3."""
    assert M >= 1 and (M & (M - 1)) == 0
    d = (M - 1).bit_length()
    c = Circuit()
    v_w = [c.input() for _ in range(m)]
    cp_w = [c.input() for _ in range(d)]
    a1 = [[c.input() for _ in range(m)] for _ in range(M)]
    a2 = [[c.input() for _ in range(m)] for _ in range(M)]
    accs = []
    for cp in range(M):
        acc = ZERO
        for p in range(m):
            acc = c.XOR(acc, c.AND(v_w[p], c.XOR(a1[cp][p], a2[cp][p])))
        accs.append(acc)
    items = list(accs)
    for lvl in range(d):
        items = [c.MUX(cp_w[lvl], items[2 * j], items[2 * j + 1]) for j in range(len(items) // 2)]
    return c, v_w, cp_w, a1, a2, items[0]


# ----------------------------------------------------------------------------- Native points
# Each entry: (K, t, d, b, q1, q0) where L = 2^t, M = 2^d, (K - 2)*L*M = m_blk * W with m_blk = 2^s
PARAMS = [
    (34, 11, 1, 2, 1024, 0),    # S =  12.3n, W = 154.21T, C = 208,896, L = 629,177
    (34, 11, 1, 3,  682, 1),    # S =  21.9n, W =  68.60T, C = 208,896, L = 629,177
    (34, 11, 1, 4,  512, 0),    # S =  49.3n, W =  38.55T, C = 208,896, L = 629,177
    (34, 11, 1, 5,  408, 2),    # S = 126.0n, W =  24.72T, C = 208,896, L = 629,177
    (34, 11, 1, 6,  338, 4),    # S = 348.2n, W =  17.20T, C = 208,896, L = 629,177
    (34, 11, 1, 7,  110, 213),  # S = 564.7n, W =  15.34T, C = 208,896, L = 629,177
    (34, 11, 1, 7,  200, 108),  # S = 777.2n, W =  13.95T, C = 208,896, L = 629,177
    (34, 11, 1, 7,  278, 17),   # Headline: S = 988.9n <= 1000n, W = 12.80T, W*C = 2.673e18 (31.9x!), W*L = 8.052e18 (32.8x!)
]


def point(K, t, d, b, q1, q0, w=W):
    L = 1 << t
    M = 1 << d
    if K < 8 or t < 1 or d < 0 or b < 2 or q1 < 1 or q0 < 0 or (b == 2 and q0 != 0):
        raise ValueError("invalid parameters")
    if q1 * b + q0 * (b - 1) != L:
        raise ValueError("requires q1*b + q0*(b - 1) == 2^t")
    p_bits = (K - 2) * L * M
    if p_bits % w != 0:
        raise ValueError("requires (K - 2) * L * M divisible by w")
    m_blk = p_bits // w
    if m_blk < 1 or (m_blk & (m_blk - 1)) != 0:
        raise ValueError("requires m_blk = (K - 2) * L * M / w to be a power of two")

    T1 = q1 + q0
    E1 = q1 * (1 << b) + q0 * (1 << (b - 1))
    E1_nz = q1 * ((1 << b) - 1) + q0 * ((1 << (b - 1)) - 1)
    m = K * L
    n0 = M * comb(K, 3) * (L ** 3)

    S = 3 * comb(K, 3) * L * M * (E1 ** 2)
    R = comb(K, 2) * (T1 ** 2) * m_blk
    U = w * R
    assert U == 3 * comb(K, 3) * L * M * (T1 ** 2)
    GA = U - M * m
    assert GA == K * L * M * (comb(K - 1, 2) * (T1 ** 2) - 1)
    GP = 3 * comb(K, 3) * L * M * E1_nz * (E1_nz - L)
    Cq = m
    Ca = M * m
    GQ = U3(K) + (4 * K - 9) * t + K * (3 * L - 2)
    GR = 3 * M * m + 2 * M - 3

    server = dict(S=S, R=R, B=R, U=U, GA=GA, GP=GP, Cq=Cq, Ca=Ca)
    return dict(
        family="fr2d-bt3",
        variant="fr2d-bt3-4KiB",
        params=dict(K=K, t=t, d=d, b=b, q1=q1, q0=q0, m_blk=m_blk),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(*p, w=w) for p in PARAMS]


def direct_sums(grid_size=None, pts=None):
    return []


# ----------------------------------------------------------------------------- Small-case verification
SMALL_K = [8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 34]


def unrank3_reference(rk, K):
    out = []
    t = 3
    for p in range(K - 1, -1, -1):
        if t == 0: break
        c_pt = comb(p, t)
        if rk >= c_pt:
            out.append(p); rk -= c_pt; t -= 1
    assert t == 0 and rk == 0 and len(out) == 3
    return tuple(reversed(out))  # (b1, b2, b3) with b1 < b2 < b3


def check_unrank3_invariants(K):
    c = Circuit()
    width = max(1, (comb(K, 3) - 1).bit_length())
    rk_w = [c.input() for _ in range(width)]
    trace = []
    v_blk, b2, b3, _ = build_unrank_with_roles(c, rk_w, K, 3, _trace_out=trace)
    total = comb(K, 3)
    checked = 0
    for rk in range(total):
        val = {ZERO: 0, ONE: 1}
        for idx, bv in zip(rk_w, bits_of(rk, width)):
            val[idx] = bv
        for i, node in enumerate(c.nodes):
            if node[0] == "g": val[i] = (node[1] >> (2 * val[node[2]] + val[node[3]])) & 1
            elif node[0] == "not": val[i] = 1 - val[node[1]]
        lval = lambda lit: val[lit[0]] ^ lit[1]
        t_star, s_star = 3, rk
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
        b1_r, b2_r, b3_r = unrank3_reference(rk, K)
        assert [lval(lit) for lit in v_blk] == [1 if p in (b1_r, b2_r, b3_r) else 0 for p in range(K)]
        for p in range(1, K - 2):
            assert lval(b2[p]) == (1 if p == b2_r else 0)
        for p in range(2, K - 1):
            assert lval(b3[p]) == (1 if p == b3_r else 0)
    return checked


def branch_coverage_report():
    small_hits, param_hits = {}, {}
    for K in SMALL_K:
        c = Circuit()
        rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
        build_unrank_with_roles(c, rk, K, 3, _branch_counts=small_hits)
    for K in sorted({p[0] for p in PARAMS}):
        c = Circuit()
        rk = [c.input() for _ in range(max(1, (comb(K, 3) - 1).bit_length()))]
        build_unrank_with_roles(c, rk, K, 3, _branch_counts=param_hits)
    missing = sorted(set(param_hits) - set(small_hits))
    return {"branches_covered": len(missing) == 0, "missing_branches": missing,
            "small_branch_count": len(small_hits), "param_branch_count": len(param_hits)}


def simulate_end_to_end(K, t, d, b, q1, q0, w_small, n_queries=64):
    """Exact end-to-end FR2D-BT3 PIR simulation verifying hierarchical power-of-2 layout,
    0-address-gate server reads, preprocessing, query, and reconstruction."""
    L = 1 << t
    M = 1 << d
    m = K * L
    p_bits = (K - 2) * L * M
    assert p_bits % w_small == 0
    m_blk = p_bits // w_small
    assert (m_blk & (m_blk - 1)) == 0
    groups = tile_groups(L, b, q1, q0)
    T1 = len(groups)
    tile_base, total_blocks = hierarchical_tile_layout(K, L, b, q1, q0, m_blk)
    E1 = q1 * (1 << b) + q0 * (1 << (b - 1))
    assert total_blocks == comb(K, 2) * (E1 ** 2) * m_blk

    rng = random.Random(20261231 + K * 100 + L * 10 + M)
    triples = list(combinations(range(K), 3))
    # Random database A[cp][(a, b, c)][ua][ub][uc]
    A = [
        {tr: [[[rng.randint(0, 1) for _ in range(L)] for _ in range(L)] for _ in range(L)] for tr in triples}
        for _ in range(M)
    ]

    # Build server memory DS[blk][bit] via joint 3D-tile shared-axis preprocessing (0 duplicate gates!)
    DS = [[0] * w_small for _ in range(total_blocks)]
    gp_counted = 0
    pairs = list(combinations(range(K), 2))
    others_idx = {(a, b_ch): {c_ch: idx for idx, c_ch in enumerate(c_x for c_x in range(K) if c_x != a and c_x != b_ch)}
                  for a, b_ch in pairs}
    for cp in range(M):
        for a, b_ch, c_ch in triples:
            T_abc = A[cp][(a, b_ch, c_ch)]
            oi_ab = others_idx[(a, b_ch)][c_ch]
            oi_ac = others_idx[(a, c_ch)][b_ch]
            oi_bc = others_idx[(b_ch, c_ch)][a]
            for ga, (off_a, ba) in enumerate(groups):
                for gb, (off_b, bb) in enumerate(groups):
                    for gc, (off_c, bc) in enumerate(groups):
                        # 1D axis subset-XOR tables computed ONCE and shared across both consuming pairs
                        R1 = [[[0] * bc for _ in range(bb)] for _ in range(1 << ba)]
                        for q in range(bb):
                            for r in range(bc):
                                for u in range(1, 1 << ba):
                                    lsb = (u & -u).bit_length() - 1
                                    prev = u ^ (1 << lsb)
                                    if prev == 0:
                                        R1[u][q][r] = T_abc[off_a + lsb][off_b + q][off_c + r]
                                    else:
                                        R1[u][q][r] = R1[prev][q][r] ^ T_abc[off_a + lsb][off_b + q][off_c + r]
                                        gp_counted += 1
                        R2 = [[[0] * bc for _ in range(1 << bb)] for _ in range(ba)]
                        for p in range(ba):
                            for r in range(bc):
                                for v in range(1, 1 << bb):
                                    lsb = (v & -v).bit_length() - 1
                                    prev = v ^ (1 << lsb)
                                    if prev == 0:
                                        R2[p][v][r] = T_abc[off_a + p][off_b + lsb][off_c + r]
                                    else:
                                        R2[p][v][r] = R2[p][prev][r] ^ T_abc[off_a + p][off_b + lsb][off_c + r]
                                        gp_counted += 1
                        R3 = [[[0] * (1 << bc) for _ in range(bb)] for _ in range(ba)]
                        for p in range(ba):
                            for q in range(bb):
                                for w in range(1, 1 << bc):
                                    lsb = (w & -w).bit_length() - 1
                                    prev = w ^ (1 << lsb)
                                    if prev == 0:
                                        R3[p][q][w] = T_abc[off_a + p][off_b + q][off_c + lsb]
                                    else:
                                        R3[p][q][w] = R3[p][q][prev] ^ T_abc[off_a + p][off_b + q][off_c + lsb]
                                        gp_counted += 1

                        # Pair (a, b_ch) -> target c_ch
                        base_ab = tile_base[(a, b_ch, ga, gb)]
                        for r in range(bc):
                            out_idx = (oi_ab * L + off_c + r) * M + cp
                            blk_r, bit_r = out_idx // w_small, out_idx % w_small
                            P_ab = [[0] * (1 << bb) for _ in range(1 << ba)]
                            for u in range(1, 1 << ba):
                                u_s = (u & (u - 1)) == 0
                                p_bit = (u & -u).bit_length() - 1
                                for v in range(1, 1 << bb):
                                    if u_s:
                                        val = R2[p_bit][v][r]
                                    elif (v & (v - 1)) == 0:
                                        q_bit = (v & -v).bit_length() - 1
                                        val = R1[u][q_bit][r]
                                    else:
                                        q_bit = (v & -v).bit_length() - 1
                                        val = P_ab[u][v ^ (1 << q_bit)] ^ R1[u][q_bit][r]
                                        gp_counted += 1
                                    P_ab[u][v] = val
                                    DS[base_ab + (((u << bb) | v) * m_blk) + blk_r][bit_r] = val

                        # Pair (a, c_ch) -> target b_ch
                        base_ac = tile_base[(a, c_ch, ga, gc)]
                        for q in range(bb):
                            out_idx = (oi_ac * L + off_b + q) * M + cp
                            blk_r, bit_r = out_idx // w_small, out_idx % w_small
                            P_ac = [[0] * (1 << bc) for _ in range(1 << ba)]
                            for u in range(1, 1 << ba):
                                u_s = (u & (u - 1)) == 0
                                p_bit = (u & -u).bit_length() - 1
                                for w in range(1, 1 << bc):
                                    if u_s:
                                        val = R3[p_bit][q][w]
                                    elif (w & (w - 1)) == 0:
                                        r_bit = (w & -w).bit_length() - 1
                                        val = R1[u][q][r_bit]
                                    else:
                                        r_bit = (w & -w).bit_length() - 1
                                        val = P_ac[u][w ^ (1 << r_bit)] ^ R1[u][q][r_bit]
                                        gp_counted += 1
                                    P_ac[u][w] = val
                                    DS[base_ac + (((u << bc) | w) * m_blk) + blk_r][bit_r] = val

                        # Pair (b_ch, c_ch) -> target a
                        base_bc = tile_base[(b_ch, c_ch, gb, gc)]
                        for p in range(ba):
                            out_idx = (oi_bc * L + off_a + p) * M + cp
                            blk_r, bit_r = out_idx // w_small, out_idx % w_small
                            P_bc = [[0] * (1 << bc) for _ in range(1 << bb)]
                            for v in range(1, 1 << bb):
                                v_s = (v & (v - 1)) == 0
                                q_bit = (v & -v).bit_length() - 1
                                for w in range(1, 1 << bc):
                                    if v_s:
                                        val = R3[p][q_bit][w]
                                    elif (w & (w - 1)) == 0:
                                        r_bit = (w & -w).bit_length() - 1
                                        val = R2[p][v][r_bit]
                                    else:
                                        r_bit = (w & -w).bit_length() - 1
                                        val = P_bc[v][w ^ (1 << r_bit)] ^ R2[p][v][r_bit]
                                        gp_counted += 1
                                    P_bc[v][w] = val
                                    DS[base_bc + (((v << bc) | w) * m_blk) + blk_r][bit_r] = val

    E1_nz = q1 * ((1 << b) - 1) + q0 * ((1 << (b - 1)) - 1)
    assert gp_counted == 3 * comb(K, 3) * L * M * E1_nz * (E1_nz - L)

    # Build Query and Reconstruct circuits and confirm exact gate counts
    cq, idx_w, z_w, v_w, q2_w = build_query(K, t)
    assert cq.size(v_w + q2_w) == U3(K) + (4 * K - 9) * t + K * (3 * L - 2)
    cr, rv_w, rcp_w, ra1_w, ra2_w, rout = build_reconstruct(m, M)
    assert cr.size([rout]) == 3 * M * m + 2 * M - 3

    def run_server(q_bits):
        # Zero-address-gate pure bit-concatenation reads!
        out_acc = [[0] * m for _ in range(M)]
        seen_blks = set()
        xor_count = 0
        first_written = [[False] * m for _ in range(M)]
        s_shift = (m_blk - 1).bit_length()
        for a, b_ch in pairs:
            others = [c_ch for c_ch in range(K) if c_ch != a and c_ch != b_ch]
            for ga, (off_a, ba) in enumerate(groups):
                u_val = sum(q_bits[a * L + off_a + p] << p for p in range(ba))
                for gb, (off_b, bb) in enumerate(groups):
                    v_val = sum(q_bits[b_ch * L + off_b + q] << q for q in range(bb))
                    base_blk = tile_base[(a, b_ch, ga, gb)]
                    # Pure bit-concatenation (base_blk is multiple of 2^(ba + bb + s_shift))!
                    entry_shift = ((u_val << bb) | v_val) << s_shift
                    assert (base_blk & (((1 << (ba + bb + s_shift)) - 1))) == 0
                    for blk_r in range(m_blk):
                        blk_addr = base_blk | entry_shift | blk_r
                        assert blk_addr == base_blk + ((u_val << bb) | v_val) * m_blk + blk_r
                        seen_blks.add(blk_addr)
                        block_bits = DS[blk_addr]
                        for bit_r in range(w_small):
                            out_idx = blk_r * w_small + bit_r
                            cp = out_idx % M
                            tmp = out_idx // M
                            rc = tmp % L
                            c_ch = others[tmp // L]
                            pos = c_ch * L + rc
                            if not first_written[cp][pos]:
                                out_acc[cp][pos] = block_bits[bit_r]
                                first_written[cp][pos] = True
                            else:
                                out_acc[cp][pos] ^= block_bits[bit_r]
                                xor_count += 1
        assert len(seen_blks) == comb(K, 2) * (T1 ** 2) * m_blk
        assert xor_count == K * L * M * (comb(K - 1, 2) * (T1 ** 2) - 1)
        return out_acc

    # Run random end-to-end PIR queries
    rk_width = max(1, (comb(K, 3) - 1).bit_length())
    for _ in range(n_queries):
        rk_val = rng.randrange(comb(K, 3))
        u1_v, u2_v, u3_v = rng.randrange(L), rng.randrange(L), rng.randrange(L)
        cp_v = rng.randrange(M)
        z_bits = [rng.randint(0, 1) for _ in range(m)]
        q_in = bits_of(u1_v, t) + bits_of(u2_v, t) + bits_of(u3_v, t) + bits_of(rk_val, rk_width) + z_bits
        q_out = cq.evaluate(q_in, v_w + q2_w)
        v_bits, q2_bits = q_out[:m], q_out[m:]
        a1_out = run_server(z_bits)
        a2_out = run_server(q2_bits)
        r_in = v_bits + bits_of(cp_v, d) + [b_x for cp in range(M) for b_x in a1_out[cp]] + [b_x for cp in range(M) for b_x in a2_out[cp]]
        got = cr.evaluate(r_in, [rout])[0]
        tr = unrank3_reference(rk_val, K)
        want = A[cp_v][tr][u1_v][u2_v][u3_v]
        assert got == want
    return n_queries


def small_case_test():
    checked = 0
    CHUNK = 4096
    # 1. Exhaustive EVERY-INPUT verification of coin-free build_unrank3_circuit(K) across ALL SMALL_K
    #    (INCLUDING the actual headline K = 34 on 100% of all 5,984 valid ranks!)
    for K in SMALL_K:
        cu, rk_w, v_blk, b2, b3, outs_lits, outs = build_unrank3_circuit(K)
        assert cu.size(outs) == U3(K)
        width = len(rk_w)
        total = comb(K, 3)
        for base in range(0, total, CHUNK):
            cnt = min(CHUNK, total - base)
            rk_masks = [0] * width
            want = [0] * len(outs_lits)
            for idx in range(cnt):
                rk = base + idx; bit = 1 << idx
                for j in range(width):
                    if (rk >> j) & 1: rk_masks[j] |= bit
                b1_r, b2_r, b3_r = unrank3_reference(rk, K)
                for p in range(K):
                    if p in (b1_r, b2_r, b3_r): want[p] |= bit
                for idx_2, p in enumerate(range(1, K - 2)):
                    if p == b2_r: want[K + idx_2] |= bit
                for idx_3, p in enumerate(range(2, K - 1)):
                    if p == b3_r: want[K + (K - 3) + idx_3] |= bit
            got = cu.evaluate_bitvec(rk_masks, cnt, outs)
            all1 = (1 << cnt) - 1
            for o_i, (_, neg) in enumerate(outs_lits):
                g = (all1 ^ got[o_i]) if neg else got[o_i]
                assert g == want[o_i]
            checked += cnt

    # 2. Strict invariants (I1)-(I3) on K in {8, 12, 16, 34} + 100% branch coverage
    for K in (8, 12, 16, 34):
        checked += check_unrank3_invariants(K)
    bc = branch_coverage_report()
    assert bc["branches_covered"]

    # 3. Exact joint 3D-tile shared-axis preprocessing circuits for (2,2,2), (3,2,2), (3,3,2), (3,3,3)
    for ba, bb, bc_s in ((2, 2, 2), (3, 2, 2), (3, 3, 2), (3, 3, 3)):
        cp, fin, _, fout = build_3d_tile_preprocess(ba, bb, bc_s)
        da = (1 << ba) - 1 - ba
        db = (1 << bb) - 1 - bb
        dc = (1 << bc_s) - 1 - bc_s
        want_gp = da * bb * bc_s + ba * db * bc_s + ba * bb * dc + da * db * bc_s + da * bb * dc + ba * db * dc
        assert cp.size(fout) == want_gp
        if ba * bb * bc_s <= 8:
            for db_int in range(1 << (ba * bb * bc_s)):
                db_bits = bits_of(db_int, ba * bb * bc_s)
                got = cp.evaluate(db_bits, fout)
                # Verify all 3 output tables
                idx_o = 0
                for u in range(1 << ba):
                    for v in range(1 << bb):
                        for r in range(bc_s):
                            exp = 0
                            for p in range(ba):
                                if (u >> p) & 1:
                                    for q in range(bb):
                                        if (v >> q) & 1:
                                            exp ^= db_bits[(p * bb + q) * bc_s + r]
                            assert got[idx_o] == exp; idx_o += 1
                for u in range(1 << ba):
                    for q in range(bb):
                        for w in range(1 << bc_s):
                            exp = 0
                            for p in range(ba):
                                if (u >> p) & 1:
                                    for r in range(bc_s):
                                        if (w >> r) & 1:
                                            exp ^= db_bits[(p * bb + q) * bc_s + r]
                            assert got[idx_o] == exp; idx_o += 1
                for p in range(ba):
                    for v in range(1 << bb):
                        for w in range(1 << bc_s):
                            exp = 0
                            for q in range(bb):
                                if (v >> q) & 1:
                                    for r in range(bc_s):
                                        if (w >> r) & 1:
                                            exp ^= db_bits[(p * bb + q) * bc_s + r]
                            assert got[idx_o] == exp; idx_o += 1
                checked += 1

    # 4. Exact Query gate count check on headline (K=34, t=11) + small cases
    cq34, _, _, v34, q2_34 = build_query(34, 11)
    assert cq34.size(v34 + q2_34) == U3(34) + (4 * 34 - 9) * 11 + 34 * (3 * 2048 - 2)
    checked += 1

    # 5. End-to-end FR2D-BT3 simulations covering ALL three regions (HH, HL/LH, LL), M=1 and M=2, m_blk=1 and m_blk=2!
    checked += simulate_end_to_end(K=8, t=2, d=0, b=2, q1=2, q0=0, w_small=24, n_queries=48)
    checked += simulate_end_to_end(K=8, t=3, d=1, b=3, q1=2, q0=1, w_small=48, n_queries=48)

    return {
        "mode": "small_case_test",
        "passed": True,
        "checked": checked,
        "branches_covered": bc["branches_covered"],
        "branch_coverage": bc,
    }


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for pt in native_points():
            s = pt["servers"][0]
            Wv = W * s["R"] + s["GA"]
            C = s["Cq"] + s["Ca"]
            Lv = pt["GQ"] + pt["GR"]
            P = s["S"] + s["GP"]
            print(pt["params"], f"n0={pt['n0']}", f"W={Wv}", f"S={s['S']}", f"C={C}", f"L={Lv}", f"P={P}")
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
            p = pt["params"]
            s1, s2 = pt["servers"][0], pt["servers"][1]
            out.append({
                "id": f"K{p['K']}t{p['t']}d{p['d']}b{p['b']}q{p['q1']}",
                "n0": str(pt["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(pt["GQ"]),
                "gr": str(pt["GR"]),
                "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
                "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
            })
        print(json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out, "direct_sums": []}))
    else:
        raise ValueError(f"unknown mode: {mode!r}")


if __name__ == "__main__":
    _yukon_entrypoint()
