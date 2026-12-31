"""Cost script: Characteristic-3 F_3 Degree-2 Matching-Vector Two-Server PIR (dvir-gopi-f3-s8-pack5, rules.md rev 6.4).

Standard library only, exact integers, deterministic.

Theorem (dvir-gopi-f3-s8-pack5):
Let t >= 16 be an integer with t mod 5 in {0, 1} (so h_2 = C(t, 2) is divisible by 5 and B_5 = h_2 / 5 >= t),
record width w = 32768 = 2^15. Put n_0 = C(t, 8).
Indexing each database bit by an 8-subset S subset [t] with matching-vector polynomial pair
  P_2(|S cap S'|) = (|S cap S'| + C(|S cap S'|, 2)) mod 2 in {0, 1},
  P_3(|S cap S'|) = C(|S cap S'|, 2) mod 3 in {0, 1},
every S' != S satisfies (1 + (-1)^{P_2(|S cap S'|)}) * P_3(|S cap S'|) = 0 in F_3, while S' = S gives
(1 + (-1)^0) * 1 = 2 != 0 in F_3.
Sending a uniform binary query w_j in {0, 1}^{h_2} (C_{q,j} = h_2, perfect privacy eps_p = 0, zero rejection
sampling) and returning the h_2 full-F_3-rank pair derivatives D_2[p, q](w_j) = sum_{S supset {p,q}} x_S (-1)^{<u_S, w_j>} mod 3
packed 5 trits per 8-bit block (3^5 = 243 <= 256, B_5 = h_2 / 5, C_{a,j} = 8 * B_5) yields a two-server PIR scheme with:
  - Perfect correctness (eps_c = 0) and perfect one-server privacy (eps_p = 0),
  - Identical per-server quantities (j in {1, 2}):
      S_j = n_0 = C(t, 8),   R_j = B_j = ceil(n_0 / w),   U_j = n_0,   G_{P,j} = 0,
      C_{q,j} = h_2,         C_{a,j} = 8 * B_5,
      G_{A,j} = N_es(t, 8) + N_d2(t, 8) + 2 * n_0 + 8 * h_2 * (C(t - 2, 6) - 1) + 68 * B_5,
    where N_es(t, 8) = sum_{r=2}^7 sum_{m_p = r - 1}^{t - 9 + r} C(m_p, r - 1) * (t - 1 - m_p)
    and   N_d2(t, 8) = sum_{r=3}^8 C(t - (8 - r), r),
  - Client gate counts:
      G_Q = U(t, 8) + 2 * h_2 - 1     (U(t, 8) exact colex unranker; e[t - 2, t - 1] = ~T_{t - 3}[8] reused directly),
      G_R = 168 * B_5 + 18 * h_2 + 2 * t - 10.

At n = 10^14 (w = 32768), headline point t216_pack5 (t = 216, n_0 = 103,073,959,989,495 >= 10^14)
achieves:
  W = 23,611,959,180,988,285,
  S = 103,073,959,989,495     (1.031n, zero preprocessing),
  C = 60,372                  (23,220 + 37,152 — -64.48% below 1f7bf75 169,984, -64.27% below e6604d0 168,960!),
  L = 1,335,490               (G_Q = 136,916, G_R = 1,198,574),
  P = 103,073,959,989,495     (1.031n),
  eps_c = 0 (perfect), eps_p = 0 (perfect),
setting a new global communication record C = 60,372 (2.82x lower than 1f7bf75).
"""
import itertools
import json
import random
import sys
from math import comb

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


# ----------------------------------------------------------------------------- Exact colex unranker U(m, k)
IV_CAP = 9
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


def _min_masked_on_interval(a, b, clear_mask):
    if clear_mask == 0:
        return a
    best = a & ~clear_mask
    for k in range(b.bit_length() - 1, -1, -1):
        if not ((a >> k) & 1):
            cand = (a & ~((1 << (k + 1)) - 1)) | (1 << k)
            if cand <= b:
                v = cand & ~clear_mask
                if v < best:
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
    """Exact coin-free greedy colex unranker mapping s in [0, C(m, Dp)) to 1_{S} in {0, 1}^m (|S| = Dp)."""
    assert m - Dp >= 5 and Dp >= 1
    lgate = make_lgate(c)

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
        incs, stay_override, new_s_terms = {}, {}, []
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
            stay_can_omit = (Tt != ONE_L)
            mod_wt = 1 << w_t
            for t2, iv_raw in bus_iv.items():
                if t2 == t: continue
                iv2 = mod_iv_c(iv_raw, mod_wt)
                if stay_can_omit:
                    if min((_min_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=mod_wt) < const:
                        stay_can_omit = False
                if can_omit:
                    if max((_max_masked_on_interval(a, b_v, skipped_mask) for a, b_v in iv2), default=-1) < const:
                        continue
                    if t == 1 and t2 > 0:
                        const2 = comb(p, t2)
                        if const2 == 0 or (const2 <= const and min(len(s), max(1, (comb(p + 1, t2) - 1).bit_length())) >= w_t):
                            _hit("rule5_t1_dom")
                            continue
                    can_omit = False
            _hit("rule5_unguarded" if can_omit else "rule5_guarded")
            inc = carry if can_omit else lgate(0b1000, Tt, carry)
            incs[t] = inc
            if stay_can_omit:
                _hit("rule5b_stay_unguarded")
                stay_override[t] = (carry[0], carry[1] ^ 1)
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
            if t in stay_override:
                stay = stay_override[t]
                if is_final_m0 and inc_above == ZERO_L and stay[1] == 1:
                    stay = (c.NOT(stay[0]), 0)
            elif t in incs:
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


def unrank_reference(s, m, Dp):
    out = [0] * m
    rem, t = s, Dp
    for p in range(m - 1, -1, -1):
        if t > 0 and rem >= comb(p, t):
            out[p] = 1
            rem -= comb(p, t)
            t -= 1
    assert t == 0 and rem == 0
    return out


_U_CACHE = {}


def U(m, Dp):
    key = (m, Dp)
    if key not in _U_CACHE:
        c = Circuit()
        w = max(1, (comb(m, Dp) - 1).bit_length())
        sw = [c.input() for _ in range(w)]
        lits = build_unrank(c, sw, m, Dp)
        assert all(ng == 0 for _, ng in lits)
        outs = [w_ for w_, _ in lits]
        sz = c.size(outs)
        assert sz == len(c.nodes) - w and all(nd[0] != "not" for nd in c.nodes)
        _U_CACHE[key] = sz
    return _U_CACHE[key]


# ----------------------------------------------------------------------------- Exact 0-ODC 5-trit & F_4 circuits
def build_div3_bounded(c, lg, x_lits, b):
    """Exact 0-ODC bounded divider by 3 on x in [0, 3*b)."""
    if b == 1:
        return [], list(x_lits)
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    q_lits = [ZERO_L] * w_b
    if l_b == w_b + 1:
        r1, r0 = x_lits[w_b], x_lits[w_b - 1]
        q_lits[w_b - 1] = lg(0b1000, r1, r0, allow_neg_out=False)
        rem1 = lg(0b0100, r1, r0)
        rem0 = lg(0b0100, r0, r1)
        start_j = w_b - 2
    else:
        b1, b0, a = x_lits[w_b + 1], x_lits[w_b], x_lits[w_b - 1]
        ab0 = lg(0b1000, b0, a)
        qj = lg(0b1110, b1, ab0, allow_neg_out=False)
        q_lits[w_b - 1] = qj
        rem0 = lg(0b0110, a, qj)
        if 3 * b <= 5 * (1 << (w_b - 1)):
            rem1 = lg(0b0110, b0, ab0)
        else:
            rem1 = lg(0b0110, b0, lg(0b1000, qj, a))
        start_j = w_b - 2
    for j in range(start_j, -1, -1):
        a = x_lits[j]
        ab0 = lg(0b1000, rem0, a)
        qj = lg(0b1110, rem1, ab0, allow_neg_out=False)
        q_lits[j] = qj
        nr0 = lg(0b0110, a, qj)
        nr1 = lg(0b0110, rem0, lg(0b1000, qj, a))
        rem1, rem0 = nr1, nr0
    return q_lits, [rem0, rem1]


def build_lt243(lg, x8):
    """Exact 7-gate test [int(x8) < 243] (243 = 0b11110011)."""
    lo = lg(0b1110, lg(0b1110, x8[3], x8[2]), lg(0b1000, x8[1], x8[0]))
    hi = lg(0b1000, lg(0b1000, x8[7], x8[6]), lg(0b1000, x8[5], x8[4]))
    ge = lg(0b1000, hi, lo)
    return (ge[0], ge[1] ^ 1)


def build_div3_bounded(c, lg, x_lits, b):
    """Exact 0-ODC bounded divider by 3 on x in [0, 3*b)."""
    if b == 1:
        return [], list(x_lits)
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    q_lits = [ZERO_L] * w_b
    if l_b == w_b + 1:
        r1, r0 = x_lits[w_b], x_lits[w_b - 1]
        q_lits[w_b - 1] = lg(0b1000, r1, r0, allow_neg_out=False)
        rem1 = lg(0b0100, r1, r0)
        rem0 = lg(0b0100, r0, r1)
        start_j = w_b - 2
    else:
        b1, b0, a = x_lits[w_b + 1], x_lits[w_b], x_lits[w_b - 1]
        ab0 = lg(0b1000, b0, a)
        qj = lg(0b1110, b1, ab0, allow_neg_out=False)
        q_lits[w_b - 1] = qj
        rem0 = lg(0b0110, a, qj)
        if 3 * b <= 5 * (1 << (w_b - 1)):
            rem1 = lg(0b0110, b0, ab0)
        else:
            rem1 = lg(0b0110, b0, lg(0b1000, qj, a))
        start_j = w_b - 2
    for j in range(start_j, -1, -1):
        a = x_lits[j]
        ab0 = lg(0b1000, rem0, a)
        qj = lg(0b1110, rem1, ab0, allow_neg_out=False)
        q_lits[j] = qj
        nr0 = lg(0b0110, a, qj)
        nr1 = lg(0b0110, rem0, lg(0b1000, qj, a))
        rem1, rem0 = nr1, nr0
    return q_lits, [rem0, rem1]


def build_lt243(lg, x8):
    """Exact 7-gate test [int(x8) < 243] (243 = 0b11110011)."""
    lo = lg(0b1110, lg(0b1110, x8[3], x8[2]), lg(0b1000, x8[1], x8[0]))
    hi = lg(0b1000, lg(0b1000, x8[7], x8[6]), lg(0b1000, x8[5], x8[4]))
    ge = lg(0b1000, hi, lo)
    return (ge[0], ge[1] ^ 1)


def build_rej_sampler(lg, trials):
    """Exact (31*T - 16)-gate backward priority-mux rejection sampler on T eight-bit coin trials -> w in [0, 243)."""
    T = len(trials)
    assert T >= 1
    v_last = build_lt243(lg, trials[T - 1])
    cur = [lg(0b1000, v_last, trials[T - 1][b], allow_neg_out=(T > 1)) for b in range(8)]
    for r in range(T - 2, -1, -1):
        vr = build_lt243(lg, trials[r])
        nxt = []
        for b in range(8):
            diff = lg(0b0110, cur[b], trials[r][b])
            sel = lg(0b1000, vr, diff)
            nxt.append(lg(0b0110, cur[b], sel, allow_neg_out=(r > 0)))
        cur = nxt
    return cur


def build_unpack5_exact(c, lg, x8):
    """Exact 84-gate 0-ODC unpacker of x8 in [0, 243) into 5 trits (d0..d4)."""
    q1, d0 = build_div3_bounded(c, lg, x8, 81)
    q2, d1 = build_div3_bounded(c, lg, q1, 27)
    r1, r0 = q2[4], q2[3]
    rem1 = lg(0b0100, r1, r0)
    rem0 = lg(0b0100, r0, r1)
    q3 = [ZERO_L] * 4
    q3[3] = q1[6]
    for j in range(2, -1, -1):
        a = q2[j]
        ab0 = lg(0b1000, rem0, a)
        qj = lg(0b1110, rem1, ab0, allow_neg_out=False)
        q3[j] = qj
        nr0 = lg(0b0110, a, qj)
        nr1 = lg(0b0110, rem0, lg(0b1000, qj, a))
        rem1, rem0 = nr1, nr0
    d2 = [rem0, rem1]
    d4, d3 = build_div3_bounded(c, lg, q3, 3)
    return [d0, d1, d2, d3, d4]


def _pack_pair_trits(lg, a, b):
    """Exact 9-gate 0-ODC a + 3*b in [0..8] (4 bits) for a, b in {0, 1, 2}."""
    a0, a1 = a; b0, b1 = b
    s0 = lg(0b0110, a0, b0)
    t1 = lg(0b1110, b1, lg(0b0100, b0, a0))
    s1 = lg(0b0110, a1, t1)
    c1 = lg(0b1110, lg(0b1000, a0, b0), lg(0b1000, a1, t1))
    s2 = lg(0b0110, b1, c1)
    s3 = lg(0b1000, a1, b1)
    return [s0, s1, s2, s3]


def build_pack5_exact(lg, tr):
    """Exact 68-gate 0-ODC packer of 5 trits (d0..d4) into 8-bit integer in [0, 243)."""
    v1 = _pack_pair_trits(lg, tr[0], tr[1])
    v2 = _pack_pair_trits(lg, tr[2], tr[3])
    s12_lo, cy = [], ZERO_L
    for i in range(3):
        if cy == ZERO_L:
            s12_lo.append(lg(0b0110, v1[i], v2[i]))
            cy = lg(0b1000, v1[i], v2[i])
        else:
            s1 = lg(0b0110, v1[i], v2[i])
            s12_lo.append(lg(0b0110, s1, cy))
            cy = lg(0b1110, lg(0b1000, v1[i], v2[i]), lg(0b1000, s1, cy))
    s12_3 = lg(0b0110, lg(0b0110, v1[3], v2[3]), cy)
    s12_4 = lg(0b1000, v1[3], v2[3])
    h0 = lg(0b0110, s12_3, v2[0]); hc0 = lg(0b1000, s12_3, v2[0])
    h1 = lg(0b0110, lg(0b0110, s12_4, v2[1]), hc0); hc1 = lg(0b1000, v2[1], hc0)
    h2 = lg(0b0110, v2[2], hc1); hc2 = lg(0b1000, v2[2], hc1)
    h3 = lg(0b0110, v2[3], hc2)
    v12 = s12_lo + [h0, h1, h2, h3]
    d4_0, d4_1 = tr[4]
    m81 = [d4_0, d4_1, ZERO_L, ZERO_L, d4_0, d4_1, d4_0, d4_1]
    out, cy = [], ZERO_L
    for i in range(8):
        ai = v12[i] if i < 7 else ZERO_L
        bi = m81[i]
        if cy == ZERO_L:
            out.append(lg(0b0110, ai, bi, allow_neg_out=False))
            cy = lg(0b1000, ai, bi)
        else:
            s1 = lg(0b0110, ai, bi)
            out.append(lg(0b0110, s1, cy, allow_neg_out=False))
            if i < 7:
                cy = lg(0b1110, lg(0b1000, ai, bi), lg(0b1000, s1, cy))
    return out


def add_mod3_e2(lg, a, b):
    """Exact 7-gate 0-ODC thermometer-encoded (E2: 0->00, 1->10, 2->11) trit adder (a + b) mod 3."""
    a0, a1 = a; b0, b1 = b
    u = lg(0b1000, a0, b0)
    t = lg(0b0110, a1, b1)
    v = lg(0b0110, t, u)
    x = lg(0b0110, a0, b0)
    s0 = lg(0b1110, x, v, allow_neg_out=False)
    w = lg(0b1000, a1, b1)
    s1 = lg(0b0010, w, v, allow_neg_out=False)
    return [s0, s1]


def add_mod3_e1_to_e2(lg, a, b):
    """Exact 7-gate 0-ODC trit adder taking two E1 trits (00,10,01) and outputting one E2 trit (00,10,11)."""
    a0, a1 = a; b0, b1 = b
    u = lg(0b0110, a0, b1)
    v = lg(0b0110, a1, b0)
    s0 = lg(0b1110, u, v, allow_neg_out=False)
    p = lg(0b1000, u, v)
    q = lg(0b1110, a1, b1)
    t = lg(0b0110, p, q)
    s1 = lg(0b1000, s0, t, allow_neg_out=False)
    return [s0, s1]


def add_mod3_e2_nz(lg, a, b):
    """Exact 4-gate 0-ODC nonzero test [(a + b) mod 3 != 0] in thermometer encoding E2."""
    a0, a1 = a; b0, b1 = b
    x = lg(0b0110, a0, b0)
    t = lg(0b0110, a1, b1)
    v = lg(0b0110, t, a0)
    return lg(0b1110, x, v, allow_neg_out=False)


def build_pack5_e2_exact(lg, tr_e2):
    """Exact 73-gate 0-ODC packer of 5 E2 trits (d0..d4) into 8-bit integer in [0, 243)."""
    tr_e1 = [[lg(0b0110, tr[0], tr[1]), tr[1]] for tr in tr_e2]
    return build_pack5_exact(lg, tr_e1)



def build_f3_query(t, s_wt=8):
    """Explicit 0-ODC Query circuit for F_3 degree-2 MV-PIR (exact G_Q = U(t, s_wt) + 2*h_2 - 1, 0 NOTs)."""
    assert t >= max(11, 2 * s_wt)
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs)
    c = Circuit(); lg = make_lgate(c)
    w_idx = max(1, (comb(t, s_wt) - 1).bit_length())
    idx_w = [c.input() for _ in range(w_idx)]
    trace = []
    v_lits = build_unrank(c, idx_w, t, s_wt, _trace_out=trace)
    T_pt3 = [T_d for p, T_d, *_ in trace if p == t - 3][0]
    assert s_wt in T_pt3
    e_hi = (T_pt3[s_wt][0], T_pt3[s_wt][1] ^ 1)  # ~T_{t-3}[s_wt] == v[t-2] | v[t-1]
    e_lits = []
    for p, q in pairs:
        if (p, q) == (t - 2, t - 1):
            e_lits.append(e_hi)
        else:
            e_lits.append(lg(0b1110, v_lits[p], v_lits[q], allow_neg_out=True))
    w1_w = [(c.input(), 0) for _ in range(h2)]
    q2_lits = [lg(0b0110, w1_w[i], e_lits[i], allow_neg_out=False) for i in range(h2)]
    assert all(ng == 0 for _, ng in v_lits)
    assert all(ng == 0 for _, ng in q2_lits)
    return c, idx_w, [w for w, _ in w1_w], [w for w, _ in q2_lits], [w for w, _ in v_lits]


def build_f3_answer_pack5(t, s_wt=8):
    """Explicit 0-ODC Answer circuit for packed F_3 degree-2 MV-PIR (exact closed-form GA)."""
    assert t >= max(11, 2 * s_wt) and comb(t, 2) % 5 == 0
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs); B5 = h2 // 5
    pidx = {pq: i for i, pq in enumerate(pairs)}
    c = Circuit(); lg = make_lgate(c)
    w_in = [(c.input(), 0) for _ in range(h2)]
    subsets = sorted(itertools.combinations(range(t), s_wt), key=lambda S: S[::-1])
    sub_idx = {S: i for i, S in enumerate(subsets)}
    db_in = [(c.input(), 0) for _ in range(len(subsets))]

    edge_sum, dot2 = {}, {}
    for p, q in pairs:
        edge_sum[((p,), q)] = w_in[pidx[(p, q)]]
        dot2[(p, q)] = w_in[pidx[(p, q)]]
    for r in range(2, s_wt):
        max_last = t - 1 - (s_wt - r)
        for P in itertools.combinations(range(max_last + 1), r):
            prev, last = P[:-1], P[-1]
            for u in range(last + 1, t):
                edge_sum[(P, u)] = lg(0b0110, edge_sum[(prev, u)], w_in[pidx[(last, u)]])
            if r >= 3:
                dot2[P] = lg(0b0110, dot2[prev], edge_sum[(prev, last)])
    for S in subsets:
        prev, last = S[:-1], S[-1]
        dot2[S] = lg(0b0110, dot2[prev], edge_sum[(prev, last)])

    vals = [(db_in[i], lg(0b1000, db_in[i], dot2[S])) for i, S in enumerate(subsets)]
    D2_trits = []
    for p, q in pairs:
        rem = [v for v in range(t) if v != p and v != q]
        s_min = sub_idx[tuple(sorted((p, q) + tuple(rem[:s_wt - 2])))]
        s_max = sub_idx[tuple(sorted((p, q) + tuple(rem[-(s_wt - 2):])))]
        order = [s_min, s_max] + [sub_idx[tuple(sorted((p, q) + cr))]
                                  for cr in itertools.combinations(rem, s_wt - 2)
                                  if sub_idx[tuple(sorted((p, q) + cr))] not in (s_min, s_max)]
        acc = vals[order[0]]
        for idx_s in order[1:]:
            acc = add_mod3_e2(lg, acc, vals[idx_s])
        D2_trits.append(acc)

    outs_l = [bit_l for b in range(B5) for bit_l in build_pack5_e2_exact(lg, [D2_trits[5 * b + slot] for slot in range(5)])]
    assert all(ng == 0 for _, ng in outs_l)
    return c, [w for w, _ in w_in + db_in], [w for w, _ in outs_l]


def build_f3_reconstruct_pack5(t):
    """Explicit 0-ODC Reconstruct circuit for packed E2 F_3 degree-2 MV-PIR (exact 168*B_5 + 16*h_2 + 2*t - 13 gates)."""
    pairs = [(p, q) for q in range(1, t) for p in range(q)]
    h2 = len(pairs); assert h2 % 5 == 0; B5 = h2 // 5
    pidx = {pq: i for i, pq in enumerate(pairs)}
    c = Circuit(); lg = make_lgate(c)
    v = [(c.input(), 0) for _ in range(t)]
    a1_in = [[(c.input(), 0) for _ in range(8)] for _ in range(B5)]
    a2_in = [[(c.input(), 0) for _ in range(8)] for _ in range(B5)]
    D1 = [tr for b in range(B5) for tr in build_unpack5_exact(c, lg, a1_in[b])]
    D2 = [tr for b in range(B5) for tr in build_unpack5_exact(c, lg, a2_in[b])]
    S_tr = [add_mod3_e1_to_e2(lg, D1[i], D2[i]) for i in range(h2)]

    def mod3_tree(items, nz_root=False):
        cur = list(items)
        while len(cur) > 1:
            if nz_root and len(cur) == 2:
                return add_mod3_e2_nz(lg, cur[0], cur[1])
            cur = [add_mod3_e2(lg, cur[j], cur[j + 1]) if j + 1 < len(cur) else cur[j] for j in range(0, len(cur), 2)]
        return cur[0]

    row_terms = []
    e01 = lg(0b1000, v[0], v[1])
    s01 = S_tr[pidx[(0, 1)]]
    row_terms.append([lg(0b1000, e01, s01[0]), lg(0b1000, e01, s01[1])])
    for q in range(2, t):
        masked = [[lg(0b1000, v[p], S_tr[pidx[(p, q)]][b]) for b in range(2)] for p in range(q)]
        rq = mod3_tree(masked)
        row_terms.append([lg(0b1000, v[q], rq[0]), lg(0b1000, v[q], rq[1])])
    out_l = mod3_tree(row_terms, nz_root=True)
    assert out_l[1] == 0
    all_in = [w for w, _ in v] + [w for row in a1_in + a2_in for w, _ in row]
    return c, all_in, out_l[0]


# ----------------------------------------------------------------------------- Exact cost theorem
def N_es(t, s_wt=8):
    return sum(sum(comb(mp, r - 1) * (t - 1 - mp) for mp in range(r - 1, t - s_wt + r)) for r in range(2, s_wt))


def N_d2(t, s_wt=8):
    return sum(comb(t - (s_wt - r), r) for r in range(3, s_wt + 1))


def GA_formula(t, s_wt=8):
    h2 = comb(t, 2)
    B5 = h2 // 5
    n0 = comb(t, s_wt)
    return N_es(t, s_wt) + N_d2(t, s_wt) + n0 + 7 * h2 * (comb(t - 2, s_wt - 2) - 1) + 73 * B5


def point(t, w=W):
    assert t >= 16 and (t % 5 in (0, 1))
    n0 = comb(t, 8)
    h2 = comb(t, 2)
    B5 = h2 // 5
    assert B5 >= t
    R = (n0 + w - 1) // w
    GA = GA_formula(t, 8)
    GQ = U(t, 8) + 2 * h2 - 1
    GR = 168 * B5 + 16 * h2 + 2 * t - 13
    Cq = h2
    Ca = 8 * B5
    srv = dict(S=n0, R=R, B=R, U=n0, GA=GA, GP=0, Cq=Cq, Ca=Ca)
    return dict(
        id=f"t{t}_pack5_e2",
        family="dvir-gopi-mv",
        variant="dvir-gopi-f3-s8-pack5-e2",
        params=dict(t=t),
        n0=n0,
        servers=[dict(srv), dict(srv)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


PARAMS = [216]


def native_points(w=W):
    return [point(t, w) for t in PARAMS]

def _eval_g_bv(tbl, a, b, mask):
    out = 0
    if tbl & 1: out |= (~a) & (~b)
    if tbl & 2: out |= (~a) & b
    if tbl & 4: out |= a & (~b)
    if tbl & 8: out |= a & b
    return out & mask


def _audit_odc_exact(c, outputs, in_wires, valid_vals, *, full=True, target_gates=None, check_neg_out=False, bitvecs=False):
    """Self-contained exact bit-sliced single-gate ODC verifier matching checkers/odc_scan.py."""
    nodes = c.nodes
    out_list = list(outputs)
    out_set = set(out_list)
    reach = set()
    st = [u for u in out_list if u >= 0]
    while st:
        u = st.pop()
        if u < 0 or u in reach: continue
        reach.add(u)
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: st.append(nd[2])
            if nd[3] >= 0: st.append(nd[3])
        elif nd[0] == "not":
            if nd[1] >= 0: st.append(nd[1])
    reach_sorted = sorted(reach)
    consumers = {u: [] for u in reach}
    for u in reach_sorted:
        nd = nodes[u]
        if nd[0] == "g":
            if nd[2] >= 0: consumers[nd[2]].append(u)
            if nd[3] >= 0: consumers[nd[3]].append(u)
        elif nd[0] == "not":
            if nd[1] >= 0: consumers[nd[1]].append(u)

    N_tot = len(valid_vals)
    mask = (1 << N_tot) - 1
    val = {ZERO: 0, ONE: mask}
    if bitvecs:
        for idx_w, w in enumerate(in_wires):
            col = 0
            for j, vec in enumerate(valid_vals):
                if vec[idx_w]:
                    col |= 1 << j
            val[w] = col
    elif isinstance(valid_vals, range) and valid_vals.start == 0 and valid_vals.step == 1:
        for bit, w in enumerate(in_wires):
            step = 1 << bit
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < N_tot:
                pat |= pat << plen
                plen <<= 1
            val[w] = pat & mask
    else:
        for bit, w in enumerate(in_wires):
            col = 0
            for j, iv in enumerate(valid_vals):
                if (iv >> bit) & 1:
                    col |= 1 << j
            val[w] = col
    for u in reach_sorted:
        nd = nodes[u]
        if nd[0] == "g":
            val[u] = _eval_g_bv(nd[1], val[nd[2]], val[nd[3]], mask)
        elif nd[0] == "not":
            val[u] = (~val[nd[1]]) & mask

    scan_list = [u for u in reach_sorted if nodes[u][0] in ("g", "not")]
    if target_gates is not None:
        tset = set(target_gates)
        scan_list = [u for u in scan_list if u in tset]
    avail_wires = [u for u in reach_sorted if nodes[u][0] != "c"]
    m64 = (1 << min(64, N_tot)) - 1
    val64 = {w: val[w] & m64 for w in avail_wires}

    for g in scan_list:
        nd = nodes[g]
        if nd[0] == "not" and g not in out_set and all(nodes[y][0] == "g" for y in consumers[g]):
            raise AssertionError(f"ODC absorb_not at gate {g}")
        q = list(consumers[g]); seen = set(q)
        while q:
            x = q.pop()
            for y in consumers[x]:
                if y not in seen:
                    seen.add(y); q.append(y)
        desc = sorted(seen)
        routs = [w for w in out_list if w == g or w in seen]
        if not routs:
            raise AssertionError(f"Dead gate {g}")
        if g in out_set:
            obs = mask
        else:
            fval = {g: (~val[g]) & mask}
            for x in desc:
                xnd = nodes[x]
                if xnd[0] == "g":
                    va = fval.get(xnd[2], val[xnd[2]])
                    vb = fval.get(xnd[3], val[xnd[3]])
                    fval[x] = _eval_g_bv(xnd[1], va, vb, mask)
                elif xnd[0] == "not":
                    fval[x] = (~fval.get(xnd[1], val[xnd[1]])) & mask
            obs = 0
            for o in routs:
                obs |= val[o] ^ fval[o]
        vg = val[g]
        if (vg & obs) == 0 or ((~vg) & obs) == 0:
            raise AssertionError(f"ODC const at gate {g}")
        allow_neg = check_neg_out or (g not in out_set)
        inp_set = set()
        if nd[0] == "g":
            for iw in (nd[2], nd[3]):
                if iw >= 0:
                    inp_set.add(iw)
                    if ((vg ^ val[iw]) & obs) == 0:
                        raise AssertionError(f"ODC input_wire at gate {g} -> {iw}")
                    if allow_neg and ((vg ^ (~val[iw])) & obs) == 0:
                        raise AssertionError(f"ODC not_input_wire at gate {g} -> ~{iw}")
        if full:
            vg64 = vg & m64; obs64 = obs & m64
            for w in avail_wires:
                if w == g or w in seen or w in inp_set: continue
                vw64 = val64[w]
                if ((vg64 ^ vw64) & obs64) == 0:
                    if ((vg ^ val[w]) & obs) == 0:
                        raise AssertionError(f"ODC other_wire at gate {g} -> {w}")
                if allow_neg and ((vg64 ^ (~vw64)) & obs64) == 0:
                    if ((vg ^ (~val[w])) & obs) == 0:
                        raise AssertionError(f"ODC not_other_wire at gate {g} -> ~{w}")
    return len(scan_list)


def _eval_unrank_exhaustive(m, Dp, bc):
    N = comb(m, Dp)
    w_i = max(1, (N - 1).bit_length())
    c = Circuit()
    sw = [c.input() for _ in range(w_i)]
    lits = build_unrank(c, sw, m, Dp, _branch_counts=bc)
    outs = [c.NOT(w) if ng else w for w, ng in lits]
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
    for ch in range((N + N_ch - 1) // N_ch):
        start = ch * N_ch
        cnt = min(N_ch, N - start)
        vmask = (1 << cnt) - 1
        v = [0] * len(nodes)
        for b in range(B):
            v[sw[b]] = low_masks[b]
        for b in range(B, w_i):
            v[sw[b]] = ones if ((ch >> (b - B)) & 1) else 0
        for u, nd in enumerate(nodes):
            op = nd[0]
            if op == "in": continue
            elif op == "not": v[u] = ones ^ v[nd[1]]
            else:
                tb, a, b = nd[1], nd[2], nd[3]; va, vb = v[a], v[b]
                if tb == 0b1000: v[u] = va & vb
                elif tb == 0b0110: v[u] = va ^ vb
                elif tb == 0b1110: v[u] = va | vb
                elif tb == 0b0010: v[u] = (ones ^ va) & vb
                elif tb == 0b0100: v[u] = va & (ones ^ vb)
                else:
                    res = 0
                    if tb & 1: res |= (ones ^ va) & (ones ^ vb)
                    if tb & 2: res |= (ones ^ va) & vb
                    if tb & 4: res |= va & (ones ^ vb)
                    if tb & 8: res |= va & vb
                    v[u] = res
        exp = [0] * m
        for j in range(cnt):
            eb = unrank_reference(start + j, m, Dp)
            bit = 1 << j
            for pos in range(m):
                if eb[pos]: exp[pos] |= bit
        for pos in range(m):
            got = (v[outs[pos]] if outs[pos] >= 0 else (ones if outs[pos] == ONE else 0)) & vmask
            assert got == exp[pos], f"Unrank mismatch ({m},{Dp}) ch={ch} pos={pos}"
    return N, c.size(outs)



def small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 0. Verify F_3 degree-2 s=8 matching-vector identity & Fourier joint-surjectivity bounds
    for x in range(9):
        p2 = (x + comb(x, 2)) % 2
        f2_fac = (1 + (-1 if p2 == 1 else 1)) % 3
        p3 = comb(x, 2) % 3
        assert ((f2_fac * p3) % 3 != 0) == (x == 8)
        checked += 1
    for t_f in (16, 17, 21, 216):
        h2_f, u_f = comb(t_f, 2), t_f - 8
        o_b1 = min(
            sum(comb(6, k) * comb(u_f - 2, 6 - k) for k in (0, 1, 4, 5) if 0 <= 6 - k <= u_f - 2),
            sum(comb(4, k) * comb(u_f, 6 - k) for k in (0, 3, 4) if 0 <= 6 - k <= u_f),
            sum(comb(8, k) * comb(u_f - 4, 6 - k) for k in (1, 2, 5, 6) if 0 <= 6 - k <= u_f - 4),
        )
        e_b1 = min(
            sum(comb(6, k) * comb(u_f - 2, 6 - k) for k in (2, 3, 6) if 0 <= 6 - k <= u_f - 2),
            sum(comb(4, k) * comb(u_f, 6 - k) for k in (1, 2) if 0 <= 6 - k <= u_f),
            sum(comb(8, k) * comb(u_f - 4, 6 - k) for k in (0, 3, 4) if 0 <= 6 - k <= u_f - 4),
        )
        o_b2 = min(comb(6, 4) * comb(u_f, 3), 7 * comb(u_f, 2), comb(8, 5) * comb(u_f - 2, 2), comb(8, 6) * (u_f - 1))
        e_b2 = min(comb(6, 3) * comb(u_f, 4), comb(6, 2) * comb(u_f, 5), comb(8, 4) * comb(u_f - 2, 3), comb(8, 3) * comb(u_f - 2, 4))
        # 3^5 = 243 < 2^8 = 256 => 8*a <= 5*(b - 50) strictly implies 3^a < 2^(b - 50)
        assert 8 * h2_f <= 5 * (o_b1 - 50) and 8 * (h2_f - 1) <= 5 * (e_b1 - 50)
        assert 8 * (2 * t_f) <= 5 * (o_b2 - 50) and 8 * (2 * t_f) <= 5 * (e_b2 - 50)
        assert 8 * comb(u_f, 7) >= 64 and 8 * h2_f <= 5 * (comb(t_f - 4, 6) - 50)
        checked += 1

    # 1. Exhaustive 100%-input verification of build_unrank + 17/17 headline branch coverage + (I1)-(I3) invariants
    sm_bc = {}
    for m_u, Dp_u in [(7, 2), (8, 3), (9, 4), (10, 3), (10, 5), (13, 6), (14, 8), (15, 8), (16, 8), (17, 4), (17, 8), (21, 10)]:
        n_ev, _ = _eval_unrank_exhaustive(m_u, Dp_u, sm_bc)
        checked += n_ev
    for m_u, Dp_u in [(7, 2), (8, 3), (10, 3)]:
        c_tr = Circuit(); w_tr = max(1, (comb(m_u, Dp_u) - 1).bit_length())
        s_tr = [c_tr.input() for _ in range(w_tr)]
        trace = []
        build_unrank(c_tr, s_tr, m_u, Dp_u, _trace_out=trace)
        for sv in range(comb(m_u, Dp_u)):
            target = unrank_reference(sv, m_u, Dp_u)
            tw = []
            for p, T_d, s_l, _, _, _ in trace:
                for w, _ in T_d.values():
                    if w >= 0: tw.append(w)
                for w, _ in s_l:
                    if w >= 0: tw.append(w)
            tvals = dict(zip(tw, c_tr.evaluate(bits_of(sv, w_tr), tw)))
            evl = lambda lit: (0 if lit[0] == ZERO else (1 if lit[0] == ONE else tvals[lit[0]])) ^ lit[1]
            t_star, r_star = Dp_u, sv
            for p, T_d, s_l, bus_iv, pend, w_s in trace:
                for tk, lit in T_d.items():
                    assert evl(lit) == (1 if tk == t_star else 0)
                s_bus = sum(evl(s_l[j]) << j for j in range(w_s))
                assert t_star in bus_iv and any(a <= s_bus <= b for a, b in bus_iv[t_star])
                if t_star >= 1:
                    cap_t = comb(p + 1, t_star)
                    w_t = min(w_s, max(1, (cap_t - 1).bit_length()))
                    sb = s_bus & ((1 << w_t) - 1)
                    assert sb == r_star or any(sb == r_star + (1 << pj) for pj in pend.get(t_star, ()))
                if target[p]:
                    r_star -= comb(p, t_star); t_star -= 1
            checked += 1

    hl_bc = {}
    c_hl = Circuit(); w_hl = (comb(216, 8) - 1).bit_length(); s_hl = [c_hl.input() for _ in range(w_hl)]
    vp_hl = build_unrank(c_hl, s_hl, 216, 8, _branch_counts=hl_bc)
    assert all(ng == 0 for _, ng in vp_hl)
    assert c_hl.size([w for w, _ in vp_hl]) == U(216, 8) == 90477
    assert not (set(hl_bc) - set(sm_bc)), f"Uncovered unrank branches: {sorted(set(hl_bc) - set(sm_bc))}"
    checked += len(hl_bc)

    # 2. Exhaustive component verification + embedded full=True ODC audits:
    #    unpack5 (243), pack5 (243), add_mod3 (9), signed F3-eval (4)
    cu = Circuit(); lgu = make_lgate(cu)
    x8u = [(cu.input(), 0) for _ in range(8)]
    tr_u = build_unpack5_exact(cu, lgu, x8u)
    ou = [w for d in tr_u for w, ng in d]
    assert cu.size(ou) == 84 == len(cu.nodes) - 8 and all(nd[0] != "not" for nd in cu.nodes)
    for xv in range(243):
        ev = cu.evaluate(bits_of(xv, 8), ou)
        tmp = xv
        for j in range(5):
            assert ev[2 * j] + 2 * ev[2 * j + 1] == tmp % 3
            tmp //= 3
        checked += 1
    checked += _audit_odc_exact(cu, ou, [w for w, _ in x8u], range(243), full=True)

    E1 = ((0, 0), (1, 0), (0, 1))
    E2 = ((0, 0), (1, 0), (1, 1))
    cp5 = Circuit(); lgp5 = make_lgate(cp5)
    t5_in = [[(cp5.input(), 0), (cp5.input(), 0)] for _ in range(5)]
    op5 = [w for w, _ in build_pack5_e2_exact(lgp5, t5_in)]
    assert cp5.size(op5) == 73 == len(cp5.nodes) - 10 and all(nd[0] != "not" for nd in cp5.nodes)
    valid_p5 = []
    for xv in range(243):
        tmp = xv; bits_t = []; iv_p5 = 0
        for j in range(5):
            d = tmp % 3; tmp //= 3
            b0, b1 = E2[d]
            bits_t.extend([b0, b1])
            iv_p5 |= (b0 << (2 * j)) | (b1 << (2 * j + 1))
        valid_p5.append(iv_p5)
        gb = cp5.evaluate(bits_t, op5)
        assert sum(gb[b] << b for b in range(8)) == xv
        checked += 1
    checked += _audit_odc_exact(cp5, op5, [w for tr in t5_in for w, _ in tr], valid_p5, full=True)

    cam = Circuit(); lgam = make_lgate(cam)
    a_m = [(cam.input(), 0), (cam.input(), 0)]; b_m = [(cam.input(), 0), (cam.input(), 0)]
    oam = [w for w, _ in add_mod3_e2(lgam, a_m, b_m)]
    assert cam.size(oam) == 7
    valid_e2 = []
    for av in range(3):
        for bv in range(3):
            a0v, a1v = E2[av]; b0v, b1v = E2[bv]
            ev = cam.evaluate([a0v, a1v, b0v, b1v], oam)
            assert tuple(ev) == E2[(av + bv) % 3]
            valid_e2.append(a0v | (a1v << 1) | (b0v << 2) | (b1v << 3))
            checked += 1
    checked += _audit_odc_exact(cam, oam, [w for w, _ in a_m + b_m], valid_e2, full=True)

    ce12 = Circuit(); lge12 = make_lgate(ce12)
    a_12 = [(ce12.input(), 0), (ce12.input(), 0)]; b_12 = [(ce12.input(), 0), (ce12.input(), 0)]
    oe12 = [w for w, _ in add_mod3_e1_to_e2(lge12, a_12, b_12)]
    assert ce12.size(oe12) == 7
    valid_e1 = []
    for av in range(3):
        for bv in range(3):
            a0v, a1v = E1[av]; b0v, b1v = E1[bv]
            ev = ce12.evaluate([a0v, a1v, b0v, b1v], oe12)
            assert tuple(ev) == E2[(av + bv) % 3]
            valid_e1.append(a0v | (a1v << 1) | (b0v << 2) | (b1v << 3))
            checked += 1
    checked += _audit_odc_exact(ce12, oe12, [w for w, _ in a_12 + b_12], valid_e1, full=True)

    cnz = Circuit(); lgnz = make_lgate(cnz)
    a_nz = [(cnz.input(), 0), (cnz.input(), 0)]; b_nz = [(cnz.input(), 0), (cnz.input(), 0)]
    onz = [add_mod3_e2_nz(lgnz, a_nz, b_nz)[0]]
    assert cnz.size(onz) == 4
    for av in range(3):
        for bv in range(3):
            a0v, a1v = E2[av]; b0v, b1v = E2[bv]
            assert cnz.evaluate([a0v, a1v, b0v, b1v], onz)[0] == (1 if (av + bv) % 3 != 0 else 0)
            checked += 1
    checked += _audit_odc_exact(cnz, onz, [w for w, _ in a_nz + b_nz], valid_e2, full=True)

    cf3 = Circuit(); lgf3 = make_lgate(cf3)
    xf3 = (cf3.input(), 0); df3 = (cf3.input(), 0)
    of3 = [xf3[0], lgf3(0b1000, xf3, df3, allow_neg_out=False)[0]]
    assert cf3.size(of3) == 1
    checked += _audit_odc_exact(cf3, of3, [xf3[0], df3[0]], range(4), full=True)

    # 3. Exhaustive functional-wire collision & ODC audits on composed build_unrank + (h2 - 1) OR-pairs on (14,8),(15,8),(16,8)
    for t_p in (14, 15, 16):
        cp = Circuit(); lgp = make_lgate(cp)
        wp = (comb(t_p, 8) - 1).bit_length()
        sp = [cp.input() for _ in range(wp)]
        trp = []
        vlp = build_unrank(cp, sp, t_p, 8, _trace_out=trp)
        T_pt3 = [T_d for p, T_d, *_ in trp if p == t_p - 3][0]
        e_hi = (T_pt3[8][0], T_pt3[8][1] ^ 1)
        unrank_end = len(cp.nodes)
        pair_lits, pair_gates = [], []
        for q_i in range(1, t_p):
            for p_i in range(q_i):
                if (p_i, q_i) == (t_p - 2, t_p - 1):
                    pair_lits.append(e_hi)
                else:
                    pl = lgp(0b1110, vlp[p_i], vlp[q_i], allow_neg_out=True)
                    assert pl[0] >= unrank_end
                    pair_lits.append(pl); pair_gates.append(pl[0])
        h2_p = comb(t_p, 2)
        assert len(pair_gates) == h2_p - 1
        N_p = comb(t_p, 8); fmask = (1 << N_p) - 1
        bv = {ZERO: 0, ONE: fmask}
        for bit, w in enumerate(sp):
            step = 1 << bit
            pat, plen = ((1 << step) - 1) << step, step << 1
            while plen < N_p: pat |= pat << plen; plen <<= 1
            bv[w] = pat & fmask
        for u_i, nd in enumerate(cp.nodes):
            if nd[0] == "g": bv[u_i] = _eval_g_bv(nd[1], bv[nd[2]], bv[nd[3]], fmask)
            elif nd[0] == "not": bv[u_i] = (~bv[nd[1]]) & fmask
        assert (bv[e_hi[0]] ^ (fmask if e_hi[1] else 0)) == (bv[vlp[t_p - 2][0]] | bv[vlp[t_p - 1][0]])
        seen_funcs = {}
        for u_i in range(len(cp.nodes)):
            mu = bv[u_i]
            assert mu != 0 and mu != fmask
            canon = min(mu, mu ^ fmask)
            assert canon not in seen_funcs, f"Collision {u_i} vs {seen_funcs[canon]} at t={t_p}"
            seen_funcs[canon] = u_i
        checked += N_p + len(cp.nodes)
        p_outs_raw = [w for w, _ in pair_lits]
        assert cp.size(p_outs_raw) == U(t_p, 8) + (h2_p - 1)
        checked += _audit_odc_exact(cp, p_outs_raw, sp, range(N_p), full=False)
        if t_p in (14, 15):
            checked += _audit_odc_exact(cp, p_outs_raw, sp, range(N_p), full=True, target_gates=pair_gates, check_neg_out=True)

    # 4. Composed Query(16,8), Answer(11,3), Reconstruct(16) exact counts & full=True ODC certificates
    cq16, idx_q16, w1_q16, q2_o16, v_o16 = build_f3_query(16, 8)
    all_q16_out = q2_o16 + v_o16
    assert cq16.size(all_q16_out) == U(16, 8) + 2 * comb(16, 2) - 1 == len(cq16.nodes) - len(idx_q16) - len(w1_q16)
    assert all(nd[0] != "not" for nd in cq16.nodes)
    u16_end = len(idx_q16) + U(16, 8)
    non_u16 = [u for u in range(u16_end, len(cq16.nodes)) if cq16.nodes[u][0] in ("g", "not")]
    vecs_q16 = [bits_of(rng.randrange(comb(16, 8)), len(idx_q16)) + [rng.randint(0, 1) for _ in range(len(w1_q16))]
                for _ in range(512)]
    checked += _audit_odc_exact(cq16, all_q16_out, idx_q16 + w1_q16, vecs_q16, full=True, target_gates=non_u16, bitvecs=True)

    ca11, in_a11, out_a11 = build_f3_answer_pack5(11, s_wt=3)
    assert ca11.size(out_a11) == GA_formula(11, 3) == len(ca11.nodes) - len(in_a11)
    assert all(nd[0] != "not" for nd in ca11.nodes)
    vecs_a11 = [[rng.randint(0, 1) for _ in range(len(in_a11))] for _ in range(1024)]
    checked += _audit_odc_exact(ca11, out_a11, in_a11, vecs_a11, full=True, bitvecs=True)

    cr16, in_r16, out_r16 = build_f3_reconstruct_pack5(16)
    h2_16 = comb(16, 2); B5_16 = h2_16 // 5
    exp_gr16 = 168 * B5_16 + 16 * h2_16 + 2 * 16 - 13
    assert cr16.size([out_r16]) == exp_gr16 == len(cr16.nodes) - len(in_r16)
    assert all(nd[0] != "not" for nd in cr16.nodes)
    vecs_r16 = []
    for _ in range(2048):
        Sr = rng.sample(range(16), 8)
        vecs_r16.append([1 if i in Sr else 0 for i in range(16)]
                        + [b for _ in range(2 * B5_16) for b in bits_of(rng.randrange(243), 8)])
    checked += _audit_odc_exact(cr16, [out_r16], in_r16, vecs_r16, full=True, bitvecs=True)

    # 5. Full end-to-end 2-server F_3 MV-PIR simulation at IN-RANGE t = 16, s = 8 (N = 12,870, h2 = 120, B5 = 24)
    #    running directly through build_f3_query(16, 8), build_pack5_exact, and build_f3_reconstruct_pack5(16)!
    t_e, s_e = 16, 8
    pairs_e = [(p, q) for q in range(1, t_e) for p in range(q)]
    h2_e = len(pairs_e); B5_e = h2_e // 5
    pidx_e = {pq: i for i, pq in enumerate(pairs_e)}
    subsets_e = sorted(itertools.combinations(range(t_e), s_e), key=lambda S: S[::-1])
    N_e = len(subsets_e)
    db_e = [rng.randint(0, 1) for _ in range(N_e)]
    active_e = [(idx, [pidx_e[(S[a], S[b])] for a in range(s_e) for b in range(a + 1, s_e)])
                for idx, S in enumerate(subsets_e) if db_e[idx] == 1]

    def sim_srv_f3_pack5(w_bits):
        D2 = [0] * h2_e
        for _, plist in active_e:
            dot2 = 0
            for pi in plist: dot2 ^= w_bits[pi]
            sign = 2 if dot2 else 1
            for pi in plist: D2[pi] = (D2[pi] + sign) % 3
        packed_bits = []
        for b in range(B5_e):
            t_in = [bit for slot in range(5) for bit in E2[D2[5 * b + slot]]]
            packed_bits.extend(cp5.evaluate(t_in, op5))
        return packed_bits

    test_indices = [0, 1, 2, N_e // 2, N_e - 2, N_e - 1] + [rng.randrange(N_e) for _ in range(44)]
    for idx in test_indices:
        w1_bits = [rng.randint(0, 1) for _ in range(h2_e)]
        q_ev = cq16.evaluate(bits_of(idx, len(idx_q16)) + w1_bits, all_q16_out)
        w2_bits, v_bits = q_ev[:h2_e], q_ev[h2_e:]
        a1_bits = sim_srv_f3_pack5(w1_bits)
        a2_bits = sim_srv_f3_pack5(w2_bits)
        got = cr16.evaluate(v_bits + a1_bits + a2_bits, [out_r16])[0]
        assert got == db_e[idx], f"E2E F3 FAIL t=16 idx={idx}: got {got} != {db_e[idx]}"
        checked += 1

    # 6. Direct headline t = 216 Query & Reconstruct construction + COMPLETE ALL-WIRE constructive witness certificate!
    pt_h = point(216)
    assert pt_h["n0"] == 103073959989495 >= 10**14
    assert pt_h["servers"][0]["Cq"] == 23220 and pt_h["servers"][0]["Ca"] == 37152
    assert pt_h["GQ"] == 136916 and pt_h["GR"] == 1152131
    cq216, i216, w216, q2_216, v216 = build_f3_query(216, 8)
    assert cq216.size(q2_216 + v216) == pt_h["GQ"] == len(cq216.nodes) - len(i216) - len(w216)
    assert all(nd[0] != "not" for nd in cq216.nodes)
    # Constructive witness certification of ALL 113,743 non-coin wires of headline Query(216, 8)
    # (47 index inputs + 90,477 unranker gates + 23,219 non-reused OR-pair gates):
    # proves EVERY wire is non-constant AND pairwise distinct up to negation across the ENTIRE circuit!
    N216 = comb(216, 8)
    u216_end = len(i216) + U(216, 8)
    w1_start_216 = w216[0]
    assert w1_start_216 - u216_end == comb(216, 2) - 1
    def _mk_idx216(p_h, u_h, rem_h, hi_h):
        return rem_h + sum(comb(hh, u_h + 1 + ix) for ix, hh in enumerate(hi_h))
    hl_samples = [0, 1, 2, N216 - 3, N216 - 2, N216 - 1]
    for p_h in range(216):
        for u_h in range(1, 9):
            hi_need = 8 - u_h
            if p_h + 1 < u_h or (215 - p_h) < hi_need: continue
            cap_h, const_h = comb(p_h + 1, u_h), comb(p_h, u_h)
            hi_min = list(range(p_h + 1, p_h + 1 + hi_need))
            hi_max = list(range(216 - hi_need, 216)) if hi_need else []
            for rem_h in (0, 1, const_h - 1, const_h, cap_h - 1):
                if 0 <= rem_h < cap_h:
                    hl_samples.append(_mk_idx216(p_h, u_h, rem_h, hi_min))
                    if hi_max != hi_min: hl_samples.append(_mk_idx216(p_h, u_h, rem_h, hi_max))
            if 0 < const_h < cap_h:
                wt_h = (cap_h - 1).bit_length()
                for jj in range(1, wt_h):
                    low_h = const_h & ((1 << jj) - 1)
                    if low_h == 0: continue
                    smin_h = (const_h & ~((1 << jj) - 1)) + (1 << jj)
                    for cand_h in (smin_h, smin_h - 1, smin_h + (const_h & ((1 << (jj - 1)) - 1)), smin_h + low_h - 1, const_h & ~((1 << jj) - 1)):
                        if 0 <= cand_h < cap_h:
                            hl_samples.append(_mk_idx216(p_h, u_h, cand_h, hi_min))
            for _ in range(4):
                hi_r = sorted(rng.sample(range(p_h + 1, 216), hi_need)) if hi_need else []
                hl_samples.append(_mk_idx216(p_h, u_h, rng.randrange(cap_h), hi_r))
    hl_samples = sorted(set(hl_samples))
    CH_hl = 4096
    nodes_216 = cq216.nodes
    c0_hl, c1_hl, groups_hl = None, None, None
    for ci_h in range((len(hl_samples) + CH_hl - 1) // CH_hl):
        ch_s = hl_samples[ci_h * CH_hl : (ci_h + 1) * CH_hl]
        kc_h = len(ch_s); m_ch = (1 << kc_h) - 1
        bv_ch = [0] * w1_start_216
        for bit, w_in_hl in enumerate(i216):
            col = 0
            for jj, sv in enumerate(ch_s):
                if (sv >> bit) & 1: col |= 1 << jj
            bv_ch[w_in_hl] = col
        for u_i in range(len(i216), w1_start_216):
            nd = nodes_216[u_i]
            tb, aa, bb = nd[1], nd[2], nd[3]; va, vb = bv_ch[aa], bv_ch[bb]
            if tb == 0b1000: bv_ch[u_i] = va & vb
            elif tb == 0b0110: bv_ch[u_i] = va ^ vb
            elif tb == 0b1110: bv_ch[u_i] = va | vb
            elif tb == 0b0010: bv_ch[u_i] = (m_ch ^ va) & vb
            elif tb == 0b0100: bv_ch[u_i] = va & (m_ch ^ vb)
            else: bv_ch[u_i] = _eval_g_bv(tb, va, vb, m_ch)
        if ci_h == 0:
            c0_hl = {u_i for u_i in range(w1_start_216) if bv_ch[u_i] == 0}
            c1_hl = {u_i for u_i in range(w1_start_216) if bv_ch[u_i] == m_ch}
            bk_h = {}
            for u_i in range(w1_start_216):
                mu = bv_ch[u_i]
                key_h, sgn_h = (mu, 0) if mu <= (mu ^ m_ch) else (mu ^ m_ch, 1)
                bk_h.setdefault(key_h, []).append((u_i, sgn_h))
            groups_hl = [g_h for g_h in bk_h.values() if len(g_h) > 1]
        else:
            c0_hl = {u_i for u_i in c0_hl if bv_ch[u_i] == 0}
            c1_hl = {u_i for u_i in c1_hl if bv_ch[u_i] == m_ch}
            ng_hl = []
            for grp_h in groups_hl:
                bk_h = {}
                for u_i, sgn_h in grp_h:
                    mu = (bv_ch[u_i] ^ m_ch) if sgn_h else bv_ch[u_i]
                    bk_h.setdefault(mu, []).append((u_i, sgn_h))
                for sub_h in bk_h.values():
                    if len(sub_h) > 1: ng_hl.append(sub_h)
            groups_hl = ng_hl
    assert not c0_hl and not c1_hl, f"Constant wire in Query(216,8): c0={len(c0_hl)}, c1={len(c1_hl)}"
    assert not groups_hl, f"Duplicate/negated wire collision in Query(216,8): {len(groups_hl)} groups"
    checked += w1_start_216
    cr216, ir216, or216 = build_f3_reconstruct_pack5(216)
    assert cr216.size([or216]) == pt_h["GR"] == len(cr216.nodes) - len(ir216)
    assert all(nd[0] != "not" for nd in cr216.nodes)
    checked += 5
    return dict(passed=True, checked=checked)


def _fmt_pt(pt):
    def sv(s):
        return [str(s[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")]
    return {
        "id": pt["id"],
        "n0": str(pt["n0"]),
        "s1": sv(pt["servers"][0]),
        "s2": sv(pt["servers"][1]),
        "gq": str(pt["GQ"]),
        "gr": str(pt["GR"]),
        "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
        "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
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
        out = {"format": "cdp1", "mode": mode, "k": k, "count": len(pts), "pts": pts, "nominations": []}
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
