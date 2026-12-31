"""Cost script: Block-Parallel Pairwise-Parity 3-Block PIR (pp3-4KiB) + Block-Parallel Half-DB (p1-halfdb-4KiB) at 4 KiB (rules.md rev 6.4).

Standard library only, exact integers, deterministic.

Theorem A (pp3-4KiB — Block-Parallel Pairwise-Parity 3-Block PIR):
For block width w = 32768 = 2^15 and any integers b >= 1, K >= 128, put M = b*w and n_0 = 3*M = 3*b*w.
View the database as b banks of 3 aligned 4 KiB blocks (X_0[blk], X_1[blk], X_2[blk]) (blk in [b]).
- Server 1 stores the 3b raw blocks (X_0[blk], X_1[blk], X_2[blk]) at block addresses 3*blk + {0, 1, 2}:
    S_1 = 3*M, R_1 = B_1 = b, U_1 = C_{a,1} = M, G_{A,1} = 0, G_{P,1} = 0, C_{q,1} = 2.
- Server 2 stores the 3b pairwise XORs (Y_0[blk] = X_1[blk] ^ X_2[blk], Y_1[blk] = X_0[blk] ^ X_2[blk],
  Y_2[blk] = X_0[blk] ^ X_1[blk]) at block addresses 3*blk + {0, 1, 2}:
    S_2 = 3*M, R_2 = B_2 = b, U_2 = C_{a,2} = M, G_{A,2} = 0, G_{P,2} = 3*M, C_{q,2} = 2.
- Client Query draws K uniform binary coins c in {0, 1}^K, reduces them mod 3 via the exact 0-ODC
  (4*K - 6)-gate recurrence to r in {0, 1, 2}, splits x = floor(i / w) in [0, 3b) via exact 0-ODC
  bounded division by 3 (G_div3(b) gates) into blk = floor(x / 3) and t = x mod 3, sets q_1 = r,
  q_2 = (-t - r) mod 3, and use_s2 = [t != r] (9 gates):
    G_Q = G_div3(b) + 4*K + 3,
  with exact correctness error eps_c = 0 (perfect) and exact one-server privacy statistical distance
  eps_p = 2^(-K) (Server 1 SD = 0; Server 2 SD = 2^(-K) identically for all t != t').
- Server j Answer uses hard-wired constant bases 3*blk + 2-bit offset q_j (0 address gates!) to read
  b distinct blocks and return them unmodified (G_{A,j} = 0).
- Client Reconstruct computes y[t] = a_1[t] ^ (use_s2 & a_2[t]) (2*M gates), decodes i_low in [w] to
  power-of-two one-hot (2*w - 4 gates), takes b block inner products ((2*w - 1)*b gates), and selects
  block blk via M(b, 1) (3*(b - 1) gates):
    G_R = 4*M + 2*b + 2*w - 7.

Theorem B (p1-halfdb-4KiB — Block-Parallel Half-DB):
For w = 32768 = 2^15 and any integer b_1 >= 1, put M_1 = b_1*w and n_0 = 2*M_1:
  S_j = M_1, R_j = B_j = b_1, U_j = C_{a,j} = M_1, G_{A,j} = G_{P,j} = C_{q,j} = G_Q = 0,
  G_R = 3*(2*M_1 - 1), eps_c = eps_p = 0 (perfect).

At n = 10^14 (w = 32768), the nominated direct sum 1*PP3_b1017252603_K128 + 1*P1_b2 covers
n_sum = 100,000,000,016,384 >= 10^14 bits with:
  W = 33,333,333,360,640  (33.333T — -33.33% vs headline 076f3d6 50.000T, -11.11% vs 832eec9 37.500T),
  S = 99,999,999,950,848  (0.9999999995n <= 1.0n exactly!),
  C = 33,333,333,360,642  (33.333T),
  L = 133,335,368,145,188 (133.335T — -55.55% vs 076f3d6 300.000T),
  P = 199,999,999,836,160 (2.000n),
  eps_c = 0 (perfect), eps_p = 2^(-128) (k_p = 128),
setting new concrete server-work records in BOTH the S <= 1.0n and S <= 1.1n regimes.
"""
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


# ----------------------------------------------------------------------------- Exact closed-form formulas & circuits
def G_div3(b):
    """Exact gate count of build_div3_bounded on [0, 3*b)."""
    assert b >= 1
    if b == 1:
        return 0
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    if l_b == w_b + 1:
        return 5 * w_b - 2
    if 3 * b <= 5 * (1 << (w_b - 1)):
        return 5 * w_b - 1
    return 5 * w_b


def build_div3_bounded(c, lg, x_lits, b):
    """Exact 0-ODC bounded divider by 3 on x in [0, 3*b) -> (blk_lits[0..w_b-1], [t0, t1])."""
    assert b >= 1
    if b == 1:
        return [], list(x_lits)
    w_b = (b - 1).bit_length()
    l_b = (3 * b - 1).bit_length()
    assert len(x_lits) == l_b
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


def build_mod3_coins(c, lg, coins):
    """Exact 0-ODC K-coin mod-3 reducer (4*K - 6 gates for K >= 2) -> (r0, r1) in {(0,0),(1,0),(0,1)}."""
    K = len(coins)
    assert K >= 2
    r0 = lg(0b0100, coins[0], coins[1], allow_neg_out=False)
    r1 = lg(0b0010, coins[0], coins[1], allow_neg_out=False)
    for j in range(2, K):
        cj = coins[j]
        m = lg(0b0110, r1, cj)
        nr0 = lg(0b0100, m, r0, allow_neg_out=False)
        nz = lg(0b1110, r0, r1)
        nr1 = lg(0b0010, m, nz, allow_neg_out=False)
        r0, r1 = nr0, nr1
    return r0, r1


def build_pp3_query(b, K):
    """Explicit 0-ODC Query circuit for PP3(b, K) (G_div3(b) + 4*K + 3 gates, 0 NOTs)."""
    assert b >= 1 and K >= 2
    l_b = (3 * b - 1).bit_length()
    c = Circuit()
    lg = make_lgate(c)
    xw = [c.input() for _ in range(l_b)]
    cw = [c.input() for _ in range(K)]
    blk_l, t_l = build_div3_bounded(c, lg, [(w, 0) for w in xw], b)
    r0, r1 = build_mod3_coins(c, lg, [(w, 0) for w in cw])
    t0, t1 = t_l
    d0 = lg(0b0110, t0, r0)
    d1 = lg(0b0110, t1, r1)
    use_s2 = lg(0b1110, d0, d1, allow_neg_out=False)
    q2_0 = lg(0b1110, lg(0b0100, d1, d0), lg(0b1000, t0, r0), allow_neg_out=False)
    q2_1 = lg(0b1110, lg(0b0100, d0, d1), lg(0b1000, t1, r1), allow_neg_out=False)
    all_l = [r0, r1, q2_0, q2_1, use_s2] + blk_l
    assert all(ng == 0 for _, ng in all_l)
    outs = [w for w, _ in all_l]
    return c, xw, cw, outs


def build_pp3_prep_s2(b, w_rec):
    """Explicit Server-2 Preprocessing circuit for PP3(b) at block width w_rec (3*b*w_rec XOR gates)."""
    M = b * w_rec
    c = Circuit()
    x0 = [c.input() for _ in range(M)]
    x1 = [c.input() for _ in range(M)]
    x2 = [c.input() for _ in range(M)]
    y0 = [c.XOR(x1[t], x2[t]) for t in range(M)]
    y1 = [c.XOR(x0[t], x2[t]) for t in range(M)]
    y2 = [c.XOR(x0[t], x1[t]) for t in range(M)]
    return c, x0 + x1 + x2, y0 + y1 + y2


def build_oh_pow2(c, lg, sel_lits):
    """Exact power-of-two one-hot decoder on p_w >= 2 bits -> 2^{p_w} signed literals (2^{p_w + 1} - 4 gates)."""
    p_w = len(sel_lits)
    assert p_w >= 2
    cur = [(sel_lits[0][0], sel_lits[0][1] ^ 1), sel_lits[0]]
    for j in range(1, p_w):
        s = sel_lits[j]
        nxt = [lg(0b0100, lit, s) for lit in cur] + [lg(0b1000, lit, s) for lit in cur]
        cur = nxt
    return cur


def build_mux_tree(c, data, sel):
    """Canonical M(k, 1) binary multiplexer tree (3*(k - 1) gates, 0 NOTs)."""
    cur = list(data)
    lvl = 0
    while len(cur) > 1:
        s = sel[lvl]
        nxt = []
        for i in range(0, len(cur), 2):
            if i + 1 < len(cur):
                nxt.append(c.XOR(cur[i], c.AND(s, c.XOR(cur[i], cur[i + 1]))))
            else:
                nxt.append(cur[i])
        cur = nxt
        lvl += 1
    return cur[0]


def build_pp3_reconstruct(b, p_w):
    """Explicit 0-ODC Reconstruct circuit for PP3(b) at w_rec = 2^{p_w} (4*b*w_rec + 2*b + 2*w_rec - 7 gates)."""
    assert b >= 1 and p_w >= 2
    w_rec = 1 << p_w
    M = b * w_rec
    w_b = (b - 1).bit_length() if b > 1 else 0
    c = Circuit()
    lg = make_lgate(c)
    a1 = [c.input() for _ in range(M)]
    a2 = [c.input() for _ in range(M)]
    use_s2 = c.input()
    i_low = [c.input() for _ in range(p_w)]
    blk = [c.input() for _ in range(w_b)]
    y = [c.XOR(a1[t], c.AND(use_s2, a2[t])) for t in range(M)]
    oh = build_oh_pow2(c, lg, [(u, 0) for u in i_low])
    blk_w = []
    for j in range(b):
        cur = [lg(0b1000, oh[u], (y[j * w_rec + u], 0), allow_neg_out=False)[0] for u in range(w_rec)]
        while len(cur) > 1:
            nxt = []
            for idx in range(0, len(cur), 2):
                nxt.append(c.OR(cur[idx], cur[idx + 1]) if idx + 1 < len(cur) else cur[idx])
            cur = nxt
        blk_w.append(cur[0])
    out = build_mux_tree(c, blk_w, blk) if b > 1 else blk_w[0]
    return c, a1 + a2 + [use_s2] + i_low + blk, out


def build_p1_reconstruct(b1, w_rec):
    """Explicit Reconstruct circuit for P1(b1) at block width w_rec: M(2*b1*w_rec, 1) (3*(2*b1*w_rec - 1) gates)."""
    M1 = b1 * w_rec
    n0 = 2 * M1
    l_idx = (n0 - 1).bit_length()
    c = Circuit()
    idx_w = [c.input() for _ in range(l_idx)]
    a1 = [c.input() for _ in range(M1)]
    a2 = [c.input() for _ in range(M1)]
    interleaved = []
    for t in range(M1):
        interleaved.append(a1[t])
        interleaved.append(a2[t])
    out = build_mux_tree(c, interleaved, idx_w)
    return c, idx_w + a1 + a2, out


# ----------------------------------------------------------------------------- Exact cost theorems
def pp3_point(b, K, w=W):
    assert b >= 1 and K >= 128 and (w & (w - 1)) == 0 and w >= 4
    M = b * w
    n0 = 3 * M
    S = 3 * M
    R = b
    U = M
    GQ = G_div3(b) + 4 * K + 3
    GR = 4 * M + 2 * b + 2 * w - 7
    s1 = dict(S=S, R=R, B=R, U=U, GA=0, GP=0, Cq=2, Ca=M)
    s2 = dict(S=S, R=R, B=R, U=U, GA=0, GP=3 * M, Cq=2, Ca=M)
    return dict(
        id=f"PP3_b{b}_K{K}",
        family="pp3-coded",
        variant="pp3-4KiB",
        params=dict(b=b, K=K),
        n0=n0,
        servers=[s1, s2],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp=K,
    )


def p1_point(b1, w=W):
    assert b1 >= 1 and w >= 1
    M1 = b1 * w
    n0 = 2 * M1
    S = M1
    R = b1
    U = M1
    GR = 3 * (2 * M1 - 1)
    srv = dict(S=S, R=R, B=R, U=U, GA=0, GP=0, Cq=0, Ca=M1)
    return dict(
        id=f"P1_b{b1}",
        family="halfdb",
        variant="p1-halfdb-4KiB",
        params=dict(b1=b1),
        n0=n0,
        servers=[dict(srv), dict(srv)],
        GQ=0,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


HEADLINE_B = 1017252603
HEADLINE_K = 128
HEADLINE_B1 = 2


def native_points(w=W):
    return [pp3_point(HEADLINE_B, HEADLINE_K, w), p1_point(HEADLINE_B1, w)]


def direct_sums(k):
    if k == 14:
        return [dict(x=f"PP3_b{HEADLINE_B}_K{HEADLINE_K}", a=1, y=f"P1_b{HEADLINE_B1}", b=1)]
    return []


# ----------------------------------------------------------------------------- Exhaustive small-case & headline tests
def small_case_test():
    checked = 0
    rng = random.Random(20261231)

    # 1. Exhaustive build_div3_bounded across ALL x in [0, 3*b) for b = 1..20 (covers all 4 branches of G_div3)
    for b in range(1, 21):
        c = Circuit(); lg = make_lgate(c)
        l_b = (3 * b - 1).bit_length()
        xw = [c.input() for _ in range(l_b)]
        ql, tl = build_div3_bounded(c, lg, [(w, 0) for w in xw], b)
        outs = [c.NOT(w) if ng else w for w, ng in ql + tl]
        assert c.size(outs) == G_div3(b) == len(c.nodes) - l_b
        assert all(nd[0] != "not" for nd in c.nodes)
        for x in range(3 * b):
            ev = c.evaluate(bits_of(x, l_b), outs)
            qg = sum(ev[j] << j for j in range(len(ql)))
            rg = ev[len(ql)] + 2 * ev[len(ql) + 1]
            assert (qg, rg) == divmod(x, 3)
            checked += 1

    # 2. Exhaustive build_mod3_coins across ALL 2^K coin strings for K = 2..12 + exact count & SD = 2^(-K) identity
    for K in range(2, 13):
        c = Circuit(); lg = make_lgate(c)
        cw = [c.input() for _ in range(K)]
        r0, r1 = build_mod3_coins(c, lg, [(w, 0) for w in cw])
        assert r0[1] == 0 and r1[1] == 0
        outs = [r0[0], r1[0]]
        assert c.size(outs) == 4 * K - 6 == len(c.nodes) - K
        assert all(nd[0] != "not" for nd in c.nodes)
        cnts = [0, 0, 0]
        for cv in range(1 << K):
            cb = bits_of(cv, K)
            ev = c.evaluate(cb, outs)
            rv = ev[0] + 2 * ev[1]
            exp = (cb[0] + 2 * cb[1]) % 3
            for j in range(2, K):
                exp = (2 * exp + cb[j]) % 3
            assert rv == exp and rv in (0, 1, 2)
            cnts[rv] += 1
            checked += 1
        if K % 2 == 0:
            exp_cnts = [( (1 << K) + 2 ) // 3, ( (1 << K) - 1 ) // 3, ( (1 << K) - 1 ) // 3]
        else:
            exp_cnts = [( (1 << K) + 1 ) // 3, ( (1 << K) + 1 ) // 3, ( (1 << K) - 2 ) // 3]
        assert cnts == exp_cnts
        checked += 1

    # 3. Exhaustive build_pp3_query on 100% of ALL (x, c) in [0, 3*b) x {0, 1}^K for b = 1..8, K = 2..5
    for b in range(1, 9):
        for K in (2, 3, 4, 5):
            c, xw, cw, outs = build_pp3_query(b, K)
            assert c.size(outs) == G_div3(b) + 4 * K + 3 == len(c.nodes) - len(xw) - len(cw)
            assert all(nd[0] != "not" for nd in c.nodes)
            l_b = len(xw)
            for x in range(3 * b):
                blk_e, t_e = divmod(x, 3)
                for cv in range(1 << K):
                    cb = bits_of(cv, K)
                    r_e = (cb[0] + 2 * cb[1]) % 3
                    for j in range(2, K):
                        r_e = (2 * r_e + cb[j]) % 3
                    ev = c.evaluate(bits_of(x, l_b) + cb, outs)
                    q1 = ev[0] + 2 * ev[1]
                    q2 = ev[2] + 2 * ev[3]
                    use_s2 = ev[4]
                    blk_g = sum(ev[5 + j] << j for j in range(len(outs) - 5))
                    assert q1 == r_e and q2 == (-t_e - r_e) % 3
                    assert use_s2 == (1 if t_e != r_e else 0)
                    assert blk_g == blk_e
                    checked += 1

    # 4. Exact Preprocess_2 & Reconstruct circuits + FULL end-to-end 2-server PIR simulation & exact SD check!
    for b in (1, 2, 3, 5):
        p_w = 2
        w_rec = 1 << p_w  # 4
        M = b * w_rec
        cp, _, p_outs = build_pp3_prep_s2(b, w_rec)
        assert cp.size(p_outs) == 3 * M == len(cp.nodes) - 3 * M
        cr, _, r_out = build_pp3_reconstruct(b, p_w)
        assert cr.size([r_out]) == 4 * M + 2 * b + 2 * w_rec - 7 == len(cr.nodes) - (2 * M + 1 + p_w + ((b - 1).bit_length() if b > 1 else 0))
        assert all(nd[0] != "not" for nd in cr.nodes)

        # Random DB: X[t][blk][u] for t in {0,1,2}, blk in [b], u in [w_rec]
        db = [[[rng.randint(0, 1) for _ in range(w_rec)] for _ in range(b)] for _ in range(3)]
        # Server 1 storage: 3*b contiguous blocks, block 3*blk + v = X[v][blk]
        ds1 = [db[v][blk] for blk in range(b) for v in range(3)]
        # Server 2 storage via actual Preprocess_2 circuit!
        flat_x = [db[v][blk][u] for v in range(3) for blk in range(b) for u in range(w_rec)]
        p_ev = cp.evaluate(flat_x, p_outs)
        y_arr = [[p_ev[(v * M) + blk * w_rec + u] for u in range(w_rec)] for v in range(3) for blk in range(b)]
        ds2 = [y_arr[v * b + blk] for blk in range(b) for v in range(3)]

        for K in (2, 3, 4):
            cq, xw, cw, q_outs = build_pp3_query(b, K)
            l_b = len(xw)
            dist_q1 = {}
            dist_q2 = {}
            for idx in range(3 * M):
                x = idx >> p_w
                i_low = idx & (w_rec - 1)
                blk_e, t_e = divmod(x, 3)
                c1 = [0, 0, 0]
                c2 = [0, 0, 0]
                for cv in range(1 << K):
                    cb = bits_of(cv, K)
                    ev = cq.evaluate(bits_of(x, l_b) + cb, q_outs)
                    q1 = ev[0] + 2 * ev[1]
                    q2 = ev[2] + 2 * ev[3]
                    use_s2 = ev[4]
                    blk_bits = ev[5:]
                    c1[q1] += 1
                    c2[q2] += 1
                    # Zero-gate server Answer: read block 3*blk + q_j for each blk in [b]
                    a1 = [bit for blk in range(b) for bit in ds1[3 * blk + q1]]
                    a2 = [bit for blk in range(b) for bit in ds2[3 * blk + q2]]
                    got = cr.evaluate(a1 + a2 + [use_s2] + bits_of(i_low, p_w) + blk_bits, [r_out])[0]
                    assert got == db[t_e][blk_e][i_low], f"PP3 E2E FAIL b={b} K={K} idx={idx} cv={cv}"
                    checked += 1
                dist_q1[idx] = tuple(c1)
                dist_q2[idx] = tuple(c2)
            # Verify exact privacy: Server 1 SD == 0, Server 2 max SD == 2^(-K) (in units of 2^K: sum|c-c'| / 2 == 1)
            assert len(set(dist_q1.values())) == 1
            for i1 in range(3):
                for i2 in range(i1 + 1, 3):
                    d1, d2 = dist_q2[i1 * w_rec], dist_q2[i2 * w_rec]
                    sd_num = sum(abs(a - b_) for a, b_ in zip(d1, d2)) // 2
                    assert sd_num == 1, f"SD mismatch: {d1} vs {d2}"
            checked += 1

    # 5. Exhaustive P1(b1) E2E simulation for b1 in {1, 2} at w_rec = 4
    for b1 in (1, 2):
        w_rec = 4
        M1 = b1 * w_rec
        n0 = 2 * M1
        cr1, _, rout1 = build_p1_reconstruct(b1, w_rec)
        assert cr1.size([rout1]) == 3 * (n0 - 1) == len(cr1.nodes) - ((n0 - 1).bit_length() + 2 * M1)
        db1 = [rng.randint(0, 1) for _ in range(n0)]
        a1 = [db1[2 * t] for t in range(M1)]
        a2 = [db1[2 * t + 1] for t in range(M1)]
        l1 = (n0 - 1).bit_length()
        for idx in range(n0):
            got = cr1.evaluate(bits_of(idx, l1) + a1 + a2, [rout1])[0]
            assert got == db1[idx]
            checked += 1

    # 6. Build and verify ACTUAL HEADLINE Query(1017252603, 128) (665 gates, 0 NOTs) + headline coverage/storage!
    cq_h, xw_h, cw_h, q_outs_h = build_pp3_query(HEADLINE_B, HEADLINE_K)
    assert cq_h.size(q_outs_h) == G_div3(HEADLINE_B) + 4 * HEADLINE_K + 3 == 665 == len(cq_h.nodes) - len(xw_h) - len(cw_h)
    assert all(nd[0] != "not" for nd in cq_h.nodes)
    l_h = len(xw_h)
    for x in [0, 1, 2, 3, 3 * HEADLINE_B - 3, 3 * HEADLINE_B - 2, 3 * HEADLINE_B - 1] + [rng.randrange(3 * HEADLINE_B) for _ in range(20)]:
        blk_e, t_e = divmod(x, 3)
        cb = [rng.randint(0, 1) for _ in range(HEADLINE_K)]
        r_e = (cb[0] + 2 * cb[1]) % 3
        for j in range(2, HEADLINE_K):
            r_e = (2 * r_e + cb[j]) % 3
        ev = cq_h.evaluate(bits_of(x, l_h) + cb, q_outs_h)
        q1 = ev[0] + 2 * ev[1]
        q2 = ev[2] + 2 * ev[3]
        use_s2 = ev[4]
        blk_g = sum(ev[5 + j] << j for j in range(len(q_outs_h) - 5))
        assert q1 == r_e and q2 == (-t_e - r_e) % 3 and use_s2 == (1 if t_e != r_e else 0) and blk_g == blk_e
        checked += 1

    p3 = pp3_point(HEADLINE_B, HEADLINE_K)
    p1 = p1_point(HEADLINE_B1)
    assert p3["n0"] + p1["n0"] == 100000000016384 >= 10**14
    assert p3["servers"][0]["S"] + p1["servers"][0]["S"] == 99999999950848 <= 10**14
    checked += 2
    return dict(passed=True, checked=checked)


# ----------------------------------------------------------------------------- Yukon CLI protocol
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
        ds = [{"x": d["x"], "a": str(d["a"]), "y": d["y"], "b": str(d["b"])} for d in direct_sums(k)]
        out = {"format": "cdp1", "mode": mode, "k": k, "count": len(pts), "pts": pts, "direct_sums": ds}
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
