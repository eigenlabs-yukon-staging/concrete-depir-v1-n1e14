"""Cost script: Balanced Parity-Split two-server PIR with 4 KiB records (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates exactly the cost theorem of proof.md (§0, §5)
for k = 1 (Half-DB base case) and all integers k >= 3 (Balanced Parity-Split PIR on 2k blocks of w = 32768 bits),
lists native points P1, P3, P4, P5, P6, and nominates Pareto-optimal direct sums at k = 14 (n = 10^14) setting
new records across S <= 1n (W = 37.50T), S <= 1.1n (W = 35.00T), and S <= 2n (W = 24.49T).

Parameters: k in {1} union {k >= 3}, w = 32768 = 2^15.
  k = 1 (Half-DB base case):
    n0 = 2 w
    per server (both identical): S = w, R = B = 1, U = w, GA = 0, GP = 0, Cq = 0, Ca = w
    client: GQ = 0, GR = 2 (2 w) + 2^9 + 2^9 - 7 = 132,089  (Factored-Chunk MUX, p_lo = p_hi = 8)
  k >= 3 (Balanced Parity-Split, b = k - 1 >= 2):
    n0 = 2 k w
    per server (both identical):
      S  = (2^k - 1) w,   R = B = 2,   U = 2 w,
      GA = 2 k - 4,       GP = (2^k - 3) w,   Cq = 2 (k - 1),   Ca = 2 w
    client:
      GQ = D_oh_minus(k) + 2 (k - 1)
      GR = 2 (k - 2) + (2^(p_lo + 1) - 4) + 4 (2 w + 2^(p_hi + 1) - 3) + 7
         = 2 k + 8 w + 2^(p_lo + 1) + 8 * 2^(p_hi) - 13     (p_lo = 7, p_hi = 8 -> 2k + 264,435)
    errors: perfect correctness, perfect privacy.
"""
import json
import random
import sys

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
            if table == 0b1100:
                return a
            if table == 0b0011:
                return self.NOT(a)
            if table == 0b1010:
                return b
            return self.NOT(b)
        if table == 0:
            return ZERO
        if table == 0b1111:
            return ONE
        key = ("g", table, a, b)
        if key not in self.memo:
            self.nodes.append(key)
            self.memo[key] = len(self.nodes) - 1
        return self.memo[key]

    def AND(self, a, b): return self.gate(0b1000, a, b)
    def OR(self, a, b): return self.gate(0b1110, a, b)
    def XOR(self, a, b): return self.gate(0b0110, a, b)
    def XNOR(self, a, b): return self.gate(0b1001, a, b)
    def NOR(self, a, b): return self.gate(0b0001, a, b)
    def ANDN(self, a, b): return self.gate(0b0100, a, b)  # a & ~b

    def MUX(self, s, a, b):
        """s ? b : a, as a XOR (s AND (a XOR b)): 3 gates."""
        return self.XOR(a, self.AND(s, self.XOR(a, b)))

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


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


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


def build_query(k):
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


def build_reconstruct(k, p_rec):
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


def point(k, w=W):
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


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(k, w) for k in K_PARAMS]


def nominated_direct_sums(grid_k):
    """Pareto-optimal direct sums at grid size n = 10^grid_k (at most 8 per §5.3)."""
    n = 10 ** grid_k
    M = (n + W - 1) // W
    ds = []
    # 1. Best S <= 2.0n: a*P5 + b*P4 (10a + 8b >= M, 31a + 15b <= floor(2n/W))
    cap2 = (2 * n) // W
    a = max(1, (8 * cap2 - 15 * M) // (8 * 31 - 15 * 10))
    while True:
        b = (M - 10 * a + 7) // 8
        if b >= 1 and 31 * a + 15 * b <= cap2 and 10 * a + 8 * b >= M:
            a += 1
        else:
            a -= 1
            break
    if a >= 1:
        b = (M - 10 * a + 7) // 8
        if b >= 1:
            ds.append(["P5", a, "P4", b])

    # 2. Best S <= 1.1n and S <= 1.0n: a*P3 + b*P1 (6a + 2b >= M, 7a + b <= floor(sigma*n/W))
    for num, den in ((11, 10), (1, 1)):
        cap_blk = (n * num // den) // W
        a = max(1, (2 * cap_blk - M) // 8)
        while True:
            b = (M - 6 * a + 1) // 2
            if b >= 1 and 7 * a + b <= cap_blk and 6 * a + 2 * b >= M:
                a += 1
            else:
                a -= 1
                break
        if a >= 1:
            b = (M - 6 * a + 1) // 2
            if b >= 1:
                ds.append(["P3", a, "P1", b])

    # 3. Intermediate S = 1.5n (a*P4 + b*P3) and S = 2.5n (a*P5 + b*P4)
    cap15 = (3 * n // 2) // W
    a = max(1, (6 * cap15 - 7 * M) // (6 * 15 - 7 * 8))
    while True:
        b = (M - 8 * a + 5) // 6
        if b >= 1 and 15 * a + 7 * b <= cap15 and 8 * a + 6 * b >= M:
            a += 1
        else:
            a -= 1
            break
    if a >= 1:
        b = (M - 8 * a + 5) // 6
        if b >= 1:
            ds.append(["P4", a, "P3", b])

    cap25 = (5 * n // 2) // W
    a = max(1, (8 * cap25 - 15 * M) // (8 * 31 - 15 * 10))
    while True:
        b = (M - 10 * a + 7) // 8
        if b >= 1 and 31 * a + 15 * b <= cap25 and 10 * a + 8 * b >= M:
            a += 1
        else:
            a -= 1
            break
    if a >= 1:
        b = (M - 10 * a + 7) // 8
        if b >= 1:
            ds.append(["P5", a, "P4", b])

    return ds


def direct_sums(grid_size=None, pts=None):
    """Pareto-optimal nominated direct sums in rules.md §9 {n, X, a, Y, b} format."""
    ks = [14] if grid_size is None else [k for k in range(9, 25) if 10 ** k == grid_size]
    out = []
    for gk in ks:
        n_val = 10 ** gk
        for x_id, a_val, y_id, b_val in nominated_direct_sums(gk):
            out.append({"n": n_val, "X": x_id, "a": a_val, "Y": y_id, "b": b_val})
    return out


# ----------------------------------------------------------------------------- Small-case verification
def small_case_test():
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
        cq, pos_w, z0_w, z1_w, q1e_w, q2e_w = build_query(k)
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
        cr, ctrl_w, data_w, out_r = build_reconstruct(k, 4)
        assert cr.size([out_r]) == GR_ps(k, 4)
        cq, _, _, _, q1e_w, q2e_w = build_query(k)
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


def _yukon_entrypoint():
    raw = sys.stdin.read().strip()
    if not raw:
        for pt in native_points():
            s = pt["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(pt["params"], f"n0={pt['n0']}", f"W={Wv}", f"S={s['S']}",
                  f"C={s['Cq'] + s['Ca']}", f"L={pt['GQ'] + pt['GR']}", f"P={s['S'] + s['GP']}")
        return
    req = json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        print(json.dumps(small_case_test()))
    elif mode == "size":
        grid_k = int(req["k"])
        pts = native_points()
        out = []
        for pt in pts:
            s1, s2 = pt["servers"][0], pt["servers"][1]
            out.append({
                "id": f"P{pt['params']['k']}",
                "n0": str(pt["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(pt["GQ"]),
                "gr": str(pt["GR"]),
                "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
                "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
            })
        ds = direct_sums(10 ** grid_k)
        print(json.dumps({"mode": "size", "k": grid_k, "count": len(out), "pts": out, "direct_sums": ds}))
    else:
        raise ValueError(f"unknown mode: {mode!r}")


if __name__ == "__main__":
    _yukon_entrypoint()
