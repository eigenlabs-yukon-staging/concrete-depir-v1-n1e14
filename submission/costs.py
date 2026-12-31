"""Cost script: Zero-Address-Gate Power-of-2 Four-Russians b-row CGKS PIR (rules.md rev 6.4).

Standard library only, exact integers, deterministic. Evaluates exactly the cost theorem of proof.md (§0, §5)
for all integers b >= 1, g >= 2, p >= 15 (c = 2^p, c_blk = 2^(p - 15), m = b * g, n0 = b * g * c):
  Server (both servers identical):
    S = 2^b * g * c,   R = B = g * c_blk,   U = g * c,
    GA = (g - 1) * c,  GP = (2^b - 1 - b) * g * c,   Cq = b * g,   Ca = c
  Client:
    GQ = D_oh(b * g) + b * g
    GR = 3 * c + 2^(p_hi + 1) + 2^(p_lo + 1) - 7   (p_lo = floor(p / 2), p_hi = p - p_lo)
  Errors: perfect correctness, perfect privacy.
"""
import json
import sys

W = 32768


def ceil_div(a, b):
    return (a + b - 1) // b


def onehot_exact_gates(m):
    """Exact gate count D_oh(m) of the range-aware MSB-to-LSB one-hot decoder for x in [0, m), m >= 2 (§4.3)."""
    assert m >= 2
    nb = (m - 1).bit_length()
    total = 0
    for k in range(nb - 1):
        step = 1 << k
        cnt = (m - 1 + step) // (2 * step)
        total += 2 * cnt
        if cnt >= 1 and 3 * step >= m:
            total -= 1
    return total


def GR_formula(p):
    c_len = 1 << p
    p_lo = p // 2
    p_hi = p - p_lo
    return 3 * c_len + (1 << (p_hi + 1)) + (1 << (p_lo + 1)) - 7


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


def bits_of(value, width):
    return [(value >> p) & 1 for p in range(width)]


# ----------------------------------------------------------------------------- Explicit circuits (§4.1 - §4.4)
def build_prep_group_1bit(b):
    """Preprocess one group of b rows (1 column): slot 0 = ZERO, all 2^b - 1 nonzero XORs in 2^b - 1 - b gates (§4.1)."""
    c = Circuit()
    X = [c.input() for _ in range(b)]
    outs = {0: ZERO}
    for u in range(1, 1 << b):
        if (u & (u - 1)) == 0:
            outs[u] = X[u.bit_length() - 1]
        else:
            lb = u & -u
            outs[u] = c.XOR(outs[u ^ lb], outs[lb])
    return c, X, [outs[u] for u in range(1 << b)]


def decode_onehot_msb_exact(c, x, m):
    """Range-aware MSB-to-LSB one-hot decoder for x in [0, m), m >= 2 (§4.3)."""
    assert m >= 2
    nb = (m - 1).bit_length()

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
        if table == 0: return (ZERO, 0)
        if table == 15: return (ZERO, 1)
        if table == 0b1100: return (wa, 0)
        if table == 0b0011: return (wa, 1)
        if table == 0b1010: return (wb, 0)
        if table == 0b0101: return (wb, 1)
        if allow_neg_out and (table & 1):
            return (c.gate(table ^ 15, wa, wb), 1)
        return (c.gate(table, wa, wb), 0)

    states = [(0, (ZERO, 1))]
    for k in range(nb - 1, -1, -1):
        xk = (x[k], 0)
        step = 1 << k
        nxt = []
        for val, lit in states:
            if val + step >= m:
                nxt.append((val, lit))
            else:
                nxt.append((val, lgate(0b0100, lit, xk, allow_neg_out=True)))
                if val == 0 and 3 * step >= m:
                    nxt.append((val + step, xk))
                else:
                    nxt.append((val + step, lgate(0b1000, lit, xk, allow_neg_out=True)))
        states = nxt
    return [lit for _, lit in states], lgate


def build_query(b, g):
    """Query circuit of proof.md §4.3: inputs row (ceil(log2(b*g)) wires) and z (b*g wires); outputs q2 = z XOR e_row."""
    m = b * g
    nb = (m - 1).bit_length()
    c = Circuit()
    row = [c.input() for _ in range(nb)]
    z = [c.input() for _ in range(m)]
    v_lits, lgate = decode_onehot_msb_exact(c, row, m)
    q2 = []
    for r in range(m):
        w, neg = lgate(0b0110, (z[r], 0), v_lits[r], allow_neg_out=False)
        assert neg == 0
        q2.append(w)
    return c, row, z, q2


def build_answer_logic(g, c_len):
    """Answer circuit logic of proof.md §4.2: 0 address gates, 0 masking gates, (g - 1) * c_len pure XOR gates."""
    assert g >= 2 and c_len >= 1
    c = Circuit()
    r_blk = [[c.input() for _ in range(c_len)] for _ in range(g)]
    acc = [r_blk[0][col] for col in range(c_len)]
    for j in range(1, g):
        for col in range(c_len):
            acc[col] = c.XOR(acc[col], r_blk[j][col])
    return c, r_blk, acc


def _build_mux_tree(c, strings, t):
    items = list(strings)
    level = 0
    while len(items) > 1:
        nxt = []
        for a in range(0, len(items) - 1, 2):
            nxt.append([c.MUX(t[level], u, v) for u, v in zip(items[a], items[a + 1])])
        if len(items) % 2:
            nxt.append(items[-1])
        items, level = nxt, level + 1
    return items[0]


def build_reconstruct(p):
    """Factored-chunk XOR + multiplexer reconstruction circuit of proof.md §4.4 for c = 2^p (p >= 4)."""
    assert p >= 4
    c_len = 1 << p
    p_lo = p // 2
    p_hi = p - p_lo
    q_c = 1 << p_hi
    chunk_sz = 1 << p_lo
    c = Circuit()
    a1 = [c.input() for _ in range(c_len)]
    a2 = [c.input() for _ in range(c_len)]
    col_lo = [c.input() for _ in range(p_lo)]
    col_hi = [c.input() for _ in range(p_hi)]
    d = [c.XOR(a1[u], a2[u]) for u in range(c_len)]
    e = [
        c.gate(0b0001, col_lo[0], col_lo[1]),
        c.gate(0b0100, col_lo[0], col_lo[1]),
        c.gate(0b0010, col_lo[0], col_lo[1]),
        c.gate(0b1000, col_lo[0], col_lo[1]),
    ]
    for bit in range(2, p_lo):
        e = [c.gate(0b0100, w, col_lo[bit]) for w in e] + [c.AND(w, col_lo[bit]) for w in e]
    y = []
    for j in range(q_c):
        acc = c.AND(e[0], d[j * chunk_sz])
        for u in range(1, chunk_sz):
            acc = c.XOR(acc, c.AND(e[u], d[j * chunk_sz + u]))
        y.append([acc])
    out = _build_mux_tree(c, y, col_hi)[0]
    return c, a1, a2, col_lo, col_hi, out


# ----------------------------------------------------------------------------- Cost theorem & native points
def point(b, g, p, w=W):
    if b < 1 or g < 2 or p < 15:
        raise ValueError("requires integers b >= 1, g >= 2, p >= 15")
    c_len = 1 << p
    c_blk = c_len // w
    m = b * g
    n0 = m * c_len
    slots = 1 << b
    server = dict(
        S=slots * g * c_len,
        R=g * c_blk,
        B=g * c_blk,
        U=g * c_len,
        GA=(g - 1) * c_len,
        GP=(slots - 1 - b) * g * c_len,
        Cq=m,
        Ca=c_len,
    )
    return dict(
        family="four-russians-cgks",
        variant="fr2p-b-cgks",
        params=dict(b=b, g=g, p=p),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=onehot_exact_gates(m) + m,
        GR=GR_formula(p),
        kc="perfect",
        kp="perfect",
    )


def _best_gp(N, b):
    best = None
    for p in range(15, 60):
        c_len = 1 << p
        g = ceil_div(N, b * c_len)
        if g < 2:
            continue
        comm = b * g + c_len
        if best is None or comm < best[0]:
            best = (comm, g, p)
    return best[1], best[2]


# 13 native points at n = 10^14 spanning b = 1..13 (S from 2.00n to 630.2n, W from 200T down to 15.38T, all C = 20.31M!)
PARAMS = [(b, *_best_gp(10 ** 14, b)) for b in range(1, 14)]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(b, g, p, w) for b, g, p in PARAMS]


# ----------------------------------------------------------------------------- Small-case verification
def small_case_test():
    checked = 0
    # 1. Preprocess exact (2^b - 1 - b) gates for b = 1..6 (with slot 0 == constant ZERO)
    for b in range(1, 7):
        cp, X, outs = build_prep_group_1bit(b)
        assert cp.size(outs) == (1 << b) - 1 - b
        assert outs[0] == ZERO
        for x_int in range(1 << b):
            xb = bits_of(x_int, b)
            got = cp.evaluate(xb, outs)
            for u in range(1 << b):
                want = 0
                for j in range(b):
                    if (u >> j) & 1:
                        want ^= xb[j]
                assert got[u] == want
            checked += 1

    # 2. Query exact closed-form GQ for m = 2..32 + exhaustive every-(row, z) check on m in {2, 3, 4, 6}
    for m in range(2, 33):
        nb = (m - 1).bit_length()
        cq, row_w, z_w, q2_w = build_query(1, m)
        assert cq.size(q2_w) == onehot_exact_gates(m) + m
        if m <= 6:
            for rv in range(m):
                rb = bits_of(rv, nb)
                for z_i in range(1 << m):
                    zb = bits_of(z_i, m)
                    out = cq.evaluate(rb + zb, q2_w)
                    assert out == [zb[r] ^ (1 if r == rv else 0) for r in range(m)]
                    checked += 1
        else:
            for rv in range(m):
                out = cq.evaluate(bits_of(rv, nb) + [0] * m, q2_w)
                assert out == [1 if r == rv else 0 for r in range(m)]
                checked += 1

    # 3. Answer exact GA = (g - 1) * c_len and GR for p = 4..7
    for g in (2, 3, 5, 8):
        for c_len in (1, 4, 16):
            ca, _, acc = build_answer_logic(g, c_len)
            assert ca.size(acc) == (g - 1) * c_len
            checked += 1
    for p in (4, 5, 6, 7):
        cr, _, _, _, _, out_r = build_reconstruct(p)
        assert cr.size([out_r]) == GR_formula(p)
        checked += 1

    # 4. End-to-end two-server PIR simulation across b in {1, 2, 3, 4} (including u = 0^b zero-slot reads!)
    h = 0xBB67AE8584CAA73B
    for b, g, p in [(1, 4, 4), (2, 3, 4), (3, 2, 4), (4, 2, 4)]:
        c_len = 1 << p
        m = b * g
        n0 = m * c_len
        cq, _, _, q2_w = build_query(b, g)
        ca, _, acc = build_answer_logic(g, c_len)
        cr, _, _, _, _, out_r = build_reconstruct(p)
        db = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db.append((h >> 33) & 1)
        # Build power-of-two slot tables: slots[j][0] = 0^c_len, slots[j][u] = XOR_{r in u} row[b*j + r]
        slots = []
        for j in range(g):
            rows = [db[(b * j + r) * c_len : (b * j + r + 1) * c_len] for r in range(b)]
            grp = [[0] * c_len]
            for u in range(1, 1 << b):
                row_u = [0] * c_len
                for r in range(b):
                    if (u >> r) & 1:
                        for col in range(c_len):
                            row_u[col] ^= rows[r][col]
                grp.append(row_u)
            slots.append(grp)

        def server_answer(q_vec):
            read_rows = []
            for j in range(g):
                u_val = sum(q_vec[b * j + r] << r for r in range(b))
                assert 0 <= u_val < (1 << b)
                read_rows.extend(slots[j][u_val])
            return ca.evaluate(read_rows, acc)

        nb = (m - 1).bit_length()
        p_lo = p // 2
        p_hi = p - p_lo
        for trial in range(48):
            idx = (trial * 17 + 3) % n0
            col = idx & (c_len - 1)
            row = idx >> p
            if trial == 0:
                z_vec = [0] * m  # force u = 0^b on every group of Server 1 and all but one group of Server 2!
            else:
                z_vec = []
                for _ in range(m):
                    h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
                    z_vec.append((h >> 33) & 1)
            q1 = z_vec
            q2 = cq.evaluate(bits_of(row, nb) + z_vec, q2_w)
            a1 = server_answer(q1)
            a2 = server_answer(q2)
            got = cr.evaluate(a1 + a2 + bits_of(col & ((1 << p_lo) - 1), p_lo) + bits_of(col >> p_lo, p_hi), [out_r])[0]
            assert got == db[idx], f"mismatch at b={b} g={g} p={p} idx={idx}"
            checked += 1

    return dict(passed=True, checked=checked)


# ----------------------------------------------------------------------------- Yukon CLI protocol
def _fmt_pt(pt):
    b, g, p = pt["params"]["b"], pt["params"]["g"], pt["params"]["p"]
    def sv(s):
        return [str(s[k]) for k in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")]
    return {
        "id": f"b{b}g{g}p{p}",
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
        out = {"mode": mode, "k": k, "count": len(pts), "pts": pts}
        if k == 14:
            out["nominations"] = []
        print(json.dumps(out))
        return
    raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    main()
