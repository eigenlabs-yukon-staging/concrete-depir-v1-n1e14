"""Cost script: 3D-Cube two-server PIR with range-aware 1-hot decoding (rules.md revision 6.4).

Standard library only, exact integers, deterministic. It evaluates exactly the expressions of the cost theorem
in proof.md (§5) and lists the native points of the submission. Dec(c) (the 1-hot decoder gate count for the
third dimension c >= 3) is a procedure-defined count (rules §3, §8): the exact number of gates of
build_decode_onehot_msb(c) that feed an output. small_case_test() evaluates the exact built query, answer, and
reconstruction circuits on small parameters against direct specifications and checks 100% branch coverage of
build_decode_onehot_msb over all listed parameters.

Parameters: integers p >= 2, q >= 2, c >= 3; put a = 2^p, b = 2^q, n0 = a * b * c.
    per server (both identical):
      S = n0,  R = B = ceil(n0 / w),  U = n0,
      GA = 4*a*b*c + 4*b*c - a - b - c,  GP = 0,
      Cq = a + b + c,  Ca = a + b + c
    client:
      GQ = 2*(a - 2) + 2*(b - 2) + Dec(c) + (a + b + c)
      GR = 3*(a + b + c) - 1
    errors: perfect correctness, perfect privacy.
"""

W = 32768
ZERO, ONE = -1, -2


def ceil_div(x, y):
    return (x + y - 1) // y


class Circuit:
    """Gate-level builder identical to checkers/reference_circuits.py."""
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


def lgate(c, table, a, b):
    """Apply a 2-input Boolean truth table to signed literals (wire, neg), returning an unnegated wire (id, 0)."""
    wa, na = a
    wb, nb = b
    if na:
        table = sum(((table >> (2 * (1 - x) + y)) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    if nb:
        table = sum(((table >> (2 * x + (1 - y))) & 1) << (2 * x + y) for x in (0, 1) for y in (0, 1))
    return (c.gate(table, wa, wb), 0)


def decode_onehot_msb(c, x_bits, m, _branch_counts=None):
    """Range-aware MSB-to-LSB 1-hot decoder for unsigned binary x in [0, m), m >= 3.

    For each val in [0, m), the exact minimal prime implicant on [0, m) keeps every 1-bit k of val
    (literal (x_k, 0)) and every 0-bit k of val with val + 2^k < m (literal (x_k, 1)), ordered from
    MSB down to LSB. Prefix conjunctions are memoized so shared prefixes reuse gates. Because m >= 3,
    val = 0 always retains at least two literals (k = 0 and k = 1), and every val >= 1 has at least one
    positive literal; hence every returned output is an unnegated wire (neg == 0) with zero standalone NOTs.
    """
    if m < 3:
        raise ValueError("decode_onehot_msb requires m >= 3")

    def _hit(tag):
        if _branch_counts is not None:
            _branch_counts[tag] = _branch_counts.get(tag, 0) + 1

    w = (m - 1).bit_length()
    memo = {}

    def conj(lits):
        if len(lits) == 1:
            _hit("conj_len1")
            return lits[0]
        if lits in memo:
            _hit("conj_memo_hit")
            return memo[lits]
        _hit("conj_new_gate")
        prev = conj(lits[:-1])
        res = lgate(c, 0b1000, prev, lits[-1])
        memo[lits] = res
        return res

    out = []
    for val in range(m):
        lits = []
        for k in range(w - 1, -1, -1):
            if (val >> k) & 1:
                _hit("bit_one")
                lits.append((x_bits[k], 0))
            elif val + (1 << k) < m:
                _hit("bit_zero_keep")
                lits.append((x_bits[k], 1))
            else:
                _hit("bit_zero_drop")
        w_id, neg = conj(tuple(lits))
        assert neg == 0
        out.append(w_id)
    return out


_DEC = {}


def Dec(m):
    """Exact gate count of decode_onehot_msb on m >= 3 (procedure-defined count, §4.3)."""
    if m < 3:
        raise ValueError("Dec requires m >= 3")
    if m not in _DEC:
        c = Circuit()
        w = (m - 1).bit_length()
        x = [c.input() for _ in range(w)]
        e = decode_onehot_msb(c, x, m)
        _DEC[m] = c.size(e)
    return _DEC[m]


def build_query(p, q, c_dim):
    """Exact query circuit of proof.md §4.3 for a = 2^p, b = 2^q, c_dim >= 3.
    Inputs: index i (p + q + ceil(log2 c_dim) wires, LSB first) and coins z (a + b + c_dim wires).
    Outputs: client state e = (e_a, e_b, e_c) (a + b + c_dim unnegated wires) and q2 = z XOR e."""
    if p < 2 or q < 2 or c_dim < 3:
        raise ValueError("requires p >= 2, q >= 2, c >= 3")
    a, b = 1 << p, 1 << q
    wc = (c_dim - 1).bit_length()
    circ = Circuit()
    i_w = [circ.input() for _ in range(p + q + wc)]
    z_w = [circ.input() for _ in range(a + b + c_dim)]
    ea = decode_onehot_msb(circ, i_w[:p], a)
    eb = decode_onehot_msb(circ, i_w[p:p + q], b)
    ec = decode_onehot_msb(circ, i_w[p + q:], c_dim)
    e_all = ea + eb + ec
    q2 = [circ.XOR(zj, ej) for zj, ej in zip(z_w, e_all)]
    return circ, i_w, z_w, e_all, q2


def build_answer(a, b, c_dim):
    """Exact answer circuit of proof.md §4.2 for arbitrary a, b, c_dim >= 2."""
    circ = Circuit()
    qx = [circ.input() for _ in range(a)]
    qy = [circ.input() for _ in range(b)]
    qz = [circ.input() for _ in range(c_dim)]
    D = [[[circ.input() for _ in range(c_dim)] for _ in range(b)] for _ in range(a)]
    t = [[None] * c_dim for _ in range(b)]
    for y in range(b):
        for z in range(c_dim):
            acc = circ.AND(qx[0], D[0][y][z])
            for x in range(1, a):
                acc = circ.XOR(acc, circ.AND(qx[x], D[x][y][z]))
            t[y][z] = acc
    outY = []
    for y in range(b):
        acc = circ.AND(qz[0], t[y][0])
        for z in range(1, c_dim):
            acc = circ.XOR(acc, circ.AND(qz[z], t[y][z]))
        outY.append(acc)
    outZ = []
    for z in range(c_dim):
        acc = circ.AND(qy[0], t[0][z])
        for y in range(1, b):
            acc = circ.XOR(acc, circ.AND(qy[y], t[y][z]))
        outZ.append(acc)
    p_yz = [[circ.AND(qy[y], qz[z]) for z in range(c_dim)] for y in range(b)]
    outX = []
    for x in range(a):
        acc = None
        for y in range(b):
            for z in range(c_dim):
                term = circ.AND(p_yz[y][z], D[x][y][z])
                acc = term if acc is None else circ.XOR(acc, term)
        outX.append(acc)
    d_flat = [D[x][y][z] for x in range(a) for y in range(b) for z in range(c_dim)]
    return circ, qx + qy + qz, d_flat, outX + outY + outZ


def build_reconstruct(a, b, c_dim):
    """Exact reconstruction circuit of proof.md §4.4: inputs client state e (a+b+c wires) and
    answers a1, a2 (a+b+c wires each); outputs reconstructed database bit."""
    m = a + b + c_dim
    circ = Circuit()
    e_w = [circ.input() for _ in range(m)]
    a1_w = [circ.input() for _ in range(m)]
    a2_w = [circ.input() for _ in range(m)]
    acc = None
    for eu, u1, u2 in zip(e_w, a1_w, a2_w):
        term = circ.AND(eu, circ.XOR(u1, u2))
        acc = term if acc is None else circ.XOR(acc, term)
    return circ, e_w, a1_w, a2_w, acc


# ----------------------------------------------------------------------------- the cost theorem (§5)
def point(p, q, c_dim, w=W):
    if p < 2 or q < 2 or c_dim < 3:
        raise ValueError("needs integers p >= 2, q >= 2, c >= 3")
    a, b = 1 << p, 1 << q
    n0 = a * b * c_dim
    R = ceil_div(n0, w)
    GA = 4 * a * b * c_dim + 4 * b * c_dim - a - b - c_dim
    Cq = a + b + c_dim
    Ca = a + b + c_dim
    server = dict(S=n0, R=R, B=R, U=n0, GA=GA, GP=0, Cq=Cq, Ca=Ca)
    GQ = 2 * (a - 2) + 2 * (b - 2) + Dec(c_dim) + (a + b + c_dim)
    GR = 3 * (a + b + c_dim) - 1
    return dict(
        family="cube-3d",
        variant="cube-3d-pow2-range-onehot",
        params=dict(p=p, q=q, c=c_dim),
        source_stated=True,
        n0=n0,
        servers=[dict(server), dict(server)],
        GQ=GQ,
        GR=GR,
        kc="perfect",
        kp="perfect",
    )


# Native points declared by this submission, including the headline n = 10^14 point (p=16, q=15, c=46567).
PARAMS = [
    (10, 10, 954),      # n0 ~ 1.00e9
    (12, 11, 11921),    # n0 ~ 1.00e11
    (13, 13, 14902),    # n0 ~ 1.00e12
    (15, 14, 18627),    # n0 ~ 1.00e13
    (16, 15, 46567),    # n0 = 100,001,871,036,416 >= 10^14 (headline)
    (17, 17, 58208),    # n0 ~ 1.00e15
]


def native_points(grid_sizes=None, cap=None, w=W):
    return [point(p, q, c_dim, w) for p, q, c_dim in PARAMS]


# ----------------------------------------------------------------------------- small-case test (rules §8.5)
SMALL_DECODER_CASES = [3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 15, 16, 17]
SMALL_PROTOCOL_CASES = [(2, 2, 3), (2, 2, 4), (2, 2, 5), (2, 3, 3), (3, 2, 3)]


def branch_coverage_report(cases=SMALL_DECODER_CASES, target_params=None):
    if target_params is None:
        target_params = PARAMS
    per_exh = {}
    per_cases = {}
    for m in cases:
        bc = {}
        c = Circuit()
        x = [c.input() for _ in range((m - 1).bit_length())]
        decode_onehot_msb(c, x, m, _branch_counts=bc)
        for name, cnt in bc.items():
            per_exh[name] = per_exh.get(name, 0) + cnt
            per_cases.setdefault(name, []).append((m, cnt))
    per_par = {}
    for p, q, c_dim in target_params:
        for m in (1 << p, 1 << q, c_dim):
            bc = {}
            c = Circuit()
            x = [c.input() for _ in range((m - 1).bit_length())]
            decode_onehot_msb(c, x, m, _branch_counts=bc)
            for name, cnt in bc.items():
                per_par[name] = per_par.get(name, 0) + cnt
    missing = sorted(set(per_par) - set(per_exh))
    assert not missing, ("uncovered_branches_in_PARAMS", missing)
    return [
        {
            "branch": name,
            "exhaustive_firings": per_exh.get(name, 0),
            "params_firings": per_par.get(name, 0),
            "exhaustive_cases": per_cases.get(name, []),
        }
        for name in sorted(set(per_exh) | set(per_par))
    ]


def small_case_test():
    """Exhaustively verify decode_onehot_msb, build_query, build_answer, build_reconstruct, and
    end-to-end 3D-Cube two-server PIR retrieval on small parameters."""
    branch_coverage_report()
    checked = 0

    # 1. Exhaustive verification of decode_onehot_msb on EVERY valid input x in [0, m)
    for m in SMALL_DECODER_CASES:
        c = Circuit()
        w = (m - 1).bit_length()
        x = [c.input() for _ in range(w)]
        e = decode_onehot_msb(c, x, m)
        sz = c.size(e)
        assert sz == Dec(m)
        if m & (m - 1) == 0:
            assert sz == 2 * (m - 2), (m, sz)
        for xv in range(m):
            xb = [(xv >> k) & 1 for k in range(w)]
            got = c.evaluate(xb, e)
            want = [1 if j == xv else 0 for j in range(m)]
            assert got == want, ("decode_onehot", m, xv, got, want)
            checked += m

    # 2. Exact gate count verification and end-to-end PIR protocol checks on SMALL_PROTOCOL_CASES
    h = 0x243F6A8885A308D3
    for p, q, c_dim in SMALL_PROTOCOL_CASES:
        a, b = 1 << p, 1 << q
        n0 = a * b * c_dim
        cq, iw, zw, ew, q2w = build_query(p, q, c_dim)
        want_gq = 2 * (a - 2) + 2 * (b - 2) + Dec(c_dim) + (a + b + c_dim)
        assert cq.size(ew + q2w) == want_gq, ("GQ", p, q, c_dim, cq.size(ew + q2w), want_gq)

        ca, qa_w, da_w, outa_w = build_answer(a, b, c_dim)
        want_ga = 4 * a * b * c_dim + 4 * b * c_dim - a - b - c_dim
        assert ca.size(outa_w) == want_ga, ("GA", a, b, c_dim, ca.size(outa_w), want_ga)

        cr, er_w, a1r_w, a2r_w, outr_w = build_reconstruct(a, b, c_dim)
        want_gr = 3 * (a + b + c_dim) - 1
        assert cr.size([outr_w]) == want_gr, ("GR", a, b, c_dim, cr.size([outr_w]), want_gr)

        # Build a deterministic database of n0 bits and verify EVERY index i in [0, n0) end-to-end!
        db = []
        for _ in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            db.append((h >> 33) & 1)
        # Reorder db into build_answer's d_flat order: D[x][y][z] = db[x + a*y + a*b*z]
        d_flat = [db[x + a * y + a * b * z] for x in range(a) for y in range(b) for z in range(c_dim)]
        m_q = a + b + c_dim
        for idx in range(n0):
            h = (h * 6364136223846793005 + 1442695040888963407) & ((1 << 64) - 1)
            z_bits = [(h >> (j % 64)) & 1 for j in range(m_q)]
            # Also test all-zero and all-one masks on the first two indices
            if idx == 0:
                z_bits = [0] * m_q
            elif idx == 1:
                z_bits = [1] * m_q
            ib = [(idx >> k) & 1 for k in range(len(iw))]
            q_out = cq.evaluate(ib + z_bits, ew + q2w)
            e_state = q_out[:m_q]
            q2_bits = q_out[m_q:]
            a1_bits = ca.evaluate(z_bits + d_flat, outa_w)
            a2_bits = ca.evaluate(q2_bits + d_flat, outa_w)
            got_bit = cr.evaluate(e_state + a1_bits + a2_bits, [outr_w])[0]
            assert got_bit == db[idx], ("e2e", p, q, c_dim, idx, got_bit, db[idx])
            checked += 1

    # 3. Verify exact headline decoder count Dec(46567) matches build_decode_onehot_msb on sampled inputs
    c_hl = Circuit()
    w_hl = (46567 - 1).bit_length()
    x_hl = [c_hl.input() for _ in range(w_hl)]
    e_hl = decode_onehot_msb(c_hl, x_hl, 46567)
    assert c_hl.size(e_hl) == Dec(46567) == 93197
    for xv in (0, 1, 2, 32767, 32768, 46565, 46566):
        xb = [(xv >> k) & 1 for k in range(w_hl)]
        got = c_hl.evaluate(xb, e_hl)
        assert sum(got) == 1 and got[xv] == 1
        checked += 1

    return checked


# --- Yukon llm-verifier Docker initial_runs entrypoint (stdin JSON -> stdout JSON) ---
def _yukon_entrypoint():
    import json as _json, sys as _sys
    raw = _sys.stdin.read().strip()
    if not raw:
        for pt in native_points():
            s = pt["servers"][0]
            Wv = W * s["R"] + s["GA"]
            print(pt["params"], "n0=%d" % pt["n0"], "W=%d" % Wv, "S=%d" % s["S"],
                  "C=%d" % (s["Cq"] + s["Ca"]), "L=%d" % (pt["GQ"] + pt["GR"]),
                  "P=%d" % (s["S"] + s["GP"]))
        return
    req = _json.loads(raw)
    mode = req.get("mode")
    if mode == "small_case_test":
        checked = small_case_test()
        rows = branch_coverage_report()
        out = {
            "mode": "small_case_test",
            "passed": True,
            "checked": checked,
            "branches_covered": all(r["exhaustive_firings"] > 0 for r in rows if r["params_firings"] > 0),
            "branch_coverage": rows,
        }
        print(_json.dumps(out))
    elif mode == "size":
        k = int(req["k"])
        pts = native_points()
        out = []
        for pt in pts:
            s1, s2 = pt["servers"][0], pt["servers"][1]
            pr = pt["params"]
            out.append({
                "id": f"p{pr['p']}q{pr['q']}c{pr['c']}",
                "n0": str(pt["n0"]),
                "s1": [str(s1[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "s2": [str(s2[f]) for f in ("S", "R", "B", "U", "GA", "GP", "Cq", "Ca")],
                "gq": str(pt["GQ"]),
                "gr": str(pt["GR"]),
                "kc": "p" if pt["kc"] == "perfect" else str(pt["kc"]),
                "kp": "p" if pt["kp"] == "perfect" else str(pt["kp"]),
            })
        print(_json.dumps({"mode": "size", "k": k, "count": len(out), "pts": out}))
    else:
        raise ValueError(f"unknown mode: {mode}")


if __name__ == "__main__":
    _yukon_entrypoint()
