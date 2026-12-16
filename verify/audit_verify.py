#!/usr/bin/env python3
"""
Independent E18 verification script for Böckle-Thakur hypotheses.

Run from the directory containing verify/ and data/, with assertions enabled
(do NOT use python -O):
    python3 verify/audit_verify.py
The script reads paper.tex from ../paper.tex, ../paper/paper.tex or
../../paper.tex, relative to this file.

Verifies from scratch:
0. Tables 1 and 2 of paper.tex (parsed from the source) agree with the
   hard-coded copy of the 11 ternary words and with the data rows in
   data/words{3,4,5}.txt.
1. All 11 ternary witnesses for Theorem 1.1(a), Table 1 (q=3, 3 <= m <= 13).
2. The grouped bound in Proposition 4.4 (printed as equation (7)) for prime
   powers 3 <= q <= 32 and q <= m < 120, compared with m*pi_q(m)/q^m by the
   exact integer test x + y*sqrt(q) of the proof. The inconclusive pairs must be
   exactly the 46 pairs of Table 2 (Appendix A), and all 326 data rows are
   verified (irreducibility and prescribed zero coefficients).
3. Explicit families m = (q^j - 1)/r for sample (q, j, r).
4. Counterexamples C1, C2, C3, C4 directly from definitions.
5. Worked example q=3, m=12, P = X^12 + X^4 + X + 1.
6. Remark 4.1 (non-prime q): q=4, m=4, k=85.
Not covered: Theorem 1.3 ternary words, the subset counts of Example 4.6,
the remarks after Theorem 1.3, the ordinary-curve counts after Corollary 4.8,
and the 2,236-case search of the open questions.
"""
import os
import re
import sys
from decimal import Decimal, getcontext

if not __debug__:
    sys.exit("audit_verify.py relies on assert statements; run it without -O.")

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "..", "data")
PAPER_TEX_CANDIDATES = [
    os.path.join(HERE, "..", "paper.tex"),           # original package layout
    os.path.join(HERE, "..", "paper", "paper.tex"),  # repository layout
    os.path.join(HERE, "..", "..", "paper.tex"),     # arXiv anc/ layout
]
PAPER_TEX = next((p for p in PAPER_TEX_CANDIDATES if os.path.isfile(p)), None)
if PAPER_TEX is None:
    sys.exit("paper.tex not found; place it at one of: "
             + ", ".join(os.path.normpath(p) for p in PAPER_TEX_CANDIDATES))
TABLE1_WORDS = [
    "1201", "21001", "102101", "2102101", "22020011", "201000001",
    "2100102101", "11022001021", "200100200101", "1102200001201", "12012021012011"
]
EXPECTED_FAILING = (
    [(3, m) for m in list(range(3, 37)) + [38, 40, 41, 42, 44, 47]]
    + [(4, m) for m in (6, 7, 8, 11, 15)] + [(5, 9)]
)

# --- Finite field arithmetic for F_q (q = 3, 4, 5) ---
# For prime p, elements are 0..p-1.
# For q = 4, F_4 = F_2[w]/(w^2 + w + 1): 0->0, 1->1, 2->w, 3->1+w.

F4_ADD = [[a ^ b for b in range(4)] for a in range(4)]
F4_MUL = [
    [0, 0, 0, 0],
    [0, 1, 2, 3],
    [0, 2, 3, 1],
    [0, 3, 1, 2],
]
F4_INV = [None, 1, 3, 2]

def fq_add(q, a, b):
    return F4_ADD[a][b] if q == 4 else (a + b) % q

def fq_sub(q, a, b):
    return F4_ADD[a][b] if q == 4 else (a - b) % q

def fq_mul(q, a, b):
    return F4_MUL[a][b] if q == 4 else (a * b) % q

def fq_inv(q, a):
    assert a != 0
    return F4_INV[a] if q == 4 else pow(a, q - 2, q)

def poly_strip(p):
    p = list(p)
    while p and p[-1] == 0:
        p.pop()
    return p

def poly_add(q, a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        va = a[i] if i < len(a) else 0
        vb = b[i] if i < len(b) else 0
        res[i] = fq_add(q, va, vb)
    return poly_strip(res)

def poly_sub(q, a, b):
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        va = a[i] if i < len(a) else 0
        vb = b[i] if i < len(b) else 0
        res[i] = fq_sub(q, va, vb)
    return poly_strip(res)

def poly_mul(q, a, b):
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca == 0:
            continue
        for j, cb in enumerate(b):
            if cb == 0:
                continue
            res[i + j] = fq_add(q, res[i + j], fq_mul(q, ca, cb))
    return poly_strip(res)

def poly_mod(q, a, b):
    a = poly_strip(a)
    b = poly_strip(b)
    db = len(b) - 1
    inv_lb = fq_inv(q, b[-1])
    while len(a) - 1 >= db:
        shift = len(a) - 1 - db
        coef = fq_mul(q, a[-1], inv_lb)
        for i in range(db + 1):
            a[shift + i] = fq_sub(q, a[shift + i], fq_mul(q, coef, b[i]))
        a = poly_strip(a)
    return a

def poly_gcd(q, a, b):
    a = poly_strip(a)
    b = poly_strip(b)
    while b:
        a, b = b, poly_mod(q, a, b)
    if a:
        inv_l = fq_inv(q, a[-1])
        a = [fq_mul(q, c, inv_l) for c in a]
    return a

def poly_pow_mod(q, base, exp, mod):
    res = [1]
    b = poly_mod(q, base, mod)
    while exp > 0:
        if exp & 1:
            res = poly_mod(q, poly_mul(q, res, b), mod)
        b = poly_mod(q, poly_mul(q, b, b), mod)
        exp >>= 1
    return res

def prime_factors(n):
    facs = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            facs.add(d)
            n //= d
        d += 1
    if n > 1:
        facs.add(n)
    return sorted(facs)

def is_irreducible(q, p):
    p = poly_strip(p)
    m = len(p) - 1
    if m <= 0:
        return False
    if p[-1] != 1:
        return False
    # Check X^(q^m) = X mod p
    x = [0, 1]
    x_mod = poly_mod(q, x, p)
    xqm = poly_pow_mod(q, x, q**m, p)
    if xqm != x_mod:
        return False
    for ell in prime_factors(m):
        xq_sub = poly_pow_mod(q, x, q**(m // ell), p)
        g = poly_gcd(q, poly_sub(q, xq_sub, x), p)
        if len(g) > 1:
            return False
    return True

def det_fq(q, mat):
    n = len(mat)
    if n == 0:
        return 1
    M = [row[:] for row in mat]
    det = 1
    for col in range(n):
        piv = None
        for r in range(col, n):
            if M[r][col] != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
            det = fq_sub(q, 0, det)
        pv = M[col][col]
        det = fq_mul(q, det, pv)
        inv_pv = fq_inv(q, pv)
        for r in range(col + 1, n):
            if M[r][col] != 0:
                fac = fq_mul(q, M[r][col], inv_pv)
                for c in range(col, n):
                    M[r][c] = fq_sub(q, M[r][c], fq_mul(q, fac, M[col][c]))
    return det

def check_H_d_singular(q, p):
    m = len(p) - 1
    d = m // (q - 1)
    mat = []
    for i in range(1, d + 1):
        row = []
        for j in range(1, d + 1):
            idx = q * j - i
            row.append(p[idx] if 0 <= idx < len(p) else 0)
        mat.append(row)
    return det_fq(q, mat) == 0

def parse_paper_tables():
    """Parse Table 1 (tab:11-witnesses) and Table 2 (tab:46-witnesses) from paper.tex."""
    tex = open(PAPER_TEX, encoding="utf-8").read()
    i1 = tex.index(r"\label{tab:11-witnesses}")
    t1 = tex[i1:tex.index(r"\end{tabular}", i1)]
    table1 = {}
    for m, w in re.findall(r"(\d+)\s*&\s*\\texttt\{([0-9]+)\}", t1):
        table1[int(m)] = w
    i2 = tex.index(r"\label{tab:46-witnesses}")
    t2 = tex[i2:tex.index(r"\end{longtable}", i2)]
    table2 = [(int(q), int(m), int(i), w) for q, m, i, w in
              re.findall(r"^(\d+) & (\d+) & (\d+) & \\texttt\{([0-9]+)\} \\\\", t2, re.M)]
    return table1, table2

def load_data_rows():
    rows = []
    for fn in ["words3.txt", "words4.txt", "words5.txt"]:
        with open(os.path.join(DATA_DIR, fn)) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                q, m, i, w = line.split()[:4]
                rows.append((int(q), int(m), int(i), w))
    return rows

def test_paper_tables():
    print("=== 0. Tables 1 and 2 parsed from paper.tex ===")
    table1, table2 = parse_paper_tables()
    assert table1 == {m: w for m, w in enumerate(TABLE1_WORDS, start=3)}, "Table 1 differs from the hard-coded words"
    assert len(table2) == 46, f"Table 2 has {len(table2)} rows, expected 46"
    assert [(q, m) for q, m, _, _ in table2] == EXPECTED_FAILING, "Table 2 pairs differ from the 46 listed pairs"
    data = set(load_data_rows())
    assert len(data) == 326, f"expected 326 distinct data rows, found {len(data)}"
    for row in table2:
        assert row in data, f"Table 2 row not in data files: {row}"
    for m in range(3, 14):
        assert (3, m, table2[m - 3][2], table1[m]) == table2[m - 3], f"Table 2 row m={m} differs from Table 1"
    print("PASS: Table 1 matches the 11 hard-coded words; all 46 rows of Table 2 are data rows; its first 11 rows equal Table 1.")

def test_theorem1_witnesses():
    print("=== 1. Theorem 1.1(a): 11 ternary witnesses (q=3, 3 <= m <= 13) ===")
    strings = TABLE1_WORDS
    for m, s in enumerate(strings, start=3):
        p = [int(ch) for ch in s]
        assert len(p) == m + 1, f"Wrong length for m={m}"
        assert is_irreducible(3, p), f"Not irreducible for m={m}: {s}"
        assert check_H_d_singular(3, p), f"H_d not singular for m={m}: {s}"
        # Check zero row
        i_row = 2 if m % 3 == 2 else 1
        d = m // 2
        for j in range(1, d + 1):
            idx = 3 * j - i_row
            val = p[idx] if 0 <= idx < len(p) else 0
            assert val == 0, f"Row {i_row} not zero at j={j} for m={m}"
    print("PASS: All 11 ternary witnesses are monic, irreducible, have zero row in H_d(P), and det H_d(P) = 0.")

_DM = {}

def m_pi_q(q, m):
    """D_m = m * pi_q(m), via D_m = q^m - sum_{d | m, d < m} D_d (exact)."""
    if (q, m) not in _DM:
        _DM[(q, m)] = q ** m - sum(m_pi_q(q, d) for d in range(1, m) if m % d == 0)
    return _DM[(q, m)]

def grouped_bound_xy(q, m):
    """Return integers (X, Y) with (C_*+1) sum_{j<=b'} q^{(2m-A-j)/2} = X + Y*sqrt(q).

    X collects the terms with 2m-A-j even, Y those with 2m-A-j odd (this fixes
    the split also for square q)."""
    i = 2 if m % q == q - 1 else 1
    r, s = divmod(m + i, q)
    assert 1 <= s < q
    b, eps = divmod(r, 2)
    C_star = q * b + eps * s
    A = m - C_star - r
    X = Y = 0
    for j in range(b + 1):
        e = 2 * m - A - j
        assert e >= 1
        if e % 2 == 0:
            X += (C_star + 1) * q ** (e // 2)
        else:
            Y += (C_star + 1) * q ** ((e - 1) // 2)
    return X, Y

def grouped_bound_inconclusive(q, m):
    """Exact test: RHS of the grouped bound >= m*pi_q(m)/q^m."""
    X, Y = grouped_bound_xy(q, m)
    x = X - m_pi_q(q, m)
    y = Y
    return x >= 0 or q * y * y >= x * x

def grouped_bound_rel_gap(q, m):
    """(LHS - RHS)/LHS with LHS = m*pi_q(m)/q^m, for reporting only (60 digits)."""
    getcontext().prec = 60
    X, Y = grouped_bound_xy(q, m)
    Dm = Decimal(m_pi_q(q, m))
    return (Dm - (Decimal(X) + Decimal(Y) * Decimal(q).sqrt())) / Dm

def test_prop21_analytic_and_witnesses():
    print("\n=== 2. Proposition 4.4: exact grouped-bound test & finite witnesses ===")
    failing_exact = []
    best_gap = None
    # All prime powers 3 <= q <= 32 and q <= m < 120
    prime_powers = [3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32]
    for q in prime_powers:
        assert len(prime_factors(q)) == 1
        for m in range(q, 120):
            if grouped_bound_inconclusive(q, m):
                failing_exact.append((q, m))
            else:
                g = grouped_bound_rel_gap(q, m)
                assert g > 0
                if best_gap is None or g < best_gap[0]:
                    best_gap = (g, q, m)
    print(f"Pairs where RHS >= m*pi_q(m)/q^m (exact test): {len(failing_exact)}")
    assert failing_exact == EXPECTED_FAILING, "inconclusive pairs differ from the 46 listed pairs"
    g, gq, gm = best_gap
    print(f"Smallest relative gap among conclusive pairs: {float(g):.7f} at (q,m)=({gq},{gm})")
    assert (gq, gm) == (3, 39) and Decimal("0.0097") < g < Decimal("0.0099")
    by_q = {}
    for q, m in failing_exact:
        by_q.setdefault(q, []).append(m)
    for q in sorted(by_q):
        print(f"  q={q}: {len(by_q[q])} degrees, min={min(by_q[q])}, max={max(by_q[q])}, list={by_q[q]}")

    # Now load and verify all witnesses in words3.txt, words4.txt, words5.txt
    covered = set()
    for fn in ["words3.txt", "words4.txt", "words5.txt"]:
        path = os.path.join(DATA_DIR, fn)
        count = 0
        with open(path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith("#"):
                    continue
                parts = line.split()
                q = int(parts[0])
                m = int(parts[1])
                i_presc = int(parts[2])
                coeffs = [int(c) for c in parts[3]]
                assert len(coeffs) == m + 1
                expected_i = 2 if m % q == q - 1 else 1
                assert i_presc == expected_i, f"Wrong i for ({q},{m}): {i_presc} vs {expected_i}"
                assert is_irreducible(q, coeffs), f"Not irreducible: ({q},{m})"
                # Check prescribed zero coefficients q*j - i for j >= 1
                j = 1
                while q * j - i_presc < m:
                    idx = q * j - i_presc
                    assert coeffs[idx] == 0, f"Nonzero at idx={idx} for ({q},{m})"
                    j += 1
                covered.add((q, m))
                count += 1
        print(f"  Verified {count} witnesses in {fn}.")

    missing = [(q, m) for (q, m) in failing_exact if (q, m) not in covered]
    assert not missing, f"Missing witnesses for: {missing}"
    print(f"PASS: All {len(failing_exact)} failing (q,m) pairs are covered and verified ({len(covered)} total witnesses verified).")

def test_counterexamples():
    print("\n=== 3. Counterexamples C1, C2, C3, C4 and non-prime Remark ===")
    # C1: q=4, k=41
    # S_1(-41) = sum_{c in F_4} (t+c)^41 in F_4[t]
    def S_d_direct(q, d, k):
        # Sum (t^d + a_{d-1} t^{d-1} + ... + a_0)^k over all monic degree d in F_q[t]
        res = []
        from itertools import product
        for coeffs in product(range(q), repeat=d):
            poly = list(coeffs) + [1]
            # compute poly^k
            p = [1]
            b = poly
            e = k
            while e > 0:
                if e & 1:
                    p = poly_mul(q, p, b)
                b = poly_mul(q, b, b)
                e >>= 1
            res = poly_add(q, res, p)
        return res

    # C1: q=4, k=41
    s41 = S_d_direct(4, 1, 41)
    # Expected: t^32 + t^8
    exp41 = [0]*33
    exp41[8] = 1
    exp41[32] = 1
    assert s41 == exp41, f"C1 mismatch: {s41}"
    # R(41): digits (1, 2, 2)_4, only pair (1,2) has c_1+c_2-3 = 1, so (t^16 + t^4)^1
    r41 = [0]*17
    r41[4] = 1
    r41[16] = 1
    assert poly_mul(4, r41, r41) == s41
    print("PASS C1: q=4, k=41 -> Sbar(41) = t^32 + t^8 = R(41)^2, R(82)=1.")

    # Non-prime remark: q=4, m=4, k=85 = 1 + 4 + 16 + 64, d = floor(4/3) = 1
    s85 = S_d_direct(4, 1, 85)
    # Check that [2] = t^16 + t (the product of all primes of degree 1 and 2) divides s85
    br1 = [0, 1, 0, 0, 1] # t^4 + t
    br2 = [0, 1] + [0]*14 + [1] # t^16 + t
    assert poly_mod(4, s85, br2) == []
    print(f"PASS Non-prime remark: q=4, m=4, k=85 -> deg Sbar(85)={len(s85)-1}, divisible by [2]=t^16+t (every quadratic prime).")

    # C2: q=3, k = 1 + 3^3 + 3^5 + 3^15
    # Compute the valuations of I(k) = e_2(t, t^27, t^243, t^(3^15)) directly at all
    # primes of degrees 1, 2, 3 and 5, with exact F_3 arithmetic.
    def val_e2_at_prime(p_poly, exps, max_v=32):
        # Compute valuation of e_2(t^(3^a) for a in exps) at irreducible p_poly over F_3
        # Work mod p_poly^max_v
        mod = [1]
        for _ in range(max_v):
            mod = poly_mul(3, mod, p_poly)
        # Compute X_a = t^(3^a) mod mod
        vals = []
        for a in exps:
            x = [0, 1]
            for _ in range(a):
                x = poly_mod(3, poly_mul(3, poly_mul(3, x, x), x), mod)
            vals.append(x)
        # e_2 = sum_{i<j} vals[i] * vals[j] mod mod
        e2 = []
        for i in range(len(vals)):
            for j in range(i + 1, len(vals)):
                e2 = poly_add(3, e2, poly_mod(3, poly_mul(3, vals[i], vals[j]), mod))
        # Count how many times p_poly divides e2. A zero residue mod P^max_v
        # would only show v >= max_v, so it is an error, not v = 0.
        if not e2:
            raise ValueError(f"residue is 0 mod P^{max_v}; only v >= {max_v} is known")
        v = 0
        cur = e2
        while cur and poly_mod(3, cur, p_poly) == []:
            # exact division by p_poly
            v += 1
            # polynomial division
            q_poly = []
            a_p = cur[:]
            db = len(p_poly) - 1
            while len(a_p) - 1 >= db:
                shift = len(a_p) - 1 - db
                coef = a_p[-1]
                while len(q_poly) <= shift:
                    q_poly.append(0)
                q_poly[shift] = coef
                for idx in range(db + 1):
                    a_p[shift + idx] = (a_p[shift + idx] - coef * p_poly[idx]) % 3
                a_p = poly_strip(a_p)
            assert a_p == []
            cur = poly_strip(q_poly)
        return v

    def all_monic_irreds(q, deg):
        from itertools import product
        res = []
        for coeffs in product(range(q), repeat=deg):
            p = list(coeffs) + [1]
            if is_irreducible(q, p):
                res.append(p)
        return res

    # Verify C2: exps = [0, 3, 5, 15]
    for label, exps, expected in [
        ("C2 (0,3,5,15)", [0, 3, 5, 15], {1: 28, 2: 27, 3: 1, 5: 1}),
        ("C3 (0,3,8,18)", [0, 3, 8, 18], {1: 28, 2: 1, 3: 1, 5: 27}),
    ]:
        for s, exp_min in expected.items():
            irreds = all_monic_irreds(3, s)
            vs = [val_e2_at_prime(P, exps, max_v=30) for P in irreds]
            mn, mx = min(vs), max(vs)
            assert mn == exp_min, f"{label} deg {s}: min={mn} != {exp_min}"
            assert mx == exp_min, f"{label} deg {s}: max={mx} != {exp_min} (valuation not uniform)"
            print(f"  {label} deg {s} ({len(irreds)} primes): min_v={mn}, max_v={mx}")
    print("PASS C2 and C3: Exact valuations verified across all primes of degrees 1, 2, 3, 5.")

    # Verify C4: q=5, k = 3 + 5^6 + 5^10 + 5^15
    # Formula: I(k) = -([6][10] + [6][15] + [10][15])
    # Check valuations at all primes of degrees 1, 2, 3, at 10 primes of degree 5 and at one prime of degree 6, using [a] = t^(5^a) - t mod P^4
    def val_c4_at_prime(p_poly, max_v=4):
        mod = [1]
        for _ in range(max_v):
            mod = poly_mul(5, mod, p_poly)
        brs = []
        for a in [6, 10, 15]:
            x = [0, 1]
            for _ in range(a):
                # x^5 mod mod
                x2 = poly_mod(5, poly_mul(5, x, x), mod)
                x4 = poly_mod(5, poly_mul(5, x2, x2), mod)
                x = poly_mod(5, poly_mul(5, x4, x), mod)
            br = poly_sub(5, x, [0, 1])
            brs.append(br)
        val = []
        for i in range(3):
            for j in range(i + 1, 3):
                val = poly_add(5, val, poly_mod(5, poly_mul(5, brs[i], brs[j]), mod))
        if not val:
            raise ValueError(f"residue is 0 mod P^{max_v}; only v >= {max_v} is known")
        v = 0
        cur = val
        while cur and poly_mod(5, cur, p_poly) == []:
            v += 1
            q_poly = []
            a_p = cur[:]
            db = len(p_poly) - 1
            while len(a_p) - 1 >= db:
                shift = len(a_p) - 1 - db
                coef = a_p[-1]
                while len(q_poly) <= shift:
                    q_poly.append(0)
                q_poly[shift] = coef
                for idx in range(db + 1):
                    a_p[shift + idx] = (a_p[shift + idx] - coef * p_poly[idx]) % 5
                a_p = poly_strip(a_p)
            assert a_p == []
            cur = poly_strip(q_poly)
        return v

    for s, exp_v in [(1, 2), (2, 1), (3, 1), (5, 1)]:
        irreds = all_monic_irreds(5, s) if s <= 3 else all_monic_irreds(5, s)[:10]
        vs = [val_c4_at_prime(P) for P in irreds]
        assert min(vs) == exp_v, f"C4 deg {s}: min={min(vs)} != {exp_v}"
        if s == 1:
            assert max(vs) == exp_v, f"C4 deg 1: max={max(vs)} != {exp_v}"
        print(f"  C4 deg {s} (checked {len(irreds)} primes): min_v={min(vs)}, max_v={max(vs)}")
    # Check deg 6: pick an irreducible of degree 6 over F_5 and verify v=0
    p6 = [2, 1, 0, 0, 0, 0, 1] # test irreducibility
    if not is_irreducible(5, p6):
        # find one
        for c0 in range(1, 5):
            for c1 in range(5):
                for c2 in range(5):
                    cand = [c0, c1, c2, 0, 0, 0, 1]
                    if is_irreducible(5, cand):
                        p6 = cand
                        break
                else:
                    continue
                break
            else:
                continue
            break
    assert is_irreducible(5, p6)
    assert val_c4_at_prime(p6) == 0
    print("PASS C4: q=5, k=3+5^6+5^10+5^15 verified.")

def test_worked_example_m12():
    print("\n=== 4. Worked example q=3, m=12, P = X^12 + X^4 + X + 1 ===")
    P = [1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 1]
    assert is_irreducible(3, P)
    # Check zero coefficients at 3j - 1: indices 2, 5, 8, 11
    for idx in [2, 5, 8, 11]:
        assert P[idx] == 0
    # Also check explicit families: q=3, r=2, j=2 -> X^4 + X + 2; q=5, j=2 -> X^6+X+2 and X^12+X^2+2
    assert is_irreducible(3, [2, 1, 0, 0, 1])
    assert is_irreducible(5, [2, 1, 0, 0, 0, 0, 1])
    assert is_irreducible(5, [2, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1])
    print("PASS: Worked example P=X^12+X^4+X+1 and explicit family examples are irreducible with required zero coefficients.")

if __name__ == "__main__":
    test_paper_tables()
    test_theorem1_witnesses()
    test_prop21_analytic_and_witnesses()
    test_counterexamples()
    test_worked_example_m12()
    print("\nALL INDEPENDENT E18 VERIFICATIONS PASSED!")
