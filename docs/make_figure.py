#!/usr/bin/env python3
"""Draw docs/figure.svg for the explainer: the sharp deletion threshold of
Theorem 1.2 on the base-3 digits of k_12 (Example 4.6 of the paper).

Standard library only. Usage:  python3 make_figure.py [output.svg]
(default output: figure.svg next to this script)

The script first re-checks the numbers it draws, by brute force:
  q = 3, m = 12, P = t^12 + t^4 + t + 1 over F_3 (Example 4.6 writes X for t).
  For each set I of kept digit positions, k_I = sum of 3^i over i in I, and
  Sbar(k_I) = sum of a^(k_I) over monic a in F_3[t] of degree floor(|I|/2).
  It counts the sets I for which P divides Sbar(k_I), working in the field
  F_3[t]/(P) with a log table. Runtime is a few seconds.
The figure cites only Example 4.6 and Theorem 1.2; the brute-force count is a
local cross-check. It also asserts WCAG contrast >= 4.5:1 for every text colour.
The claim in the bottom row for *every* prime of degree 12 is Theorem 1.2(b);
the script checks it only for this P.
"""
import itertools
import math
import os
import sys

Q, M = 3, 12
B = M // Q                        # b = floor(m/q) = 4
P_LOW = [1, 1, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0]   # P = t^12 + t^4 + t + 1
ORDER = Q**M - 1

# ---- exact arithmetic in F_3[t]/(P): 3 bits per coefficient -----------------
ONES = sum(1 << (3 * j) for j in range(M))
LOW = (1 << (3 * M)) - 1


def enc(coeffs):
    return sum((c % 3) << (3 * j) for j, c in enumerate(coeffs))


def add(a, b):                    # coefficient-wise addition mod 3
    s = a + b
    return s - 3 * (((s + ONES) >> 2) & ONES)


NEG_P = {1: enc([-c for c in P_LOW]), 2: enc([-2 * c for c in P_LOW])}


def mul_x(v):                     # v * t, reduced with t^12 = -(t^4 + t + 1)
    v <<= 3
    top = v >> (3 * M)
    v &= LOW
    return add(v, NEG_P[top]) if top else v


def mul_gen(v):                   # v * (t^2 + 2t + 2), a generator of F_{3^12}^*
    x1 = mul_x(v)
    x2 = mul_x(x1)
    return add(add(x2, add(x1, x1)), add(v, v))


def build_tables():
    exp, v = [], 1
    for _ in range(ORDER):
        exp.append(v)
        v = mul_gen(v)
    # v must return to 1 exactly after ORDER steps, and not before
    assert v == 1 and len(set(exp)) == ORDER, "P irreducible and generator check"
    return exp, {e: i for i, e in enumerate(exp)}


def check_numbers():
    assert [i for i in range(M) if i % Q == Q - 1] == [2, 5, 8, 11]
    assert all(P_LOW[i] == 0 for i in (2, 5, 8, 11))      # zero coefficients
    exp, log = build_tables()
    logs = {}
    for d in range(M // 2 + 1):
        logs[d] = [log[enc(list(low) + [1])]
                   for low in itertools.product(range(Q), repeat=d)]

    def p_divides(kept):
        k = sum(Q**i for i in kept)
        total = 0
        for la in logs[len(kept) // 2]:
            total = add(total, exp[(k * la) % ORDER])     # a^k = g^(k log a)
        return total == 0

    counts = {}
    for r in range(B + 1):
        sets = list(itertools.combinations(range(M), M - r))
        counts[r] = (sum(p_divides(I) for I in sets), len(sets))
    survive = sum(counts[r][0] for r in range(B))
    survive_total = sum(counts[r][1] for r in range(B))
    assert survive == survive_total == 1 + 12 + 66 + 220 == 299   # Example 4.6
    assert counts[B] == (0, 495) and math.comb(M, B) == 495          # Example 4.6
    example_kept = [i for i in range(M) if i not in (2, 5, 9)]
    assert p_divides(example_kept)
    assert not p_divides(range(M - B))                               # I_0
    return survive, survive_total, counts[B]


# ---- drawing -----------------------------------------------------------------
INK, MUTED = "#1f2328", "#57606a"
KEEP_FILL, KEEP_LINE = "#dbe9ff", "#0b57d0"
DEL_FILL, DEL_LINE = "#f6f8fa", "#57606a"
OK, BAD = "#116329", "#b42318"
FONT = "font-family=\"Helvetica, Arial, sans-serif\""


def contrast(fg, bg):             # WCAG 2 contrast ratio of two #rrggbb colours
    def lum(h):
        c = [int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)]
        c = [x / 12.92 if x <= 0.04045 else ((x + 0.055) / 1.055) ** 2.4 for x in c]
        return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
    a, b = sorted((lum(fg), lum(bg)), reverse=True)
    return (a + 0.05) / (b + 0.05)


for _fg, _bg in [(INK, "#ffffff"), (MUTED, "#ffffff"), (OK, "#ffffff"), (BAD, "#ffffff"),
                 (KEEP_LINE, KEEP_FILL), (DEL_LINE, DEL_FILL)]:
    assert contrast(_fg, _bg) >= 4.5, (_fg, _bg, contrast(_fg, _bg))


def text(x, y, s, size=14, fill=INK, anchor="start", weight="normal"):
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return (f'<text x="{x}" y="{y}" {FONT} font-size="{size}" fill="{fill}" '
            f'text-anchor="{anchor}" font-weight="{weight}">{s}</text>')


def digit_row(y, deleted):
    out, x0, w, gap = [], 40, 38, 4
    for col, pos in enumerate(range(M - 1, -1, -1)):   # position 11 on the left
        x = x0 + col * (w + gap)
        if pos in deleted:
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{w}" rx="5" '
                       f'fill="{DEL_FILL}" stroke="{DEL_LINE}" stroke-width="1.5" '
                       f'stroke-dasharray="4 3"/>')
            out.append(text(x + w / 2, y + 26, "0", 18, DEL_LINE, "middle"))
        else:
            out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{w}" rx="5" '
                       f'fill="{KEEP_FILL}" stroke="{KEEP_LINE}" stroke-width="1.5"/>')
            out.append(text(x + w / 2, y + 26, "1", 18, KEEP_LINE, "middle", "bold"))
    return out


def svg(survive, survive_total, fail):
    W, H = 880, 444
    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" '
         f'viewBox="0 0 {W} {H}" role="img" aria-labelledby="t d">',
         '<title id="t">Sharp deletion threshold for q = 3, m = 12</title>',
         '<desc id="d">Base-3 digits of k_12. Deleting up to 3 digits keeps the '
         'degree-12 prime P = t^12 + t^4 + t + 1 as a factor; deleting the top 4 '
         'digits leaves no prime factor of degree 12.</desc>',
         f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>',
         text(40, 34, "Deleting base-3 digits of k = 1 + 3 + 3² + … + 3¹¹ (q = 3, m = 12)",
              17, INK, weight="bold"),
         text(40, 56, "Threshold ⌊m/q⌋ = 4. One prime of degree 12 survives every "
              "deletion of at most 3 digits.", 13, MUTED),
         text(40, 74, "One fixed deletion of 4 digits defeats every prime of degree 12.",
              13, MUTED)]
    x0, w, gap = 40, 38, 4
    o.append(text(x0 + w / 2, 118 + w + 16, "position 11", 13, MUTED, "middle"))
    o.append(text(x0 + 11 * (w + gap) + w / 2, 118 + w + 16, "position 0", 13, MUTED, "middle"))
    rows = [
        (118, set(), "No deletions", "P divides", OK),
        (208, {2, 5, 9}, "Delete 3 digits (here positions 9, 5, 2)", "P divides", OK),
        (298, {8, 9, 10, 11}, "Delete the top 4 digits (positions 8 to 11)",
         "no degree-12 prime divides", BAD),
    ]
    vx = x0 + 12 * (w + gap) + 14
    for y, deleted, label, verdict, colour in rows:
        o.append(text(x0, y - 8, label, 13, INK))
        o.extend(digit_row(y, deleted))
        mark = "✓" if colour == OK else "✗"
        o.append(text(vx, y + 26, f"{mark} {verdict}", 15, colour, weight="bold"))
    o.append(text(vx, 208 + 52, f"same for all {survive_total} ways", 13, MUTED))
    o.append(text(vx, 208 + 68, "to delete 0 to 3 digits", 13, MUTED))
    o.append(text(vx, 298 + 52, f"(P itself: 0 of {fail[1]} ways", 13, MUTED))
    o.append(text(vx, 298 + 68, "to delete 4 digits)", 13, MUTED))
    o.append(text(40, 386, "P = t¹² + t⁴ + t + 1 over F₃. “P divides” means P divides "
                  "the leading power sum of the remaining digits.", 13, MUTED))
    o.append(text(40, 405, f"Counts {survive_total} and {fail[1]}: Example 4.6 of the paper, "
                  "which writes X for t.", 13, MUTED))
    o.append(text(40, 424, "Bottom row, every prime of degree 12: Theorem 1.2(b).", 13, MUTED))
    o.append("</svg>")
    return "\n".join(o) + "\n"


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(here, "figure.svg")
    survive, survive_total, fail = check_numbers()
    with open(out, "w", encoding="utf-8") as fh:
        fh.write(svg(survive, survive_total, fail))
    print(f"checks passed ({survive}/{survive_total}, {fail[0]}/{fail[1]}); wrote {out}")
