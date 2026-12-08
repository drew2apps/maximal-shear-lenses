#!/usr/bin/env python3
"""Generate lean/ShearLens/ExactBinary.lean: the exact maximal sheared binary lens has exactly 9 images.

Untrusted generator: it only finds the polynomial certificates (coefficients for `linear_combination`);
every identity is re-checked by Lean's `ring`. Usage: python3 gen_exact_binary.py OUT.lean
"""
import re, sys
import sympy as sp

z, w, S, A, I = sp.symbols('z w S A I')
g = S / 3
GB = [A**2 - S/2, S**2 - 3, I**2 + 1]          # a Groebner basis (pairwise coprime leading terms)


def red(e):
    e = sp.expand(e)
    if e == 0:
        return [0, 0, 0], 0
    q, r = sp.reduced(e, GB, A, S, I, order='lex')
    return list(q), sp.expand(r)


def L(e, real=False):
    e = sp.expand(e)
    t = sp.sstr(e).replace('**', '^')
    sub = {'S': 's' if real else '(s:ℂ)', 'A': '(a:ℂ)', 'I': 'I', 'z': 'z', 'w': '(starRingEnd ℂ z)'}
    return '(' + re.sub(r'\b([SAIzw])\b', lambda m: sub[m.group(1)], t) + ')'


# the nine images (x, y) as functions of S = sqrt(3)
XY = [((3+S)/2, 0), (-(3+S)/2, 0), (0, (3-S)/2), (0, -(3-S)/2), (0, 0),
      (S/2, S/2), (S/2, -S/2), (-S/2, S/2), (-S/2, -S/2)]

pts = []
for k, (x, y) in enumerate(XY):
    zz, zb = x + y*I, x - y*I
    _, Dz = red(zz**2 - S/2)                       # D = z^2 - a^2, reduced
    dx, dy = Dz.coeff(I, 0), Dz.coeff(I, 1)
    q, _ = red(zz**2 - S/2 - Dz); cD = (-1, q[1], q[2])
    assert sp.expand(zz**2 - A**2 - Dz - sum(c*G for c, G in zip(cD, GB))) == 0
    q, r = red(2*zz - (zb - g*zz)*Dz); assert r == 0; cL = (q[1], q[2])
    for v in (0, S, -S):
        q, r = red(2*(zz**2 + S/2) - (g - v)*Dz**2)
        if r == 0:
            cV = (2, q[1], q[2]); break
    else:
        raise SystemExit(f'no derivative value for point {k}')
    pts.append(dict(x=x, y=y, dx=dx, dy=dy, cD=cD, cL=cL, v=v, cV=cV))

# classification certificate: eliminate w = conj z from  w D = (gD+2) z  and  z E = (gE+2) w
D = z**2 - A**2; u = (g*D + 2)*z; X = sp.Symbol('X')
Phi = lambda t: z*D*t**2 - z*A**2*D**3 - g*t**3 + g*A**2*D**2*t - 2*D**2*t
H = (z*D*(X + u) - g*(X**2 + X*u + u**2) + g*A**2*D**2 - 2*D**2).subs(X, w*D)
F = z*(w**2 - A**2) - (g*(w**2 - A**2) + 2)*w
hw = w*D - (g*D + 2)*z
assert sp.expand(D**3*F - Phi(u) - hw*H) == 0
qPhi, R = red(Phi(u))
lc = sp.Poly(R, z).LC(); assert lc == sp.Rational(2, 9)
qf, rf = red(R - lc*sp.prod([z - (x + y*I) for x, y in XY])); assert rf == 0

HEADER = open(__file__.replace('gen_exact_binary.py', 'ExactBinary_header.lean')).read()
HYP = "(hs0 : 0 < s) (hs : s ^ 2 = 3) (ha : a ^ 2 = s / 2)"
PRE = "  obtain ⟨hS, hA⟩ := cast_hyps hs ha\n  have hI := Complex.I_sq\n"
o = [HEADER]
for k, p in enumerate(pts, 1):
    o.append(f"/-- Image {k}. -/\nnoncomputable def z{k} (s : ℝ) : ℂ := P {L(p['x'], True)} {L(p['y'], True)}\n")
o.append("/-- The nine images. -/\nnoncomputable def img (s : ℝ) : Fin 9 → ℂ :=\n"
         "  ![z1 s, z2 s, z3 s, z4 s, z5 s, z6 s, z7 s, z8 s, z9 s]\n")
o.append("/-- Real parts of the nine images. -/\nnoncomputable def xs (s : ℝ) : Fin 9 → ℝ := !["
         + ", ".join(L(p['x'], True) for p in pts) + "]\n")
o.append("/-- Imaginary parts of the nine images. -/\nnoncomputable def ys (s : ℝ) : Fin 9 → ℝ := !["
         + ", ".join(L(p['y'], True) for p in pts) + "]\n")
o.append("lemma img_eq (s : ℝ) (k : Fin 9) : img s k = P (xs s k) (ys s k) := by\n  fin_cases k <;> rfl\n")
for k, p in enumerate(pts, 1):
    Dl = f"P {L(p['dx'], True)} {L(p['dy'], True)}"
    c, cl, cv = p['cD'], p['cL'], p['cV']
    jac_tac = ('simp' if p['v'] == 0 else
               'simp only [Complex.normSq_neg, Complex.normSq_ofReal]; nlinarith [hs]' if p['v'] == -S else
               'simp only [Complex.normSq_ofReal]; nlinarith [hs]')
    o.append(f"""lemma hD{k} {HYP} : (z{k} s - a) * (z{k} s + a) = {Dl} := by
{PRE}  simp only [z{k}, P]; push_cast
  linear_combination {L(c[0])} * hA + {L(c[1])} * hS + {L(c[2])} * hI

lemma D{k}_ne {HYP} : {Dl} ≠ 0 := P_ne_zero (by {'left' if p['dx'] != 0 else 'right'}; intro h; nlinarith [hs, hs0])

theorem image{k} {HYP} :
    z{k} s ≠ a ∧ z{k} s ≠ -a ∧ lensMap ((s : ℂ) / 3) a (z{k} s) = 0 := by
{PRE}  obtain ⟨h1, h2⟩ := ne_of_D (hD{k} hs0 hs ha) (D{k}_ne hs0 hs ha)
  refine ⟨sub_ne_zero.1 h1, fun h0 => h2 (by rw [h0]; ring), ?_⟩
  rw [lensMap_eq_zero_iff conj_g (Complex.conj_ofReal a)]
  have e := conj_P {L(p['x'], True)} {L(p['y'], True)}
  rw [show z{k} s = P {L(p['x'], True)} {L(p['y'], True)} from rfl, e]
  refine rMap_of (hD{k} hs0 hs ha) (D{k}_ne hs0 hs ha) ?_
  simp only [P]; push_cast
  linear_combination {L(cl[0])} * hS + {L(cl[1])} * hI

theorem deriv{k} {HYP} : rDeriv ((s : ℂ) / 3) a (z{k} s) = {L(p['v'])} := by
{PRE}  refine rDeriv_of (hD{k} hs0 hs ha) (D{k}_ne hs0 hs ha) ?_
  simp only [z{k}, P]; push_cast
  linear_combination {L(cv[0])} * hA + {L(cv[1])} * hS + {L(cv[2])} * hI

theorem jac{k} {HYP} : jac ((s : ℂ) / 3) a (z{k} s) = {'1' if p['v'] == 0 else '-2'} := by
  rw [jac, deriv{k} hs0 hs ha]
  {jac_tac}
""")
DD = '((z - (a:ℂ)) * (z + (a:ℂ)))'
o.append(open(__file__.replace('gen_exact_binary.py', 'ExactBinary_footer.lean')).read()
         .replace('@@R@@', L(R)).replace('@@DD@@', DD).replace('@@H@@', L(H))
         .replace('@@QA@@', L(qPhi[0])).replace('@@QS@@', L(qPhi[1]))
         .replace('@@FA@@', L(qf[0])).replace('@@FS@@', L(qf[1])).replace('@@FI@@', L(qf[2]))
         .replace('@@HYP@@', HYP).replace('@@PRE@@', PRE))
assert '@@' not in ''.join(o)
open(sys.argv[1], 'w').write('\n'.join(o))
print('wrote', sys.argv[1])
