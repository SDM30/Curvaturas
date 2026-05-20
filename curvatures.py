import sympy as sp
sp.init_printing(use_unicode=True)

def smart_simplify(expr):
    """Expand first, then simplify — works for trig, poly, exp, hyperbolic."""
    return sp.simplify(sp.expand(expr))

ss = smart_simplify

def load_surface(filename):
    u, v = sp.symbols('u v')
    with open(filename, 'r') as f:
        lines = [l.strip() for l in f.readlines() if l.strip()]
    local = {'u': u, 'v': v}
    x = sp.sympify(lines[0].split('=')[1].strip(), locals=local)
    y = sp.sympify(lines[1].split('=')[1].strip(), locals=local)
    z = sp.sympify(lines[2].split('=')[1].strip(), locals=local)
    return u, v, sp.Matrix([x, y, z])

u, v, r = load_surface('superficie.txt')
print("Superficie cargada:")
print(f"r(u,v) = {r.T}\n")

# Partial derivatives
r_u  = r.diff(u);   r_v  = r.diff(v)
r_uu = r_u.diff(u); r_uv = r_u.diff(v); r_vv = r_v.diff(v)

# First fundamental form
E = ss(r_u.dot(r_u))
F = ss(r_u.dot(r_v))
G = ss(r_v.dot(r_v))

# Unit normal
cross = r_u.cross(r_v)
norm  = sp.sqrt(ss(cross.dot(cross)))
n     = sp.Matrix([ss(c / norm) for c in cross])

# Second fundamental form
L = ss(n.dot(r_uu))
M = ss(n.dot(r_uv))
N = ss(n.dot(r_vv))

I1 = sp.Matrix([[E, F], [F, G]])
I2 = sp.Matrix([[L, M], [M, N]])

print("PRIMERA FORMA FUNDAMENTAL I1:")
sp.pprint(I1)
print("\nSEGUNDA FORMA FUNDAMENTAL I2:")
sp.pprint(I2)

# Curvatures
det_I1 = ss(E*G - F**2)
det_I2 = ss(L*N - M**2)
K = ss((L*N - M**2) / det_I1)
H = ss((E*N - 2*F*M + G*L) / (2 * det_I1))

print(f"\nCURVATURA GAUSSIANA  K = {K}")
print(f"CURVATURA MEDIA      H = {H}")

# Numerical evaluation
print("\n" + "="*50)
u_val = float(input("Ingresa el valor de u: "))
v_val = float(input("Ingresa el valor de v: "))

det_val = float(det_I1.subs({u: u_val, v: v_val}).evalf())
print(f"\ndet(I1) en ({u_val}, {v_val}) = {det_val:.6f}")

if abs(det_val) < 1e-10:
    print("⚠️  Punto singular: det(I1) ≈ 0. Prueba con otros valores.")
else:
    K_val = K.subs({u: u_val, v: v_val}).evalf()
    H_val = H.subs({u: u_val, v: v_val}).evalf()
    print(f"K({u_val}, {v_val}) = {K_val}")
    print(f"H({u_val}, {v_val}) = {H_val}")