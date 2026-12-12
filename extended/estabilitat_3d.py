"""Estabilitat 3D de la branca simètrica del doble con amb dos contactes en rodatge pur.
Coordenades lliures (X, phi, psi); Y i Z (i els paràmetres dels contactes) es determinen
amb les equacions exactes de tangència recta-con.  Requereix numpy i scipy."""
import numpy as np
from scipy.optimize import fsolve
from scipy.integrate import solve_ivp

R0, H = 0.03, 0.075
ta = R0 / H
beta, theta = np.radians(15), np.radians(3)
b, t = np.tan(beta), np.tan(theta)
A = b * ta
delta = np.arcsin(A * np.cos(theta))
s = np.tan(theta - delta); eta = np.sin(theta - delta); zeta = -np.cos(theta - delta)
xc = R0 / A
alpha = np.arctan(ta)

def Rz(a):
    c, s_ = np.cos(a), np.sin(a); return np.array([[c, -s_, 0], [s_, c, 0], [0, 0, 1]])
def Rx(a):
    c, s_ = np.cos(a), np.sin(a); return np.array([[1, 0, 0], [0, c, -s_], [0, s_, c]])
def rail(sign, u): return u * np.array([1.0, sign * b, t])

def surf(sign, y, ang):
    rho = R0 - y * ta
    return np.array([rho * np.cos(ang), sign * y, rho * np.sin(ang)]), np.array([np.cos(ang), sign * ta, np.sin(ang)])

def eqs(v, X, ph, psi):
    Y, Z = v[0], v[1]
    c = np.array([X, Y, Z]); Q = Rz(psi) @ Rx(ph)
    out = []
    for k, sign in enumerate((+1, -1)):
        y, ang, u = v[2 + 3 * k: 5 + 3 * k]
        p, n = surf(sign, y, ang)
        out += list(c + Q @ p - rail(sign, u))
        out.append((Q @ n) @ np.array([1.0, sign * b, t]))
    return out

def sym_guess(X):
    xr = (X + eta * R0) / (1 + eta * A); ang = np.arctan2(zeta, eta)
    return np.array([0.0, X * s + R0 / np.cos(theta - delta), xr * b, ang, xr, xr * b, ang, xr])

def solve(X, ph, psi):
    v, info, ier, msg = fsolve(eqs, sym_guess(X), args=(X, ph, psi), xtol=1e-14, full_output=True)
    if np.max(np.abs(eqs(v, X, ph, psi))) > 1e-12:
        raise RuntimeError(msg)
    c = np.array([X, v[0], v[1]]); Q = Rz(psi) @ Rx(ph)
    return v, Q, rail(+1, v[4]) - c, rail(-1, v[7]) - c

def flow(X, ph, psi):
    v, Q, rp, rm = solve(X, ph, psi)
    om = (rp - rm) / np.linalg.norm(rp - rm)
    V = -np.cross(om, rp)
    if V[0] < 0: om, V = -om, -V
    Mx = np.column_stack([[0, 0, 1], Rz(psi) @ [1, 0, 0], Q @ [0, 1, 0]])
    psidot, phidot, chidot = np.linalg.solve(Mx, om)
    # dX/dX = 1 ; consistència: dY/dX calculat ha de coincidir amb la derivada de Y(X,phi,psi)
    return np.array([phidot / V[0], psidot / V[0]]), V[1] / V[0], v[0]

def jac(X, h=1e-6):
    J = np.zeros((2, 2)); Jy = np.zeros(2)
    for k in range(2):
        e = np.zeros(2); e[k] = h
        fp, _, Yp = flow(X, *e); fm, _, Ym = flow(X, *(-e))
        J[:, k] = (fp - fm) / (2 * h); Jy[k] = (Yp - Ym) / (2 * h)
    return J, Jy

if __name__ == "__main__":
    from scipy.interpolate import interp1d
    Xs = np.linspace(0.005, 0.95 * xc, 300)
    pairs = [jac(X) for X in Xs]
    Js = np.array([p[0] for p in pairs]); Jy = np.array([p[1] for p in pairs])
    Af = interp1d(Xs, Js, axis=0, kind='cubic'); Yf = interp1d(Xs, Jy, axis=0, kind='cubic')
    X0, X1 = 0.02, 0.9 * xc
    # valors propis instantanis
    print("valors propis instantanis de A(X):")
    for X in (0.02, 0.04, 0.07, 0.1, 0.14, 0.18, 0.22, 0.25):
        ev = np.linalg.eigvals(Af(X)); K2h = (1 + eta * A) * ta / (X * b * (R0 - A * X))
        print(f"  X={X:.2f}  {np.round(ev,2)}   tr/2={np.trace(Af(X))/2:.2f}  sqrt(det)={np.sqrt(np.linalg.det(Af(X))):.2f}  K_heur={np.sqrt(K2h):.2f}")
    # matriu fonamental
    sol = solve_ivp(lambda X, y: (Af(X) @ y.reshape(2, 2)).ravel(), (X0, X1), np.eye(2).ravel(),
                    rtol=1e-10, atol=1e-12, dense_output=True, max_step=1e-3)
    Phi = sol.y[:, -1].reshape(2, 2)
    sv = np.linalg.svd(Phi)[1]
    print("Phi(X1,X0) =", Phi.round(4).tolist(), " valors singulars", sv.round(4), " det", np.linalg.det(Phi).round(5))
    print("exponents de Lyapunov d'interval finit [1/m]:", (np.log(sv) / (X1 - X0)).round(2))
    detint = np.exp(np.trapezoid([np.trace(Af(x)) for x in np.linspace(X0, X1, 2000)], np.linspace(X0, X1, 2000)))
    print("Liouville exp(int tr A) =", round(detint, 5))
    # norma màxima al llarg del camí
    grid = np.linspace(X0, X1, 400)
    nm = [np.linalg.svd(sol.sol(x).reshape(2, 2))[1][0] for x in grid]
    print("max ||Phi(X,X0)|| =", round(max(nm), 3), "a X =", round(grid[int(np.argmax(nm))], 3))
    # resposta a una inclinació inicial i a una guinyada inicial: Y(X)
    for lab, xi0 in (("phi0=1 mrad", [1e-3, 0]), ("psi0=1 mrad", [0, 1e-3])):
        Ys = [Yf(x) @ (sol.sol(x).reshape(2, 2) @ xi0) for x in grid]
        ph = [(sol.sol(x).reshape(2, 2) @ xi0) for x in grid]
        print(f"{lab}: |Y| max = {1e3*np.max(np.abs(Ys)):.4f} mm,  phi,psi finals = {np.round(np.array(ph[-1])*1e3,4)} mrad")
    # comparació amb el model heurístic Y''+K^2 Y=0 (amplificació de (Y,Y'))
    def heur(X, y):
        K2 = (1 + eta * A) * ta / (X * b * (R0 - A * X)); return [y[1], -K2 * y[0]]
    Ph = np.column_stack([solve_ivp(heur, (X0, X1), e, rtol=1e-10, atol=1e-14).y[:, -1] for e in ([1, 0], [0, 1])])
    print("heurístic: det =", np.linalg.det(Ph).round(5), "  (conservatiu: det=1)")
    # fase acumulada
    w = [np.abs(np.linalg.eigvals(Af(x)).imag).max() for x in grid]
    print("oscil·lacions completes entre X0 i X1 (3D):", round(np.trapezoid(w, grid) / (2 * np.pi), 2))

    # integració del sistema no lineal complet amb pertorbacions finites
    print("Sistema no lineal (comparació amb el lineal escalat):")
    for xi0 in ([5e-3, 0], [0, 5e-3], [2e-2, 0]):
        snl = solve_ivp(lambda X, y: flow(X, *y)[0], (X0, X1), xi0, rtol=1e-9, atol=1e-12,
                        max_step=2e-3, dense_output=True)
        lin = sol.y[:, -1].reshape(2, 2) @ np.array(xi0)
        g = np.linspace(X0, X1, 200)
        Ymax = max(abs(solve(x, *snl.sol(x))[0][0]) for x in g)
        print(f"  xi0 = {np.array(xi0)*1e3} mrad: final no lineal = {np.round(snl.y[:, -1]*1e3, 4)} mrad,"
              f" lineal = {np.round(lin*1e3, 4)} mrad, |Y|max = {Ymax*1e3:.3f} mm")
