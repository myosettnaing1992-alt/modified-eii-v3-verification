"""Extended, parametrised versions of the monograph's three models (defaults reproduce Listing 2).""" import math import numpy as np from scipy.optimize import minimize

KEYS = ("E", "S", "M", "A", "aux")

def wv(d): return np.array([d[k] for k in KEYS], dtype=float)

def lossf(r, r_b, f): return (1.0 - f) + f * (r_b / r)

def build_pv(resource_controlled=True, a_min=10.0, a_max=35.0, r_min=0.03, f_loss=0.0, p_inv=12.0, j_base=0.80, j_site=0.95, tau_base=4.0, tau_new=4.0): j_eff = j_base if resource_controlled else j_site a_b, m_b, aux_b, eta_b, r_b = 20.0, 200.0, 100.0, 0.16, 0.15 p_b = (1 - r_b) * eta_b * j_base * a_b e_b = p_b * tau_base eta = lambda t: max(1e-5, min(0.30, 0.21 * (1 - 0.004 * max(0.0, t - 25.0)))) p = lambda x: max(1e-9, (1 - x[2]) * eta(x[1]) * j_eff * x[0]) ratios = lambda x: ((p(x) * tau_new) / e_b, (p(x)) / p_b, m_b / x[3], a_b / x[0], aux_b / x[4]) cons = [ (lambda x: p_inv - p(x), p_inv), (lambda x: x[1] - (28.0 + 12.0 * x[0] / a_b), 10.0), (lambda x: x[3] - 150.0 * (x[0] / a_b) ** 1.10 * lossf(x[2], r_b, f_loss), 100.0), (lambda x: x[4] - 80.0 * (p(x) / p_b) ** 0.85, 50.0), ] return dict(name="pv", bounds=[(a_min, a_max), (25.0, 75.0), (r_min, 0.40), (80.0, 350.0), (40.0, 220.0)], cons=cons, ratios=ratios, p=p, x0=lambda r: np.array([r.uniform(14, 26), r.uniform(40, 58), r.uniform(0.06, 0.22), r.uniform(150, 240), r.uniform(70, 130)]), vars=["A_m2", "T_cell_C", "R", "M_act_kg", "M_aux_kg"])

def build_wind(resource_controlled=True, a_min=40.0, a_max=140.0, r_min=0.03, f_loss=0.0, p_rated=180.0, cp_ceiling=0.52, cp_base=0.40, rho=1.225, v_base=9.0, v_cand=10.5, tau_base=2.0, tau_new=2.0): v = v_base if resource_controlled else v_cand a_b, m_b, aux_b, r_b = 100.0, 2000.0, 1200.0, 0.15 p_b = (1 - r_b) * cp_base * (0.5 * rho * a_b * v_base ** 3) / 1000.0 e_b = p_b * tau_base cp = lambda l: max(0.05, min(cp_ceiling, cp_ceiling * math.exp(-0.04 * (l - 7.0) ** 2))) p = lambda x: max(1e-9, (1 - x[2]) * cp(x[1]) * (0.5 * rho * x[0] * v ** 3) / 1000.0) ratios = lambda x: ((p(x) * tau_new) / e_b, p(x) / p_b, m_b / x[3], a_b / x[0], aux_b / x[4]) cons = [ (lambda x: p_rated - p(x), p_rated), (lambda x: 75.0 - x[1] * v, 75.0), (lambda x: x[3] - 1500.0 * (x[0] / a_b) ** 1.15 * lossf(x[2], r_b, f_loss), 1000.0), (lambda x: x[4] - 950.0 * (p(x) / p_b) ** 0.75, 500.0), ] return dict(name="wind", bounds=[(a_min, a_max), (4.5, 9.5), (r_min, 0.40), (900.0, 3200.0), (600.0, 2200.0)], cons=cons, ratios=ratios, p=p, x0=lambda r: np.array([r.uniform(60, 120), r.uniform(5.5, 8.5), r.uniform(0.06, 0.22), r.uniform(1500, 2400), r.uniform(800, 1400)]), vars=["A_m2", "TSR", "R", "M_act_kg", "M_aux_kg"], v=v, p_b=p_b)

def build_hydro(r_min=0.03, f_loss=0.0, p_rated=300.0, q_avail=1.5, q_env=0.2, h_gross=30.0, k_loss=1.2, sigma_crit=0.4, rho_w=1000.0, g=9.81, tau_base=4.0, tau_new=4.0): q_allow = max(0.06, q_avail - q_env) q_b, eta_b, r_b = 0.5, 0.72, 0.15 h_b = h_gross - k_loss * q_b ** 2 m_b, a_b, aux_b = 4000.0, 4.0, 2500.0 p_b = (1 - r_b) * eta_b * rho_w * g * q_b * h_b / 1000.0 e_b = p_b * tau_base hn = lambda q: h_gross - k_loss * q * q aref = lambda q: max(0.5, a_b * (q / q_b) ** 0.75) p = lambda x: max(1e-9, (1 - x[2]) * x[1] * rho_w * g * x[0] * max(0.05, hn(x[0])) / 1000.0) ratios = lambda x: ((p(x) * tau_new) / e_b, p(x) / p_b, m_b / x[3], a_b / aref(x[0]), aux_b / x[4]) cons = [ (lambda x: q_allow - x[0], 1.0), (lambda x: hn(x[0]) - 1.0, 10.0), (lambda x: (1.8 - 0.55 * x[0]) - sigma_crit, 1.0), (lambda x: p_rated - p(x), p_rated), (lambda x: x[3] - 3400.0 * (x[0] / q_b) ** 0.80 * lossf(x[2], r_b, f_loss), 1000.0), (lambda x: x[4] - 2100.0 * (x[0] / q_b) ** 0.70, 500.0), ] return dict(name="hydro", bounds=[(0.05, q_allow), (0.45, 0.92), (r_min, 0.35), (2000.0, 6000.0), (1200.0, 4500.0)], cons=cons, ratios=ratios, p=p, x0=lambda r: np.array([r.uniform(0.35, min(1.05, q_allow)), r.uniform(0.65, 0.88), r.uniform(0.06, 0.22), r.uniform(3200, 4600), r.uniform(1900, 3000)]), vars=["Q_m3s", "eta", "R", "M_act_kg", "M_aux_kg"])

def psi(prob, x, w): rv = prob"ratios" if any(v <= 1e-12 for v in rv): return -1e9 return float(np.dot(w, np.log(rv)))

def solve(prob, w, n_starts=40, seed=400, extra_cons=None): rng = np.random.default_rng(seed) cons = [{"type": "ineq", "fun": c[0]} for c in prob["cons"]] if extra_cons: cons += [{"type": "ineq", "fun": c} for c in extra_cons] best, feas = None, 0 for _ in range(n_starts): x0 = np.clip(prob"x0", [b[0] for b in prob["bounds"]], [b[1] for b in prob["bounds"]]) res = minimize(lambda x: -psi(prob, x, w), x0, method="SLSQP", bounds=prob["bounds"], constraints=cons, options={"ftol": 1e-12, "maxiter": 500}) slack = min(float(c"fun") for c in cons) if res.success and slack >= -1e-6: feas += 1 val = psi(prob, res.x, w) if best is None or val > best["psi"]: best = dict(psi=val, m=math.exp(val), x=res.x.copy(), ratios=list(prob"ratios"), slack=slack) if best is not None: best["feasible_starts"] = feas return best

def kkt(prob, x, w, tol=1e-5): """Multipliers of grad f = sum lam_k grad c_k (f=-psi minimised, c>=0), in normalised variables.""" from scipy.optimize import nnls lo = np.array([b[0] for b in prob["bounds"]]); hi = np.array([b[1] for b in prob["bounds"]]) span = hi - lo z0 = (x - lo) / span fx = lambda z: -psi(prob, lo + z * span, w)

Copy
def grad(fun, z, h=1e-6):
    g = np.zeros(len(z))
    for i in range(len(z)):
        zp, zm = z.copy(), z.copy()
        zp[i] += h; zm[i] -= h
        g[i] = (fun(zp) - fun(zm)) / (2 * h)
    return g

gf = grad(fx, z0)
cols, names = [], []
for i in range(len(x)):
    if z0[i] <= tol:
        e = np.zeros(len(x)); e[i] = 1.0; cols.append(e); names.append(f"lower:{prob['vars'][i]}")
    if 1 - z0[i] <= tol:
        e = np.zeros(len(x)); e[i] = -1.0; cols.append(e); names.append(f"upper:{prob['vars'][i]}")
for k, (c, s) in enumerate(prob["cons"]):
    if abs(c(x)) / s <= tol:
        cols.append(grad(lambda z, c=c: c(lo + z * span), z0)); names.append(f"cons{k}")
if not cols:
    return dict(grad_norm=float(np.linalg.norm(gf)), residual=float(np.linalg.norm(gf)), active=[], lam=[])
C = np.array(cols).T
lam, rn = nnls(C, gf)
return dict(grad_norm=float(np.linalg.norm(gf)), residual=float(rn), active=names, lam=[float(v) for v in lam])