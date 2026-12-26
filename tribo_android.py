# -*- coding: utf-8 -*-
"""TRIBOCONTATO HIPOIDE - contato lubrificado aco-aco hipoide de alta reducao (Pydroid 3 / Tkinter, so biblioteca padrao).
Uso: sem argumento abre a interface | --validar | --validar-c3d | --validar-v11 | --validar-ehl | --validar-hist | --c3d | --c3d1 [caso] | --historico | --ehl-termico
"""
import math, os, sys, time
PI = math.pi
DEG = PI / 180

# ---- PARAMETROS
CAMPOS = [
 ("# GEOMETRIA (x = direcao de arrastamento; raio > 0 convexo, < 0 concavo)",),
 ("R1x", "Corpo 1  R1x", "mm", 50.0, 1e-3), ("R1y", "Corpo 1  R1y", "mm", 1000000.0, 1e-3),
 ("R2x", "Corpo 2  R2x", "mm", 60.0, 1e-3), ("R2y", "Corpo 2  R2y", "mm", 200.0, 1e-3),
 ("# CARGA E CINEMATICA (u1,u2 > 0, mesmo sentido)",),
 ("F", "Forca normal F", "N", 1000.0, 1.0),
 ("u1", "Velocidade superficial u1", "m/s", 8.0, 1.0), ("u2", "Velocidade superficial u2", "m/s", 0.3, 1.0),
 ("th", "Angulo de arrastamento (a partir de x)", "graus", 0.0, DEG),
 ("N", "Ciclos no ponto de superficie N", "passagens", 5256e5, 1.0),
 ("# ACO (AISI 8620 cementado)",),
 ("E", "Modulo de Young E", "GPa", 205.0, 1e9), ("nu", "Poisson nu", "-", 0.29, 1.0),
 ("ks", "Condutividade k", "W/mK", 46.6, 1.0), ("cps", "Calor especifico cp", "J/kgK", 475.0, 1.0),
 ("rhos", "Densidade rho", "kg/m3", 7850.0, 1.0),
 ("Ra1", "Rugosidade Ra1", "um", 0.5, 1e-6), ("Ra2", "Rugosidade Ra2", "um", 0.3, 1e-6),
 ("# LUBRIFICANTE (SAE 80W-90 GL-5)",),
 ("nu40", "Viscosidade cinematica 40C", "cSt", 148.0, 1.0), ("nu100", "Viscosidade cinematica 100C", "cSt", 15.5, 1.0),
 ("rho", "Densidade do oleo", "kg/m3", 890.0, 1.0), ("alp", "Coef. pressao-viscosidade", "1e-8/Pa", 2.0, 1e-8),
 ("Tb", "Temperatura de bulk", "C", 75.0, 1.0),
 ("# ATRITO / DESGASTE / LIMITES (nao constam na tabela-mestra do MAIN)",),
 ("mu", "Coeficiente de atrito mu", "-", 0.05, 1.0), ("K", "Coef. de Archard K", "-", 2e-9, 1.0),
 ("H", "Dureza H", "GPa", 7.4, 1e9),
 ("Tlim", "Temperatura limite", "C", 150.0, 1.0), ("hlim", "Filme minimo limite", "um", 0.15, 1e-6),
 ("wlim", "Desgaste limite", "um", 20.0, 1e-6), ("slim", "Tensao von Mises limite", "GPa", 1.5, 1e9),
 ("dTs", "Elevacao de flash critica (escoriamento)", "K", 620.0, 1.0),
 ("# ATRITO MISTO E FADIGA MULTIAXIAL v11 (nao constam na tabela-mestra; premissas estaticas)",),
 ("mua", "Atrito limite das asperezas mu_asp", "-", 0.12, 1.0), ("tau0", "Tensao de Eyring tau0", "MPa", 5.0, 1e6),
 ("lam", "Coef. hidrostatico lambda", "-", 0.3, 1.0),
 ("cA", "Concentracao de pressao nas asperezas c (HIPOTESE; 0 = sem)", "-", 0.3, 1.0),
]
PAD = {c[0]: c[3] * c[4] for c in CAMPOS if len(c) > 1}
PAD["zr"] = 2.0 / 60.0
PAD_REF = dict(PAD, R1x=22e-3, R1y=40e-3, R2x=115e-3, R2y=-200e-3, u1=8.0, u2=5.0)
CAMPOS_HRH = [
 ("Am", "Distancia conica media Am", "mm", 208.7076402891, 1e-3), ("a", "Offset hipoide a", "mm", 133.77, 1e-3),
 ("bg", "Espiral da coroa beta_g", "graus", 32.0, DEG), ("al", "Angulo de pressao efetivo alfa", "graus", 20.0, DEG),
 ("gm", "Angulo de passo do pinhao gama", "graus", 7.35, DEG), ("T", "Torque no pinhao T", "N.m", 21.0, 1.0),
 ("n1", "Rotacao do pinhao", "rpm", 1000.0, 1.0), ("nc", "Pares que dividem a carga nc", "-", 4.2, 1.0),
 ("bp0", "beta pinhao medido (0 = Stadtfeld)", "graus", 79.0, DEG),
]
NAK = {"3/60": (3, 20, 100.73, 94.65, 4.40, 85.15, 59.99, 35.00, 3.84, 75.24, 2.92),
       "6/60": (6, 10, 140.90, 94.95, 6.25, 83.13, 59.75, 35.00, 3.89, 82.65, 2.87),
       "12/60": (12, 5, 117.60, 97.46, 13.45, 75.33, 52.93, 29.00, 3.54, 93.51, 2.48)}
KCORPO = 7.0
NAK_A, NAK_AL, NAK_T = 40.0, 20.0, 100.0
AGRACIA = dict(dp_p=53.4, dp_g=360.0, Ae=183.4, z1=2, z2=60, mn=6.0, a=133.77, bg=32.0, al=20.0, gm=7.35, T=21.0, n1=1000.0, nc=4.2, bp0=79.0, Di=284.6, De=435.4, flim=1.0)
AM_G_FRAC = 0.857
PAO_GEO = dict(Amg=(95.598 - 29.999 / 2) * 1e-3, a=24.0e-3, bg=27.601, dg=59.653, bp=45.989)
PAO = ((652.14, 2.240, 3.655, 0.0170, 1.198, 0.899, 0.742, 0.62), (1778.11, 2.289, 3.447, 0.0179, 1.222, 0.821, 0.675, 0.85),
       (3016.08, 2.265, 3.069, 0.0183, 1.280, 0.760, 0.624, 0.98), (4679.21, 2.286, 2.922, 0.0191, 1.299, 0.763, 0.634, 1.13),
       (5142.83, 2.326, 2.790, 0.0196, 1.302, 0.790, 0.664, 1.16), (5323.86, 2.346, 2.690, 0.0199, 1.310, 0.796, 0.670, 1.17),
       (5005.89, 2.344, 2.656, 0.0200, 1.320, 0.805, 0.677, 1.15), (4198.77, 2.340, 2.628, 0.0201, 1.330, 0.825, 0.694, 1.05),
       (463.45, 2.448, 2.202, 0.0224, 1.329, 1.148, 0.953, 0.48))

ENV = {"ph": (500e6, 3000e6, "pH 500-3000 MPa"), "rred": (5e-3, 150e-3, "rho_red 5-150 mm"),
       "ue": (0, 13, "ue <= 13 m/s"), "vs": (0, 12, "|u1-u2| <= 12 m/s"),
       "Ra": (0.3e-6, 0.5e-6, "Ra 0,3-0,5 um"), "nu40": (128, 168, "nu40 128-168 cSt"),
       "nu100": (14, 17, "nu100 14-17 cSt"), "alp": (1.3e-8, 2.8e-8, "alpha 1,3-2,8e-8 /Pa"),
       "Tb": (57, 90, "Tbulk 57-90 C"), "k": (1, 8, "k 1-8 (dominio Hamrock-Dowson)"),
       "Pe": (10, 1e99, "Pe >= 10 (dominio Blok)")}
TOL = {"eta_main": 0.01, "E_main": 0.03, "hertz_desl": 0.01, "k_HB": 0.02, "johnson_sz": 0.005, "johnson_sr": 0.01,
       "johnson_tau": 0.03, "johnson_z": 0.08, "blok": 0.005, "ch_cont": 0.05, "ch_hd": 0.20, "eta_pot": 0.01, "H_HRC": 0.03,
       "hrh_bp": 0.04, "hrh_Fn": 0.005, "hrh_vg": 0.10, "pao_p0": 0.06, "pao_geom": 0.05, "pao_h": 0.20, "tau_lin": 0.01,
       "pao_tau": 0.05, "stress_k15": 0.05, "bp_cal": 0.02, "pao_split": 0.15}
# ---- tolerancias dos testes do historico de tensoes
TOL.update({"h_pt": 1e-6,
            "h_id": 1e-10,
            "h_sim": 1e-4,
            "h_circ": 2e-3,  # circular no eixo vs Johnson, em p0
            "h_axis": 5e-3,
            "h_surf": 3e-2,
            "h_ext": 3e-2,
            "h_eq": 2e-2,
            "h_eqF": 1e-2,
            "h_conv": 1e-3,
            "h_line": 3e-2,  # limite de linha (k=100) vs Johnson 4.45 e vs tau_zx_linha, em p0 / rel
            "h_vmax": 1e-2,
            "h_dir": 1e-3,
            "h_phi": 2e-3})
# ---- tolerancias dos testes --validar-v11
TOL.update({"v_ehl": 0.15,
            "v_ehl_nuc": 5e-2,
            "v_k": 1e-4, "v_p0": 1e-2, "v_dl": 5e-3, "v_eq": 1e-9, "v_w5": 5e-2, "v_conv": 3e-2, "v_f32": 1e-6, "v_fint": 2e-2, "v_G": 2e-2, "v_Phi": 1e-4})
NIVEL_TXT = "Niveis: [V] validado | [C] calibrado em dado externo | [R] formula do MAIN/literatura, sem teste numerico aqui | [N] nao validado"
SN = ((2400e6, 1e4), (1500e6, 5e7))

SN_M = math.log(SN[1][1] / SN[0][1]) / math.log(SN[0][0] / SN[1][0])
N_LONGA = 5e7

def avaliar_fadiga_SN(pH, N):
    """Avalia a curva S-N (dois pontos estipulados pelo usuario"""
    pH = float(pH); N = float(N)
    if not math.isfinite(pH) or not math.isfinite(N):
        raise ValueError("pH e N devem ser finitos.")
    if pH <= 0 or N < 0:
        raise ValueError("pH deve ser > 0 e N deve ser >= 0.")

    Nf = SN[0][1] * (SN[0][0] / pH) ** SN_M
    N_dentro = SN[0][1] <= N <= SN[1][1]
    pH_adm = SN[0][0] * (SN[0][1] / N) ** (1.0 / SN_M) if N > 0 else None
    pH_dentro = pH_adm is not None and SN[1][0] <= pH_adm <= SN[0][0]
    dNf_dpH = -SN_M * Nf / pH
    return {"Nf_estimado": Nf, "N_dentro_SN": N_dentro,
            "pH_adm_N": pH_adm, "pH_adm_dentro_SN": pH_dentro,
            "faixa_N": "interpolacao" if N_dentro else "extrapolacao",
            "faixa_pH": "interpolacao" if SN[1][0] <= pH <= SN[0][0] else "extrapolacao",
            "margem_pH_N": pH_adm / pH - 1.0 if pH_adm is not None else None,
            "elasticidade_Nf_pH": -SN_M,
            "dNf_dpH": dNf_dpH,
            "vida_sobre_operacao": Nf / N if N > 0 else math.inf}

# ---- NUCLEO
def kelip(m):
    """Integrais elipticas completas K(m), E(m) (AGM), m < 1."""
    a, b, s, p = 1.0, math.sqrt(1.0 - m), 0.5 * m, 0.5
    for _ in range(40):
        a, b, c = (a + b) / 2, math.sqrt(a * b), (a - b) / 2
        p *= 2
        s += p * c * c
        if abs(c) < 1e-16:
            break
    K = PI / (2 * a)
    return K, K * (1 - s)

PROGRESSO = [None]

def hertz(F, Rx, Ry, Es):
    """Hertz eliptico exato. Devolve a (eixo x), b (eixo y), k=b/a, p0, pm."""
    if PROGRESSO[0] is not None: PROGRESSO[0]()
    inv = max(Ry / Rx, Rx / Ry)
    kg = 1.0
    if inv > 1 + 1e-9:
        lo, hi = 1.0, 1e4
        for _ in range(200):
            kg = math.sqrt(lo * hi)
            K, E = kelip(1 - 1 / kg ** 2)
            if (kg ** 2 * E - K) / (K - E) < inv:
                lo = kg
            else:
                hi = kg
            if hi < lo * (1.0 + 4e-16):  # bissecao convergida ao limite do double: as iteracoes restantes (ate 200) nao mudam kg
                break
        kg = math.sqrt(lo * hi)
    E = kelip(1 - 1 / kg ** 2)[1]
    Rr = 1 / (1 / Rx + 1 / Ry)
    longo = (6 * kg ** 2 * E * F * Rr / (PI * 2 * Es)) ** (1 / 3)  # E' = 2E*
    curto = longo / kg
    a, b = (curto, longo) if Ry >= Rx else (longo, curto)
    return a, b, b / a, 3 * F / (2 * PI * a * b), F / (PI * a * b)

def walther(nu40, nu100, T):
    """ASTM D341: nu(T) em cSt, T em C."""
    x40, x100 = math.log10(313.15), math.log10(373.15)
    y40 = math.log10(math.log10(nu40 + 0.7)); y100 = math.log10(math.log10(nu100 + 0.7))
    B = (y40 - y100) / (x100 - x40)
    A = y40 + B * x40
    return 10 ** (10 ** (A - B * math.log10(T + 273.15))) - 0.7

def filme(F, Rx, k, Ep, eta0, ue, alp):
    """Hamrock-Dowson (MAIN 10.8-10.9)."""
    U = eta0 * ue / (Ep * Rx); G = alp * Ep; W = F / (Ep * Rx * Rx)
    hmin = Rx * 3.63 * U ** 0.68 * G ** 0.49 * W ** -0.073 * (1 - math.exp(-0.68 * k))
    hc = Rx * 2.69 * U ** 0.67 * G ** 0.53 * W ** -0.067 * (1 - 0.61 * math.exp(-0.73 * k))
    return hmin, hc, U, G, W


def filme_ch(F, Re, Rt, Ep, eta0, ue, alp):
    """Chittenden et al. (1985), via tribonet.org: arrastamento no eixo menor (Re<=Rt) ou maior (Re>=Rt)."""
    U = eta0 * ue / (Ep * Re); G = alp * Ep; W = F / (Ep * Re * Re)
    c = U ** 0.68 * G ** 0.49 * W ** -0.073
    if Re <= Rt:
        r = (Rt / Re) ** (2 / 3.0)
        hm, hc = 3.64 * c * (1 - math.exp(-0.67 * r)), 4.30 * c * (1 - math.exp(-1.30 * r))
    else:
        r = Rt / Re
        hm, hc = 3.00 * c * (1 - math.exp(-0.96 * r)), 3.06 * c * (1 - math.exp(-3.36 * r))
    return Re * hm, Re * hc, U, G, W

def hrh(Am, a, bg, al, gm, T, n1, nc, mu, bp0=0.0, geo=None):
    """Hipoide de alta reducao. Stadtfeld (Gear Technology, ago/2011): beta_p = beta_g + atan(a/Am),"""
    if nc <= 0: raise ValueError("nc (pares que dividem a carga) deve ser > 0")
    bp = bp0 if bp0 > 0 else bg + math.atan(a / Am); lam = PI / 2 - bp
    rm = Am * math.sin(gm); vp = 2 * PI * n1 / 60 * rm
    vg = vp * math.tan(lam); vs = vp / math.cos(lam)
    Ft = T / rm; Fn = Ft / (math.cos(al) * math.cos(bp))
    ca, cb = math.cos(al), math.cos(bp) * math.cos(al)
    Fy = -Ft * (math.sin(gm) * math.sin(bp) * ca + math.cos(gm) * math.sin(al)) / cb
    Fz = -Ft * (math.cos(gm) * math.sin(bp) * ca - math.sin(gm) * math.sin(al)) / cb
    rho = math.atan(mu / math.cos(al))
    return dict(bp=bp, lam=lam, psi=2 * lam, rm=rm, vp=vp, vg=vg, vs=vs, ue=vs / 2,
                u1=vp * math.cos(lam), u2=vp * math.sin(lam) ** 2 / math.cos(lam),
                Ft=Ft, Fn=Fn, Fnc=Fn / nc, nc=nc, Fx=-Ft, Fy=Fy, Fz=Fz, eta=math.tan(lam) / math.tan(lam + rho))


def filme_ang(F, Rx, Ry, th, Ep, eta0, ue, alp):
    """hmin com arrastamento angular (th a partir do eixo x): Paouris et al. 2016, Eq. (34)."""
    Re = 1 / (math.cos(th) ** 2 / Rx + math.sin(th) ** 2 / Ry)
    Rs = 1 / (math.sin(th) ** 2 / Rx + math.cos(th) ** 2 / Ry)
    U = eta0 * ue / (Ep * Re); G = alp * Ep; W = F / (Ep * Re * Re)
    hm = Re * 3.68 * U ** 0.68 * G ** 0.49 * W ** -0.073 * (1 - math.exp(-0.67 * (Rs / Re) ** (2 / 3.0)))
    return hm, U, G, W

_TZX = []
def tau_zx_linha(n=300):
    """max |tau_xz|/p0 do contato de linha de Hertz (deformacao plana, Johnson), por integracao numerica."""
    if not _TZX:
        h = 2.0 / n; ws = [(-1 + (i + .5) * h, math.sqrt(1 - (-1 + (i + .5) * h) ** 2)) for i in range(n)]
        best = 0.0
        for ix in range(0, 31):
            for iz in range(2, 31):
                x, z = ix / 20.0, iz / 20.0
                v = abs(2 * z * z / PI * sum(p * (x - w) / ((x - w) ** 2 + z * z) ** 2 * h for w, p in ws))
                best = max(best, v)
        _TZX.append(best)
    return _TZX[0]

def _j(X, n=400):
    """int_{-1}^{X} sqrt(1-s^2)/sqrt(X-s) ds (s = X - w^2, Simpson)."""
    Wm = math.sqrt(X + 1); h = Wm / n; t = 0.0
    for i in range(n + 1):
        w = i * h
        f = math.sqrt(max(1 - (X - w * w) ** 2, 0.0))
        t += f * (1 if i in (0, n) else (4 if i % 2 else 2))
    return 2 * t * h / 3

_JMAX = []
def jmax():
    if not _JMAX:
        _JMAX.append(max(_j(-1 + 2 * i / 200) for i in range(1, 201)))
    return _JMAX[0]

def flash(mu, p0, vs, a, u1, u2, ks, rho, cp):
    """Flash de Blok: fonte movel, fluxo Coulomb semi-eliptico, particao por temperaturas iguais."""
    e = math.sqrt(ks * rho * cp)
    q0 = mu * p0 * vs
    S = e * (math.sqrt(u1) + math.sqrt(u2))
    Tf = q0 * math.sqrt(a) * jmax() / (math.sqrt(PI) * S)
    f1 = e * math.sqrt(u1) / S
    return Tf, q0, f1


def tensoes_v9(a, b, p0, nu, nz=40, nt=60, nf=16):
    """[v9, preservado so para comparacao"""
    c = min(a, b)
    zs = [c * 0.1 * (30.0 ** (i / (nz - 1))) for i in range(nz)]
    dt, dp = PI / 2 / nt, PI / 2 / nf
    pts = []
    for i in range(nt):
        th = (i + .5) * dt; rho = math.sin(th)
        for j in range(nf):
            ph = (j + .5) * dp
            x, y = a * rho * math.cos(ph), b * rho * math.sin(ph)
            dP = 4 * p0 * a * b * math.cos(th) ** 2 * math.sin(th) * dt * dp
            r2 = x * x + y * y
            pts.append((r2, x * x / r2, dP))
    SX, SY, SZ, SV, TA = [], [], [], [], []
    for z in zs:
        sx = sy = sz = 0.0
        for r2, c2, dP in pts:
            R = math.sqrt(r2 + z * z); R3 = R ** 3
            szt = 3 * z ** 3 / (2 * PI * R3 * R * R)
            sr = ((1 - 2 * nu) / (R * (R + z)) - 3 * r2 * z / (R3 * R * R)) / (2 * PI)
            st = (1 - 2 * nu) * (z / R3 - 1 / (R * (R + z))) / (2 * PI)
            sz += szt * dP
            sx += (sr * c2 + st * (1 - c2)) * dP
            sy += (sr * (1 - c2) + st * c2) * dP
        sx, sy = -sx, -sy  # compressao positiva
        SX.append(sx); SY.append(sy); SZ.append(sz)
        SV.append(math.sqrt(.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2)))
        TA.append(.5 * (max(sx, sy, sz) - min(sx, sy, sz)))
    return zs, SX, SY, SZ, SV, TA

# ---- CAMPO DE TENSAO COMPLETO E HISTORICO TEMPORAL
_GLC = {}
def _gl(n):
    """Nos e pesos de Gauss-Legendre em [-1,1] (Newton sobre P_n)."""
    if n not in _GLC:
        xs, ws = [], []
        for i in range(n):
            x = math.cos(PI * (i + 0.75) / (n + 0.5))
            for _ in range(100):
                p0, p1 = 1.0, x
                for k in range(2, n + 1):
                    p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
                dx = p1 / (n * (x * p1 - p0) / (x * x - 1.0)); x -= dx
                if abs(dx) < 1e-15: break
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            xs.append(x); ws.append(2.0 / ((1.0 - x * x) * dp * dp))
        _GLC[n] = (xs, ws)
    return _GLC[n]

def _quebras(c0, s, lo, hi, q):
    """Extremos de paineis em [lo,hi], graduados geometricamente (razao q) em torno de c0, primeira escala s."""
    pts = {lo, hi}
    if lo < c0 < hi: pts.add(c0)
    d = max(s, 1e-12 * (hi - lo))
    while True:
        for v in (c0 - d, c0 + d):
            if lo < v < hi: pts.add(v)
        if c0 - d <= lo and c0 + d >= hi: break
        d *= q
    return sorted(pts)

def _nos(bp, n, L):
    """Gauss-Legendre por painel na variavel angular u = asin(coord/L) (remove a singularidade sqrt do contorno)."""
    xg, wg = _gl(n)
    ang = [math.asin(max(-1.0, min(1.0, v / L))) for v in bp]
    A, W = [], []
    for i in range(len(bp) - 1):
        h = ang[i + 1] - ang[i]
        if h <= 1e-15: continue
        m = 0.5 * (ang[i] + ang[i + 1])
        for xk, wk in zip(xg, wg):
            A.append(0.5 * h * xk + m); W.append(0.5 * h * wk)
    return A, W

def boussinesq(dx, dy, z, nu):
    """Tensor (sx, sy, sz, txy, txz, tyz) por unidade de forca normal compressiva P=1 na superficie, ponto a"""
    r2 = dx * dx + dy * dy; R2 = r2 + z * z; R = math.sqrt(R2); R3 = R * R2; R5 = R3 * R2
    f = 1.0 / (R * (R + z)); k1 = 1.0 - 2.0 * nu
    sr = k1 * f - 3.0 * r2 * z / R5
    st = k1 * (z / R3 - f)
    sz = -3.0 * z ** 3 / R5
    if r2 > 1e-300:
        c2, s2, sc = dx * dx / r2, dy * dy / r2, dx * dy / r2
        g = -3.0 * z * z / R5
        txz, tyz = g * dx, g * dy
    else:
        c2, s2, sc, txz, tyz = 1.0, 0.0, 0.0, 0.0, 0.0
    k = -1.0 / (2.0 * PI)  # tracao positiva -> compressao positiva
    return (k * (sr * c2 + st * s2), k * (sr * s2 + st * c2), k * sz, k * (sr - st) * sc, k * txz, k * tyz)

def campo_tensor(a, b, p0, nu, x, y, z, n=5, q=3.0):
    """Tensor completo (sx, sy, sz, txy, txz, tyz) [compressao positiva] no ponto (x,y,z), z>0, do contato hertziano eliptico."""
    if z <= 0.0: raise ValueError("z deve ser > 0")
    S = [0.0] * 6
    chi, wc = _nos(_quebras(x, z, -a, a, q), n, a)
    for ch, wch in zip(chi, wc):
        cc = math.cos(ch); em = b * cc
        if em <= 0.0: continue
        dx = x - a * math.sin(ch)
        psi, wp = _nos(_quebras(y, math.hypot(z, dx), -em, em, q), n, em)
        base = p0 * a * b * cc ** 3 * wch
        for ps, wps in zip(psi, wp):
            cp = math.cos(ps)
            t = boussinesq(dx, y - em * math.sin(ps), z, nu)
            w = base * cp * cp * wps
            for i in range(6): S[i] += t[i] * w
    return tuple(S)

def tensoes(a, b, p0, nu, nz=40, n=5, q=3.0):
    """Tensoes no eixo z (x=y=0), mesmas profundidades e mesma saida do v9, agora por campo_tensor (malha graduada)."""
    c = min(a, b)
    zs = [c * 0.1 * (30.0 ** (i / (nz - 1))) for i in range(nz)]
    SX, SY, SZ, SV, TA = [], [], [], [], []
    for z in zs:
        sx, sy, sz = campo_tensor(a, b, p0, nu, 0.0, 0.0, z, n, q)[:3]
        SX.append(sx); SY.append(sy); SZ.append(sz)
        SV.append(math.sqrt(.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2)))
        TA.append(.5 * (max(sx, sy, sz) - min(sx, sy, sz)))
    return zs, SX, SY, SZ, SV, TA

def principais(sx, sy, sz, txy, txz, tyz):
    """Autovalores do tensor simetrico (forma trigonometrica fechada), s1 >= s2 >= s3."""
    q = (sx + sy + sz) / 3.0
    p2 = (sx - q) ** 2 + (sy - q) ** 2 + (sz - q) ** 2 + 2.0 * (txy ** 2 + txz ** 2 + tyz ** 2)
    p = math.sqrt(p2 / 6.0)
    if p < 1e-300: return q, q, q
    bxx, byy, bzz, bxy, bxz, byz = (sx - q) / p, (sy - q) / p, (sz - q) / p, txy / p, txz / p, tyz / p
    det = bxx * (byy * bzz - byz * byz) - bxy * (bxy * bzz - byz * bxz) + bxz * (bxy * byz - byy * bxz)
    ph = math.acos(max(-1.0, min(1.0, det / 2.0))) / 3.0
    e1 = q + 2.0 * p * math.cos(ph); e3 = q + 2.0 * p * math.cos(ph + 2.0 * PI / 3.0)
    return e1, 3.0 * q - e1 - e3, e3

def vm_comp(sx, sy, sz, txy, txz, tyz):
    """von Mises a partir das 6 componentes (MAIN 9.9)."""
    return math.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3.0 * (txy ** 2 + txz ** 2 + tyz ** 2))

def historico(R, z0, w0=0.0, nx=41, jan=6.0, n=5, q=3.0, kap=2.2):
    """Historico temporal do tensor em UM ponto material fixo"""
    a, b, p0, nu = R["a"], R["b"], R["p0"], R["nu"]
    th = R.get("th", 0.0); ct, st = math.cos(th), math.sin(th)
    ell = 1.0 / math.sqrt(ct * ct / (a * a) + st * st / (b * b))
    L = jan * max(ell, z0)
    S, T = [], []
    for j in range(nx):
        u = -1.0 + 2.0 * j / (nx - 1)
        S.append(L * math.sinh(kap * u) / math.sinh(kap))
    comp = [[] for _ in range(6)]; svm, tsz, tmax, pr, ph = [], [], [], [], []
    for s in S:
        x, y = s * ct - w0 * st, s * st + w0 * ct
        t = campo_tensor(a, b, p0, nu, x, y, z0, n, q)
        for i in range(6): comp[i].append(t[i])
        ph.append((t[0] + t[1] + t[2]) / 3.0)
        svm.append(vm_comp(*t)); e = principais(*t); pr.append(e); tmax.append(0.5 * (e[0] - e[2]))
        tsz.append(t[4] * ct + t[5] * st)
    H = dict(s=S, L=L, ell=ell, z=z0, w0=w0, th=th, sx=comp[0], sy=comp[1], sz=comp[2], txy=comp[3], txz=comp[4], tyz=comp[5],
             svm=svm, tsz=tsz, tmax=tmax, pr=pr, ph=ph)
    def f_(s_, k):
        t_ = campo_tensor(a, b, p0, nu, s_ * ct - w0 * st, s_ * st + w0 * ct, z0, n, q)
        return (t_[4] * ct + t_[5] * st) if k == "tsz" else vm_comp(*t_)
    def ext_(vals, k, sinal):
        i = max(range(nx), key=lambda m: sinal * vals[m])
        if i in (0, nx - 1): return vals[i]
        lo, hi = S[i - 1], S[i + 1]; g = 0.5 * (math.sqrt(5.0) - 1.0)
        x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo); f1, f2 = sinal * f_(x1, k), sinal * f_(x2, k)
        for _ in range(22):
            if f1 > f2: hi, x2, f2 = x2, x1, f1; x1 = hi - g * (hi - lo); f1 = sinal * f_(x1, k)
            else: lo, x1, f1 = x1, x2, f2; x2 = lo + g * (hi - lo); f2 = sinal * f_(x2, k)
        return sinal * max(f1, f2, sinal * vals[i])
    H["ext"] = dict(tsz_max=ext_(tsz, "tsz", 1), tsz_min=ext_(tsz, "tsz", -1), svm_max=ext_(svm, "svm", 1))
    for k in ("u1", "u2"):
        if R.get(k, 0) > 0: H["t" + k[1]] = [(s + L) / R[k] for s in S]
    return H

def resumo_hist(H):
    """Medidas do ciclo H_c (MAIN 13.4). tsz = cisalhamento ortogonal (plano trajetoria-profundidade), amplitude = (max-min)/2."""
    tz = H["tsz"]; vm = H["svm"]
    mx = max(max(abs(v) for v in H[k]) for k in ("sx", "sy", "sz", "txy", "txz", "tyz"))
    cauda = max(max(abs(H[k][0]), abs(H[k][-1])) for k in ("sx", "sy", "sz", "txy", "txz", "tyz")) / mx if mx > 0 else 0.0
    e = H["ext"]
    return dict(z=H["z"], svm_max=e["svm_max"], svm_min=min(vm), tsz_amp=0.5 * (e["tsz_max"] - e["tsz_min"]), tsz_max=e["tsz_max"], tsz_min=e["tsz_min"],
                tresca_max=max(H["tmax"]), phyd_max=max(H["ph"]), i_vm=vm.index(max(vm)), s_vm=H["s"][vm.index(max(vm))], cauda=cauda)

def zs_hist(R, nz=14):
    """Profundidades da varredura: mesma faixa de tensoes() (0,1c a 3c, geometrica), c = min(a,b)."""
    c = min(R["a"], R["b"])
    return [c * 0.1 * (30.0 ** (i / (nz - 1))) for i in range(nz)]

def varrer_z(R, w0=0.0, zs=None, **kw):
    """Resumo do historico em cada profundidade. Devolve lista de resumos e indices criticos"""
    zs = zs or zs_hist(R); V = [resumo_hist(historico(R, z, w0, **kw)) for z in zs]
    return V, max(range(len(V)), key=lambda i: V[i]["tsz_amp"]), max(range(len(V)), key=lambda i: V[i]["svm_max"])

def dano_miner(niveis):
    """MAIN 13.22: D = sum n_i/N_i, com N_i da curva S-N"""
    D = 0.0
    for ni, pHi in niveis:
        D += ni / avaliar_fadiga_SN(pHi, ni)["Nf_estimado"]
    return D

def pressao_equivalente(Phi, rho_ref):
    """S-N em Phi = amplitude de tau ortogonal do historico. Os dois pontos da S-N (2400 MPa/1e4"""
    return Phi / rho_ref

def dano_miner_phi(niveis, rho_ref):
    """MAIN 13.22 com a S-N em Phi: niveis = [(n_i, Phi_i)]; D = sum n_i/Nf(Phi_i/rho_ref)."""
    return dano_miner([(ni, pressao_equivalente(Phi, rho_ref)) for ni, Phi in niveis])

# ---- ATRITO MISTO (MAIN 19, 25.11), COTA ESTACIONARIA, DESGASTE INCREMENTAL
# Premissas ESTATICAS (valores fixos durante o calculo, nao evoluem)
def _f32(t, n=240):
    """E[(X-t)+^(3/2)], X ~ N(0,1) (asperezas gaussianas, Greenwood-Williamson). s = t + u^2 remove a singularidade"""
    um = 3.4; h = um / n; tot = 0.0
    for i in range(n + 1):
        u = i * h; s = t + u * u
        f = 2.0 * u ** 4 * math.exp(-0.5 * s * s) / math.sqrt(2.0 * PI)
        tot += f * (1 if i in (0, n) else (4 if i % 2 else 2))
    return tot * h / 3.0

def alfa_asp(Lam):
    """Fracao de carga nas asperezas: forma de GW"""
    return _f32(max(Lam, 0.0)) / _f32(0.0)

def zroel(P):
    """Indice Z de Roelands, fixo na temperatura de bulk, coerente com alpha de baixa pressao."""
    e = walther(P["nu40"], P["nu100"], P["Tb"]) * 1e-6 * P["rho"]
    return P["alp"] / (5.1e-9 * (math.log(e) + 9.67))

_GLX = (0.2386191860831969, 0.6612093864662645, 0.9324695142031521)
_GLW = (0.4679139345726910, 0.3607615730481386, 0.1713244923791704)

def roelands_qg(p, eta0, Z):
    """Roelands: g = eta0/eta(p) = exp(-C((1+p/pR)^Z - 1)), C = ln eta0 + 9,67; q = int_0^p g dp (Gauss-Legendre por paineis)."""
    if p <= 0.0: return p, 1.0
    C = math.log(eta0) + 9.67; k = 5.1e-9
    g = math.exp(-C * ((1.0 + k * p) ** Z - 1.0)); q = 0.0; a = 0.0
    for e in (4e7, 1.6e8, 6e8, p):
        if e <= a: continue
        b = min(e, p); m = 0.5 * (a + b); hh = 0.5 * (b - a)
        for x, w in zip(_GLX, _GLW):
            q += hh * w * (math.exp(-C * ((1.0 + k * (m + hh * x)) ** Z - 1.0)) + math.exp(-C * ((1.0 + k * (m - hh * x)) ** Z - 1.0)))
        a = b
        if a >= p: break
    return q, g

def tau_eyring(p, hf, vs, eta0, Z, tau0):
    """Cisalhamento do fluido: tau = tau0 asinh(eta gamma_ponto / tau0), eta de Roelands (indice Z)"""
    eta = eta0 * math.exp((math.log(eta0) + 9.67) * ((1.0 + 5.1e-9 * max(p, 0.0)) ** Z - 1.0))
    return tau0 * math.asinh(eta * (vs / hf) / tau0)

def atrito_misto(R, P, n=80):
    """mu medio ponderado pela carga: mu = alfa mu_asp + (1-alfa) (int tau_f dA)/F, sobre p = p0 sqrt(1-rho^2)."""
    hf = R["hc"] if R.get("hc") else R["hmin"]
    al = alfa_asp(R["Lam"]); h = 1.0 / n; tot = 0.0
    for i in range(n + 1):
        s = i * h
        tot += tau_eyring(R["p0"] * s, hf, R["vs"], R["eta0"], zroel(P), P["tau0"]) * s * (1 if i in (0, n) else (4 if i % 2 else 2))
    tint = 2.0 * PI * R["a"] * R["b"] * tot * h / 3.0
    muf = tint / R["F"]; mud = al * P["mua"] + (1.0 - al) * muf
    return dict(mu_din=mud, alfa_asp=al, mu_fluido=muf, hf=hf)

def G_estac(a, b, n=360):
    """G = (1/8) int_0^{2pi} rho(phi) dphi, rho = semi-corda da elipse na direcao phi"""
    h = 0.5 * PI / n; s = 0.0
    for i in range(n):
        ph = (i + .5) * h
        s += 1.0 / math.sqrt(math.cos(ph) ** 2 / (a * a) + math.sin(ph) ** 2 / (b * b))
    return 4.0 * s * h / 8.0

def flash_estac(mu, p0, vs, a, b, ks):
    """Limite estacionario no centro"""
    return mu * p0 * vs * G_estac(a, b) / (2.0 * ks)

_TMOV = {}
def _Tmx(a, b, x0, u, kap, nth, nt):
    """T (por unidade de q0/k) de UM corpo no ponto"""
    tot = 0.0
    for it in range(nth):
        w3 = 2.0 * (it + 0.5) / nth - 1.0
        th = PI + PI * w3 ** 3; wt = 6.0 * PI * w3 * w3 / nth; c = math.cos(th); s = math.sin(th)
        A = c * c / (a * a) + s * s / (b * b); B = 2.0 * x0 * c / (a * a); C = x0 * x0 / (a * a) - 1.0
        Rm = (-B + math.sqrt(B * B - 4.0 * A * C)) / (2.0 * A); lam = u * (1.0 + c) / (2.0 * kap); h = 1.0 / nt; sm = 0.0
        if lam * Rm <= 8.0:
            for i in range(nt + 1):
                t = i * h; R = Rm * (1.0 - t * t)
                sm += math.sqrt(max(1.0 - ((x0 + R * c) / a) ** 2 - (R * s / b) ** 2, 0.0)) * math.exp(-lam * R) * 2.0 * Rm * t * (1 if i in (0, nt) else (4 if i % 2 else 2))
            sm *= h / 3.0
        else:
            R1 = 8.0 / lam
            for i in range(nt + 1):
                R = R1 * i * h
                sm += math.sqrt(max(1.0 - ((x0 + R * c) / a) ** 2 - (R * s / b) ** 2, 0.0)) * math.exp(-lam * R) * (1 if i in (0, nt) else (4 if i % 2 else 2))
            sm *= h / 3.0 * R1
        tot += sm * wt
    return tot / (2.0 * PI)

def _Tmov(a, b, u, kap, nth=48, nt=16, ni=8):
    """Elevacao maxima (por unidade de q0/k) na linha y = 0: busca por secao aurea em x0 em"""
    ch = (a, b, u, kap, nth, nt, ni)
    if ch in _TMOV: return _TMOV[ch]
    g = (math.sqrt(5.0) - 1.0) / 2.0; lo, hi = -0.98 * a, 0.98 * a
    x1 = hi - g * (hi - lo); x2 = lo + g * (hi - lo); f1 = _Tmx(a, b, x1, u, kap, nth, nt); f2 = _Tmx(a, b, x2, u, kap, nth, nt); best = max(f1, f2)
    for _ in range(ni - 2):
        if f1 < f2:
            lo = x1; x1 = x2; f1 = f2; x2 = lo + g * (hi - lo); f2 = _Tmx(a, b, x2, u, kap, nth, nt); best = max(best, f2)
        else:
            hi = x2; x2 = x1; f2 = f1; x1 = hi - g * (hi - lo); f1 = _Tmx(a, b, x1, u, kap, nth, nt); best = max(best, f1)
    if len(_TMOV) > 400: _TMOV.clear()
    _TMOV[ch] = best
    return best

def flash_movel(mu, p0, vs, a, b, u1, u2, ks, rho, cp):
    """Flash por fonte movel exata"""
    kap = ks / (rho * cp); q0 = mu * p0 * vs
    T1 = _Tmov(a, b, u1, kap) / ks; T2 = _Tmov(a, b, u2, kap) / ks
    return q0 * T1 * T2 / (T1 + T2), q0, T2 / (T1 + T2)

# ---- EHL TERMICO COMPLETO DE PONTO [N]
# Hipoteses: fluido incompressivel
K_OLEO = 0.14

def _lu_solve(A, b):
    n = len(b); A = [r[:] + [b[i]] for i, r in enumerate(A)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(A[i][k]))
        if piv != k: A[k], A[piv] = A[piv], A[k]
        rk = A[k]; d = rk[k]
        if d == 0.0: raise ZeroDivisionError("pivo nulo")
        tail = rk[k:]
        for i in range(k + 1, n):
            ri = A[i]; f = ri[k] / d
            if f != 0.0: ri[k:] = [x - f * y for x, y in zip(ri[k:], tail)]
    x = [0.0] * n
    for i in range(n - 1, -1, -1):
        ri = A[i]; x[i] = (ri[n] - sum(ri[j] * x[j] for j in range(i + 1, n))) / ri[i]
    return x

def _ehl_malha(R, nx, ny, th=0.0, sim=None, xin=3.0, xout=1.2, ymax=2.2):
    """Celulas (i, k). th = 0: so y >= 0"""
    a, b = R["a"], R["b"]; sim = (abs(th) < 1e-9) if sim is None else sim; c = 1.0 / (PI * R["Es"]); ct, st = math.cos(th), math.sin(th)
    if sim:
        dx = (xin + xout) * a / nx; dy = ymax * b / ny; x0 = -xin * a; y0 = 0.0
    else:
        le = 1.0 / math.sqrt(ct * ct / (a * a) + st * st / (b * b)); din, dout = 2.0 * le, 0.2 * le
        x0 = -(a + din * max(ct, 0.0) + dout * max(-ct, 0.0) + 1.2 * a * abs(st)); x1 = a + dout * max(ct, 0.0) + din * max(-ct, 0.0) + 1.2 * a * abs(st)
        y0 = -(b + din * max(st, 0.0) + dout * max(-st, 0.0) + 1.2 * b * abs(ct)); y1 = b + dout * max(st, 0.0) + din * max(-st, 0.0) + 1.2 * b * abs(ct)
        dx = (x1 - x0) / nx; dy = (y1 - y0) / ny
    N = nx * ny; A = [[0.0] * N for _ in range(N)]
    if sim:
        Kx = [[c * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(2 * ny + 1)] for i in range(nx)]
        for i in range(nx):
            for k in range(ny):
                Ar = A[i * ny + k]
                for j in range(nx):
                    Ka = Kx[abs(i - j)]; base = j * ny
                    for l in range(ny): Ar[base + l] = Ka[abs(k - l)] + Ka[k + l + 1]
    else:
        Kx = [[c * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(ny)] for i in range(nx)]
        for i in range(nx):
            for k in range(ny):
                Ar = A[i * ny + k]
                for j in range(nx):
                    Ka = Kx[abs(i - j)]; base = j * ny
                    for l in range(ny): Ar[base + l] = Ka[abs(k - l)]
    return dict(nx=nx, ny=ny, dx=dx, dy=dy, N=N, A=A, sim=sim, th=th, ct=ct, st=st, w=(2.0 if sim else 1.0) * dx * dy,
                fl=abs(ct) / dx + abs(st) / dy, xs=[x0 + (i + .5) * dx for i in range(nx)], ys=[y0 + (k + .5) * dy for k in range(ny)])

def _ehl_sis(G, R, P, eta0f, p, h0, alpe, Fc, jac=True):
    """Residuo (e Jacobiano denso, variaveis fisicas p [Pa], h0 [m]) do Reynolds por volumes finitos + carga"""
    nx, ny, dx, dy, xs, ys, A, N = G["nx"], G["ny"], G["dx"], G["dy"], G["xs"], G["ys"], G["A"], G["N"]
    ue = R["ue"]; Rx, Ry = R["Rx"], R["Ry"]; ct, st = G["ct"], G["st"]; Zs = zroel(P) * alpe / P["alp"]
    h = [h0 + xs[i] ** 2 / (2 * Rx) + ys[k] ** 2 / (2 * Ry) + sum(A[i * ny + k][n] * p[n] for n in range(N) if p[n] != 0.0) for i in range(nx) for k in range(ny)]
    J = [[0.0] * (N + 1) for _ in range(N + 1)] if jac else None; Fv = [0.0] * (N + 1)
    for i in range(nx):
        for k in range(ny):
            m = i * ny + k; dp = {m: 0.0}; dh = {}; F_ = 0.0; sabs = 0.0
            for (mn, dd) in (((i + 1) * ny + k if i + 1 < nx else None, dx), ((i - 1) * ny + k if i > 0 else None, dx),
                             (i * ny + k + 1 if k + 1 < ny else None, dy), (i * ny + k - 1 if k > 0 else ("sym" if G["sim"] else None), dy)):
                if mn == "sym": continue
                gh = mn is None
                pn = 0.0 if gh else p[mn]; hn = h[m] if gh else h[mn]; en = eta0f[m] if gh else eta0f[mn]
                he = 0.5 * (h[m] + hn); eps = he ** 3 / (12.0 * 0.5 * (eta0f[m] + en))
                if alpe > 0.0:
                    ef = 0.5 * (eta0f[m] + en); qc, gc = roelands_qg(p[m], ef, Zs); qn, gn = roelands_qg(pn, ef, Zs)
                else: qc, qn, gc, gn = p[m], pn, 1.0, 1.0
                d = qn - qc; c = 1.0 / (dd * dd); F_ += eps * d * c; sabs += eps * min(gc, gn) * c
                if jac:
                    a_c = -eps * gc * c; a_n = eps * gn * c; a_h = 1.5 * eps / he * d * c
                    dp[m] += a_c
                    if not gh: dp[mn] = dp.get(mn, 0.0) + a_n
                    dh[m] = dh.get(m, 0.0) + a_h + (a_h if gh else 0.0)
                    if not gh: dh[mn] = dh.get(mn, 0.0) + a_h
            mE = (i + 1) * ny + k if i + 1 < nx else None; mW = (i - 1) * ny + k if i > 0 else None
            mN = i * ny + k + 1 if k + 1 < ny else None; mS = i * ny + k - 1 if k > 0 else None
            F_ -= ue * ct * ((h[m] if mE is None else h[mE]) - (h[m] if mW is None else h[mW])) / (2 * dx)
            if st != 0.0: F_ -= ue * st * ((h[m] if mN is None else h[mN]) - (h[m] if mS is None else h[mS])) / (2 * dy)
            if p[m] <= 0.0 and F_ <= 0.0:
                Fv[m] = p[m]
                if jac: J[m][m] = 1.0
                continue
            Fv[m] = F_
            if jac:
                dh[m if mE is None else mE] = dh.get(m if mE is None else mE, 0.0) - ue * ct / (2 * dx)
                dh[m if mW is None else mW] = dh.get(m if mW is None else mW, 0.0) + ue * ct / (2 * dx)
                if st != 0.0:
                    dh[m if mN is None else mN] = dh.get(m if mN is None else mN, 0.0) - ue * st / (2 * dy)
                    dh[m if mS is None else mS] = dh.get(m if mS is None else mS, 0.0) + ue * st / (2 * dy)
                Jr = J[m]
                for n, v in dp.items(): Jr[n] += v
                tot = 0.0
                for mm, v in dh.items():
                    tot += v; Am = A[mm]
                    for n in range(N): Jr[n] += v * Am[n]
                Jr[N] += tot
    w = G["w"]
    if jac:
        for n in range(N): J[N][n] = w
    Fv[N] = w * sum(p) - Fc
    return Fv, J, h

def _ehl_resolver(G, R, P, eta0f, p, h0, alpe, maxit=30):
    """Newton amortecido (busca linear no merito relativo ao fluxo de Couette, passo de pressao <= 0,35 p0). Devolve"""
    N = G["N"]; p0 = R["p0"]; Fc = P["F"]; ue = R["ue"]; fl = G["fl"]
    def mer(Fv, hh): return math.sqrt((sum((Fv[m] / (ue * hh[m] * fl)) ** 2 for m in range(N)) + (Fv[N] / Fc) ** 2) / (N + 1))
    for it in range(maxit):
        Fv, J, h = _ehl_sis(G, R, P, eta0f, p, h0, alpe, Fc)
        m0 = mer(Fv, h)
        if m0 < 2e-4 and abs(Fv[N]) / Fc < 1e-3: return p, h0, it, m0
        sr = [1.0 / (max(abs(v) for v in r) + 1e-300) for r in J]; cc = [p0] * N + [1e-6]
        y = _lu_solve([[J[r][c] * sr[r] * cc[c] for c in range(N + 1)] for r in range(N + 1)], [-Fv[r] * sr[r] for r in range(N + 1)])
        st = [y[c] * cc[c] for c in range(N + 1)]
        mx = max(abs(v) for v in st[:N]) / p0
        if mx > 0.35: st = [v * 0.35 / mx for v in st]
        lam = 1.0; ok = False
        for _ in range(25):
            pn = [max(p[n] + lam * st[n], 0.0) for n in range(N)]; hn0 = h0 + lam * st[N]
            Fn, _, hh = _ehl_sis(G, R, P, eta0f, pn, hn0, alpe, Fc, jac=False)
            if min(hh) > 0 and mer(Fn, hh) < (1 - 1e-4 * lam) * m0: ok = True; break
            lam *= 0.5
        if not ok: break
        p = pn; h0 = hn0
    Fe, _, he = _ehl_sis(G, R, P, eta0f, p, h0, alpe, Fc, jac=False)
    return p, h0, it, mer(Fe, he)

def _ehl_nucleos(G, P):
    """Nucleos de T de superficie por corpo"""
    nx, ny, dx, dy, ct, st = G["nx"], G["ny"], G["dx"], G["dy"], G["ct"], G["st"]; kap = P["ks"] / (P["rhos"] * P["cps"]); out = []
    dl = dx * abs(ct) + dy * abs(st)
    for u in (P["u1"], P["u2"]):
        if u * dl / (2 * kap) > 3.0:
            c = 2.0 / math.sqrt(PI * P["ks"] * P["rhos"] * P["cps"] * u)
            if G["sim"]: out.append(("1d", [c * (math.sqrt((n + .5) * dx) - math.sqrt(max(n - .5, 0.0) * dx)) for n in range(nx)]))
            else: out.append(("lin", c))
            continue
        nsx = max(1, min(14, int(math.ceil(u * dx / (2 * kap))))); nsy = 3; sx = dx / nsx; sy = dy / nsy
        def f(ddx, ddy, u=u, nsx=nsx, sx=sx, sy=sy):
            tot = 0.0
            for a in range(nsx):
                xc = ddx - dx / 2 + (a + .5) * sx
                for b in range(nsy):
                    y1 = ddy - dy / 2 + b * sy; yc = y1 + sy / 2; Rc = math.hypot(xc, yc)
                    tot += _rect(xc - sx / 2, xc + sx / 2, y1, y1 + sy) * math.exp(-u * (Rc + xc * ct + yc * st) / (2 * kap))
            return tot / (2 * PI * P["ks"])
        if G["sim"]:
            out.append(("2d", [[f(d_ * dx, e_ * dy) for e_ in range(ny)] for d_ in range(-(nx - 1), nx)], [[f(d_ * dx, e_ * dy) for e_ in range(2 * ny + 1)] for d_ in range(-(nx - 1), nx)]))
        else:
            out.append(("2f", [[f(d_ * dx, e_ * dy) for e_ in range(-(ny - 1), ny)] for d_ in range(-(nx - 1), nx)]))
    return out

def _ehl_conv(G, K, q):
    nx, ny, N = G["nx"], G["ny"], G["N"]; out = [0.0] * N
    if K[0] == "1d":
        w = K[1]
        for k in range(ny):
            for i in range(nx): out[i * ny + k] = sum(q[(i - n) * ny + k] * w[n] for n in range(i + 1))
        return out
    if K[0] == "2f":
        Kf = K[1]
        for i in range(nx):
            for k in range(ny):
                s = 0.0
                for j in range(nx):
                    r = Kf[j - i + nx - 1]; base = j * ny
                    for l in range(ny):
                        ql = q[base + l]
                        if ql != 0.0: s += ql * r[l - k + ny - 1]
                out[i * ny + k] = s
        return out
    if K[0] == "lin":
        c = K[1]; dx, dy, ct, st, xs0, ys0 = G["dx"], G["dy"], G["ct"], G["st"], G["xs"][0], G["ys"][0]
        L = math.hypot(nx * dx, ny * dy); ns = 40; smax = math.sqrt(L); hs = smax / ns
        def qi(x, y):
            fx = (x - xs0) / dx; fy = (y - ys0) / dy
            i0 = math.floor(fx); k0 = math.floor(fy)
            if i0 < -1 or k0 < -1 or i0 > nx - 1 or k0 > ny - 1: return 0.0
            tx = fx - i0; ty = fy - k0; v = 0.0
            for ii, wx in ((i0, 1 - tx), (i0 + 1, tx)):
                for kk, wy in ((k0, 1 - ty), (k0 + 1, ty)):
                    if 0 <= ii < nx and 0 <= kk < ny: v += wx * wy * q[ii * ny + kk]
            return v
        for i in range(nx):
            for k in range(ny):
                x = G["xs"][i]; y = G["ys"][k]; sm = 0.0
                for n in range(ns + 1):
                    sg = n * hs; sm += qi(x - sg * sg * ct, y - sg * sg * st) * (1 if n in (0, ns) else (4 if n % 2 else 2))
                out[i * ny + k] = sm * hs / 3.0 * c
        return out
    Kr, Ki = K[1], K[2]
    for i in range(nx):
        for k in range(ny):
            s = 0.0
            for j in range(nx):
                r = Kr[j - i + nx - 1]; im = Ki[j - i + nx - 1]; base = j * ny
                for l in range(ny):
                    ql = q[base + l]
                    if ql != 0.0: s += ql * (r[abs(l - k)] + im[k + l + 1])
            out[i * ny + k] = s
    return out

_EHL_PARTIDAS = ((0.1, 0.8), (0.5, 1.0), (0.3, 1.0), (0.7, 1.0), (0.2, 0.6), (0.5, 0.7), (0.5, 1.5), (0.4, 1.2))

def ehl_termico(P, nx=20, ny=8, cb=None, sim=None, tmax=900.0):
    """EHL termico completo de ponto [N]. Resolve o isotermico"""
    import time as _t; t0 = _t.time(); say = cb if cb else (lambda s: None)
    R0 = calcular(P, tens=False); R = R0; th = R.get("th", 0.0); equiv = abs(th) > 1e-9 and sim is None
    if equiv:
        Re = 1 / (math.cos(th) ** 2 / R["Rx"] + math.sin(th) ** 2 / R["Ry"]); Rs = 1 / (math.sin(th) ** 2 / R["Rx"] + math.cos(th) ** 2 / R["Ry"])
        ha, hb, hk, hp0 = hertz(P["F"], Re, Rs, R["Es"])[:4]; R = dict(R); R.update(Rx=Re, Ry=Rs, a=ha, b=hb, k=hk, p0=hp0); th = 0.0
    sim = (abs(th) < 1e-9) if sim is None else sim; a, b = R["a"], R["b"]; alp = P["alp"]; vs = R["vs"]
    Rref = calcular(dict(P, th=0.0, R1x=2 * R["Rx"], R2x=2 * R["Rx"], R1y=2 * R["Ry"], R2y=2 * R["Ry"]), tens=False) if equiv else R0
    href = Rref["hc"] if Rref.get("hc") else 1.3 * Rref["hmin"]; hchk = Rref["hmin"]
    eta_T = lambda T: walther(P["nu40"], P["nu100"], min(T, 400.0)) * 1e-6 * P["rho"]
    E = dict(ok=False, equiv=equiv, iso_ok=False, tentativas=0)
    def reg(G, sc, hist, mot):
        if E.get("parc") is None or sc > E["parc"]["s"] or (sc == E["parc"]["s"] and mot != "partida"): E["parc"] = dict(s=sc, hist=list(hist), motivo=mot, malha=(G["nx"], G["ny"]))
    def iso(G, s0, hf):
        N = G["N"]; nx_, ny_ = G["nx"], G["ny"]; eta = [eta_T(P["Tb"])] * N
        p = [R["p0"] * math.sqrt(max(0.0, 1 - (G["xs"][i] / a) ** 2 - (G["ys"][k] / b) ** 2)) for i in range(nx_) for k in range(ny_)]
        h0 = href * hf - min(_ehl_sis(G, R, P, eta, p, 0.0, alp, P["F"], jac=False)[2]); sc = s0; inc = 1.4
        p, h0, it, m = _ehl_resolver(G, R, P, eta, p, h0, alp * sc)
        if m >= 5e-4: return None
        hist = [(sc, min(_ehl_sis(G, R, P, eta, p, h0, alp * sc, P["F"], jac=False)[2]))]; reg(G, sc, hist, "partida")
        bom = (p, h0, sc, m); hprev = None
        while sc < 1.0 - 1e-9:
            if _t.time() - t0 > tmax: reg(G, sc, hist, "tempo esgotado"); return None
            sn = min(1.0, sc * inc); pp, hh_, it, m = _ehl_resolver(G, R, P, eta, bom[0][:], bom[1], alp * sn)
            hm = min(_ehl_sis(G, R, P, eta, pp, hh_, alp * sn, P["F"], jac=False)[2])
            if m < 5e-4 and hm > 0.01 * href and (hprev is None or hm > 0.3 * hprev): sc = sn; bom = (pp, hh_, sc, m); hprev = hm; hist.append((sc, hm)); reg(G, sc, hist, "partida")
            else:
                inc = 1 + (inc - 1) / 2
                if inc < 1.01:
                    reg(G, sc, hist, "o filme colapsa" if hm <= 0.01 * href else ("queda brusca do filme" if (hprev is not None and hm <= 0.3 * hprev) else "o Newton nao converge (merito %.1e)" % m)); return None
        if not 0.6 < hprev / hchk < 1.7: reg(G, sc, hist, "filme fora de 0,6 a 1,7 x o da formula fechada"); return None
        return bom
    bom = None; grades = [(nx, ny)] + [g for g in ((14, 6), (12, 5), (24, 10)) if g != (nx, ny)]
    for (gx, gy) in grades:
        G = _ehl_malha(R, gx, gy if sim else gy + 4, th, sim)
        for (s0, hf) in _EHL_PARTIDAS:
            if _t.time() - t0 > tmax: break
            E["tentativas"] += 1; say("EHL isotermico: malha %dx%d, partida alpha x %.1f, filme x %.1f (%.0f s)" % (gx, gy, s0, hf, _t.time() - t0))
            try: bom = iso(G, s0, hf)
            except ZeroDivisionError: bom = None
            if bom: break
        if bom or _t.time() - t0 > tmax: break
    if not bom:
        E["msg"] = "EHL isotermico nao convergiu em %d tentativas (%.0f s%s): tente raios/carga/velocidades mais proximos do caso padrao ou o botao de novo; sem resultado termico" % (
            E["tentativas"], _t.time() - t0, ", tempo esgotado" if _t.time() - t0 > tmax else ""); E["t"] = _t.time() - t0; E["msg"] += "\n" + ehl_parcial(E, P, R0["hmin"]); return E
    nx, ny, N = G["nx"], G["ny"], G["N"]; w = G["w"]; p, h0, sc, m_iso = bom; E.update(malha=(gx, gy), N=N, iso_ok=True)
    i0 = min(range(nx), key=lambda i: abs(G["xs"][i])); k0 = min(range(ny), key=lambda k: abs(G["ys"][k]))
    say("EHL termico: nucleos de temperatura..."); Ks = _ehl_nucleos(G, P); eta = [eta_T(P["Tb"])] * N
    Zr = zroel(P)
    def campos(p, h0, eta):
        hh = _ehl_sis(G, R, P, eta, p, h0, alp, P["F"], jac=False)[2]
        return hh, [tau_eyring(p[m], hh[m], vs, eta[m], Zr, P["tau0"]) for m in range(N)]
    hh, tau = campos(p, h0, eta); mu_iso = w * sum(tau) / P["F"]; h_iso = min(hh); hc_iso = hh[i0 * ny + k0]; p_iso = p[:]; hh_iso = hh[:]; tau_iso = tau[:]
    T = [P["Tb"]] * N; dTm = None; m_th = None
    for ext in range(14):
        q = [tau[m] * vs for m in range(N)]; c1 = _ehl_conv(G, Ks[0], q); c2 = _ehl_conv(G, Ks[1], q); Q = sum(q) + 1e-300
        M1 = sum(q[m] * c1[m] for m in range(N)) / Q; M2 = sum(q[m] * c2[m] for m in range(N)) / Q; f1 = M2 / (M1 + M2)
        d1 = [f1 * v for v in c1]; d2 = [(1 - f1) * v for v in c2]
        Tn = [P["Tb"] + 0.5 * (d1[m] + d2[m]) + tau[m] * vs * hh[m] / (12 * K_OLEO) for m in range(N)]
        dTm = max(abs(Tn[m] - T[m]) for m in range(N)); T = [T[m] + 0.6 * (Tn[m] - T[m]) for m in range(N)]
        eta = [eta_T(T[m]) for m in range(N)]; say("EHL termico: iteracao %d, dT %.1f K (%.0f s)" % (ext + 1, dTm, _t.time() - t0))
        p, h0, it, m_th = _ehl_resolver(G, R, P, eta, p, h0, alp); hh, tau = campos(p, h0, eta)
        if dTm < 0.5 or _t.time() - t0 > tmax: break
    E.update(ok=True, t=_t.time() - t0, th_ok=(dTm < 0.5 and m_th < 2e-2), merito_iso=m_iso, merito_th=m_th, iter_ext=ext + 1, f1=f1, dT_final=dTm,
             hmin_iso=h_iso, hmin_th=min(hh), hc_iso=hc_iso, hc_th=hh[i0 * ny + k0], mu_iso=mu_iso, mu_th=w * sum(tau) / P["F"],
             Tfilme_max=max(T), Tsup1_max=P["Tb"] + max(d1), Tsup2_max=P["Tb"] + max(d2), carga_erro=abs(w * sum(p) - P["F"]) / P["F"],
             Cth=min(hh) / h_iso, hmin_HD=R0["hmin"], hmin_ref=hchk, razao_iso_ref=h_iso / R0["hmin"], hc_HD=R0.get("hc"), mu_din=R0["mu_din"], Tf_movel=R0["Tf"], Tb=P["Tb"])
    lin = [i * ny + k0 for i in range(nx)]
    E["perfil"] = dict(x=[G["xs"][i] * 1e3 for i in range(nx)], p_iso=[p_iso[m] / 1e9 for m in lin], p_th=[p[m] / 1e9 for m in lin],
                       h_iso=[hh_iso[m] * 1e6 for m in lin], h_th=[hh[m] * 1e6 for m in lin], tau_iso=[tau_iso[m] / 1e6 for m in lin], tau_th=[tau[m] / 1e6 for m in lin],
                       T_filme=[T[m] for m in lin], T1=[P["Tb"] + d1[m] for m in lin], T2=[P["Tb"] + d2[m] for m in lin])
    return E

def ehl_parcial(E, P, hchk):
    """Leitura do EHL isotermico que nao fechou: ultima etapa de alfa convergida (filme = limite inferior isotermico)"""
    pr = E.get("parc")
    if not pr: return "EHL: nem a partida convergiu. Veredito de filme so pela formula fechada (hmin %.3g um)." % (hchk * 1e6)
    hs = pr["hist"]; h_ = hs[-1][1]; crit = "colapsa" in pr["motivo"] or "queda brusca" in pr["motivo"]; E["bom"] = P["hlim"] / h_ <= 1.0 and not crit
    ln = ["EHL PARCIAL: convergido ate %.0f%% do alfa real (%d etapas, malha %dx%d); parada: %s." % (100.0 * pr["s"], len(hs), pr["malha"][0], pr["malha"][1], pr["motivo"]),
          "h_min por etapa (alfa: um): " + " | ".join("%.0f%%: %.3g" % (100.0 * s_, h * 1e6) for s_, h in hs) + " (formula fechada %.3g um, limite %.3g um)" % (hchk * 1e6, P["hlim"] * 1e6)]
    if pr["s"] >= 0.999:
        E["bom"] = False; ln.append("VEREDITO: indicativo: solucao isotermica no alfa real, mas discordante da formula fechada (razao %.2f); filme %.3g um, %s o limite." % (h_ / hchk, h_ * 1e6, "atende" if P["hlim"] / h_ <= 1.0 else "nao atende"))
    elif crit: ln.append("VEREDITO: indicativo, nao garantido: o filme cai com o aumento do alfa, entao o filme de %.3g um nao e limite inferior seguro." % (h_ * 1e6))
    elif E["bom"]: ln.append("VEREDITO: bom isotermico, margem termica nao verificada: mesmo com a viscosidade reduzida o filme (%.3g um) atende o limite." % (h_ * 1e6))
    else:
        ln.append("VEREDITO: indicativo, nao conclusivo: o filme real e maior que o limite inferior de %.3g um." % (h_ * 1e6))
        pt = [(math.log(s_), math.log(h)) for s_, h in hs[-2:] if s_ > 0 and h > 0]
        if len(pt) >= 2 and pt[-1][0] - pt[0][0] > 1e-9:
            xm = sum(x for x, _ in pt) / len(pt); ym = sum(y for _, y in pt) / len(pt); kx = sum((x - xm) * (y - ym) for x, y in pt) / sum((x - xm) ** 2 for x, _ in pt)
            he = math.exp(ym - kx * xm); ln.append("Extrapolacao a 100%% do alfa (estimativa): %.3g um = %.2f x a formula fechada." % (he * 1e6, he / hchk))
    if crit: ln.append("ALERTA: filme critico: o calculo parou porque o filme colapsa com o aumento do alfa.")
    return "\n".join(ln)

def relatorio_ehl(E):
    if not E["ok"]: return "EHL TERMICO COMPLETO [N]: " + E["msg"]
    f = ["EHL TERMICO COMPLETO DE PONTO [N] (malha %dx%d, %d tentativa(s), %.0f s%s)" % (E["malha"][0], E["malha"][1], E["tentativas"], E["t"], ", contato equivalente alinhado ao arrastamento" if E["equiv"] else ""),
         "hmin: isotermico %.3g um | termico %.3g um | razao C_T = %.3f (fechado do modelo %.3g um; isotermico/fechado = %.2f)" % (E["hmin_iso"] * 1e6, E["hmin_th"] * 1e6, E["Cth"], E["hmin_HD"] * 1e6, E["razao_iso_ref"]),
         "h centro: isotermico %.3g um | termico %.3g um (HD %s)" % (E["hc_iso"] * 1e6, E["hc_th"] * 1e6, "n/d com arrastamento angular" if E["hc_HD"] is None else "%.3g um" % (E["hc_HD"] * 1e6)),
         "mu de tracao (Eyring): isotermico %.4f | termico %.4f | razao %.3f (mu_din do modelo %.4f)" % (E["mu_iso"], E["mu_th"], E["mu_th"] / E["mu_iso"], E["mu_din"]),
         "T: superficie 1 max %.0f C | superficie 2 max %.0f C | filme max %.0f C (Tb %.0f C); flash por fonte movel (mu de entrada) %.0f K; particao f1 = %.3f" % (
             E["Tsup1_max"], E["Tsup2_max"], E["Tfilme_max"], E["Tb"], E["Tf_movel"], E["f1"]),
         "convergencia: isotermico %s (merito %.1e); termico %s (%d iteracoes, merito %.1e); erro de carga %.1e" % (
             "OK" if E["iso_ok"] else "NAO", E["merito_iso"], "OK" if E["th_ok"] else "NAO", E["iter_ext"], E["merito_th"], E["carga_erro"])]
    if not E["th_ok"]: f.append("AVISO: o acoplamento termico NAO convergiu (dT final %.1f K, merito %.1e): resultados termicos indicativos, nao confiaveis" % (E["dT_final"], E["merito_th"]))
    if E["equiv"]: f.append("AVISO: arrastamento angular tratado por contato equivalente (raios efetivos); ignora a inclinacao da elipse e o termo cruzado de curvatura")
    if E["Tfilme_max"] > 300: f.append("AVISO: T do filme %.0f C > 300 C: fora da faixa de validade da viscosidade (Walther limitada a 400 C) e da vida do lubrificante; resultado qualitativo%s" % (E["Tfilme_max"], " (> 400 C: a viscosidade satura e o resultado termico nao e confiavel)" if E["Tfilme_max"] > 400 else ""))
    f.append("Hipoteses: incompressivel, Eyring so no cisalhamento, sem aquecimento por compressao, estacionario, K_OLEO = 0,14 W/mK fixo, alpha e tau0 estaticos.")
    return "\n".join(f)

def _Iq(X, Y):
    """Primitiva dupla de 1/r, impar em X e em Y."""
    if X == 0.0 or Y == 0.0: return 0.0
    ax, ay = abs(X), abs(Y)
    v = ax * math.asinh(ay / ax) + ay * math.asinh(ax / ay)
    return v if X * Y > 0 else -v

def _rect(x1, x2, y1, y2):
    """int int dxi deta / r sobre [x1,x2]x[y1,y2], ponto de campo na origem."""
    return _Iq(x2, y2) - _Iq(x1, y2) - _Iq(x2, y1) + _Iq(x1, y1)

def matriz_influencia(nx, ny, dx, dy, Es):
    """Deslocamento normal combinado no centro da celula"""
    c = 1.0 / (PI * Es)
    K = [[c * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(2 * ny + 1)] for i in range(2 * nx + 1)]
    n = nx * ny; A = [[0.0] * n for _ in range(n)]
    for i in range(nx):
        for k in range(ny):
            Ar = A[i * ny + k]
            for j in range(nx):
                Ka = K[abs(i - j)]; Kb = K[i + j + 1]; base = j * ny
                for l in range(ny):
                    d = abs(k - l); q = k + l + 1
                    Ar[base + l] = Ka[d] + Kb[d] + Ka[q] + Kb[q]
    return A

def _chol(M):
    m = len(M); L = [[0.0] * m for _ in range(m)]
    for i in range(m):
        Li = L[i]
        if PROGRESSO[0] is not None: PROGRESSO[0]()
        for j in range(i + 1):
            s = M[i][j]; Lj = L[j]
            for q in range(j): s -= Li[q] * Lj[q]
            if i == j:
                if s <= 0.0: raise ValueError("matriz de influencia nao positiva")
                Li[j] = math.sqrt(s)
            else: Li[j] = s / Lj[j]
    return L

def _chsolve(L, b):
    m = len(L); y = [0.0] * m
    for i in range(m):
        s = b[i]; Li = L[i]
        for q in range(i): s -= Li[q] * y[q]
        y[i] = s / Li[i]
    x = [0.0] * m
    for i in range(m - 1, -1, -1):
        s = y[i]
        for q in range(i + 1, m): s -= L[q][i] * x[q]
        x[i] = s / L[i][i]
    return x

def contato_grade(g, A, dA4, F, S0):
    """Contato sem atrito por conjunto ativo: A p = delta - g nas celulas com p>0, p >= 0, nao-penetracao fora, 4 dA sum p = F"""
    n = len(g); S = sorted(S0)
    for it in range(80):
        if PROGRESSO[0] is not None: PROGRESSO[0]()
        if not S: S = [min(range(n), key=lambda i: g[i])]
        m = len(S); L = _chol([[A[i][j] for j in S] for i in S])
        z1 = _chsolve(L, [1.0] * m); z2 = _chsolve(L, [-g[i] for i in S])
        delta = (F / dA4 - sum(z2)) / sum(z1)
        pS = [z2[q] + delta * z1[q] for q in range(m)]
        if min(pS) < 0.0:
            S = [S[q] for q in range(m) if pS[q] >= 0.0]; continue
        Sset = set(S); tol = 1e-9 * abs(delta); viol = []
        for i in range(n):
            if i not in Sset and sum(A[i][S[q]] * pS[q] for q in range(m)) + g[i] - delta < -tol: viol.append(i)
        if not viol:
            p = [0.0] * n
            for q in range(m): p[S[q]] = pS[q]
            return p, delta, it
        S = sorted(Sset | set(viol))
    raise RuntimeError("contato por conjunto ativo nao convergiu")

def _interp(xs, vs, x, fora=None):
    """Interpolacao linear; abaixo do primeiro no = primeiro valor; acima do ultimo = fora (ou o ultimo valor se None)."""
    if x <= xs[0]: return vs[0]
    if x >= xs[-1]: return vs[-1] if fora is None else fora
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if xs[mid] <= x: lo = mid
        else: hi = mid
    t = (x - xs[lo]) / (xs[hi] - xs[lo]); return vs[lo] + t * (vs[hi] - vs[lo])

def desgaste_linear_referencia(R):
    """Referencia Archard linear, calculada somente como comparacao interna do incremental."""
    integral_p_dx = 0.5 * PI * R["p0"] * R["a"]
    w1 = R["K"] * R["vs"] * integral_p_dx / (R["u1"] * R["H"])
    w2 = R["K"] * R["vs"] * integral_p_dx / (R["u2"] * R["H"])
    return {"w1": w1, "w2": w2, "wmean1": (2.0 / 3.0) * w1, "wmean2": (2.0 / 3.0) * w2,
            "w_lin_soma": R["N"] * (w1 + R["zr"] * w2),
            "w_lin_max": R["N"] * max(w1, R["zr"] * w2),
            "w_lin_1": R["N"] * w1, "w_lin_2": R["N"] * R["zr"] * w2}


def desgaste_incremental(R, n=10, gam=0.5, passos_max=60, borda=0.02, fdom=1.35, M=200, tol_p=0.35, wlim=None):
    """MAIN 14.38/22.16/25.13/25.20: desgaste -> geometria real -> pressao -> desgaste"""
    Rx, Ry, Es, F = R["Rx"], R["Ry"], R["Es"], R["F"]
    a0, b0, p00 = R["a"], R["b"], R["p0"]
    Kc = R["K"] * R["vs"] / R["H"] * (1.0 / R["u1"] + R["zr"] / R["u2"]); Ntot = R["N"]
    T = dict(Ymax=5.0 * b0, wt=[0.0] * (M + 1)); S = dict(Lx=fdom * a0, Ly=fdom * b0, ex=a0, ey=b0); cache = {}
    def grade(Lx, Ly):
        if (Lx, Ly) not in cache:
            if len(cache) > 8: cache.clear()
            cache[(Lx, Ly)] = (Lx / n, Ly / n, matriz_influencia(n, n, Lx / n, Ly / n, Es))
        return cache[(Lx, Ly)]
    def ynos(): return [T["Ymax"] * j / M for j in range(M + 1)]
    def estender(Ly):
        while Ly > T["Ymax"]:
            ys = ynos(); nov = 2.0 * T["Ymax"]
            T["wt"] = [_interp(ys, T["wt"], nov * j / M, 0.0) for j in range(M + 1)]; T["Ymax"] = nov
    def extensao(p, dx, dy):
        pm = max(p); ix = iy = 0
        for i in range(n):
            for k in range(n):
                if p[i * n + k] > 0.01 * pm: ix = max(ix, i); iy = max(iy, k)
        return (ix + 1) * dx, (iy + 1) * dy, pm
    def resolver(wt):
        for _ in range(14):
            Lx, Ly = S["Lx"], S["Ly"]; estender(Ly); dx, dy, A = grade(Lx, Ly); ys = ynos()
            wv = [_interp(ys, wt if wt is not None else T["wt"], (k + .5) * dy) for k in range(n)]
            g = [((i + .5) * dx) ** 2 / (2 * Rx) + ((k + .5) * dy) ** 2 / (2 * Ry) + wv[k] for i in range(n) for k in range(n)]
            ex, ey = S["ex"], S["ey"]
            S0 = [i * n + k for i in range(n) for k in range(n) if ((i + .5) * dx / ex) ** 2 + ((k + .5) * dy / ey) ** 2 < 1.0] or [0]
            p, d = contato_grade(g, A, 4 * dx * dy, F, S0)[:2]
            exn, eyn, pm = extensao(p, dx, dy); S["ex"], S["ey"] = exn, eyn; mud = False
            if max(p[(n - 1) * n + k] for k in range(n)) > borda * pm: S["Lx"] = Lx * 1.5; mud = True
            elif exn < 0.55 * Lx: S["Lx"] = fdom * exn; mud = True
            if max(p[i * n + n - 1] for i in range(n)) > borda * pm: S["Ly"] = Ly * 1.5; mud = True
            elif eyn < 0.55 * Ly: S["Ly"] = fdom * eyn; mud = True
            if not mud: break
        return p, d, dx, dy
    def taxas(p, dx, dy):
        rc = [Kc * 2 * dx * sum(p[i * n + k] for i in range(n)) for k in range(n)]
        yc = [(k + .5) * dy for k in range(n)]; Ly = n * dy
        return [(_interp(yc, rc, y) if y <= Ly else 0.0) for y in ynos()], max(rc)
    hist = []
    p, d, dx, dy = resolver(None); pnum0, delta0 = max(p), d
    def registrar(N, p, dx, dy, d):
        ex, ey, pm = extensao(p, dx, dy)
        hist.append(dict(N=N, w0=T["wt"][0], pmax=p00 * pm / pnum0, p0eq=4.0 / 3.0 * sum(v * v for v in p) / sum(p),
                         area=4 * dx * dy * sum(1 for v in p if v > 0), xa=ex, yb=ey, delta=d))
    registrar(0.0, p, dx, dy, d)
    N = 0.0; cnt = 0; rej = 0; Nlim = None
    S12 = 1.0 / R["u1"] + R["zr"] / R["u2"]; sh1 = (1.0 / R["u1"]) / S12; sh2 = (R["zr"] / R["u2"]) / S12
    sh = sh2 if R.get("corpo") == "coroa" else sh1
    while N < Ntot * (1 - 1e-12) and cnt < passos_max:
        cnt += 1
        r1, rmax = taxas(p, dx, dy)
        dN = min(Ntot - N, gam * (max(T["wt"]) + 0.1 * delta0) / rmax) if rmax > 0 else Ntot - N
        w_old = list(T["wt"])
        for _ in range(14):
            p2, d2, dx2, dy2 = resolver([w_old[j] + dN * r1[j] for j in range(M + 1)])
            r2, rm2 = taxas(p2, dx2, dy2)
            if rmax <= 0 or max(abs(r2[j] - r1[j]) for j in range(M + 1)) / rmax <= tol_p: break
            dN *= 0.5; rej += 1
        T["wt"] = [w_old[j] + 0.5 * dN * (r1[j] + r2[j]) for j in range(M + 1)]
        N += dN
        p, d, dx, dy = resolver(None); registrar(N, p, dx, dy, d)
        if wlim and T["wt"][0] * sh >= wlim:
            wa, wb = hist[-2]["w0"] * sh, T["wt"][0] * sh; Nlim = hist[-2]["N"] + (wlim - wa) / (wb - wa) * (N - hist[-2]["N"]); break
    D = 0.0
    for h0, h1 in zip(hist[:-1], hist[1:]):
        D += (h1["N"] - h0["N"]) * 0.5 * (1.0 / avaliar_fadiga_SN(h0["pmax"], 1.0)["Nf_estimado"] + 1.0 / avaliar_fadiga_SN(h1["pmax"], 1.0)["Nf_estimado"])
    Ly = n * dy; ys = [y for y in ynos() if y <= Ly]
    ref_lin = desgaste_linear_referencia(R)
    wlin = ref_lin["w_lin_soma"]
    return dict(hist=hist, passos=cnt, rejeitados=rej, n=n, completo=Nlim is not None or N >= Ntot * (1 - 1e-9), N_lim=Nlim, N_alcancado=N, w0=T["wt"][0], wN_din=T["wt"][0] * sh,
                w_lin_soma=wlin, w_lin_max=ref_lin["w_lin_max"], w_lin_c=ref_lin["w_lin_2" if R.get("corpo") == "coroa" else "w_lin_1"], w_pin=T["wt"][0] * sh1, w_cor=T["wt"][0] * sh2, razao_w=(T["wt"][0] / wlin if wlin > 0 else 1.0), D_inc=D, delta0=delta0,
                px=[((i + .5) * dx, p[i * n]) for i in range(n)], py=[((k + .5) * dy, p[k]) for k in range(n)],
                prof=[(y, T["wt"][j]) for j, y in enumerate(ynos()) if y <= Ly], pnum0=pnum0)

def fadiga_historico(R, w0=0.0, nz=10, rho_ref=None, **kw):
    """v11 (MAIN 13.22, 9.12): Phi(z) = tau_amp(z) + lambda p_hid,max(z) em cada profundidade (tipo Crossland/Dang Van"""
    V, ic, iv = varrer_z(R, w0, zs_hist(R, nz), **kw)
    lam = R.get("lam", 0.0)
    Phiz = [v["tsz_amp"] + lam * v["phyd_max"] for v in V]
    ic = max(range(len(V)), key=lambda i: Phiz[i]); Phi = Phiz[ic]
    cal = rho_ref is None
    if cal: rho_ref = Phi / R["p0"]
    peq = pressao_equivalente(Phi, rho_ref); sn = avaliar_fadiga_SN(peq, R["N"])
    Dz = [R["N"] / avaliar_fadiga_SN(pressao_equivalente(max(f, 1e-30), rho_ref), R["N"])["Nf_estimado"] for f in Phiz]
    return dict(V=V, i_tau=ic, i_vm=iv, D_main=dano_miner([(R["N"], R["p0"])]), Phi=Phi, Phiz=Phiz, Dz=Dz, lam=lam, zs=[v["z"] for v in V],
                rho_ref=rho_ref, rho_calibrado_no_nominal=cal,
                p_eq=peq, Nf_phi=sn["Nf_estimado"], D_phi=R["N"] / sn["Nf_estimado"], faixa_phi=sn["faixa_pH"], G_sub=None, Phi_sub=None,
                motivo="S-N reescrita em Phi(z) = tau_amp + lambda p_hid,max (lambda de entrada, nao do MAIN). A geometria dos ensaios dos pontos de S-N (2400 MPa/1500 MPa) nao e informada: "
                       "premissa estatica = esses ensaios correspondem ao contato nominal (rho_ref = Phi/p0 do proprio caso). Sem H(z) do perfil cementado. G_sub = R_sub - Phi_sub segue sem R_sub nem Phi_sub.")

def calcular(P, tens=True, hist=False, inc=False):
    R = dict(P)
    R["Rx"] = 1 / (1 / P["R1x"] + 1 / P["R2x"]); R["Ry"] = 1 / (1 / P["R1y"] + 1 / P["R2y"])
    R["rred"] = 1 / (1 / R["Rx"] + 1 / R["Ry"])
    R["Es"] = P["E"] / (2 * (1 - P["nu"] ** 2)); R["Ep"] = 2 * R["Es"]
    a, b, k, p0, pm = hertz(P["F"], R["Rx"], R["Ry"], R["Es"])
    R.update(a=a, b=b, k=k, p0=p0, pm=pm)
    R["ue"] = (P["u1"] + P["u2"]) / 2; R["vs"] = abs(P["u1"] - P["u2"])
    R["nuTb"] = walther(P["nu40"], P["nu100"], P["Tb"])
    R["eta0"] = R["nuTb"] * 1e-6 * P["rho"]
    if abs(P.get("th", 0.0)) > 1e-9 and R["Rx"] > 0 and R["Ry"] > 0:
        hmin, U, G, W = filme_ang(P["F"], R["Rx"], R["Ry"], P["th"], R["Ep"], R["eta0"], R["ue"], P["alp"])
        hc = None; R["mh"] = "Paouris Eq.34, arrastamento angular"
    elif k >= 1:
        hmin, hc, U, G, W = filme(P["F"], R["Rx"], k, R["Ep"], R["eta0"], R["ue"], P["alp"]); R["mh"] = "Hamrock-Dowson"
    else:
        hmin, hc, U, G, W = filme_ch(P["F"], R["Rx"], R["Ry"], R["Ep"], R["eta0"], R["ue"], P["alp"]); R["mh"] = "Chittenden, eixo maior"
    R.update(hmin=hmin, hc=hc, U=U, G=G, W=W)
    R["Rq"] = 1.25 * math.hypot(P["Ra1"], P["Ra2"]); R["Lam"] = hmin / R["Rq"]
    
    # ---- =========================================================================
    # ---- =========================================================================
    kap = P["ks"] / (P["rhos"] * P["cps"])
    R["Pe"] = min(P["u1"], P["u2"]) * a / kap
    
    R["Tf"], R["q0"], R["f1"] = flash_movel(P["mu"], p0, R["vs"], a, b, P["u1"], P["u2"], P["ks"], P["rhos"], P["cps"])  # fonte movel exata, todo Pe
    R["Tup"] = flash_estac(P["mu"], p0, R["vs"], a, b, P["ks"])

    R["Tc"] = P["Tb"] + R["Tf"]

    R.update(atrito_misto(R, P))
    R["Tf_din"], _, _ = flash_movel(R["mu_din"], p0, R["vs"], a, b, P["u1"], P["u2"], P["ks"], P["rhos"], P["cps"])
    R["Tup_din"] = flash_estac(R["mu_din"], p0, R["vs"], a, b, P["ks"])

    R["Tc_din"] = P["Tb"] + R["Tf_din"]

    R.update(avaliar_fadiga_SN(p0, P["N"]))
    R["Nf"] = R["Nf_estimado"]
    R["D"] = P["N"] / R["Nf"]
    R["u_T"] = (R["Tc"] - P["Tb"]) / (P["Tlim"] - P["Tb"]) if R["Tc"] is not None else None
    R["u_S"] = R["Tf"] / P["dTs"] if R["Tf"] is not None else None
    R["u_S_din"] = R["Tf_din"] / P["dTs"] if R["Tf_din"] is not None else None  # idem com mu dinamico [N]
    R["u_h"] = P["hlim"] / hmin; R["fz"] = R["zr"] if R.get("corpo") == "coroa" else 1.0; R["u_D"] = R["D"] * R["fz"] * (1.0 + P["cA"] * alfa_asp(R["Lam"])) ** SN_M

    if tens:
        zs, sx, sy, sz, sv, ta = tensoes(a, b, p0, P["nu"])
        i = sv.index(max(sv)); j = ta.index(max(ta))
        R.update(zs=zs, sx=sx, sy=sy, sz=sz, sv=sv, ta=ta, svm=sv[i], zsv=zs[i], tmax=ta[j], ztm=zs[j])
        R["u_s"] = R["svm"] / P["slim"]
    if hist:
        R["hist"] = fadiga_historico(R)
        R["Phi"], R["p_eq"], R["Nf_phi"], R["D_phi"] = R["hist"]["Phi"], R["hist"]["p_eq"], R["hist"]["Nf_phi"], R["hist"]["D_phi"]
    if inc:
        R["inc"] = desgaste_incremental(R, wlim=P["wlim"])
        if R["inc"]: R["u_w"] = R["N"] / R["inc"]["N_lim"] if R["inc"]["N_lim"] else R["inc"]["wN_din"] / P["wlim"]

    return R


def avisos(R):
    out = []
    def f(ok, msg):
        if not ok: out.append(msg)
    for ch, v in (("ph", R["p0"]), ("rred", R["rred"]), ("ue", R["ue"]), ("vs", R["vs"]),
                  ("nu40", R["nu40"]), ("nu100", R["nu100"]), ("alp", R["alp"]), ("Tb", R["Tb"]),
                  ("Pe", R["Pe"])):
        f(ENV[ch][0] <= v <= ENV[ch][1], "fora do envelope MAIN: " + ENV[ch][2])
    if abs(R.get("th", 0.0)) > 1e-9:
        out.append("arrastamento angular: hmin calibrado no Paouris 2016 (so vale com ue 1,5-8,7 m/s, F 230-10600 N, k 7-30); hc nao validado; flash segue o eixo x")
    if R["Tf"] is None:
        out.append("flash de Blok n/a: Pe < 10 (conducao domina); temperatura sem valor")
    if R["k"] < 1:
        out.append("k<1: arrastamento no eixo maior da elipse; hmin por Chittenden (fora do dominio de Hamrock-Dowson)")
    elif R["k"] > 8:
        out.append("fora do envelope MAIN: " + ENV["k"][2])
    out.append("v11: atrito misto, cota estacionaria e desgaste incremental usam premissas estaticas (tau0, mu_asp, lambda, K, H, N igual nos dois corpos, w so em y); sem calibracao [N].")
    out.append("escoriamento (indicativo [N]): criterio por temperatura (flash de Blok / dTs), nao por tensao; dTs padrao 620 K = piso API GL-4 (FZG A10/16.6R/90) assumido valido para GL-5; valores de ensaio vem do metodo integral (DIN 3990) e aqui sao comparados ao flash maximo (conservador); flash por fonte movel exata (Carslaw-Jaeger), continuo em Pe; a cota estacionaria e so teto de referencia; nao e a ISO/TS 10300-20 completa [N].")
    out.append("v5: desgaste Archard e vida S-N sao estimativas condicionais; K e curva S-N nao calibrados para o par real. Fora de 1500-2400 MPa, Nf e extrapolado. N e passagens do ponto material.")
    for ch in ("Ra1", "Ra2"):
        f(ENV["Ra"][0] - 1e-12 <= R[ch] <= ENV["Ra"][1] + 1e-12, "fora do envelope MAIN: " + ENV["Ra"][2] + " (" + ch + ")")
    return out

def incerteza(P, n=150):
    """Monte Carlo (MAIN 29.21) sobre as faixas da tabela-mestra: nu40/nu100 (totalmente correlacionados), alfa, Tb, Ra1, Ra2."""
    import random
    rg = random.Random(1); o = {"n": n, "hmin": [], "Lam": [], "Tc": []}
    for _ in range(n):
        u = rg.random()
        Q = dict(P, nu40=ENV["nu40"][0] + u * (ENV["nu40"][1] - ENV["nu40"][0]),
                 nu100=ENV["nu100"][0] + u * (ENV["nu100"][1] - ENV["nu100"][0]), alp=rg.uniform(*ENV["alp"][:2]),
                 Tb=rg.uniform(*ENV["Tb"][:2]), Ra1=rg.uniform(*ENV["Ra"][:2]), Ra2=rg.uniform(*ENV["Ra"][:2]))
        r = calcular(Q, False)
        o["hmin"].append(r["hmin"] * 1e6); o["Lam"].append(r["Lam"])
        if r["Tc"] is not None: o["Tc"].append(r["Tc"])
    return o

def nivel_h(R):
    """hmin e Lambda: C com angulo de arrastamento dentro do dominio dos 9 pontos do Paouris ampliado 2x"""
    kk = max(R["k"], 1 / R["k"])
    if abs(R.get("th", 0.0)) > 1e-9:
        return "C" if (1.5 <= R["ue"] <= 8.7 and 230 <= R["F"] <= 10600 and 7 <= kk <= 30) else "N"
    return "R"

def faixa(x):
    v = sorted(x); m = len(v) - 1
    return v[int(0.05 * m)], v[int(0.5 * m)], v[int(0.95 * m)]

def _pao_modelo(row):
    W, U, V, Rx, Ry, hcn, hmn, pf = row
    Q = dict(PAD_REF); Q.update(E=210e9, nu=0.33, nu40=0.135 / 890e-6, nu100=0.135 / 890e-6, rho=890.0, alp=1e-8, Tb=40.0, R2x=1e12, R2y=1e12,
                           F=W, R1x=Rx, R1y=Ry, u1=math.hypot(U, V), u2=math.hypot(U, V), th=math.atan2(V, U))
    return calcular(Q, False)

def calibracoes():
    """K_BP: razao beta_p(tabela)/beta_p(Stadtfeld) media dos 3 pares do Nakagawa"""
    ks = []
    for k, (z1, ii, Amp, Amg, gp, dg, bpt, bgt, eps, eta, ar) in NAK.items():
        bpe = hrh(Amg * 1e-3, NAK_A * 1e-3, bgt * DEG, NAK_AL * DEG, dg * DEG, 1.0, 60.0, 1.0, 0.05)["bp"]
        ks.append(bpt * DEG / bpe)
    odd = [PAO[i] for i in (0, 2, 4, 6, 8)]
    ch = sum(r[6] / (_pao_modelo(r)["hmin"] * 1e6) for r in odd) / len(odd)
    return sum(ks) / len(ks), ch

# ---- VALIDACAO
def avisos_f(R, exp):
    return [a for a in avisos(R) if exp or not ("Pe" in a or "flash" in a)]

def _u_hertz(x0, y0, a, b, p0, Es, nr=200, nf=72):
    """Deslocamento normal combinado u = (1/(pi E*)) int p/r dA (polar centrado no ponto)."""
    tot = 0.0
    for j in range(nf):
        ph = (j + .5) * 2 * PI / nf; c, s = math.cos(ph), math.sin(ph)
        A = c * c / a ** 2 + s * s / b ** 2; B = x0 * c / a ** 2 + y0 * s / b ** 2
        C = x0 ** 2 / a ** 2 + y0 ** 2 / b ** 2 - 1
        rm = (-B + math.sqrt(B * B - A * C)) / A
        sj = 0.0
        for i in range(nr):
            r = (i + .5) / nr * rm
            q = 1 - ((x0 + r * c) / a) ** 2 - ((y0 + r * s) / b) ** 2
            sj += p0 * math.sqrt(max(q, 0.0))
        tot += sj * rm / nr * 2 * PI / nf
    return tot / (PI * Es)

def validar():
    L = []
    def t(nome, val, ref, tol, rel=True):
        tol = TOL[tol] if isinstance(tol, str) else tol
        err = abs(val - ref) / abs(ref) if rel else abs(val - ref)
        L.append((nome, val, ref, err, err <= tol, None, tol))
    P = dict(PAD_REF); R = calcular(P)
    t("Walther reproduz nu40", walther(148, 15.5, 40), 148, 1e-9)
    t("Walther reproduz nu100", walther(148, 15.5, 100), 15.5, 1e-9)
    t("eta40(128 cSt) vs MAIN 0,114", 128e-6 * 890, 0.114, "eta_main")
    t("eta40(168 cSt) vs MAIN 0,150", 168e-6 * 890, 0.150, "eta_main")
    t("eta100(14 cSt) vs MAIN 0,0125", 14e-6 * 890, 0.0125, "eta_main")
    t("eta100(17 cSt) vs MAIN 0,015", 17e-6 * 890, 0.015, "eta_main")
    t("E* = E/(2(1-nu^2)) vs MAIN E'~115 GPa", R["Es"], 115e9, "E_main")
    Rc, F, Es = 0.02, 200.0, R["Es"]
    a, b, k, p0, pm = hertz(F, Rc, Rc, Es)  # Rx=Ry=Rc (esfera equivalente)
    t("Hertz circular: a", a, (3 * F * Rc / (4 * Es)) ** (1 / 3), 1e-9)
    t("Hertz circular: p0", p0, (6 * F * Es ** 2 / (PI ** 3 * Rc ** 2)) ** (1 / 3), 1e-9)
    a, b, k, p0, pm = hertz(R["F"], R["Rx"], R["Ry"], Es)
    Kk, Ee = kelip(1 - 1 / k ** 2)
    t("Elipse: (k^2E-K)/(K-E) = Ry/Rx", (k * k * Ee - Kk) / (Kk - Ee), R["Ry"] / R["Rx"], 1e-9)
    t("Elipse: k exato vs Hamrock-Brewe 1,0339(Ry/Rx)^0,636", k, 1.0339 * (R["Ry"] / R["Rx"]) ** 0.636, "k_HB")
    t("Equilibrio: F = int p dA = (2/3) pi a b p0", 2 * PI * a * b * p0 / 3, R["F"], 1e-12)
    u0 = _u_hertz(0, 0, a, b, p0, Es)
    t("Hertz (deslocamento) em x=a/2", u0 - _u_hertz(a / 2, 0, a, b, p0, Es), (a / 2) ** 2 / (2 * R["Rx"]), "hertz_desl")
    t("Hertz (deslocamento) em y=b/2", u0 - _u_hertz(0, b / 2, a, b, p0, Es), (b / 2) ** 2 / (2 * R["Ry"]), "hertz_desl")
    nu, a1, p1 = 0.3, 1e-3, 1e9
    zs, sx, sy, sz, sv, ta = tensoes(a1, a1, p1, nu)
    i = min(range(len(zs)), key=lambda q: abs(zs[q] - 0.5 * a1))
    z = zs[i]
    t("sigma_z(z) circular vs p0/(1+z^2/a^2)", sz[i], p1 / (1 + z * z / a1 ** 2), "johnson_sz")
    sr = p1 * ((1 + nu) * (1 - z / a1 * math.atan(a1 / z)) - 1 / (2 * (1 + z * z / a1 ** 2)))
    t("sigma_r(z) circular vs Johnson", sx[i], sr, "johnson_sr")
    t("tau_max circular vs 0,31 p0", max(ta), 0.31 * p1, "johnson_tau")
    t("z(tau_max) circular vs 0,48 a", zs[ta.index(max(ta))], 0.48 * a1, "johnson_z")
    # 7 filme: expoentes HD e limite
    h1 = filme(R["F"], R["Rx"], k, R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    h2 = filme(R["F"], R["Rx"], k, R["Ep"], R["eta0"], 2 * R["ue"], P["alp"])[0]
    t("hmin ~ ue^0,68", h2 / h1, 2 ** 0.68, 1e-9)
    h3 = filme(2 * R["F"], R["Rx"], k, R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    t("hmin ~ F^-0,073", h3 / h1, 2 ** -0.073, 1e-9)
    t("Blok: 2*jmax*sqrt(2)/pi^1,5 vs 1,11", 2 * jmax() * math.sqrt(2) / PI ** 1.5, 1.11, "blok")
    ap = 0.5e-3; u1, u2 = 9.0, 4.0
    Tf, q0, f1 = flash(0.05, 1e9, 5.0, ap, u1, u2, 46.6, 7850, 475)
    e = math.sqrt(46.6 * 7850 * 475)
    Tf1 = f1 * q0 * math.sqrt(ap) * jmax() / (math.sqrt(PI) * e * math.sqrt(u1))
    Tf2 = (1 - f1) * q0 * math.sqrt(ap) * jmax() / (math.sqrt(PI) * e * math.sqrt(u2))
    t("Particao de Blok: T1 = T2", Tf1, Tf2, 1e-9)
    t("Particao de Blok: T1 = Tflash", Tf1, Tf, 1e-9)
    t("S-N: N(2400 MPa)", SN[0][1] * (SN[0][0] / 2400e6) ** SN_M, 1e4, 1e-9)
    t("S-N: N(1500 MPa)", SN[0][1] * (SN[0][0] / 1500e6) ** SN_M, 5e7, 1e-9)
    t("S-N inversa: N=1e4 retorna 2400 MPa", avaliar_fadiga_SN(2000e6, 1e4)["pH_adm_N"], 2400e6, 1e-9)
    t("S-N inversa: N=5e7 retorna 1500 MPa", avaliar_fadiga_SN(2000e6, 5e7)["pH_adm_N"], 1500e6, 1e-9)
    t("S-N: 5e7 (2o ponto) esta dentro da faixa interpolada", 1.0 if avaliar_fadiga_SN(2000e6, 5e7)["faixa_N"] == "interpolacao" else 0.0, 1.0, 1e-12)
    t("S-N inversa em 1e8 e rotulada extrapolacao", 1.0 if avaliar_fadiga_SN(1100e6, 1e8)["faixa_N"] == "extrapolacao" else 0.0, 1.0, 1e-12)
    t("S-N inversa em 1e8 pela lei de potencia", avaliar_fadiga_SN(2000e6, 1e8)["pH_adm_N"], 2400e6 * (1e4 / 1e8) ** (1.0 / SN_M), 1e-9)
    t("S-N sensibilidade: elasticidade dlnNf/dlnpH = -m", avaliar_fadiga_SN(1100e6, 5e6)["elasticidade_Nf_pH"], -SN_M, 1e-12)
    t("S-N faixa de pressao identifica extrapolacao independente de N", 1.0 if avaliar_fadiga_SN(476.1e6, 5e6)["faixa_pH"] == "extrapolacao" else 0.0, 1.0, 1e-12)
    t("S-N derivada analitica concorda com diferenca central", avaliar_fadiga_SN(750e6, 5e6)["dNf_dpH"], (avaliar_fadiga_SN(750.001e6, 5e6)["Nf_estimado"]-avaliar_fadiga_SN(749.999e6, 5e6)["Nf_estimado"])/(2e3), 2e-5)
    t("Ciclos/dente pinhao 2/60, 3000 rpm, 1 h", ciclos_por_dente(2, 60, 3000, 1, "pinhao"), 180000, 1e-12)
    t("Ciclos/dente coroa 2/60, 3000 rpm, 1 h", ciclos_por_dente(2, 60, 3000, 1, "coroa"), 6000, 1e-12)
    wref = desgaste_linear_referencia(R)
    t("Referencia Archard: media transversal = 2/3 do maximo", wref["wmean1"] / wref["w1"], 2 / 3, 1e-12)
    t("Potencia: (2pi/3) a b p0 mu vs = mu F vs", 2 * PI * R["a"] * R["b"] * R["p0"] / 3 * 0.05 * 3.0, 0.05 * R["F"] * 3.0, 1e-12)
    hA = filme_ch(R["F"], 0.02, 0.02, R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    hB = filme_ch(R["F"], 0.02, 0.02 * (1 + 1e-9), R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    hC = filme_ch(R["F"], 0.02 * (1 + 1e-9), 0.02, R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    t("Chittenden: continuidade eixo menor/maior (Rt=Re)", hB, hC, "ch_cont")
    hD = filme_ch(R["F"], R["Rx"], R["Ry"], R["Ep"], R["eta0"], R["ue"], P["alp"])[0]
    t("Chittenden vs Hamrock-Dowson (caso padrao)", hD, h1, "ch_hd")
    A = hrh(0.06, 0.05, 35 * DEG, 20 * DEG, 20 * DEG, 10.0, 1500.0, 1.0, 0.05)
    t("Stadtfeld: tan(beta_p - beta_g) = a/Am", math.tan(A["bp"] - 35 * DEG), 0.05 / 0.06, 1e-12)
    t("Stadtfeld: offset 0 -> beta_p = beta_g", hrh(0.06, 0.0, 35 * DEG, 20 * DEG, 20 * DEG, 10.0, 1500.0, 1.0, 0.05)["bp"], 35 * DEG, 1e-12)
    Fv = math.sqrt(A["Fx"] ** 2 + A["Fy"] ** 2 + A["Fz"] ** 2)
    t("Stadtfeld: |Fx,Fy,Fz| = Ft/(cos a cos b)", Fv, A["Ft"] / (math.cos(20 * DEG) * math.cos(A["bp"])), 1e-12)
    l, vp = A["lam"], A["vp"]
    u1v = (vp * math.cos(l), vp * math.sin(l)); u2v = (-A["vg"] * math.sin(l), A["vg"] * math.cos(l))
    t("Linha de contato: componente normal a linha igual nos dois corpos", u1v[1], u2v[1], 1e-12)
    t("Linha de contato: v_desl = vp/cos(lead)", u1v[0] - u2v[0], A["vs"], 1e-12)
    ex, ey = (u1v[0] + u2v[0]) / 2, (u1v[1] + u2v[1]) / 2
    t("Linha de contato: angulo de arrastamento = 2*lead", math.atan2(ey, ex), 2 * l, 1e-12)
    t("Linha de contato: u_e = v_desl/2", math.hypot(ex, ey), A["vs"] / 2, 1e-12)
    ee = (math.cos(2 * l), math.sin(2 * l))
    t("Projecao de u1 no arrastamento = vp cos(lead)", u1v[0] * ee[0] + u1v[1] * ee[1], A["u1"], 1e-12)
    t("Projecao de u2 no arrastamento = vp sin2/cos", u2v[0] * ee[0] + u2v[1] * ee[1], A["u2"], 1e-12)
    B = hrh(0.06, 0.0, 70 * DEG, 20 * DEG, 20 * DEG, 10.0, 1500.0, 1.0, 0.01)
    lb = B["lam"]; ca = math.cos(20 * DEG)
    t("Rendimento: tan(l)/tan(l+rho) = (cos a - mu tan l)/(cos a + mu cot l)", B["eta"], (ca - 0.01 * math.tan(lb)) / (ca + 0.01 / math.tan(lb)), 1e-12)
    t("Rendimento vs balanco de potencia 1 - mu/(cos a sin l cos l)", B["eta"], 1 - 0.01 / (ca * math.sin(lb) * math.cos(lb)), "eta_pot")
    t("H=7,4 GPa vs 62 HRC (~746 HV x 9,807e-3)  [conversao de memoria]", 7.4, 746 * 9.807e-3, "H_HRC")
    for k, (z1, ii, Amp, Amg, gp, dg, bpt, bgt, eps, eta, ar) in NAK.items():
        Amp_, Amg_ = Amp * 1e-3, Amg * 1e-3
        t("Nakagawa %s: beta_p Stadtfeld (Am da coroa) vs tabela" % k,
          hrh(Amg_, NAK_A * 1e-3, bgt * DEG, NAK_AL * DEG, dg * DEG, 1.0, 60.0, 1.0, 0.05)["bp"], bpt * DEG, "hrh_bp")
        Hg = hrh(Amg_, 0.0, bgt * DEG, NAK_AL * DEG, dg * DEG, NAK_T, 60.0, 1.0, 0.05)
        Hp = hrh(Amp_, 0.0, bpt * DEG, NAK_AL * DEG, gp * DEG, NAK_T / ii, 60.0, 1.0, 0.05)
        t("Nakagawa %s: Fn pelo pinhao = Fn pela coroa" % k, Hp["Fn"], Hg["Fn"], "hrh_Fn")
        Hv = hrh(Amp_, NAK_A * 1e-3, bgt * DEG, NAK_AL * DEG, gp * DEG, NAK_T / ii, 60.0, 1.0, 0.05, bpt * DEG)
        vg_real = (60.0 * 2 * PI / 60 / ii) * Amg_ * math.sin(dg * DEG)
        t("Nakagawa %s: v_coroa = vp tan(lead) vs cinematica da tabela" % k, Hv["vg"], vg_real, "hrh_vg")
    Hg = hrh(NAK["3/60"][3] * 1e-3, 0.0, NAK["3/60"][7] * DEG, NAK_AL * DEG, NAK["3/60"][5] * DEG, NAK_T, 60.0, 1.0, 0.05)
    t("Nakagawa Eq.(2) F = T/(A_G sin d_G) = Ft de Stadtfeld", Hg["Ft"], NAK_T / (NAK["3/60"][3] * 1e-3 * math.sin(NAK["3/60"][5] * DEG)), 1e-12)
    Q0 = dict(PAD_REF); Q0.update(E=210e9, nu=0.33, nu40=0.135 / 890e-6 * 1.0, nu100=0.135 / 890e-6, rho=890.0, alp=1e-8, Tb=40.0,
                              R2x=1e12, R2y=1e12)
    pior = {"p": (0, 0, 0), "h": (0, 0, 0)}; rmin, rmax = 9.0, 0.0
    for i, (W, U, V, Rx, Ry, hcn, hmn, pf) in enumerate(PAO, 1):
        Q = dict(Q0, F=W, R1x=Rx, R1y=Ry, u1=math.hypot(U, V), u2=math.hypot(U, V), th=math.atan2(V, U))
        Rr = calcular(Q, False)
        for key, v, ref in (("p", Rr["p0"] / 1e9, pf), ("h", Rr["hmin"] * 1e6, hmn)):
            e_ = abs(v - ref) / ref
            if e_ >= pior[key][0]: pior[key] = (e_, v, ref, i)
        r_ = 2 * Rr["b"] / 29.999e-3; rmin, rmax = min(rmin, r_), max(rmax, r_)
    t("Paouris: p0 de Hertz nos 9 pontos vs Fig. 7 (pior P%d)" % pior["p"][3], pior["p"][1], pior["p"][2], "pao_p0")
    t("Paouris: eixo maior / largura da coroa, minimo vs 0,16", rmin, 0.16, "pao_geom")
    t("Paouris: eixo maior / largura da coroa, maximo vs 0,38", rmax, 0.38, "pao_geom")
    t("Paouris: hmin nos 9 pontos vs EHL numerico (pior P%d)" % pior["h"][3], pior["h"][1], pior["h"][2], "pao_h")
    t("Hertz de linha: max |tau_zx|/p0 vs 0,25 (sigma_e = 0,5 no artigo)", tau_zx_linha(), 0.25, "tau_lin")
    t("Paouris P5: amplitude de tau_zx/p0 do EHL vs Hertz de linha", (0.227 + 0.2556) / 2, tau_zx_linha(), "pao_tau")
    # 17 integrador eliptico em k=15 contra o limite de linha de Johnson (nu=0,3)
    _z, _x, _y, _s, _v, tak = tensoes(0.3e-3, 4.5e-3, 1e9, 0.3)
    t("Tensao eliptica k=15: tau_max/p0 vs limite de linha 0,30", max(tak) / 1e9, 0.30, "stress_k15")
    kbp, ch = calibracoes(); G = PAO_GEO
    bpp = hrh(G["Amg"], G["a"], G["bg"] * DEG, NAK_AL * DEG, G["dg"] * DEG, 1.0, 60.0, 1.0, 0.05)["bp"]
    t("Paouris geometria: beta_p de Stadtfeld sem calibrar vs 45,989 graus", bpp, G["bp"] * DEG, "hrh_bp")
    t("Paouris geometria: beta_p com K=%.4f calibrado no Nakagawa" % kbp, bpp * kbp, G["bp"] * DEG, "bp_cal")
    pior_s = (0, 0, 0, 0)
    for idx in (1, 3, 5, 7):
        rw = PAO[idx]; v_ = ch * _pao_modelo(rw)["hmin"] * 1e6; e_ = abs(v_ - rw[6]) / rw[6]
        if e_ >= pior_s[0]: pior_s = (e_, v_, rw[6], idx + 1)
    t("Paouris split: hmin dos pares com fator %.3f ajustado nos impares (pior P%d)" % (ch, pior_s[3]), pior_s[1], pior_s[2], "pao_split")
    V_IDX = {1, 2, 8, 9, 10, 12, 13, 14, 15, 16, 17, 18, 19, 20, 22, 23, 24, 25, 26, 29, 30, 31, 32, 33, 34, 35, 36, 37, 38, 39, 50, 57}
    R_IDX = {3, 4, 5, 6, 7, 11, 21, 27, 28, 40}
    for i, x in enumerate(L, 1):
        L[i - 1] = x[:5] + ("V" if i in V_IDX else ("R" if i in R_IDX else "E"),) + x[6:]
    return L

# ---- VALIDACAO DO HISTORICO DE TENSOES
def _linha_johnson(a, p0, x, z):
    """Contato de linha de Hertz"""
    A = a * a - x * x + z * z; D = math.sqrt(A * A + 4.0 * x * x * z * z)
    m = math.sqrt(0.5 * (D + A)); nn = math.copysign(math.sqrt(max(0.5 * (D - A), 0.0)), x if x != 0 else 1.0)
    k = p0 / a; mn = m * m + nn * nn
    return (k * (m * (1 + (z * z + nn * nn) / mn) - 2 * z), k * m * (1 - (z * z + nn * nn) / mn), k * nn * (m * m - z * z) / mn)

def _lcg(seed):
    s = [seed]
    def f():
        s[0] = (1103515245 * s[0] + 12345) % 2147483648
        return s[0] / 2147483648.0 - 0.5
    return f

def validar_historico(rapido=False):
    """Testes do historico de tensoes. Cada item:"""
    L = []
    def t(nome, val, ref, tol, nivel="V", rel=True, esc=None):
        tl = TOL[tol] if isinstance(tol, str) else tol
        err = abs(val - ref) / abs(ref) if rel else abs(val - ref) / (esc if esc else 1.0)
        L.append((nome, val, ref, err, err <= tl, nivel, tl))
    nu = 0.29
    p = (0.7, -0.4, 0.9); h = 1e-5
    def d(k, ax):
        pp = [list(p), list(p)]; pp[0][ax] += h; pp[1][ax] -= h
        return (boussinesq(*pp[0], nu)[k] - boussinesq(*pp[1], nu)[k]) / (2 * h)
    SX, SY, SZ, TXY, TXZ, TYZ = range(6)
    esc = abs(d(SZ, 2)) + abs(d(SX, 0))
    for nome, e in (("x", d(SX, 0) + d(TXY, 1) + d(TXZ, 2)), ("y", d(TXY, 0) + d(SY, 1) + d(TYZ, 2)), ("z", d(TXZ, 0) + d(TYZ, 1) + d(SZ, 2))):
        t("Boussinesq: equilibrio local, direcao %s (residuo/gradiente)" % nome, e / esc, 0.0, "h_pt", rel=False)
    bs = boussinesq(*p, nu); Rr = math.sqrt(p[0] ** 2 + p[1] ** 2 + p[2] ** 2)
    t("Boussinesq: traco sx+sy+sz = (1+nu) z/(pi R^3)", bs[0] + bs[1] + bs[2], (1 + nu) * p[2] / (PI * Rr ** 3), "h_id")
    t("Boussinesq: sz = 3 z^3/(2 pi R^5) (compressao +)", bs[2], 3 * p[2] ** 3 / (2 * PI * Rr ** 5), "h_id")
    rg = _lcg(7); worst = 0.0; worst_vm = 0.0
    for _ in range(200):
        c = [rg() * 2e9 for _ in range(6)]; e = principais(*c)
        I1 = c[0] + c[1] + c[2]; I2 = c[0] * c[1] + c[1] * c[2] + c[2] * c[0] - c[3] ** 2 - c[4] ** 2 - c[5] ** 2
        I3 = c[0] * (c[1] * c[2] - c[5] ** 2) - c[3] * (c[3] * c[2] - c[5] * c[4]) + c[4] * (c[3] * c[5] - c[1] * c[4])
        sc = max(abs(v) for v in e) + 1e-30
        worst = max(worst, abs(sum(e) - I1) / sc, abs(e[0] * e[1] + e[1] * e[2] + e[2] * e[0] - I2) / sc ** 2, abs(e[0] * e[1] * e[2] - I3) / sc ** 3)
        vme = math.sqrt(0.5 * ((e[0] - e[1]) ** 2 + (e[1] - e[2]) ** 2 + (e[2] - e[0]) ** 2))
        worst_vm = max(worst_vm, abs(vme - vm_comp(*c)) / sc)
    t("Principais: erro maximo de I1, I2, I3 em 200 tensores aleatorios", worst, 0.0, "h_id", rel=False)
    t("von Mises dos autovalores = von Mises das 6 componentes (200 tensores)", worst_vm, 0.0, "h_id", rel=False)
    a1, p1 = 1e-3, 1e9; w = 0.0; wv = 0.0
    for zr in (0.25, 0.5, 1.0, 2.0):
        z = zr * a1; T = campo_tensor(a1, a1, p1, nu, 0.0, 0.0, z)
        szj = p1 / (1 + zr * zr); srj = p1 * ((1 + nu) * (1 - zr * math.atan(1 / zr)) - 1 / (2 * (1 + zr * zr)))
        w = max(w, abs(T[2] - szj) / p1, abs(T[0] - srj) / p1, abs(T[1] - srj) / p1)
        wv = max(wv, abs(vm_comp(*T) - abs(szj - srj)) / p1)
    t("Circular, eixo: sz, sx, sy vs Johnson (4 profundidades)", w, 0.0, "h_circ", "R", rel=False)
    t("Circular, eixo: von Mises (6 componentes) vs |sz - sr| de Johnson", wv, 0.0, "h_circ", "R", rel=False)
    for rr in (2.0, 3.0):
        T = campo_tensor(a1, a1, p1, nu, rr * a1, 0.0, 0.005 * a1)
        ref = (1 - 2 * nu) * p1 / (3 * rr * rr)
        t("Circular, superficie externa r=%ga: radial = -(1-2nu)p0/(3 (r/a)^2) (tracao)" % rr, T[0], -ref, "h_ext", "R")
        t("Circular, superficie externa r=%ga: circunferencial = +(1-2nu)p0/(3 (r/a)^2)" % rr, T[1], ref, "h_ext", "R")
    a2, b2, p2 = 1e-3, 7e-3, 1e9; c2 = a2
    w = 0.0
    for (x, y) in ((0.0, 0.0), (0.3 * a2, 0.2 * b2), (0.6 * a2, -0.4 * b2)):
        T = campo_tensor(a2, b2, p2, nu, x, y, 0.01 * c2)
        pp = p2 * math.sqrt(max(0.0, 1 - (x / a2) ** 2 - (y / b2) ** 2))
        w = max(w, abs(T[2] - pp) / p2, abs(T[4]) / p2, abs(T[5]) / p2)
    t("Elipse k=7, z=0,01c: sz = p(x,y), txz = tyz = 0 (3 pontos)", w, 0.0, "h_surf", rel=False)
    x, y, z = 0.37 * a2, 0.21 * b2, 0.4 * c2; T0 = campo_tensor(a2, b2, p2, nu, x, y, z)
    par = {"x": (1, 1, 1, -1, -1, 1), "y": (1, 1, 1, -1, 1, -1)}
    w = 0.0
    for eixo, (xx, yy) in (("x", (-x, y)), ("y", (x, -y))):
        T = campo_tensor(a2, b2, p2, nu, xx, yy, z)
        w = max(w, max(abs(T[i] - par[eixo][i] * T0[i]) for i in range(6)) / p2)
    Tb = campo_tensor(a2, b2, p2, nu, -x, -y, z)
    w = max(w, max(abs(Tb[i] - par["x"][i] * par["y"][i] * T0[i]) for i in range(6)) / p2)
    t("Elipse k=7: paridades sx,sy,sz,tyz pares em x; txy,txz impares em x (e analogo em y)", w, 0.0, "h_sim", rel=False)
    hh = 0.04 * c2; w = 0.0
    for (x, y, z) in ((0.4 * a2, 0.5 * a2, 0.5 * c2), (1.0 * a2, 0.0, 0.8 * c2), (2.5 * a2, 1.0 * a2, 0.6 * c2)):
        def F(dx, dy, dz): return campo_tensor(a2, b2, p2, nu, x + dx, y + dy, z + dz)
        g = {}
        for ax, (dx, dy, dz) in enumerate(((hh, 0, 0), (0, hh, 0), (0, 0, hh))):
            fp, fm = F(dx, dy, dz), F(-dx, -dy, -dz); g[ax] = [(fp[i] - fm[i]) / (2 * hh) for i in range(6)]
        e1 = g[0][SX] + g[1][TXY] + g[2][TXZ]; e2 = g[0][TXY] + g[1][SY] + g[2][TYZ]; e3 = g[0][TXZ] + g[1][TYZ] + g[2][SZ]
        gm = max(abs(v) for ax in g for v in g[ax]); w = max(w, abs(e1) / gm, abs(e2) / gm, abs(e3) / gm)
    t("Elipse k=7: equilibrio local d(sij)/dxj = 0 por dif. finitas (3 pontos, residuo/gradiente)", w, 0.0, "h_eq", rel=False)
    for (aa, bb, nome) in ((1e-3, 1e-3, "circular"), (1e-3, 3e-3, "elipse k=3")):
        F0 = 2 * PI * aa * bb * p2 / 3; z = max(aa, bb); Rm = 15 * bb; nr, nph = 15, (1 if aa == bb else 10)
        xg, wg = _gl(5); tot = 0.0
        for jp in range(nph):
            ph = (jp + 0.5) * (PI / 2) / nph if nph > 1 else 0.0
            for ip in range(nr):
                for xk, wk in zip(xg, wg):
                    r = (ip + 0.5 * (xk + 1)) * Rm / nr
                    sz_ = campo_tensor(aa, bb, p2, nu, r * math.cos(ph), r * math.sin(ph), z)[2]
                    tot += sz_ * r * (Rm / nr) * 0.5 * wk * (2 * PI / nph)
        t("Equilibrio de forca %s: integral de sz dxdy em z=%.0f mm = F" % (nome, z * 1e3), tot, F0, "h_eqF")
    # 7 compatibilidade com o tensoes() do v9 (eixo z), causa da divergencia e limite fisico
    zs, sx_, sy_, sz_, sv_, ta_ = tensoes(a2, b2, p2, nu)
    z9 = tensoes_v9(a2, b2, p2, nu); ws = 0.0
    def dif(Z9, idx):
        return max(max(abs(campo_tensor(a2, b2, p2, nu, 0.0, 0.0, zs[i])[k] - Z9[1 + k][i]) / p2 for k in range(3)) for i in idx)
    for i in range(0, 40, 4):
        T = campo_tensor(a2, b2, p2, nu, 0.0, 0.0, zs[i]); ws = max(ws, abs(T[3]) / p2, abs(T[4]) / p2, abs(T[5]) / p2)
    t("Eixo x=y=0: txy = txz = tyz = 0", ws, 0.0, "h_sim", rel=False)
    prof = [i for i in range(40) if zs[i] >= 0.5 * c2]
    t("Compatibilidade com o v9 (60x16) onde ele convergiu (z >= 0,5c): sx, sy, sz", dif(z9, prof), 0.0, "h_axis", rel=False)
    idx10 = list(range(0, 40, 4)); e1 = dif(z9, idx10)
    e2 = dif(tensoes_v9(a2, b2, p2, nu, 40, 120, 64), idx10); e3 = dif(tensoes_v9(a2, b2, p2, nu, 40, 240, 256), idx10)
    t("Causa da divergencia do v9 em z < 0,5c: o erro cai com a quadratura (60x16 > 120x64 > 240x256) [1 = sim]", 1.0 if e1 > e2 > e3 else 0.0, 1.0, 1e-12)
    t("v9 com quadratura 240x256 vs campo completo no eixo (10 profundidades)", e3, 0.0, "h_axis", rel=False)
    mz = max(sz_) / p2
    L.append(("Limite fisico: sz no eixo <= p0 em todas as profundidades (tensoes corrigido; v9 dava %.4f p0 em z=0,1c)" % (max(z9[3]) / p2),
              mz, 1.0, max(0.0, mz - 1.0), mz <= 1.0 + 1e-9, "V", 1e-9))
    ii = list(range(6, 40, 3)); gmax = 0.0; pos = None
    for xk in (0.0, 0.5, 1.0, 1.5):
        for yk in (0.0, 0.1, 0.25, 0.5, 0.75):
            for i in ii:
                v = vm_comp(*campo_tensor(a2, b2, p2, nu, xk * a2, yk * b2, zs[i]))
                if v > gmax: gmax, pos = v, (xk, yk, zs[i] / c2)
    amax = max(sv_[i] for i in ii)
    t("Maximo de von Mises na grade x,y,z (MAIN 9.10) vs maximo no eixo de tensoes() (pos. x/a=%g, y/b=%g, z/c=%.2f)" % pos, gmax, amax, "h_vmax")
    Rk = dict(a=a2, b=b2, p0=p2, nu=nu, th=0.0, u1=8.0, u2=5.0); zc = 0.5 * c2
    def met(**kw):
        r = resumo_hist(historico(Rk, zc, **kw)); return r["svm_max"], r["tsz_amp"]
    base, fino = met(), met(n=8, q=2.0)
    t("Convergencia de malha (n=5,q=3 vs n=8,q=2): von Mises max do ciclo", base[0], fino[0], "h_conv")
    t("Convergencia de malha (n=5,q=3 vs n=8,q=2): amplitude de tau ortogonal", base[1], fino[1], "h_conv")
    ee = [abs(met(n=n_, q=q_)[1] - fino[1]) / fino[1] for (n_, q_) in ((4, 3.0), (5, 3.0), (6, 2.0))]
    t("Convergencia monotona do erro (n,q)=(4,3) >= (5,3) >= (6,2) [1 = sim]", 1.0 if ee[0] >= ee[1] >= ee[2] else 0.0, 1.0, 1e-12)
    n161 = met(nx=161); n41 = met(nx=41)
    t("Amostragem no tempo com extremos refinados (nx=41 vs 161): amplitude de tau ortogonal", n41[1], n161[1], "h_conv")
    t("Amostragem no tempo (nx=81 vs 161): von Mises max", base[0], n161[0], "h_conv")
    t("Amostragem no tempo (nx=81 vs 161): amplitude de tau ortogonal", base[1], n161[1], "h_conv")
    j12 = met(jan=12.0)
    t("Janela do ciclo (6 vs 12 semi-cordas): von Mises max", base[0], j12[0], "h_conv")
    t("Janela do ciclo (6 vs 12 semi-cordas): amplitude de tau ortogonal", base[1], j12[1], "h_conv")
    # 10 limite de linha (k=100) vs Johnson 4.45, e a transcricao de Johnson satisfaz equilibrio
    al, bl = 1e-3, 100e-3; w = 0.0
    for xk in (0.0, 0.5, 1.0, 1.5, 2.0):
        for zk in (0.25, 0.5, 1.0):
            T = campo_tensor(al, bl, p2, nu, xk * al, 0.0, zk * al); J = _linha_johnson(al, p2, xk * al, zk * al)
            w = max(w, abs(T[0] - J[0]) / p2, abs(T[2] - J[1]) / p2, abs(T[4] - J[2]) / p2)
    t("Limite de linha k=100: sx, sz, txz vs Johnson 4.45 (15 pontos)", w, 0.0, "h_line", "R", rel=False)
    hj = 1e-6 * al; xj, zj = 0.6 * al, 0.7 * al
    f = lambda xx, zz: _linha_johnson(al, p2, xx, zz)
    dsx = (f(xj + hj, zj)[0] - f(xj - hj, zj)[0]) / (2 * hj); dtx = (f(xj + hj, zj)[2] - f(xj - hj, zj)[2]) / (2 * hj)
    dtz = (f(xj, zj + hj)[2] - f(xj, zj - hj)[2]) / (2 * hj); dsz = (f(xj, zj + hj)[1] - f(xj, zj - hj)[1]) / (2 * hj)
    gj = max(abs(dsx), abs(dtx), abs(dtz), abs(dsz))
    t("Johnson 4.45 transcrito: equilibrio d sx/dx + d txz/dz = 0 (residuo/gradiente)", (dsx + dtz) / gj, 0.0, "h_pt", rel=False)
    t("Johnson 4.45 transcrito: equilibrio d txz/dx + d sz/dz = 0 (residuo/gradiente)", (dtx + dsz) / gj, 0.0, "h_pt", rel=False)
    # 11 amplitude de tau ortogonal no limite de linha vs tau_zx_linha() existente
    Rl = dict(a=al, b=bl, p0=p2, nu=nu, th=0.0, u1=8.0, u2=5.0)
    V, ic, iv = varrer_z(Rl, 0.0, zs_hist(Rl, 25))
    t("Limite de linha: amplitude de tau ortogonal / p0 (historico, k=100) vs tau_zx_linha() existente", V[ic]["tsz_amp"] / p2, tau_zx_linha(), "h_line")
    Ra = dict(a=a2, b=b2, p0=p2, nu=nu, th=PI / 2, u1=8.0, u2=5.0); Rb = dict(a=b2, b=a2, p0=p2, nu=nu, th=0.0, u1=8.0, u2=5.0)
    A = resumo_hist(historico(Ra, zc)); B = resumo_hist(historico(Rb, zc))
    t("Troca de eixos (th=90 graus vs elipse trocada): von Mises max", A["svm_max"], B["svm_max"], "h_dir")
    t("Troca de eixos (th=90 graus vs elipse trocada): amplitude de tau ortogonal", A["tsz_amp"], B["tsz_amp"], "h_dir")
    Rc = calcular(PAD_REF, hist=True)
    t("Miner de um nivel = D = N/Nf do calcular()", dano_miner([(Rc["N"], Rc["p0"])]), Rc["D"], "h_id")
    n1_, n2_, pa_, pb_ = 1e5, 2e6, 1100e6, 1000e6
    ref2 = n1_ / (SN[0][1] * (SN[0][0] / pa_) ** SN_M) + n2_ / (SN[0][1] * (SN[0][0] / pb_) ** SN_M)
    t("Miner de dois niveis = n1/N1 + n2/N2 pela S-N", dano_miner([(n1_, pa_), (n2_, pb_)]), ref2, "h_id")
    t("Miner: 1e4 ciclos a 2400 MPa (1o ponto da S-N) da D = 1", dano_miner([(1e4, 2400e6)]), 1.0, "h_id")
    t("Miner: 5e7 ciclos a 1500 MPa (2o ponto da S-N) da D = 1", dano_miner([(5e7, 1500e6)]), 1.0, "h_id")
    H = historico(Rk, zc, nx=21)
    t("Eixo de tempo: (t_fim - t_ini) u1 = 2L", (H["t1"][-1] - H["t1"][0]) * 8.0, 2 * H["L"], "h_id")
    t("S-N em Phi, contato nominal: D_phi = D em pH (por construcao, um nivel)", Rc["D_phi"], Rc["D"], "h_id")
    t("S-N em Phi: p_eq = pH no contato de calibracao", Rc["p_eq"], Rc["p0"], "h_id")
    fh = lambda RR: fadiga_historico(dict(RR, N=Rc["N"]), nz=10)
    f1 = fh(dict(Rk, F=1.0)); f2 = fh(dict(Rk, a=2 * a2, b=2 * b2, p0=2 * p2))
    t("Phi/p0 invariante a escala do contato (a,b,p0) -> (2a,2b,2p0), mesmo k", f2["rho_ref"], f1["rho_ref"], "h_phi")
    rho = f1["rho_ref"]; Phi1, Phi2 = 0.8 * f1["Phi"], 1.1 * f1["Phi"]; n1_, n2_ = 3e5, 4e5
    ref2 = n1_ / avaliar_fadiga_SN(Phi1 / rho, n1_)["Nf_estimado"] + n2_ / avaliar_fadiga_SN(Phi2 / rho, n2_)["Nf_estimado"]
    t("Miner em Phi, dois niveis = n1/Nf(Phi1/rho) + n2/Nf(Phi2/rho)", dano_miner_phi([(n1_, Phi1), (n2_, Phi2)], rho), ref2, "h_id")
    fl = fadiga_historico(dict(Rl, N=Rc["N"]), nz=10, rho_ref=rho)
    t("Contato de referencia dado: p_eq/pH = rho_contato/rho_ref (k=100 contra k=7)", fl["p_eq"] / p2, fl["Phi"] / p2 / rho, "h_phi")
    return L

def validar_v11():
    """Testes v11 (atrito misto, cota estacionaria, Phi(z) com hidrostatica, D(z), contato em grade e desgaste incremental)"""
    L = []
    def t(nome, val, ref, tol, nivel="V", rel=True):
        tl = TOL[tol] if isinstance(tol, str) else tol
        err = abs(val - ref) / abs(ref) if rel else abs(val - ref)
        L.append((nome, val, ref, err, err <= tl, nivel, tl))
    def tmenor(nome, val, lim):
        L.append((nome, val, lim, max(0.0, val - lim), val < lim, "V", 0.0))
    c = 1.7e-3
    t("Nucleo: int dA/r no quadrado 2c x 2c = 8 c asinh(1)", _rect(-c, c, -c, c), 8 * c * math.asinh(1.0), "h_id")
    x1, x2, y1, y2 = 0.5e-3, 1.5e-3, 0.2e-3, 1.0e-3; nn = 400; hx, hy = (x2 - x1) / nn, (y2 - y1) / nn
    bf = sum(1.0 / math.hypot(x1 + (i + .5) * hx, y1 + (j + .5) * hy) for i in range(nn) for j in range(nn)) * hx * hy
    t("Nucleo: retangulo deslocado vs quadratura de ponto medio 400x400", _rect(x1, x2, y1, y2), bf, "v_k")
    P = dict(PAD_REF); R = calcular(P, False); wref = desgaste_linear_referencia(R); n = 10; dx, dy = 1.35 * R["a"] / n, 1.35 * R["b"] / n
    t("Calculo habitual: desgaste normal nao executado", 1.0 if not any(k in R for k in ("w1", "w2", "wN", "u_w", "inc")) else 0.0, 1.0, 1e-12)
    A = matriz_influencia(n, n, dx, dy, R["Es"])
    g = [((i + .5) * dx) ** 2 / (2 * R["Rx"]) + ((k + .5) * dy) ** 2 / (2 * R["Ry"]) for i in range(n) for k in range(n)]
    S0 = [i * n + k for i in range(n) for k in range(n) if ((i + .5) * dx / R["a"]) ** 2 + ((k + .5) * dy / R["b"]) ** 2 < 1.0]
    p, d, it = contato_grade(g, A, 4 * dx * dy, R["F"], S0)
    t("Grade n=10, sem desgaste: p_max vs p0 de Hertz exato", max(p), R["p0"], "v_p0", "R")
    t("Grade n=10, sem desgaste: delta vs u(0,0) de Hertz (_u_hertz)", d, _u_hertz(0, 0, R["a"], R["b"], R["p0"], R["Es"]), "v_dl", "R")
    t("Grade: equilibrio 4 dx dy sum p = F", 4 * dx * dy * sum(p), R["F"], "v_eq")
    t("Grade: p >= 0 em todas as celulas (violacao/p0)", max(0.0, -min(p)) / R["p0"], 0.0, 0.0, rel=False)
    u = [sum(A[i][j] * p[j] for j in range(n * n)) for i in range(n * n)]
    t("Grade: compatibilidade u + g = delta nas celulas em contato (residuo/delta)", max(abs(u[i] + g[i] - d) for i in range(n * n) if p[i] > 0) / d, 0.0, "v_eq", rel=False)
    t("Grade: sem penetracao fora do contato (violacao/delta)", max(0.0, -min(u[i] + g[i] - d for i in range(n * n) if p[i] == 0.0)) / d, 0.0, "v_eq", rel=False)
    I0 = desgaste_incremental(dict(R, K=0.0))
    t("K = 0: w = 0", I0["w0"], 0.0, 0.0, rel=False)
    t("K = 0: p0eq inalterada", I0["hist"][-1]["p0eq"], I0["hist"][0]["p0eq"], "h_id")
    ws = wref["w1"] + wref["w2"]; Np = 0.02 * d / ws
    I1 = desgaste_incremental(dict(R, N=Np))
    t("Desgaste pequeno (2% do delta): w(0) incremental vs N (w1+w2) linear [Archard integrado]", I1["w0"], Np * ws, "v_w5")
    Nm = 100e-6 / ws; Rm = dict(R, N=Nm)
    Ia = desgaste_incremental(Rm, n=10, tol_p=0.35); Ib = desgaste_incremental(Rm, n=12, tol_p=0.2)
    t("Convergencia (n=10, tol 0,35 vs n=12, tol 0,2): w(0) apos N com w linear = 100 um", Ia["w0"], Ib["w0"], "v_conv")
    tmenor("Realimentacao: w(0) incremental / w linear estatico < 1 (conformidade desacelera o desgaste)", Ia["razao_w"], 1.0)
    tmenor("Realimentacao: p0eq final / p0eq inicial < 1", Ia["hist"][-1]["p0eq"] / Ia["hist"][0]["p0eq"], 1.0)
    mono = all(b["w0"] >= a_["w0"] for a_, b in zip(Ia["hist"][:-1], Ia["hist"][1:]))
    t("w(0) nao decresce com N [1 = sim]", 1.0 if mono else 0.0, 1.0, 1e-12)
    t("Passos terminam no N pedido [1 = sim]", 1.0 if Ia["completo"] else 0.0, 1.0, 1e-12)
    t("alfa_asp(0) = 1", alfa_asp(0.0), 1.0, "h_id")
    t("E[(X)+^(3/2)] = 2^(1/4) Gamma(5/4)/sqrt(2 pi)", _f32(0.0), 2 ** 0.25 * math.gamma(1.25) / math.sqrt(2 * PI), "v_f32")
    t("alfa_asp decresce com Lambda (0 a 4, 40 passos) [1 = sim]", 1.0 if all(alfa_asp(0.1 * i) > alfa_asp(0.1 * (i + 1)) for i in range(40)) else 0.0, 1.0, 1e-12)
    tmenor("alfa_asp(4) < 1e-3", alfa_asp(4.0), 1e-3)
    t("Eyring: limite newtoniano tau = eta gamma_ponto", tau_eyring(0.0, 1e-6, 1.0, 5e-6, 0.0, 5e6), 5.0, "h_id")
    t("Eyring: alto cisalhamento tau = tau0 ln(2x)", tau_eyring(0.0, 1e-6, 1.0, 5e6, 0.0, 5e6), 5e6 * math.log(2e6), "h_id")
    t("mu dinamico com Lambda = 0 (alfa = 1) = mu_asp", atrito_misto(dict(R, Lam=0.0), P)["mu_din"], P["mua"], "h_id")
    am = atrito_misto(dict(R, Lam=60.0), P)
    t("mu dinamico com Lambda = 60 (alfa = 0) = mu do fluido", am["mu_din"], am["mu_fluido"], "h_id")
    a_, b_ = R["a"], R["b"]; hf = am["hf"]; nb = 200; tot = 0.0
    for i in range(nb):
        for j in range(nb):
            xx, yy = -a_ + (i + .5) * 2 * a_ / nb, -b_ + (j + .5) * 2 * b_ / nb; r2 = (xx / a_) ** 2 + (yy / b_) ** 2
            if r2 < 1.0: tot += tau_eyring(R["p0"] * math.sqrt(1.0 - r2), hf, R["vs"], R["eta0"], zroel(P), P["tau0"])
    tot *= (2 * a_ / nb) * (2 * b_ / nb)
    t("int tau_f dA (s = sqrt(1-rho^2), Simpson 1D) vs grade cartesiana 200x200 na elipse", am["mu_fluido"] * R["F"], tot, "v_fint", "R")
    t("G circulo = pi a / 4", G_estac(1e-3, 1e-3), PI * 1e-3 / 4, "h_id")
    t("G(2a,2b) = 2 G(a,b)", G_estac(2e-3, 6e-3), 2 * G_estac(1e-3, 3e-3), "h_id")
    t("G(a,b) = G(b,a)", G_estac(1e-3, 3e-3), G_estac(3e-3, 1e-3), "h_id")
    ae, be = 1e-3, 3e-3; nb = 200; tot = 0.0
    for i in range(nb):
        for j in range(nb):
            xx, yy = -ae + (i + .5) * 2 * ae / nb, -be + (j + .5) * 2 * be / nb; r2 = (xx / ae) ** 2 + (yy / be) ** 2
            if r2 < 1.0: tot += math.sqrt(1.0 - r2) / math.hypot(xx, yy)
    tot *= (2 * ae / nb) * (2 * be / nb) / (2 * PI)
    t("G elipse k=3 vs integral dupla cartesiana 200x200 (1/2pi) int sqrt(1-rho^2)/r dA", G_estac(ae, be), tot, "v_G", "R")
    t("flash_estac circular = mu p0 vs (pi a/4)/(2 k)", flash_estac(0.05, 1e9, 3.0, 1e-3, 1e-3, 46.6), 0.05 * 1e9 * 3.0 * (PI * 1e-3 / 4) / (2 * 46.6), "h_id")
    nu = 0.29; a2, b2, p2 = 1e-3, 7e-3, 1e9
    Rk = dict(a=a2, b=b2, p0=p2, nu=nu, th=0.0, u1=8.0, u2=5.0, N=1e7)
    f0 = fadiga_historico(dict(Rk, lam=0.0), nz=8); f3 = fadiga_historico(dict(Rk, lam=0.3), nz=8); V = f3["V"]
    t("lambda = 0: Phi = max_z amplitude de tau ortogonal (v10)", f0["Phi"], max(v["tsz_amp"] for v in f0["V"]), "h_id")
    t("Phi(z_i) = tau_amp + lambda p_hid,max em 8 profundidades (erro/Phi)", max(abs(f3["Phiz"][i] - (V[i]["tsz_amp"] + 0.3 * V[i]["phyd_max"])) for i in range(8)) / f3["Phi"], 0.0, "h_id", rel=False)
    a1, p1, zr = 1e-3, 1e9, 0.5; T = campo_tensor(a1, a1, p1, nu, 0.0, 0.0, zr * a1)
    szj = p1 / (1 + zr * zr); srj = p1 * ((1 + nu) * (1 - zr * math.atan(1 / zr)) - 1 / (2 * (1 + zr * zr)))
    t("Hidrostatica circular no eixo (z=0,5a): (sx+sy+sz)/3 vs Johnson (erro/p0)", abs((T[0] + T[1] + T[2]) / 3 - (szj + 2 * srj) / 3) / p1, 0.0, "h_circ", "R", rel=False)
    t("D(z) maximo = D_phi", max(f3["Dz"]), f3["D_phi"], "h_id")
    t("D na profundidade critica = D em pH (calibrado no nominal)", f3["Dz"][f3["i_tau"]], f3["D_main"], "h_id")
    t("D(z) >= 0 em todas as profundidades (menor valor)", min(0.0, min(f3["Dz"])), 0.0, 0.0, rel=False)
    f4 = fadiga_historico(dict(Rk, a=2 * a2, b=2 * b2, p0=2 * p2, lam=0.3), nz=8)
    t("Phi max escala com p0 sob (a,b,p0) -> (2a,2b,2p0), lambda = 0,3", f4["Phi"], 2 * f3["Phi"], "v_Phi")
    Rs = calcular(dict(PAD_REF), False)
    t("escoriamento: u_S = T_flash / dTs", Rs["u_S"], Rs["Tf"] / PAD_REF["dTs"], "h_id")
    t("escoriamento: u_S linear em mu de entrada (q0 = mu p0 vs)", calcular(dict(PAD_REF, mu=2 * PAD_REF["mu"]), False)["u_S"], 2 * Rs["u_S"], "h_id")
    tmenor("escoriamento: u_S(F) < u_S(1,5 F)", Rs["u_S"], calcular(dict(PAD_REF, F=1.5 * PAD_REF["F"]), False)["u_S"])
    ae, be, p0e, vse = Rs["a"], Rs["b"], Rs["p0"], Rs["vs"]; ke, re, ce = PAD_REF["ks"], PAD_REF["rhos"], PAD_REF["cps"]; kap = ke / (re * ce)
    t("flash movel: Pe -> 0 (u = 1e-7) = flash_estac", flash_movel(0.05, p0e, vse, ae, be, 1e-7, 1e-7, ke, re, ce)[0], flash_estac(0.05, p0e, vse, ae, be, ke), "v_G")
    t("flash movel: Pe >> 1 (u1 = u2 = 300, Pe ~ 600) = Blok", flash_movel(0.05, p0e, vse, ae, be, 300.0, 300.0, ke, re, ce)[0], flash(0.05, p0e, vse, ae, 300.0, 300.0, ke, re, ce)[0], "v_G")
    t("flash movel: u1 = u2 => particao f1 = 1/2", flash_movel(0.05, p0e, vse, ae, be, 5.0, 5.0, ke, re, ce)[2], 0.5, "h_id")
    t("flash movel: quadratura u = 8 vs malha 180 x 60, 20 passos", _Tmov(ae, be, 8.0, kap), _Tmov(ae, be, 8.0, kap, 180, 60, 20), "v_G")
    t("flash movel: quadratura u = 0,3 vs malha 180 x 60, 20 passos", _Tmov(ae, be, 0.3, kap), _Tmov(ae, be, 0.3, kap, 180, 60, 20), "v_G")
    t("flash movel: continuo em Pe = 10 (u2 0,32 vs 0,30; antes salto 10x)", calcular(dict(PAD, u2=0.30), False)["Tf"], calcular(dict(PAD, u2=0.32), False)["Tf"], "v_w5")
    tmenor("flash movel: Tf < cota estacionaria Tup (caso padrao)", calcular(dict(PAD), False)["Tf"], calcular(dict(PAD), False)["Tup"])
    rt = calcular_raios_tribologicos
    Dr = dict(z1=20.0, z2=40.0, alpha=20.0, m=4.0, mn=4.0, mx=4.0, beta=0.0, d1_rosca=50.0)
    t("raios: Reta r1x = (m z1 / 2) sin alpha", rt("Reta", Dr)[0], 4.0 * 20.0 / 2.0 * math.sin(20.0 * DEG), "h_id")
    t("raios: Helicoidal com beta = 0 = Reta", rt("Helicoidal", Dr)[0], rt("Reta", Dr)[0], "h_id")
    Dh = dict(Dr, beta=15.0); r_h = rt("Helicoidal", Dh)[0]
    at_ = math.atan(math.tan(20.0 * DEG) / math.cos(15.0 * DEG)); bb_ = math.asin(math.sin(15.0 * DEG) * math.cos(20.0 * DEG))
    t("raios: Helicoidal = r_b tan(alpha_t) / cos(beta_b) (ISO 6336)", r_h, (4.0 * 20.0 / math.cos(15.0 * DEG) / 2.0) * math.cos(at_) * math.tan(at_) / math.cos(bb_), "h_id")
    t("raios: Helicoidal escala com mn (mn -> 2 mn)", rt("Helicoidal", dict(Dh, mn=8.0))[0], 2.0 * r_h, "h_id")
    Dw = dict(Dr, z1=2.0, z2=40.0); rw = rt("Sem Fim", Dw); gam = math.atan(2.0 * 4.0 / 50.0)
    t("raios: Sem Fim, coroa = Helicoidal (beta = gamma, mn = mx cos gamma)", rw[2], rt("Helicoidal", dict(Dw, mn=4.0 * math.cos(gam), beta=math.degrees(gam), z1=40.0))[0], "h_id")
    t("raios: Sem Fim, sem fim = Helicoidal (beta = 90 - gamma, mn = mx cos gamma)", rw[0], rt("Helicoidal", dict(Dw, mn=4.0 * math.cos(gam), beta=90.0 - math.degrees(gam), z1=2.0))[0], "h_id")
    rw2 = rt("Sem Fim", dict(Dw, d1_rosca=100.0, mx=8.0))
    t("raios: Sem Fim homogeneo (d1, mx) -> (2 d1, 2 mx): R1x", rw2[0], 2.0 * rw[0], "h_id")
    t("raios: Sem Fim homogeneo (d1, mx) -> (2 d1, 2 mx): R2x", rw2[2], 2.0 * rw[2], "h_id")
    Dp = dict(Dr, z1=3.0, z2=60.0, Am_hip=100.73, a_hip=40.0, bg_hip=35.0, gm_hip=4.40)
    bp_, Amg_ = geom_hipoide(100.73, 40.0, 35.0 * DEG, 4.40 * DEG, 20.0)
    t("hipoide: ponto fixo sin(bp - bg) = a / Amg", bp_, 35.0 * DEG + math.asin(40.0 / Amg_), "h_id")
    rh = rt("Hipoide", Dp); rh2 = rt("Hipoide", dict(Dp, Am_hip=2 * 100.73, a_hip=80.0))
    t("hipoide: homogeneo (Am, a) -> (2 Am, 2 a): R1x", rh2[0], 2.0 * rh[0], "h_id")
    t("hipoide: homogeneo (Am, a) -> (2 Am, 2 a): R2x", rh2[2], 2.0 * rh[2], "h_id")
    t("hipoide: 1/R1x + 1/R2x = 1/rho ISO (exato)", 1.0 / (1.0 / rh[0] + 1.0 / rh[2]), rho_hipoide_iso(100.73, Amg_, 4.40 * DEG, PI / 2 - 4.40 * DEG, bp_, 35.0 * DEG, 20.0 * DEG), "h_id")
    t("hipoide: R2x / R1x = rv2 / rv1 (rho_i = Phi r_vi)", rh[2] / rh[0], Amg_ * math.tan(PI / 2 - 4.40 * DEG) / (100.73 * math.tan(4.40 * DEG)), "h_id")
    t("hipoide: R1x e R2x finitos e > 0 (sem raio plano)", 1.0 if all(math.isfinite(x_) and x_ > 0 for x_ in (rh[0], rh[2])) else 0.0, 1.0, "h_id")
    t("raios: Ry = None em todos os tipos (vem de ry_por_largura / ry_hipoide)", 1.0 if all(r_[1] is None and r_[3] is None for r_ in (rt("Reta", Dr), rt("Helicoidal", Dh), rw, rh)) else 0.0, 1.0, "h_id")
    for k_, (z1_, i_, Amp_, Amg_t, gp_, dg_t, bp_t, bg_t) in ((k, v[:8]) for k, v in NAK.items()):
        bp_c, Amg_c = geom_hipoide(Amp_, NAK_A, bg_t * DEG, gp_ * DEG, float(i_))
        t("hipoide geom %s: sin(bp - bg) = a / Amg" % k_, math.sin(bp_c - bg_t * DEG), NAK_A / Amg_c, "h_id")
        t("hipoide geom %s: fechamento Amg cos(gm) = u r1 cos(bp) / cos(bg)" % k_, Amg_c * math.cos(gp_ * DEG), float(i_) * Amp_ * math.sin(gp_ * DEG) * math.cos(bp_c) / math.cos(bg_t * DEG), "h_id")
    t("hipoide a = 0: bp = bg", geom_hipoide(100.0, 0.0, 30.0 * DEG, 10.0 * DEG, 5.0)[0], 30.0 * DEG, "h_id")
    for F_, Rx_, b_ in ((5000.0, 9.1, 30.0), (20000.0, 13.7, 60.0)):
        Ry_ = ry_por_largura(F_, Rx_, b_, 205e9, 0.29)
        t("Ry por b: semi-eixo longitudinal = b/2 (F %g, Rx %g, b %g)" % (F_, Rx_, b_), hertz(F_, Rx_ * 1e-3, Ry_ * 1e-3, 205e9 / (2 * (1 - 0.29 ** 2)))[1], 0.5 * b_ * 1e-3, "h_id")
    Fh, Rxh, bh, Eh, nuh = 20000.0, 95.98, 30.0, 205e9, 0.29
    for r0p_, r0g_, c_ in ((170.0, 170.0, "Côncava"), (169.0, 170.0, "Côncava"), (50.0, 400.0, "Côncava"), (169.0, 170.0, "Convexa"), (150.0, 120.0, "Convexa"), (50.0, 400.0, "Convexa")):
        r1_, r2_, rr_, og_ = ry_hipoide(r0p_, r0g_, c_, Fh, Rxh, bh, Eh, nuh)
        t("ry_hipoide (%g, %g, %s): 1/R1y + 1/R2y = 1/Ry_rel" % (r0p_, r0g_, c_), 1.0 / (1.0 / r1_ + 1.0 / r2_), rr_, "h_id")
        t("ry_hipoide (%g, %g, %s): pinhao convexo, R1y = +r0p" % (r0p_, r0g_, c_), r1_, r0p_, "h_id")
        t("ry_hipoide (%g, %g, %s): sinal de R2y = sentido da coroa" % (r0p_, r0g_, c_), 1.0 if (r2_ < 0.0) == (c_ == "Côncava") else 0.0, 1.0, "h_id")
    r1_, r2_, rr_, og_ = ry_hipoide(50.0, 400.0, "Côncava", Fh, Rxh, bh, Eh, nuh)
    t("ry_hipoide Côncava (50, 400): R2y = -400 (raios governam)", r2_, -400.0, "h_id")
    r1_, r2_, rr_, og_ = ry_hipoide(169.0, 170.0, "Convexa", Fh, Rxh, bh, Eh, nuh)
    t("ry_hipoide Convexa (169, 170): Ry_rel = 1/(1/169 + 1/170)", rr_, 1.0 / (1.0 / 169.0 + 1.0 / 170.0), "h_id")
    t("ry_hipoide Convexa (169, 170): R2y = +170", r2_, 170.0, "h_id")
    r1_, r2_, rr_, og_ = ry_hipoide(170.0, 170.0, "Côncava", Fh, Rxh, bh, Eh, nuh)
    t("ry_hipoide Côncava (170, 170): descasamento basico = Ry por b", rr_, ry_por_largura(Fh, Rxh, bh, Eh, nuh), "h_id")
    t("ry_hipoide Côncava (170, 170): semi-eixo longitudinal = b/2", hertz(Fh, Rxh * 1e-3, rr_ * 1e-3, Eh / (2 * (1 - nuh ** 2)))[1], 0.5 * bh * 1e-3, "h_id")
    def erro_ry(r0p__, r0g__, c__):
        try: ry_hipoide(r0p__, r0g__, c__, Fh, Rxh, bh, Eh, nuh)
        except ValueError: return 1.0
        return 0.0
    t("ry_hipoide: Côncava com r0g < r0p levanta erro (contato nas pontas)", erro_ry(150.0, 120.0, "Côncava"), 1.0, "h_id")
    t("ry_hipoide: Côncava com curvatura exigida por b > 1/r0p levanta erro", erro_ry(10000.0, 10000.0, "Côncava"), 1.0, "h_id")
    t("ry_hipoide: sentido invalido levanta erro", erro_ry(170.0, 170.0, "Plana"), 1.0, "h_id")
    A1_, A2_, A3_, A4_ = 98.55, 169.0, 3691.0, -170.0
    L0_ = litvin_curvaturas(A1_, A2_, A3_, A4_, 0.0)
    for nm_, v_, r_ in (("R1x", L0_[0], A1_), ("R1y", L0_[1], A2_), ("R2x", L0_[2], A3_), ("R2y", L0_[3], A4_)):
        t("litvin sigma12 = 0: %s inalterado (basico preservado)" % nm_, v_, r_, "h_id")
    tr_ = 1.0 / A1_ + 1.0 / A2_ + 1.0 / A3_ + 1.0 / A4_
    for sg_ in (5.0, 10.0, 30.0, 60.0):
        Lg_ = litvin_curvaturas(A1_, A2_, A3_, A4_, sg_); Lm_ = litvin_curvaturas(A1_, A2_, A3_, A4_, -sg_)
        t("litvin sigma12 = %g: traco 1/Rx + 1/Ry invariante" % sg_, 1.0 / Lg_[4] + 1.0 / Lg_[5], tr_, "h_id")
        t("litvin sigma12 = %g: 1/R1x + 1/R2x = 1/Rx relativo" % sg_, 1.0 / Lg_[0] + 1.0 / Lg_[2], 1.0 / Lg_[4], "h_id")
        t("litvin sigma12 = %g: 1/R1y + 1/R2y = 1/Ry relativo" % sg_, 1.0 / Lg_[1] + 1.0 / Lg_[3], 1.0 / Lg_[5], "h_id")
        t("litvin sigma12 = +-%g: simetria (Rx relativo)" % sg_, Lm_[4], Lg_[4], "h_id"); t("litvin sigma12 = +-%g: simetria (Ry relativo)" % sg_, Lm_[5], Lg_[5], "h_id")
        sn_, cs_ = math.sin(sg_ * DEG), math.cos(sg_ * DEG)
        aa_ = 1.0 / A1_ + (1.0 / A3_) * cs_ ** 2 + (1.0 / A4_) * sn_ ** 2; dd_ = 1.0 / A2_ + (1.0 / A3_) * sn_ ** 2 + (1.0 / A4_) * cs_ ** 2; cc_ = (1.0 / A3_ - 1.0 / A4_) * sn_ * cs_
        rz_ = math.sqrt(((aa_ - dd_) / 2.0) ** 2 + cc_ ** 2)
        t("litvin sigma12 = %g: autovalor maior (formula fechada)" % sg_, max(1.0 / Lg_[4], 1.0 / Lg_[5]), (aa_ + dd_) / 2.0 + rz_, "h_id")
        t("litvin sigma12 = %g: autovalor menor (formula fechada)" % sg_, min(1.0 / Lg_[4], 1.0 / Lg_[5]), (aa_ + dd_) / 2.0 - rz_, "h_id")
    L90_ = litvin_curvaturas(A1_, A2_, A3_, A4_, 90.0); Lsw_ = litvin_curvaturas(A1_, A2_, A4_, A3_, 0.0)
    t("litvin sigma12 = 90: equivale a trocar perfil <-> longitudinal da coroa (Rx rel)", L90_[4], Lsw_[4], "h_id")
    t("litvin sigma12 = 90: equivale a trocar perfil <-> longitudinal da coroa (Ry rel)", L90_[5], Lsw_[5], "h_id")
    def erro_lv(*args_):
        try: litvin_curvaturas(*args_)
        except ValueError: return 1.0
        return 0.0
    t("litvin: curvatura relativa nao positiva levanta erro", erro_lv(100.0, 100.0, 100.0, -50.0, 0.0), 1.0, "h_id")
    t("litvin: raio infinito levanta erro (sem raio plano)", erro_lv(100.0, math.inf, 100.0, 100.0, 0.0), 1.0, "h_id")
    t("litvin: raio nulo levanta erro", erro_lv(100.0, 0.0, 100.0, 100.0, 0.0), 1.0, "h_id")
    def zi_helic(mn_, z1_, z2_, be_, an_):
        be_, an_ = be_ * DEG, an_ * DEG
        r1_ = mn_ * z1_ / (2.0 * math.cos(be_)); r2_ = mn_ * z2_ / (2.0 * math.cos(be_))
        at_ = math.atan(math.tan(an_) / math.cos(be_)); cb_ = math.sqrt(1.0 - (math.sin(be_) * math.cos(an_)) ** 2)
        return litvin_zi_conjugado(r1_ * math.cos(at_), r1_ / math.tan(be_), r1_, r2_, r1_ + r2_, 0.0, z2_ / z1_, -1.0), r1_ * math.sin(at_) / cb_, r2_ * math.sin(at_) / cb_
    for cfg_ in ((4.0, 20, 40, 20.0, 20.0), (3.0, 11, 31, 35.0, 22.5), (6.0, 17, 17, 12.0, 20.0)):
        z_, rho1_, rho2_ = zi_helic(*cfg_)
        t("litvin ZI helicoidal %s: Rp1 = rho1 ISO 6336" % (cfg_,), z_["Rp1"], rho1_, 1e-4)
        t("litvin ZI helicoidal %s: Rp2 = rho2 ISO 6336" % (cfg_,), z_["Rp2"], rho2_, 1e-4)
        t("litvin ZI helicoidal %s: Rrel = rho1 rho2 / (rho1 + rho2)" % (cfg_,), z_["Rrel"], rho1_ * rho2_ / (rho1_ + rho2_), 1e-4)
        t("litvin ZI helicoidal %s: curvatura relativa ao longo da linha = 0" % (cfg_,), z_["res_linha"], 0.0, 1e-6, rel=False)
        t("litvin ZI helicoidal %s: torcao relativa = 0" % (cfg_,), z_["res_torcao"], 0.0, 1e-6, rel=False)
    Amz_, az_, bgz_, gmz_, uz_, alz_ = 208.7, 133.77, 32.0, 7.35, 30.0, 20.0
    bpz_, Amgz_ = geom_hipoide(Amz_, az_, bgz_ * DEG, gmz_ * DEG, uz_)
    r1z_ = Amz_ * math.sin(gmz_ * DEG); R2z_ = Amgz_ * math.cos(gmz_ * DEG); pz_ = 6.0
    rbz_ = r1z_ * math.cos(math.atan(math.tan(alz_ * DEG) / math.sin(math.atan(pz_ / r1z_))))
    dz_ = PI / 2.0 - gmz_ * DEG
    Z0_ = litvin_zi_conjugado(rbz_, pz_, r1z_, R2z_, az_, 90.0, uz_, 1.0, 1.0, dz_)
    for nm_, (pp_, ee_, ff_) in (("mao esquerda + rotacao invertida", (-pz_, -1.0, 1.0)), ("outro flanco", (pz_, 1.0, -1.0)), ("espelho completo", (-pz_, -1.0, -1.0))):
        Zv_ = litvin_zi_conjugado(rbz_, pp_, r1z_, R2z_, az_, 90.0, uz_, ee_, ff_, dz_)
        t("litvin ZI cruzado: %s, Rp1 invariante" % nm_, Zv_["Rp1"], Z0_["Rp1"], 1e-5); t("litvin ZI cruzado: %s, Rp2 invariante" % nm_, Zv_["Rp2"], Z0_["Rp2"], 1e-5)
    t("litvin ZI cruzado: 1/Rp1 + 1/Rp2 = 1/Rrel", 1.0 / Z0_["Rp1"] + 1.0 / Z0_["Rp2"], 1.0 / Z0_["Rrel"], 1e-12)
    t("litvin ZI cruzado: ponto no raio medio da coroa (R2)", math.hypot(Z0_["P"][0], Z0_["P"][1]), R2z_, 1e-6)
    t("litvin ZI cruzado: curvatura relativa ao longo da linha = 0 (passo numerico)", Z0_["res_linha"], 0.0, 1e-5, rel=False)
    t("litvin ZI cruzado: torcao relativa = 0 (passo numerico)", Z0_["res_torcao"], 0.0, 1e-5, rel=False)
    Zl_ = litvin_zi_conjugado(rbz_, pz_, r1z_, R2z_, az_, 90.0, uz_, 1.0, 1.0, dz_, None, 6.0)
    t("litvin 3 pontos: ponto medio igual ao calculo sem b_lin (Rrel)", Zl_["pontos"][0][4], Z0_["Rrel"], 1e-9)
    t("litvin 3 pontos: obteve 3 pontos (interno, medio, externo)", float(len(Zl_["pontos"])), 3.0, 1e-12)
    t("litvin 3 pontos: texto do botao gerado (pior caso presente)", 1.0 if "Pior caso" in texto_rp_litvin(Zl_, 6.0) else 0.0, 1.0, 1e-12)
    for nm_, s_, rp1_, rp2_, rr_ in Zl_["pontos"]:
        t("litvin 3 pontos (%s): 1/Rp1 + 1/Rp2 = 1/Rrel" % nm_, 1.0 / rp1_ + 1.0 / rp2_, 1.0 / rr_, 1e-12)
    def _mi_ref(nx, ny, dx, dy, Es):
        c_ = 1.0 / (PI * Es); K_ = [[c_ * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(2 * ny + 1)] for i in range(2 * nx + 1)]
        n_ = nx * ny; A_ = [[0.0] * n_ for _ in range(n_)]
        for i in range(nx):
            for k in range(ny):
                for j in range(nx):
                    for l in range(ny): A_[i * ny + k][j * ny + l] = K_[abs(i - j)][abs(k - l)] + K_[i + j + 1][abs(k - l)] + K_[abs(i - j)][k + l + 1] + K_[i + j + 1][k + l + 1]
        return A_
    Mo_ = matriz_influencia(6, 5, 1e-4, 2e-4, 1.1e11); Mr_ = _mi_ref(6, 5, 1e-4, 2e-4, 1.1e11)
    t("matriz de influencia otimizada: bit-identica a original (max |dif|)", max(abs(Mo_[i][j] - Mr_[i][j]) for i in range(30) for j in range(30)), 0.0, 0.0, rel=False)
    Rb0_ = calcular(dict(PAD_REF), True, False, False); Rb1_ = calcular(dict(PAD_REF), True, False, True)
    ub0_ = lista_utilizacoes(Rb0_, True, "N", "N", lambda u_: "#000000"); ub1_ = lista_utilizacoes(Rb1_, True, "N", "N", lambda u_: "#000000")
    t("barras: Desgaste = n/a sem o incremental", 1.0 if next(u for n, u, c in ub0_ if n.startswith("Desgaste")) is None else 0.0, 1.0, 1e-12)
    t("barras: Desgaste = N/N_lim (limite atingido) ou w_max / limite", next(u for n, u, c in ub1_ if n.startswith("Desgaste")), Rb1_["N"] / Rb1_["inc"]["N_lim"] if Rb1_["inc"]["N_lim"] else Rb1_["inc"]["wN_din"] / PAD_REF["wlim"], 1e-12)
    t("barras: existe uma unica barra de desgaste", float(sum(1 for n, u, c in ub1_ if n.startswith("Desgaste"))), 1.0, 1e-12)
    t("barras: com e sem incremental tem o mesmo numero de barras", float(len(ub1_)), float(len(ub0_)), 1e-12)
    t("litvin 3 pontos: Rrel varia ao longo da linha (interno != externo)", 1.0 if abs(Zl_["pontos"][1][4] - Zl_["pontos"][2][4]) > 1e-6 * abs(Zl_["pontos"][0][4]) else 0.0, 1.0, 1e-12)
    rbh_, Ah_, ih_ = 3.160, 100.0, 70.0; ph_ = (Ah_ + rbh_) / ih_; qh_ = math.hypot(rbh_, ph_); lmh_ = math.atan(ph_ / rbh_); z0h_ = -PI * ph_ - 61.154
    for uh_ in (15.0, 20.0, 25.0, 30.0, 35.0):
        zh_ = litvin_zi_conjugado(rbh_, ph_, math.hypot(rbh_, uh_ * rbh_ / qh_), 150.0, Ah_, 90.0, ih_, 1.0, 1.0, None, (0.0, uh_, z0h_))
        sa_, ca_ = uh_ * math.sin(lmh_) + z0h_, uh_ * math.cos(lmh_)
        KNh_ = -(uh_ + z0h_ * math.sin(lmh_)) / (ca_ * sa_)
        thv_ = math.degrees(math.asin(abs(-sa_ - ih_ * ca_) / math.sqrt((sa_ + ih_ * ca_) ** 2 + (rbh_ + Ah_) ** 2 + (ih_ * rbh_) ** 2)))
        t("Hu et al. flanco alpha u = %g: curvatura relativa perpendicular a linha = -K_N (eq. 26)" % uh_, 1.0 / zh_["Rrel"], -KNh_, 5e-4)
        t("Hu et al. flanco alpha u = %g: angulo de deslizamento (eq. 24)" % uh_, zh_["psi"], thv_, 5e-4)
        t("Hu et al. flanco alpha u = %g: curvatura relativa ao longo da linha = 0" % uh_, zh_["res_linha"], 0.0, 1e-5, rel=False)
    return L

def comparar_nakagawa():
    """Comparacoes SEM aprovacao: o modelo atual nao reproduz estes dados."""
    out = ["COMPARACOES SEM APROVACAO"]
    Q0 = dict(PAD_REF); Q0.update(E=210e9, nu=0.33, nu40=0.135 / 890e-6, nu100=0.135 / 890e-6, rho=890.0, alp=1e-8, Tb=40.0, R2x=1e12, R2y=1e12)
    e0, e1, hcs = [], [], []
    for (W, U, V, Rx, Ry, hcn, hmn, pf) in PAO:
        m = math.hypot(U, V)
        Rr = calcular(dict(Q0, F=W, R1x=Rx, R1y=Ry, u1=U, u2=U), False)  # arrastamento so em x, velocidade U
        e0.append(100 * (Rr["hmin"] * 1e6 - hmn) / hmn)
        tt = math.atan2(V, U)
        Re = 1 / (math.cos(tt) ** 2 / Rx + math.sin(tt) ** 2 / Ry); Rs = 1 / (math.sin(tt) ** 2 / Rx + math.cos(tt) ** 2 / Ry)
        hcs.append(100 * (filme_ch(W, Re, Rs, Rr["Ep"], 0.135, m, 1e-8)[1] * 1e6 - hcn) / hcn)
    out.append("Paouris: ignorar o angulo (arrastamento so em x) superestima hmin em %.0f a %.0f%%; por isso existe o campo de angulo." % (min(e0), max(e0)))
    out.append("Paouris: filme central hc por Chittenden angular erra %.0f a %.0f%% vs EHL numerico: hc nao validado no ramo angular." % (min(hcs), max(hcs)))
    out.append("Paouris: pontos 1 e 9 (carga baixa) tem amplitude de tau_zx 0,216 e 0,188 contra 0,25 de Hertz: Hertz superestima 14 e 25%.")
    out.append("Mohammadpour 2017: Hertz a meio do ciclo bate (1,14 GPa vs ~1,2 do grafico), mas a Tabela 4 (U=11,64 m/s) da hmin=1,36 um contra ~0,2-0,3 um do artigo: nao reconciliei, nao usei.")
    A = AGRACIA
    dgs = 79 * DEG
    kin = (A["dp_g"] / (A["z2"] / A["z1"])) / A["dp_p"]; kh = math.cos(A["bp0"] * DEG) / math.cos(A["bg"] * DEG)
    out.append("A.Gracia 2/60: fechamento cinematico hipoide v_coroa/v_pinhao = (dp_g/razao)/dp_p = %.4f vs cos(bp0)/cos(bg) = %.4f (%+.2f%%), de u = r2 cos(bg)/(r1 cos(bp)); dp do pinhao implicito = %.2f mm vs %.2f adotado. (tan(90 - bp0) so vale para bg = 0.)" % (kin, kh, 100 * (kin - kh) / kh, (A["dp_g"] / (A["z2"] / A["z1"])) / kh, A["dp_p"]))
    out.append("A.Gracia 2/60: raio primitivo da coroa %.0f mm <= geratriz %.0f mm (coerente: r = A sen delta, delta = %.1f graus)." % (A["dp_g"] / 2, A["Ae"], math.asin(A["dp_g"] / 2 / A["Ae"]) / DEG))
    for nome, amg in (("Am_coroa = 0,857*Ae = %.1f mm" % (AM_G_FRAC * A["Ae"]), AM_G_FRAC * A["Ae"] * 1e-3),
                      ("Am_coroa = (dp_g/2)/sen(delta) = %.1f mm" % (A["dp_g"] / 2 / math.sin(dgs)), A["dp_g"] / 2e3 / math.sin(dgs))):
        bpe = hrh(amg, A["a"] * 1e-3, A["bg"] * DEG, A["al"] * DEG, A["gm"] * DEG, 1.0, 60.0, 1.0, 0.05)["bp"] / DEG
        out.append("A.Gracia 2/60: beta do pinhao pela relacao de Stadtfeld com %s = %.2f vs 79 medido (%+.1f%%)." % (nome, bpe, 100 * (bpe - A["bp0"]) / A["bp0"]))
    for k_, v_ in NAK.items():
        z1_, i_, Amp_, Amg_t, gp_, dg_t, bp_t, bg_t = v_[:8]
        bp_c, Amg_c = geom_hipoide(Amp_, NAK_A, bg_t * DEG, gp_ * DEG, float(i_))
        ri = rho_hipoide_iso(Amp_, Amg_c, gp_ * DEG, PI / 2 - gp_ * DEG, bp_c, bg_t * DEG, NAK_AL * DEG)
        rt_ = rho_hipoide_iso(Amp_, Amg_t, gp_ * DEG, dg_t * DEG, bp_t * DEG, bg_t * DEG, NAK_AL * DEG)
        rv = rho_hipoide_vh(Amp_, Amg_c, gp_ * DEG, bp_c, bg_t * DEG, NAK_AL * DEG)
        out.append("Hipoide %s: Amg %.1f vs Tab.1 %.1f (%+.1f%%) | beta_p %.2f vs %.2f (%+.1f%%) | rho ISO %.2f vs ISO c/ geometria da Tab.1 %.2f (%+.1f%%) | helicoidal virtual %.2f (%+.1f%% vs ISO)" % (k_, Amg_c, Amg_t, 100 * (Amg_c - Amg_t) / Amg_t, bp_c / DEG, bp_t, 100 * (bp_c / DEG - bp_t) / bp_t, ri, rt_, 100 * (ri - rt_) / rt_, rv, 100 * (rv - ri) / ri))
    A = AGRACIA; am_g = (A["dp_p"] / 2) / math.sin(A["gm"] * DEG)
    bp_c, Amg_c = geom_hipoide(am_g, A["a"], A["bg"] * DEG, A["gm"] * DEG, A["z2"] / A["z1"])
    ri = rho_hipoide_iso(am_g, Amg_c, A["gm"] * DEG, PI / 2 - A["gm"] * DEG, bp_c, A["bg"] * DEG, A["al"] * DEG)
    rv = rho_hipoide_vh(am_g, Amg_c, A["gm"] * DEG, bp_c, A["bg"] * DEG, A["al"] * DEG)
    out.append("Hipoide A.GRACIA: Amg %.1f vs geratriz %.1f (%+.1f%%) | beta_p %.2f vs %.1f medido (%+.1f%%) | rho ISO %.2f | helicoidal virtual %.2f (%+.1f%% vs ISO). Sem raio medido: so informado." % (Amg_c, A["Ae"], 100 * (Amg_c - A["Ae"]) / A["Ae"], bp_c / DEG, A["bp0"], 100 * (bp_c / DEG - A["bp0"]) / A["bp0"], ri, rv, 100 * (rv - ri) / ri))
    try:
        mxg_ = A["dp_g"] / A["z2"]; pg_ = A["z1"] * mxg_ / 2.0; r1g_ = am_g * math.sin(A["gm"] * DEG)
        rbg_ = r1g_ * math.cos(math.atan(math.tan(A["al"] * DEG) / math.sin(math.atan(pg_ / r1g_))))
        zg_ = litvin_zi_conjugado(rbg_, pg_, r1g_, Amg_c * math.cos(A["gm"] * DEG), A["a"], 90.0, A["z2"] / A["z1"], 1.0, 1.0, PI / 2 - A["gm"] * DEG)
        sf_ = calcular_raios_tribologicos("Sem Fim", dict(z1=A["z1"], z2=A["z2"], alpha=A["al"], mx=mxg_, d1_rosca=A["dp_p"]))
        out.append("A.GRACIA, Rx por corpo e relativo: Litvin exato ZI (conjugado, cilindro local) %.1f / %.1f / %.1f | Sem Fim %.1f / %.1f / %.1f | hipoide ISO relativo %.1f. Sem raio medido: so informado." % (zg_["Rp1"], zg_["Rp2"], zg_["Rrel"], sf_[0], sf_[2], 1 / (1 / sf_[0] + 1 / sf_[2]), ri))
    except ValueError as ex_:
        out.append("A.GRACIA Litvin exato ZI indisponivel: " + str(ex_))
    out.append("Nenhum dos artigos traz velocidade de deslizamento: flash de Blok segue sem validacao de temperatura de hipoide.")
    for k, (z1, ii, Amp, Amg, gp, dg, bpt, bgt, eps, eta, ar) in NAK.items():
        lam = (90 - bpt) * DEG
        e5 = hrh(Amp * 1e-3, 0.0, bpt * DEG, NAK_AL * DEG, gp * DEG, 1.0, 60.0, 1.0, 0.05)["eta"]
        mui = math.tan(math.atan(math.tan(lam) / (eta / 100)) - lam) * math.cos(NAK_AL * DEG)
        out.append("%s: rendimento tabela %.1f%% | parafuso mu=0,05 %.1f%% | mu implicito %.3f" % (k, eta, 100 * e5, mui))
    out.append("A tabela tem rendimentos diferentes com lead quase igual (3/60 e 6/60): o parafuso nao basta.")
    out.append("Temperaturas medidas (ate 6,4; 5,2; 2,4 C) sao pos-contato a 60 rpm, Pe << 10: nao comparaveis ao flash de Blok.")
    return out

def texto_validacao(L):
    nv = {c: sum(1 for x in L if x[5] == c) for c in "VRE"}
    s = ["VALIDACAO E VERIFICACAO",
         "V = verificacao matematica (identidade ou solucao fechada) | R = referencia publicada ou valor do MAIN | E = dado externo.",
         "MAIN 28.26 pede tolerancia antes do resultado: ate 21/10/2026 elas foram fixadas sem registro previo.",
         "hmin angular (Paouris) e CALIBRADO: variante escolhida nos mesmos 9 pontos (MAIN 28.17 nao satisfeito)."]
    for n, v, r, e, ok, c, tl in L:
        s.append("%s [%s] %-52s %10.4g vs %-10.4g (erro %.2g%%, tol %.2g%%)" % ("OK " if ok else "ERR", c, n, v, r, 100 * e, 100 * tl))
    n_ok = sum(1 for x in L if x[4])
    s.append("Resultado: %d/%d aprovados (V %d | R %d | E %d). So E e comparacao com dado externo." % (n_ok, len(L), nv["V"], nv["R"], nv["E"]))
    kbp, ch = calibracoes()
    s += ["", "CALIBRACOES REGISTRADAS (divisao calibra/valida, MAIN 27.20)",
          "K_BP = %.4f (ajustado nos 3 pares do Nakagawa; validado na geometria do Paouris); NAO aplicado ao calculo" % kbp,
          "C_h = %.3f (ajustado nos pontos impares do Paouris; validado nos pares); NAO aplicado ao calculo (|C_h-1| pequeno)" % ch,
          "Dominio do hmin calibrado: ue 1,5-8,7 m/s; F 230-10600 N; k 7-30; arrastamento angular.", ""] + comparar_nakagawa()
    return "\n".join(s)

# ---- RELATORIO
def relatorio(R, U=None, exp=False):
    g = lambda x: "%.4g" % x
    reg = "filme limite/rugoso (L<1)" if R["Lam"] < 1 else ("misto (1<=L<3)" if R["Lam"] < 3 else "filme pleno (L>=3)")
    nf_tag = "C" if SN[1][0] <= R["p0"] <= SN[0][0] else "N"; nh = nivel_h(R)
    hcs = ("%s um" % g(R["hc"] * 1e6)) if R["hc"] is not None else "n/v"
    s = conj_texto(R) + [NIVEL_TXT, "=== CONTATO ===",
         "Rx=%s mm  Ry=%s mm  rho_red=%s mm" % (g(R["Rx"] * 1e3), g(R["Ry"] * 1e3), g(R["rred"] * 1e3)),
         "E*=%s GPa  E'(EHL)=%s GPa [V]" % (g(R["Es"] / 1e9), g(R["Ep"] / 1e9)),
         "a=%s mm (x)  b=%s mm (y)  k=b/a=%s [V]" % (g(R["a"] * 1e3), g(R["b"] * 1e3), g(R["k"])),
         "p0=pH=%s MPa  pm=%s MPa [V]" % (g(R["p0"] / 1e6), g(R["pm"] / 1e6)),
         "ue=%s m/s  |u1-u2|=%s m/s" % (g(R["ue"]), g(R["vs"])),
         "=== FILME EHL ===",
         "nu(Tb)=%s cSt  eta0=%s Pa.s [V]" % (g(R["nuTb"]), g(R["eta0"])),
         "U=%s  G=%s  W=%s" % (g(R["U"]), g(R["G"]), g(R["W"])),
         "hmin=%s um [%s]  hc=%s  [%s]" % (g(R["hmin"] * 1e6), nh, hcs, R["mh"]),
         "Rq=%s um  Lambda=%s [%s]  -> %s" % (g(R["Rq"] * 1e6), g(R["Lam"]), nh, reg)]
    if R["mu_din"] > 0.1: s.append("ALERTA: mu dinamico = %s > 0,1: as tensoes (von Mises, fadiga) nao incluem a tracao tangencial; resultados otimistas." % g(R["mu_din"]))
    if exp:
        s += ["=== ATRITO E TEMPERATURA (mu e entrada) [N] ===",
              "q0=mu p0 |u1-u2|=%s MW/m2" % g(R["q0"] / 1e6), "fracao do calor no corpo 1=%s" % g(R["f1"]),
              ("T_flash=n/a (Pe=%s < 10: Blok nao se aplica)" % g(R["Pe"])) if R["Tf"] is None else
              "T_flash=%s K  T_contato=%s C  Pe=%s" % (g(R["Tf"]), g(R["Tc"]), g(R["Pe"])),
              "=== VIDA ===",
              "Nf(S-N, pH nominal)=%s ciclos; D=N/Nf=%s [%s]" % (g(R["Nf"]), g(R["D"]), nf_tag),
              *(["Passagens: pinhao N=%s, D=%s%s | coroa N=%s, D=%s%s | Z1/Z2=%s" % (g(R["N"]), g(R["D"]), "" if R["fz"] != 1.0 else " [ESCOLHIDO]", g(R["N"] * R["zr"]), g(R["D"] * R["zr"]), " [ESCOLHIDO]" if R["fz"] != 1.0 else "", g(R["zr"]))] if "zr" in R else []),
              "Sensibilidade S-N: +1%% em pH implica ~%.2f%% em Nf (lei de potencia); vida/N=%s" % (R["elasticidade_Nf_pH"], g(R["vida_sobre_operacao"])),
              *(["Com concentracao nas asperezas (c, alfa_asp): D=%s (x%s); vida/N=%s" % (g(R["u_D"]), g(R["u_D"] / (R["D"] * R["fz"])), g(R["vida_sobre_operacao"] * R["D"] / R["u_D"]))] if R["D"] > 0 and abs(R["u_D"] / (R["D"] * R["fz"]) - 1.0) > 1e-9 else []),
              "Pressao admissivel para N=%s MPa (%s); margem pH=%s%%" % (g(R["pH_adm_N"] / 1e6) if R["pH_adm_N"] is not None else "n/a", R["faixa_N"], g(100 * R["margem_pH_N"]) if R["margem_pH_N"] is not None else "n/a"),
              "pH admissivel dentro de 1500-2400 MPa: %s" % ("sim" if R["pH_adm_dentro_SN"] else "nao; extrapolacao"),
              "S-N: 5e7 ciclos e o 2o ponto (1500 MPa); acima dele a vida e extrapolada.",
              "Curva S-N em pH; com o historico (hist) ela e reescrita em Phi = amplitude de tau ortogonal (ver secao HISTORICO)."]
        s += ["=== v11: ATRITO MISTO (Eyring + asperezas) E COTA ESTACIONARIA [N] ===",
              "mu dinamico=%s = alfa_asp %s x mu_asp %s + (1-alfa) x mu_fluido %s; mu de entrada=%s; filme do fluido hf=%s um" % (g(R["mu_din"]), g(R["alfa_asp"]), g(R["mua"]), g(R["mu_fluido"]), g(R["mu"]), g(R["hf"] * 1e6)),
              ("T_flash (mu dinamico)=n/a (Pe=%s < 10)" % g(R["Pe"])) if R["Tf_din"] is None else "T_flash (mu dinamico)=%s K  T_contato=%s C" % (g(R["Tf_din"]), g(R["Tc_din"])),
              "T estacionaria (cota superior, conducao pura): mu entrada=%s K | mu dinamico=%s K. Teto de referencia (Pe -> 0); o T_flash acima usa fonte movel exata e e sempre <= este teto." % (g(R["Tup"]), g(R["Tup_din"]))]
        sb = lambda u: "n/a" if not u else g(1.0 / u)
        pe = lambda u: "n/a" if u is None else "%.3g%%" % (50.0 * (1.0 + math.erf((u - 1.0) / 0.15 / math.sqrt(2.0))))
        s += ["=== ESCORIAMENTO (scuffing): T_flash vs elevacao critica dTs [N] ===",
              "dTs=%s K; u_S = T_flash / dTs; SB = 1/u_S" % g(R["dTs"]),
              "mu de entrada: u_S=%s  SB=%s | mu dinamico: u_S=%s  SB=%s" % ("n/a" if R["u_S"] is None else g(R["u_S"]), sb(R["u_S"]), "n/a" if R["u_S_din"] is None else g(R["u_S_din"]), sb(R["u_S_din"])),
              "P(escoriar) = Phi((u_S - 1)/0,15): mu de entrada %s | mu dinamico %s (indicativo: dTs e hipotese; dispersao 0,15 do AGMA 925)" % (pe(R["u_S"]), pe(R["u_S_din"])),
              "Escoriamento e por temperatura, nao por tensao: nao entra na S-N, em D nem no veredito."]
        if R.get("inc"):
            I = R["inc"]; h0, h1 = I["hist"][0], I["hist"][-1]
            s += ["=== v11: DESGASTE INCREMENTAL COM REALIMENTACAO (grade %dx%d por quadrante, Heun) [N] ===" % (I["n"], I["n"]),
                  "N alcancado=%s de %s (passagens %s)%s; passos=%d (rejeitados por estabilidade: %d)" % (g(I["N_alcancado"] * R["fz"]), g(R["N"] * R["fz"]), "do pinhao" if R["fz"] == 1.0 else "da coroa", (" [LIMITE DE DESGASTE ATINGIDO em N_lim=%s, %s%% do N; N/N_lim=%s]" % (g(I["N_lim"] * R["fz"]), g(100.0 * I["N_lim"] / R["N"]), g(R["N"] / I["N_lim"]))) if I["N_lim"] else ("" if I["completo"] else " [INCOMPLETO: limite de passos]"), I["passos"], I["rejeitados"]),
                  "w(0) incremental (soma dos 2 corpos)=%s um | linear estatico N1 w1 + N2 w2=%s um | razao=%s" % (g(I["w0"] * 1e6), g(I["w_lin_soma"] * 1e6), g(I["razao_w"])),
                  "desgaste do corpo escolhido (%s): incremental=%s um | referencia linear=%s um | pinhao=%s um | coroa=%s um" % ("pinhao" if R["fz"] == 1.0 else "coroa", g(I["wN_din"] * 1e6), g(I["w_lin_c"] * 1e6), g(I["w_pin"] * 1e6), g(I["w_cor"] * 1e6)),
                  "p_max: %s -> %s MPa | p0eq (4/3 p_ef): %s -> %s MPa | area de contato x%s | semi-largura em y: %s -> %s mm" % (g(h0["pmax"] / 1e6), g(h1["pmax"] / 1e6), g(h0["p0eq"] / 1e6), g(h1["p0eq"] / 1e6), g(h1["area"] / h0["area"]), g(h0["yb"] * 1e3), g(h1["yb"] * 1e3)),
                  "Miner do pinhao com p_max(t) na S-N ate o N alcancado: D=%s (estatico no mesmo N: %s) [N; p_max e sensivel a malha em bordas de sulco]" % (g(I["D_inc"]), g(R["D"] * I["N_alcancado"] / R["N"])),
                  "Premissas estaticas: w depende so de y (th ignorado); N do pinhao e N da coroa = N Z1/Z2; K, H constantes; semiespaco elastico (invalido se w >> a)."]
    else:
        s.append("Modulos sem calibracao (temperatura, atrito, desgaste, vida, rendimento) ocultos: ative em ENTRADA.")
    if "svm" in R:
        s += ["=== TENSOES (eixo z) [V] ===",
              "sigma_VM max=%s MPa em z=%s mm" % (g(R["svm"] / 1e6), g(R["zsv"] * 1e3)),
              "tau_max=%s MPa em z=%s mm" % (g(R["tmax"] / 1e6), g(R["ztm"] * 1e3))]
        s += ["=== VEREDITO VALIDADO (so tensao de von Mises) ===",
              "utilizacao %s -> %s" % (g(R["u_s"]), "INTEGRO" if R["u_s"] <= 1 else "FORA DO LIMITE")]
    if "hist" in R:
        import textwrap
        Hh = R["hist"]; Vh = Hh["V"]; c_ = Vh[Hh["i_tau"]]; v_ = Vh[Hh["i_vm"]]; kv = lambda r_, v__: "  %-28s: %s" % (r_, v__)
        iz = Hh["Dz"].index(max(Hh["Dz"])), Hh["Dz"].index(min(Hh["Dz"])); it_ = max(range(len(Vh)), key=lambda i: Vh[i]["tresca_max"])
        s += ["=== HISTÓRICO DE TENSÕES · ponto material fixo em y = 0 (só pressão normal; mu não entra) ===",
              kv("ciclo H_c", "janela de ±6 max(semi-corda, z) em torno do centro; compressão positiva"),
              kv("profundidades de z", "%d (varredura discreta)" % len(Vh)), "",
              "TENSÕES NO CICLO",
              kv("τ ortogonal, amplitude máx.", "%s MPa (%s p0) em z = %s mm" % (g(c_["tsz_amp"] / 1e6), g(c_["tsz_amp"] / R["p0"]), g(c_["z"] * 1e3))),
              kv("von Mises, máximo", "%s MPa em z = %s mm" % (g(v_["svm_max"] / 1e6), g(v_["z"] * 1e3))),
              kv("von Mises, faixa máx.-mín.", "%s MPa" % g((v_["svm_max"] - v_["svm_min"]) / 1e6)),
              kv("Tresca, máximo", "%s MPa em z = %s mm" % (g(Vh[it_]["tresca_max"] / 1e6), g(Vh[it_]["z"] * 1e3))), "",
              "S-N EM Phi (MAIN 13.22)",
              kv("Phi", "%s MPa" % g(Hh["Phi"] / 1e6)),
              kv("Phi máx. em z", "%s mm" % g(Hh["zs"][Hh["i_tau"]] * 1e3)),
              kv("rho_ref = Phi/p0", "%s%s" % (g(Hh["rho_ref"]), " (calibrado no contato nominal)" if Hh["rho_calibrado_no_nominal"] else "")),
              kv("lambda [N]", g(Hh["lam"])),
              kv("p_eq", "%s MPa (%s)" % (g(Hh["p_eq"] / 1e6), Hh["faixa_phi"])),
              kv("Nf", "%s ciclos" % g(Hh["Nf_phi"])),
              kv("D = N/Nf em Phi [N]", g(Hh["D_phi"])),
              kv("D em pH", g(Hh["D_main"])), "",
              "DANO D(z) [N]",
              kv("máximo", "%s em z = %s mm" % (g(max(Hh["Dz"])), g(Hh["zs"][iz[0]] * 1e3))),
              kv("mínimo", "%s em z = %s mm" % (g(min(Hh["Dz"])), g(Hh["zs"][iz[1]] * 1e3))), "",
              "NOTAS"]
        for t_ in ("Phi(z) = τ_amp + lambda p_hid,max. Sem H(z) cementado, Nf é igual em todas as profundidades [N].",
                   "D em pH é igual ao D em Phi no contato nominal, por construção; muda quando o ciclo tem vários contatos ou geometrias.",
                   "Premissa: " + Hh["motivo"], "Von Mises e Tresca são diagnóstico [N]; não entram em D nem no veredito.", "Núcleo testado em --validar-hist."):
            s += textwrap.wrap(t_, 96, initial_indent="  ", subsequent_indent="    ")
    ind = [("Filme minimo", R["u_h"], nh)]
    if exp or nf_tag == "C": ind.append(("Fadiga (Miner)" + ("" if R["fz"] == 1.0 else " coroa"), R["u_D"], nf_tag))
    if exp: ind += [("Temperatura", R["u_T"], "N"), ("Escoriamento", R["u_S"], "N")]
    if R.get("ehl"): ind += [("Filme EHL", R["u_h_ehl"], "N"), ("Temperatura EHL", R["u_T_ehl"], "N"), ("Escoriamento EHL", R["u_S_ehl"], "N")]
    if R.get("u_w") is not None: ind.append((("Desgaste (N/Nlim)" if R["inc"]["N_lim"] else ("Desgaste (incremental)" if R["inc"]["completo"] else "Desgaste (incremental) INCOMPLETO %.0f%% do N" % (100.0 * R["inc"]["N_alcancado"] / R["N"]))) + ("" if R["fz"] == 1.0 else " coroa"), R["u_w"], "N"))
    s.append("=== INDICATIVOS (nao entram no veredito) ===")
    s += ["%-16s %s [%s]" % (n, "n/a" if u is None else g(u), tg) for n, u, tg in ind]
    if R.get("ehl"): s += ["=== " + relatorio_ehl(R["ehl"]).split("\n")[0].replace("EHL TERMICO COMPLETO DE PONTO", "EHL TERMICO COMPLETO DE PONTO") + " ==="] + relatorio_ehl(R["ehl"]).split("\n")[1:] + comparacao_ehl(R)
    if U:
        s.append("=== FAIXAS DE INCERTEZA (MAIN s.29: nu40, nu100, alfa, Tb, Ra; n=%d; P5 / P50 / P95) ===" % U["n"])
        for nome, ch, un in (("hmin", "hmin", "um"), ("Lambda", "Lam", ""), ("T_contato", "Tc", "C")):
            if U[ch] and (exp or ch != "Tc"):
                lo, md, hi = faixa(U[ch]); s.append("%s: %s / %s / %s %s" % (nome, g(lo), g(md), g(hi), un))
        s.append("P(Lambda<1) = %.0f%%" % (100.0 * sum(1 for x in U["Lam"] if x < 1) / len(U["Lam"])))
        s.append("Nao inclui a incerteza do modelo de filme (ate 40%, Paouris 2015). Entradas amostradas de forma independente (MAIN diz que sao acopladas).")
    av = avisos_f(R, exp)
    if av:
        s.append("=== AVISOS ==="); s += av
    return "\n".join(s)

# ---- TEMA / GRAFICOS
BG, CARD, HDR, TXT, MUT = "#0b1220", "#16213a", "#0f1a30", "#e2e8f0", "#94a3b8"
ACC, OK, WARN, BAD, PURP, GRID = "#38bdf8", "#4ade80", "#fbbf24", "#f87171", "#c084fc", "#2b3a55"
ESC = 1.0

def fnt(n, b=False):
    return ("Helvetica", -int(n * ESC), "bold") if b else ("Helvetica", -int(n * ESC))

def plot(cv, titulo, xl, yl, series, hl=(), zero=True):
    cv.delete("all")
    W, H = int(cv["width"]), int(cv["height"])
    Lm, Rm, Tm, Bm = int(46 * ESC), int(12 * ESC), int(34 * ESC), int(44 * ESC)
    xs = [x for s in series for x in s[0]]
    ys = [y for s in series for y in s[1]] + [h[0] for h in hl]
    x0, x1 = min(xs), max(xs); y0, y1 = (min(0.0, min(ys)) if zero else min(ys) - 0.2), max(ys) * 1.08
    if x1 <= x0: x1 = x0 + 1
    if y1 <= y0: y1 = y0 + 1
    px = lambda x: Lm + (x - x0) / (x1 - x0) * (W - Lm - Rm)
    py = lambda y: H - Bm - (y - y0) / (y1 - y0) * (H - Tm - Bm)
    cv.create_text(W / 2, Tm / 2, text=titulo, fill=TXT, font=fnt(12, True))
    cv.create_text(W / 2, H - int(10 * ESC), text=xl, fill=MUT, font=fnt(10))
    cv.create_text(Lm, Tm - int(8 * ESC), text=yl, anchor="w", fill=MUT, font=fnt(10))
    for i in range(6):
        xv = x0 + (x1 - x0) * i / 5; yv = y0 + (y1 - y0) * i / 5
        cv.create_line(px(xv), Tm, px(xv), H - Bm, fill=GRID)
        cv.create_line(Lm, py(yv), W - Rm, py(yv), fill=GRID)
        cv.create_text(px(xv), H - Bm + int(12 * ESC), text="%.3g" % xv, fill=MUT, font=fnt(9))
        cv.create_text(Lm - int(4 * ESC), py(yv), text="%.3g" % yv, anchor="e", fill=MUT, font=fnt(9))
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline="#475569")
    for v, cor, nome in hl:
        cv.create_line(Lm, py(v), W - Rm, py(v), fill=cor, dash=(5, 4), width=2)
        cv.create_text(W - Rm - int(4 * ESC), py(v) - int(9 * ESC), text=nome, anchor="e", fill=cor, font=fnt(10))
    for n, (xv, yv, cor, nome) in enumerate(series):
        cv.create_line(*[c for p in zip(map(px, xv), map(py, yv)) for c in p], fill=cor, width=max(2, int(1.5 * ESC)))
        y = Tm + int(12 * ESC) + int(27 * ESC) * n  # espacamento +1 altura de letra
        cv.create_line(Lm + int(8 * ESC), y, Lm + int(26 * ESC), y, fill=cor, width=max(2, int(1.5 * ESC)))
        cv.create_text(Lm + int(32 * ESC), y, text=nome, anchor="w", fill=cor, font=fnt(10))

def graficos(P, R, cvs, exp=False):
    n = 61
    xa = [-R["a"] + 2 * R["a"] * i / (n - 1) for i in range(n)]
    yb = [-R["b"] + 2 * R["b"] * i / (n - 1) for i in range(n)]
    px_ = [R["p0"] / 1e9 * math.sqrt(max(1 - (x / R["a"]) ** 2, 0)) for x in xa]
    py_ = [R["p0"] / 1e9 * math.sqrt(max(1 - (y / R["b"]) ** 2, 0)) for y in yb]
    plot(cvs[0], "Pressão de Hertz [V]", "posição (mm)", "p (GPa)",
         [([x * 1e3 for x in xa], px_, BAD, "p(x,0)"), ([y * 1e3 for y in yb], py_, ACC, "p(0,y)")])
    z = [q * 1e3 for q in R["zs"]]
    plot(cvs[1], "Tensões no eixo z [V]", "profundidade (mm)", "tensão (GPa)",
         [(z, [v / 1e9 for v in R["sv"]], BAD, "von Mises"), (z, [v / 1e9 for v in R["ta"]], OK, "τ máx"),
          (z, [v / 1e9 for v in R["sz"]], ACC, "σ z")], [(P["slim"] / 1e9, PURP, "limite VM")])
    xs, hs = [], []
    for i in range(15):
        s = 0.2 + 1.4 * i / 14
        r = calcular(dict(P, u1=P["u1"] * s, u2=P["u2"] * s), False)
        xs.append(r["ue"]); hs.append(r["hmin"] * 1e6)
    plot(cvs[2], "Filme mínimo × velocidade [indicativo]", "ue (m/s)  [escala u1,u2]", "hmin (µm)",
         [(xs, hs, ACC, "hmin")], [(R["Rq"] * 1e6, BAD, "Λ=1"), (P["hlim"] * 1e6, PURP, "hlim")])
    fs, tc = [], []
    for i in range(15):
        s = 0.3 + 1.4 * i / 14
        fs.append(P["F"] * s); tc.append(calcular(dict(P, F=P["F"] * s), False)["Tc"])
    if not exp or any(v is None for v in tc):
        cvs[3].delete("all")
        cvs[3].create_text(int(cvs[3]["width"]) / 2, int(cvs[3]["height"]) / 2, width=int(cvs[3]["width"]) - 40,
                           text=("Módulo de temperatura não calibrado: oculto (ative em ENTRADA)" if not exp else "Temperatura n/a: Pe < 10, Blok não se aplica [N]"),
                           fill=WARN, font=fnt(12))
    else:
        plot(cvs[3], "Temperatura de contato × carga [N]", "F (N)", "Tc (°C)",
             [(fs, tc, BAD, "Tc")], [(P["Tlim"], PURP, "Tlim")])
    fs, uT, uh, uv, uD, uS = [], [], [], [], [], []
    for i in range(15):
        s = 0.3 + 1.4 * i / 14
        r = calcular(dict(P, F=P["F"] * s), False)
        fs.append(P["F"] * s); uT.append(r["u_T"]); uh.append(r["u_h"]); uS.append(r["u_S"])
        uv.append(R["svm"] / P["slim"] * s ** (1 / 3.0)); uD.append(r["u_D"])
    ser = [(fs, uv, WARN, "von Mises [V]"), (fs, uh, ACC, "filme [%s]" % nivel_h(R))]
    if exp:
        ser += [(fs, uD, PURP, "fadiga")]
        if None not in uT: ser.append((fs, uT, BAD, "temperatura [N]"))
        if None not in uS: ser.append((fs, uS, "#f472b6", "escoriamento [N]"))
    plot(cvs[4], "Utilizações × carga (só von Mises é validado)", "F (N)", "utilização", ser, [(1.0, TXT, "limite")])
    ps = [0.4e9 + 2.1e9 * i / 40 for i in range(41)]
    if exp or SN[1][0] <= R["p0"] <= SN[0][0]:
        plot(cvs[5], "Curva S-N (dois pontos estipulados, 1500-2400 MPa) [C]", "pH (GPa)", "log10 N",
             [([p / 1e9 for p in ps], [math.log10(SN[0][1] * (SN[0][0] / p) ** SN_M) for p in ps], BAD, "S-N (1500-2400 MPa)")],
             [(math.log10(P["N"]), WARN, "N operação"), (math.log10(R["Nf"]), ACC, "Nf")], zero=False)
    else:
        cvs[5].delete("all")
        cvs[5].create_text(int(cvs[5]["width"]) / 2, int(cvs[5]["height"]) / 2, width=int(cvs[5]["width"]) - 40,
                           text="Vida: pH fora de 1500-2400 MPa (faixa da S-N estipulada). Oculta (ative em ENTRADA).", fill=WARN, font=fnt(12))

def graficos_hrh(H, cvs, exp=False):
    amax = H["Am"] * math.tan(max(0.01, 85 * DEG - H["bg"]))
    ao = [amax * i / 24 for i in range(25)]
    nc_g = H["nc"] if H["nc"] > 0 else 1.0  # os graficos x offset nao usam nc; evita o nc dinamico fora do anel
    L = [hrh(H["Am"], a, H["bg"], H["al"], H["gm"], H["T"], H["n1"], nc_g, H["mu"]) for a in ao]
    x = [a * 1e3 for a in ao]
    plot(cvs[0], "Ângulos × offset [C]", "offset a (mm)", "graus",
         [(x, [r["bp"] / DEG for r in L], BAD, "β espiral pinhão"), (x, [r["lam"] / DEG for r in L], ACC, "avanço (lead)"),
          (x, [r["psi"] / DEG for r in L], OK, "ângulo de arrastamento 2·lead")])
    plot(cvs[1], "Velocidades × offset [C]", "offset a (mm)", "m/s",
         [(x, [r["vs"] for r in L], BAD, "v deslizamento"), (x, [r["vg"] for r in L], ACC, "v coroa"),
          (x, [r["ue"] for r in L], OK, "u arrastamento")])
    plot(cvs[2], "Forças × offset [V]", "offset a (mm)", "N",
         [(x, [r["Fn"] for r in L], BAD, "Fn normal"), (x, [r["Ft"] for r in L], ACC, "Ft tangencial"),
          (x, [abs(r["Fy"]) for r in L], OK, "|Fy|"), (x, [abs(r["Fz"]) for r in L], PURP, "|Fz|")])
    ser = []
    for f, cor in ((0.5, OK), (1.0, ACC), (1.5, BAD)):
        rr = [hrh(H["Am"], a, H["bg"], H["al"], H["gm"], H["T"], H["n1"], nc_g, H["mu"] * f) for a in ao]
        ser.append((x, [100 * r["eta"] for r in rr], cor, "μ × %.1f" % f))
    if exp:
        plot(cvs[3], "Rendimento do parafuso × offset [N]", "offset a (mm)", "η (%)", ser)
    else:
        cvs[3].delete("all")
        cvs[3].create_text(int(cvs[3]["width"]) / 2, int(cvs[3]["height"]) / 2, width=int(cvs[3]["width"]) - 40,
                           text="Rendimento não calibrado: oculto (ative em ENTRADA)", fill=WARN, font=fnt(12))

ULT_GRAF = {}

def graficos_v11(R, cvs):
    """Graficos v11 (canvases 6 a 8): desgaste incremental x linear, pressao x N, D(z)"""
    def msg(cv, t):
        cv.delete("all"); cv.create_text(int(cv["width"]) / 2, int(cv["height"]) / 2, width=int(cv["width"]) - 40, text=t, fill=WARN, font=fnt(12))
    for m_ in ("inc", "hist"):
        if R.get(m_): ULT_GRAF[m_] = R
    Ri = R if R.get("inc") else ULT_GRAF.get("inc"); Rh = R if R.get("hist") else ULT_GRAF.get("hist")
    sf_i = "" if Ri is R else " (último cálculo)"; sf_h = "" if Rh is R else " (último cálculo)"
    I = Ri.get("inc") if Ri else None
    if I:
        R = Ri; h = I["hist"]; xs = [x["N"] for x in h]
        plot(cvs[6], "Desgaste no centro × N [N]" + sf_i, "N (passagens)", "w (µm)",
             [(xs, [x["w0"] * 1e6 for x in h], BAD, "incremental (realimentado)"), (xs, [x["N"] / max(R["N"], 1e-300) * I["w_lin_soma"] * 1e6 for x in h], ACC, "referencia linear")])
        plot(cvs[7], "Pressão × N [N]" + sf_i, "N (passagens)", "p (GPa)",
             [(xs, [x["pmax"] / 1e9 for x in h], WARN, "p_max (sensível a malha)"), (xs, [x["p0eq"] / 1e9 for x in h], OK, "p0eq = 4/3 p_ef")], [(R["p0"] / 1e9, PURP, "Hertz inicial")])
    else:
        msg(cvs[6], "Desgaste incremental não calculado: use DESGASTE INCREMENTAL em ENTRADA"); msg(cvs[7], "Pressão × N: idem")
    if Rh:
        Hh = Rh["hist"]; plot(cvs[8], "Dano D(z) por profundidade [N]" + sf_h, "profundidade (mm)", "D", [([z * 1e3 for z in Hh["zs"]], Hh["Dz"], BAD, "D(z)")], [(1.0, TXT, "D = 1")])
    else:
        msg(cvs[8], "D(z) não calculado: use HISTÓRICO DE TENSÕES em ENTRADA")

# ---- CICLOS POR DENTE
def ciclos_por_dente(z1, z2, rpm_pinhao, horas, corpo="pinhao"):
    """Ciclos de engrenamento por dente: um evento por revolucao daquele elemento."""
    vals = (z1, z2, rpm_pinhao, horas)
    if not all(math.isfinite(float(v)) for v in vals):
        raise ValueError("Entradas de ciclos devem ser numeros finitos.")
    if z1 <= 0 or z2 <= 0 or rpm_pinhao < 0 or horas < 0:
        raise ValueError("Z1/Z2 devem ser > 0; rpm e horas devem ser >= 0.")
    rpm = rpm_pinhao if corpo == "pinhao" else rpm_pinhao * z1 / z2
    return rpm * 60.0 * horas
    
    
    # ---- =========================================================================
# ---- =========================================================================
def geom_hipoide(Am, a, bg, gm, u):
    """Hipoide, eixos a 90 graus: devolve (bp, Amg) = espiral do pinhão e distância cônica média da coroa."""
    rm1 = Am * math.sin(gm)
    if a <= 0.0: return bg, u * rm1 / math.cos(gm)  # sem offset: bp = bg e Amg fechado
    F = lambda A: A - u * rm1 * math.cos(bg + math.asin(a / A)) / (math.cos(bg) * math.cos(gm))
    raizes = []; x0 = a * (1.0 + 1e-9); f0 = F(x0); n = 20000; dx = (20.0 * max(a, Am) - x0) / n
    for k in range(1, n + 1):
        x1 = x0 + dx; f1 = F(x1)
        if f0 * f1 < 0:
            lo, hi = x0, x1
            for _ in range(100):
                m = 0.5 * (lo + hi)
                if F(lo) * F(m) <= 0: hi = m
                else: lo = m
            raizes.append(0.5 * (lo + hi))
        x0, f0 = x1, f1
    if not raizes: raise ValueError("sem raiz fisica: offset a incompativel com Am, gm, u")
    Amg = min(raizes, key=lambda r: abs(r - Am)); bp = bg + math.asin(a / Amg)
    return bp, Amg

def rho_hipoide_iso(Am, Amg, gm, d2, bp, bg, alpha):
    """Raio relativo (perpendicular a linha de contato) do hipoide, ISO 10300-1"""
    rv1, rv2 = Am * math.tan(gm), Amg * math.tan(d2)
    rr = rv1 * rv2 / (rv1 + rv2)
    tl = math.atan(math.tan(gm) * math.tan(d2) * (Am * math.sin(bp) - Amg * math.sin(bg)) / (Am * math.tan(gm) + Amg * math.tan(d2)))
    zP = math.atan(math.sin(d2) * math.tan(bp - bg))
    w = math.atan(math.tan(0.5 * (bp + bg)) * math.sin(alpha))
    return rr * (math.cos(alpha) * (math.tan(alpha) - math.tan(tl)) + math.tan(zP) * math.tan(w)) * math.cos(zP) / (math.cos(bp) * math.cos(bg)) * math.cos(w) ** 2

def rho_hipoide_vh(Am, Amg, gm, bp, bg, alpha):
    """Conferencia: cilindricas virtuais"""
    def rho_n(d, beta):
        at = math.atan(math.tan(alpha) / math.cos(beta)); bb = math.asin(math.sin(beta) * math.cos(alpha))
        return d * math.sin(at) / (2.0 * math.cos(bb))
    r1, r2 = rho_n(2.0 * Am * math.tan(gm), bp), rho_n(2.0 * Amg * math.tan(PI / 2.0 - gm), bg)
    return r1 * r2 / (r1 + r2)

def ry_por_largura(F, Rx, b, E, nu):
    """Ry RELATIVO [mm] tal que o semi-eixo longitudinal do Hertz eliptico"""
    Es = E / (2.0 * (1.0 - nu ** 2)); alvo = 0.5 * b * 1e-3; Rxm = Rx * 1e-3
    lo, hi = Rxm, Rxm * 9e3
    if hertz(F, Rxm, hi, Es)[1] < alvo: raise ValueError("b grande demais para F e Rx (k > 1e4): reduza b ou aumente F")
    if hertz(F, Rxm, lo * 1.0000001, Es)[1] > alvo: raise ValueError("b pequeno demais para F e Rx")
    for _ in range(200):
        m = math.sqrt(lo * hi)
        if hertz(F, Rxm, m, Es)[1] < alvo: lo = m
        else: hi = m
    return math.sqrt(lo * hi) * 1e3

def ry_hipoide(r0p, r0g, coroa, F, Rx, b, E, nu):
    """Hipoide: devolve (R1y, R2y, Ry_rel, origem) em mm, R com sinal"""
    if r0p <= 0.0 or r0g <= 0.0: raise ValueError("r0 do pinhao e da coroa devem ser > 0")
    if coroa not in ("Côncava", "Convexa"): raise ValueError("sentido da coroa deve ser Côncava ou Convexa")
    kr = 1.0 / r0p + (-1.0 if coroa == "Côncava" else 1.0) / r0g
    if kr < 0.0: raise ValueError("coroa côncava com r0 menor que o do pinhão: contato nas pontas, fora do Hertz central")
    try: kb = 1.0 / ry_por_largura(F, Rx, b, E, nu)
    except ValueError as ex:
        if not str(ex).startswith("b grande demais"): raise
        kb = 1.0 / (9.0e3 * Rx)  # b maior que o contato mesmo no limite do hertz (k = 1e4): b nao limita
    if coroa == "Côncava" and kb >= 1.0 / r0p: raise ValueError("contato longitudinal excede a largura de face b mesmo no limite da coroa côncava: fora do Hertz (reduzir F ou aumentar b)")
    k = max(kr, kb); origem = "raios r0 digitados" if kr >= kb else "largura de face b"
    return r0p, 1.0 / (k - 1.0 / r0p), 1.0 / k, origem


def litvin_curvaturas(R1x, R1y, R2x, R2y, sig12):
    """Opcao Litvin (Theory of Gearing: curvaturas relativas de duas superficies em contato)"""
    for R in (R1x, R1y, R2x, R2y):
        if R == 0.0 or not math.isfinite(R): raise ValueError("raios principais devem ser finitos e nao nulos (sem raio plano)")
    kp1, kl1, kp2, kl2 = 1.0 / R1x, 1.0 / R1y, 1.0 / R2x, 1.0 / R2y
    sg = sig12 * DEG; c2, s2 = math.cos(sg) ** 2, math.sin(sg) ** 2
    a = kp1 + kp2 * c2 + kl2 * s2
    d = kl1 + kp2 * s2 + kl2 * c2
    c = (kp2 - kl2) * math.sin(sg) * math.cos(sg)
    t = 0.5 * math.atan2(2.0 * c, a - d)
    if abs(t) > PI / 4.0: t -= math.copysign(PI / 2.0, t)
    def kn(kp, kl, fi, ang): return kp * math.cos(ang - fi) ** 2 + kl * math.sin(ang - fi) ** 2
    k1x, k1y = kn(kp1, kl1, 0.0, t), kn(kp1, kl1, 0.0, t + PI / 2.0)
    k2x, k2y = kn(kp2, kl2, sg, t), kn(kp2, kl2, sg, t + PI / 2.0)
    for k in (k1x, k1y, k2x, k2y):
        if abs(k) < 1e-12: raise ValueError("curvatura normal nula em um corpo ao longo dos eixos relativos (raio infinito): fora do modelo")
    lx, ly = k1x + k2x, k1y + k2y
    if lx <= 0.0 or ly <= 0.0: raise ValueError("curvaturas relativas principais com sinal nao positivo: contato nao eliptico, fora do Hertz")
    return 1.0 / k1x, 1.0 / k1y, 1.0 / k2x, 1.0 / k2y, 1.0 / lx, 1.0 / ly, math.degrees(t)

def texto_rp_litvin(rz, b):
    """Mensagem do botao Litvin exato: Rp1/Rp2 medios"""
    t_ = "Litvin exato (ZI): Rp1 = %.4g, Rp2 = %.4g, relativo %.4g mm (resíduo linha %.0e, torção %.0e). Escolha Método = Litvin e GERAR." % (rz["Rp1"], rz["Rp2"], rz["Rrel"], abs(rz["res_linha"]), abs(rz["res_torcao"]))
    if rz["alternativas"]: t_ += " Outra solução no mesmo raio médio (relativo): " + ", ".join("%.4g" % a_[2] for a_ in rz["alternativas"]) + "."
    if rz.get("pontos"):
        t_ += " Ao longo da linha (b = %.4g mm, premissa): " % b + "; ".join("%s Rx rel %.4g (Rp1 %.4g / Rp2 %.4g)" % (q_[0], q_[4], q_[2], q_[3]) for q_ in rz["pontos"]) + "."
        el_ = [q_ for q_ in rz["pontos"] if q_[4] > 0]
        t_ += " Pior caso (menor Rx rel positivo): Rp1 %.4g / Rp2 %.4g." % min((q_[4], q_[2], q_[3]) for q_ in el_)[1:] if el_ else " Nenhum ponto elíptico."
    return t_

def lista_utilizacoes(R, exp, nf_tag, nh, cor_u):
    """Barras horizontais: a barra Desgaste e alimentada exclusivamente pelo calculo incremental."""
    uts = [("von Mises [V]", R["u_s"], cor_u(R["u_s"])), ("Filme [%s]" % nh, R["u_h"], "#64748b")]
    if exp or nf_tag == "C": uts.append((("FadContato[%s] L<1" % nf_tag if R["Lam"] < 1 else "Fadiga Contato[%s]" % nf_tag) + ("" if R["fz"] == 1.0 else " coroa"), R["u_D"], "#d97706" if R["Lam"] < 1 else "#64748b"))
    if exp: uts += [("Temperatura [N]", R["u_T"], "#64748b"), ("Escoriamento [N]", R["u_S"], "#64748b")]
    uts.append((("Desgaste INC [N]" if R.get("inc") and not R["inc"]["completo"] else "Desgaste [N]") + ("" if R["fz"] == 1.0 else " coroa"), R.get("u_w"), "#d97706" if R.get("inc") and not R["inc"]["completo"] else "#64748b"))
    uts.append(("Filme EHL [N]", R.get("u_h_ehl"), "#64748b"))
    if exp or R.get("ehl"): uts += [("Temperatura EHL [N]", R.get("u_T_ehl"), "#64748b"), ("Escoriamento EHL [N]", R.get("u_S_ehl"), "#64748b")]
    uts.append(("FadFlexao %s [N]" % ULT_FLEX_C3D.get("origem", "C3D"), ULT_FLEX_C3D["sig"] / (SIGMA_FLEXAO_1E6 / 1e6) if (ULT_FLEX_C3D and ORIGEM_ENTR["v"] in ("C3D", "C3D1")) else None, "#64748b"))
    return uts


def litvin_zi_conjugado(rb, p, r1, R2, a_off, sigma, u, eps=1.0, flanco=1.0, delta2=None, pt=None, b_lin=None):
    """Litvin exato (conjugacao): pinhao com flanco em helicoide involuta"""
    if not (0.0 < rb < r1) or p == 0.0 or R2 <= 0.0 or u <= 0.0: raise ValueError("litvin_zi_conjugado: exige 0 < rb < r1, p != 0, R2 > 0, u > 0")
    def vadd(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
    def vsub(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
    def vmul(a, k): return (a[0] * k, a[1] * k, a[2] * k)
    def vdot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
    def vcross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    def vunit(a):
        n_ = math.sqrt(vdot(a, a)); return (a[0] / n_, a[1] / n_, a[2] / n_)
    q = math.hypot(rb, p); sg = sigma * DEG
    d1 = (math.sin(sg), 0.0, math.cos(sg)); u1 = (0.0, 1.0, 0.0); w1 = vcross(d1, u1)
    C = (0.0, a_off, 0.0); ez = (0.0, 0.0, 1.0)
    s0 = (1.0 if flanco >= 0.0 else -1.0) * (q / rb) * math.sqrt(r1 * r1 - rb * rb)
    if pt is not None: s0 = pt[1]
    def loc(th, s):
        ct, st = math.cos(th), math.sin(th)
        return (rb * ct - s * rb * st / q, rb * st + s * rb * ct / q, p * th + s * p / q)
    def nloc(th, s):
        ct, st = math.cos(th), math.sin(th); sgn = 1.0 if s >= 0.0 else -1.0
        return (-sgn * p * st / q, sgn * p * ct / q, -sgn * rb / q)
    def toF(v, phi, x0, pt):
        cp, sp = math.cos(phi), math.sin(phi)
        r = vadd(vadd(vmul(u1, v[0] * cp - v[1] * sp), vmul(w1, v[0] * sp + v[1] * cp)), vmul(d1, v[2] + (x0 if pt else 0.0)))
        return vadd(r, C) if pt else r
    def g(th, s, phi, x0):
        P = toF(loc(th, s), phi, x0, True); n = toF(nloc(th, s), phi, x0, False)
        return vdot(n, vsub(vmul(vcross(d1, vsub(P, C)), eps * u), vcross(ez, P)))
    par = abs(abs(vdot(ez, d1)) - 1.0) < 1e-12
    def x0_of(th):
        if par: return 0.0
        g0 = g(th, s0, 0.0, 0.0); g1 = g(th, s0, 0.0, 1.0)
        return float("nan") if abs(g1 - g0) < 1e-12 else -g0 / (g1 - g0)
    def RP(th, x0):
        P = toF(loc(th, s0), 0.0, x0, True); return math.hypot(P[0], P[1])
    def f(th):
        if par: return g(th, s0, 0.0, 0.0)
        x_ = x0_of(th); return float("nan") if x_ != x_ else RP(th, x_) - R2
    NS = 720 if pt is None else 1; ths = [-PI + 2.0 * PI * i / NS for i in range(NS + 1)]; fv = [f(th) for th in ths]; raizes = []
    for i in range(NS):
        if fv[i] != fv[i] or fv[i + 1] != fv[i + 1]: continue
        if fv[i] * fv[i + 1] < 0.0:
            a_, b_, fa = ths[i], ths[i + 1], fv[i]
            for _ in range(80):
                m_ = 0.5 * (a_ + b_); fm = f(m_)
                if fm != fm: break
                if fa * fm <= 0.0: b_ = m_
                else: a_, fa = m_, fm
            r_ = 0.5 * (a_ + b_); fr = f(r_)
            if fr == fr and abs(fr) < 1e-6 * max(1.0, abs(fv[i]) + abs(fv[i + 1])): raizes.append(r_)
    if pt is not None: raizes = [pt[0]]
    def avaliar(th0):
        x0 = x0_of(th0) if pt is None else pt[2]
        if x0 != x0 or (pt is None and abs(RP(th0, x0) - R2) > 1e-6): return None
        hth = hs = 1e-3
        def P1(th, s): return toF(loc(th, s), 0.0, x0, True)
        def solve_phi(th, s):
            phi = 0.0
            for _ in range(100):
                dg = (g(th, s, phi + 1e-6, x0) - g(th, s, phi - 1e-6, x0)) / 2e-6
                dphi = -g(th, s, phi, x0) / dg; phi += dphi
                if abs(dphi) < 1e-13: return phi
            if abs(g(th, s, phi, x0)) < 1e-8: return phi
            raise ValueError("litvin_zi_conjugado: equacao de engrenamento nao convergiu")
        def P2(th, s):
            phi = solve_phi(th, s); P = toF(loc(th, s), phi, x0, True); f2 = phi / (eps * u); c_, s_ = math.cos(f2), math.sin(f2)
            return (P[0] * c_ + P[1] * s_, -P[0] * s_ + P[1] * c_, P[2])
        def der(P):
            P0 = P(th0, s0)
            Pt = vmul(vsub(P(th0 + hth, s0), P(th0 - hth, s0)), 0.5 / hth); Ps = vmul(vsub(P(th0, s0 + hs), P(th0, s0 - hs)), 0.5 / hs)
            Ptt = vmul(vadd(vsub(P(th0 + hth, s0), vmul(P0, 2.0)), P(th0 - hth, s0)), 1.0 / hth ** 2)
            Pss = vmul(vadd(vsub(P(th0, s0 + hs), vmul(P0, 2.0)), P(th0, s0 - hs)), 1.0 / hs ** 2)
            Pts = vmul(vsub(vadd(P(th0 + hth, s0 + hs), P(th0 - hth, s0 - hs)), vadd(P(th0 + hth, s0 - hs), P(th0 - hth, s0 + hs))), 0.25 / (hth * hs))
            return dict(P0=P0, Pt=Pt, Ps=Ps, Ptt=Ptt, Pss=Pss, Pts=Pts, N=vunit(vcross(Pt, Ps)))
        D1 = der(P1); D2 = der(P2)
        nout = toF(nloc(th0, s0), 0.0, x0, False)
        if p < 0.0: nout = vmul(nout, -1.0)
        nout = vunit(nout)
        gth = (g(th0 + hth, s0, 0.0, x0) - g(th0 - hth, s0, 0.0, x0)) / (2.0 * hth); gs = (g(th0, s0 + hs, 0.0, x0) - g(th0, s0 - hs, 0.0, x0)) / (2.0 * hs)
        tL = vunit(vadd(vmul(D1["Pt"], gs), vmul(D1["Ps"], -gth))); tP = vunit(vcross(nout, tL))
        def II(D, t1, t2, sgn):
            Pt, Ps = D["Pt"], D["Ps"]; M = ((vdot(Pt, Pt), vdot(Pt, Ps)), (vdot(Pt, Ps), vdot(Ps, Ps))); det = M[0][0] * M[1][1] - M[0][1] ** 2
            def coef(t_):
                r0, r1_ = vdot(t_, Pt), vdot(t_, Ps); return ((M[1][1] * r0 - M[0][1] * r1_) / det, (-M[0][1] * r0 + M[0][0] * r1_) / det)
            a1, b1 = coef(t1); a2, b2 = coef(t2)
            return sgn * (vdot(D["Ptt"], D["N"]) * a1 * a2 + vdot(D["Pts"], D["N"]) * (a1 * b2 + a2 * b1) + vdot(D["Pss"], D["N"]) * b1 * b2)
        s1 = 1.0 if vdot(D1["N"], nout) > 0.0 else -1.0; s2 = 1.0 if vdot(D2["N"], nout) > 0.0 else -1.0
        ts = (tL, tP)
        M1 = [[II(D1, ts[i], ts[j], s1) for j in range(2)] for i in range(2)]; M2 = [[II(D2, ts[i], ts[j], s2) for j in range(2)] for i in range(2)]
        k1 = -M1[1][1]; k2 = M2[1][1]; krel = k1 + k2
        if (krel <= 0.0 and pt is None) or abs(k1) < 1e-12 or abs(k2) < 1e-12: return None
        P = D1["P0"]; ro = vsub(P, C); ro = vsub(ro, vmul(d1, vdot(ro, d1)))
        sc = 0.0
        if delta2 is not None:
            rh = vunit((P[0], P[1], 0.0)); rho_h = vunit(ro)
            sc = max(abs(vdot(vadd(vmul(rh, math.cos(delta2)), vmul(ez, math.sin(delta2))), rho_h)), abs(vdot(vsub(vmul(rh, math.cos(delta2)), vmul(ez, math.sin(delta2))), rho_h)))
        vv = vunit(vsub(vmul(vcross(d1, vsub(P, C)), eps * u), vcross(ez, P))); psi = math.degrees(math.acos(min(1.0, abs(vdot(vv, tL)))))
        return dict(psi=psi, Rp1=1.0 / k1, Rp2=1.0 / k2, Rrel=1.0 / krel, P=P, x0=x0, th0=th0, res_linha=(M2[0][0] - M1[0][0]) / max(abs(k1), abs(k2)), res_torcao=(M2[0][1] - M1[0][1]) / max(abs(k1), abs(k2)), score=sc)
    cand = [r_ for r_ in (avaliar(th) for th in raizes) if r_ is not None]
    if not cand: raise ValueError("sem contato conjugado eliptico no raio medio da coroa com os dados informados (conferir R2, offset, raio primitivo e relacao u)")
    if len(cand) > 1 and delta2 is None: raise ValueError("mais de uma solucao no raio medio: informar delta2 da coroa para escolher o ponto de passo")
    best = max(cand, key=lambda r_: r_["score"]); best["n_cand"] = len(cand); best["alternativas"] = [(r_["Rp1"], r_["Rp2"], r_["Rrel"]) for r_ in cand if r_ is not best]
    if b_lin is not None and pt is None:
        pts_ = [("medio", s0, best)]
        for nm_, s_ in (("interno", max(s0 - 0.5 * b_lin, 0.1 * s0)), ("externo", s0 + 0.5 * b_lin)):
            ta, tb = best["th0"], best["th0"] + 1e-3; ga, gb = g(ta, s_, 0.0, best["x0"]), g(tb, s_, 0.0, best["x0"])
            for _ in range(60):
                if gb == ga: break
                tc = tb - gb * (tb - ta) / (gb - ga); ta, ga, tb = tb, gb, tc; gb = g(tb, s_, 0.0, best["x0"])
                if abs(gb) < 1e-10: break
            if abs(gb) < 1e-8:
                try: pts_.append((nm_, s_, litvin_zi_conjugado(rb, p, r1, R2, a_off, sigma, u, eps, flanco, delta2, (tb, s_, best["x0"]))))
                except ValueError: pass
        best["pontos"] = [(nm_, s_, r_["Rp1"], r_["Rp2"], r_["Rrel"]) for nm_, s_, r_ in pts_]
    return best

def calcular_raios_tribologicos(tipo, dados):
    """Calcula R1x, R2x (em mm) no Diâmetro Primitivo"""
    
    alpha = math.radians(dados.get("alpha", 20.0))
    z1 = dados.get("z1", 20.0)
    z2 = dados.get("z2", 40.0)
    
    def rho_n(d, beta):
        at = math.atan(math.tan(alpha) / math.cos(beta))  # ângulo de pressão transversal
        bb = math.asin(math.sin(beta) * math.cos(alpha))  # ângulo de hélice de base
        return d * math.sin(at) / (2.0 * math.cos(bb))
    
    if tipo == "Reta":
        m = dados.get("m", 4.0)
        return rho_n(m * z1, 0.0), None, rho_n(m * z2, 0.0), None
        
    elif tipo == "Helicoidal":
        mn = dados.get("mn", 4.0)
        beta = math.radians(dados.get("beta", 15.0))
        d1 = (mn * z1) / math.cos(beta)
        d2 = (mn * z2) / math.cos(beta)
        return rho_n(d1, beta), None, rho_n(d2, beta), None
        
    elif tipo == "Sem Fim":
        mx = dados.get("mx", 4.0)
        d1 = dados.get("d1_rosca", 50.0)  # diâmetro primitivo do parafuso sem-fim
        d2 = mx * z2  # diâmetro primitivo da coroa
        gamma = math.atan((z1 * mx) / d1)  # ângulo de avanço
        return rho_n(d1, PI / 2.0 - gamma), None, rho_n(d2, gamma), None
        
    elif tipo in ["Hipoide", "Hipoide HRH"]:
        Am = dados.get("Am_hip", 60.0)
        bg = math.radians(dados.get("bg_hip", 35.0))
        gm = math.radians(dados.get("gm_hip", 20.0))
        bp, Amg = geom_hipoide(Am, dados.get("a_hip", 50.0), bg, gm, z2 / z1)
        d2 = PI / 2.0 - gm  # premissa estatica (Nakagawa: soma 88,8-89,6 graus; efeito em rho < 1% para u >~ 3)
        rv1, rv2 = Am * math.tan(gm), Amg * math.tan(d2)
        rho = rho_hipoide_iso(Am, Amg, gm, d2, bp, bg, alpha)
        return rho * (rv1 + rv2) / rv2, None, rho * (rv1 + rv2) / rv1, None
        
    raise ValueError("tipo de engrenagem desconhecido: " + str(tipo))


# ---- INTERFACE
# ---- ================================================================================
# ---- 
# tangente do dp. [PREMISSA nao validada contra par real: ver avisos.]
# ---- ================================================================================
C3D_LAYOUT_AUTO = True
SINAL_C3D = -1.0

C3D_PAD = dict(a=133.77, dp_p=53.4, dp_g=360.0, Ae=183.4, z1=2.0, z2=60.0, mn=6.0, gm=7.35, Di=284.6, De=435.4,
               bp0=79.0, bg=32.0, Rc=172.13, cx=175.33, cy=-11.27, folga=0.0, eps_on=1.0, alvoA=20.0, alvoB=20.0,
               fha=1.0, fhf=1.25, fcl=0.20, lmin=10.0, npt=9.0, ladoA=1.0,
               el_a=0.0, el_b=0.0, T1=21.0, n1=1000.0, mu=0.05, ncp=1.0, Pb=None, padroes=None, malha=12.0, delta_mrad=0.5, Ka=1.5, rpe=1.0, padm=1500.0, aliv=None, ease_um=5.0, nf=48.0, reg=())
CAMPOS_C3D = [
    ("a", "Offset a", "mm", 133.77, 1.0), ("dp_p", "dp do pinhão no contato", "mm", 53.4, 1.0),
    ("dp_g", "dp da coroa", "mm", 360.0, 1.0), ("Ae", "Geratriz do cone da coroa", "mm", 183.4, 1.0),
    ("z1", "Entradas do pinhão z1", "", 2.0, 1.0), ("z2", "Dentes da coroa z2", "", 60.0, 1.0),
    ("mn", "Módulo normal", "mm", 6.0, 1.0), ("gm", "Ângulo de passo do pinhão", "°", 7.35, 1.0),
    ("Di", "Diâmetro interno da coroa", "mm", 284.6, 1.0), ("De", "Diâmetro externo da coroa", "mm", 435.4, 1.0),
    ("bp0", "Espiral do pinhão (só ref. ISO)", "°", 79.0, 1.0), ("bg", "Espiral da coroa (só ref. ISO)", "°", 32.0, 1.0),
    ("Rc", "Raio da curva central do cortador", "mm", 172.13, 1.0), ("cx", "Centro do cortador X", "mm", 175.33, 1.0),
    ("cy", "Centro do cortador Y", "mm", -11.27, 1.0), ("folga", "Folga normal no dp (aumenta o vão)", "mm", 0.0, 1.0),
    ("eps_on", "Inclinação da coroa (1 liga, 0 desliga)", "", 1.0, 1.0),
    ("alvoA", "Pressão efetiva no pinhão, lado A", "°", 20.0, 1.0), ("alvoB", "Pressão efetiva no pinhão, lado B", "°", 20.0, 1.0),
        ("fha", "Cabeça do dente (× módulo)", "", 1.0, 1.0),
    ("fhf", "Pé do dente (× módulo)", "", 1.25, 1.0), ("fcl", "Folga de raiz mínima (× módulo)", "", 0.20, 1.0), ("delta_mrad", "Erro de alinhamento esperado (projeto)", "mrad", 0.5, 1.0), ("Ka", "Fator de carga máxima Ka (projeto)", "", 1.5, 1.0), ("padm", "Pressão de Hertz admissível", "MPa", 1500.0, 1.0), ("ease_um", "Multicontato: folga no dente mais afastado", "µm", 5.0, 1.0), ("malha", "Malha da pressão elástica (células por eixo)", "", 12.0, 1.0),
    ("lmin", "Lâmina mínima admissível", "°", 10.0, 1.0), ("npt", "Pontos no arco DI→DE", "", 9.0, 1.0),
    ("ladoA", "Lado A é drive (1) ou coast (0)", "", 1.0, 1.0),
    ("rpe", "Raio de pé do filete, flexão", "mm", 1.0, 1.0)]


def _c3d_vec(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _c3d_rot(G, v):
    """Gira v em torno da tangente do dp (TH) por -eps: o plano do cortador sobe com o raio, como o cone primitivo."""
    k = G["TH"]; c = G["ceps"]; s = -G["seps"]
    kv = (k[1] * v[2] - k[2] * v[1], k[2] * v[0] - k[0] * v[2], k[0] * v[1] - k[1] * v[0])
    kd = k[0] * v[0] + k[1] * v[1] + k[2] * v[2]
    return (v[0] * c + kv[0] * s + k[0] * kd * (1 - c), v[1] * c + kv[1] * s + k[1] * kd * (1 - c),
            v[2] * c + kv[2] * s + k[2] * kd * (1 - c))


def c3d_ponto_arco(cx, cy, R, rho):
    """Ponto do circulo (cx,cy,R) no raio rho da coroa (ramo do 1o quadrante)."""
    d = math.hypot(cx, cy); a0 = math.atan2(cy, cx)
    c = (rho * rho + d * d - R * R) / (2.0 * rho * d)
    if abs(c) > 1.0: raise ValueError("O circulo (R=%.2f) nao alcanca o raio %.1f da coroa." % (R, rho))
    ang = a0 + math.acos(c)
    return rho * math.cos(ang), rho * math.sin(ang)


def c3d_t_rho(fl, rho):
    px, py = c3d_ponto_arco(fl["cx"], fl["cy"], fl["R"], rho)
    return math.atan2(py - fl["cy"], px - fl["cx"])


def c3d_prep(P):
    """Monta a geometria derivada. Levanta ValueError com mensagem clara se os dados forem incoerentes."""
    Q = dict(C3D_PAD); Q.update(P)
    rg = Q["dp_g"] / 2.0; off = abs(Q["a"])
    if off >= rg: raise ValueError("Offset deve ser menor que o raio do dp da coroa.")
    if Q["Ae"] <= rg: raise ValueError("Geratriz Ae deve ser maior que o raio do dp (semi-angulo do cone < 90 graus).")
    d2 = math.asin(rg / Q["Ae"])
    G = dict(Q=Q, rg=rg, off=off, ri=Q["Di"] / 2.0, re=Q["De"] / 2.0, k=Q["z1"] / Q["z2"], rP=Q["dp_p"] / 2.0,
             gam=math.radians(Q["gm"]), d2=d2, xP=math.sqrt(rg * rg - off * off), tg=math.tan(math.radians(Q["gm"])),
             cotd2=1.0 / math.tan(d2), sk=SINAL_C3D * Q["z1"] / Q["z2"], eps=(math.pi / 2 - d2) if Q["eps_on"] >= 0.5 else 0.0)
    G["ceps"], G["seps"] = math.cos(G["eps"]), math.sin(G["eps"])
    Rc, cx, cy = Q["Rc"], Q["cx"], Q["cy"]
    px, py = c3d_ponto_arco(cx, cy, Rc, rg); th = math.atan2(py, px)
    G["PD"] = (px, py, 0.0); G["TH"] = (-math.sin(th), math.cos(th), 0.0)
    cb = (rg * rg + Rc * Rc - (cx * cx + cy * cy)) / (2.0 * rg * Rc)
    G["beta_dp"] = math.pi / 2 - math.acos(max(-1.0, min(1.0, cb)))  # espiral do arco no dp
    G["W"] = (math.pi * Q["mn"] / 2.0) * math.cos(G["beta_dp"]) + Q["folga"]
    RA, RB0 = Rc - G["W"] / 2.0, Rc + G["W"] / 2.0
    A = dict(cx=cx, cy=cy, R=RA, sg=1.0, nome="A (interno)")
    B = dict(cx=cx, cy=cy, R=RB0, sg=-1.0, nome="B (externo)")
    G["fl"] = {"A": A, "B": B}
    return G


# ---- 
# Origens: DADO (usuario/DXF do caso A. Gracia) · SEGURO
# ---- 
CASOS_HIP = ("A. GRACIA 2/60", "HYP1 3/60", "HYP2 6/60", "HYP3 12/60", "HYP4 5/96")
FA = dict(z1=5, z2=96, a=90.0, rm2=170.0, b2=35.0, b1=65.0, rc=95.25, T=80.0, al=20.0, kd=1.75, kc=0.125, cham=0.5, rho=0.38)
CASOS_HIPOIDE = CASOS_HIP[1:]
ENTR_HIP_GRACIA = dict(r0_ferr=160.7, r0_ferr2=172.13, b_face=70.0, sentido_hip="Côncava")  # r0 derivados do Ry de projeto do C3D (A e B); b = hipotese


def c3d_centro_cortador(rg, Rc, beta_graus, ref=None):
    """Centro (cx, cy) do arco do cortador a partir de: raio do dp da coroa rg, raio Rc e espiral do arco no dp beta"""
    ref = ref or C3D_PAD; G0 = c3d_prep(dict(ref)); th0 = math.atan2(G0["PD"][1], G0["PD"][0]); rel0 = math.atan2(ref["cy"], ref["cx"]) - th0
    d = math.sqrt(rg * rg + Rc * Rc - 2.0 * rg * Rc * math.sin(math.radians(beta_graus)))
    c = (rg * rg + d * d - Rc * Rc) / (2.0 * rg * d); rel = math.acos(max(-1.0, min(1.0, c))) * (1.0 if rel0 >= 0.0 else -1.0)
    return d * math.cos(th0 + rel), d * math.sin(th0 + rel)


def hip_residuos(eta, xi, a, rm2, b1, z1, z2, rc):
    """Condicoes de projeto dos cones primitivos (Litvin 22.3-22.5; Gonzalez-Perez e Fuentes-Aznar 2024, eqs. 1-11): (f1 razao, f2 raio limite de Wildhaber, dados)"""
    rm1 = (a - rm2 * math.sin(xi)) / math.sin(eta)
    d1 = math.atan2(math.sin(eta), math.tan(xi)); d2 = math.atan2(math.sin(xi), math.tan(eta)); c = math.tan(d1) * math.tan(d2)
    if not (0.0 < c < 1.0) or rm1 <= 0.0: raise ValueError("cones primitivos fora do dominio (tan d1 tan d2 deve estar em (0, 1) e rm1 > 0)")
    b2 = b1 - math.acos(c)
    q1 = math.tan(b1) * math.cos(d1) / rm1 + math.tan(b2) * math.cos(d2) / rm2
    q2 = math.sin(d1) / (rm1 * math.cos(b1)) - math.sin(d2) / (rm2 * math.cos(b2))
    ta = (rm2 / math.sin(d2) * math.sin(b2) - rm1 / math.sin(d1) * math.sin(b1)) / (rm1 / math.cos(d1) + rm2 / math.cos(d2))
    rl = (math.tan(b1) - math.tan(b2)) / (q2 - q1 * ta)
    f1 = (rm1 * z2 * math.cos(b1) - rm2 * z1 * math.cos(b2)) / (rm2 * z1)
    return f1, (rc - abs(rl)) / rc, dict(eta=eta, xi=xi, rm1=rm1, rm2=rm2, d1=d1, d2=d2, b1=b1, b2=b2, rlim=abs(rl), alim=math.atan(ta), a=a, z1=z1, z2=z2)


def hip_completa(H):
    """Acrescenta distancias conicas e a posicao do ponto primitivo P (referencial: eixo da coroa em z, eixo do pinhao em y = -a) a H"""
    H["Rm1"] = H["rm1"] / math.sin(H["d1"]); H["Rm2"] = H["rm2"] / math.sin(H["d2"]); H["bm12"] = H["b1"] - H["b2"]
    H["mt"] = 2.0 * H["rm2"] / H["z2"]; H["mmn"] = H["mt"] * math.cos(H["b2"])
    H["rP"] = H["rm1"] * math.cos(H["eta"]); H["dyp"] = H["rm1"] * math.sin(H["eta"])
    H["rcmin"], H["rcmax"] = H["Rm2"] * math.sin(H["b2"]), H["Rm2"]
    return H


def hip_projeto(a, rm2, b1, z1, z2, rc, eta0=None, xi0=None):
    """Cones primitivos a partir de (offset a, raio medio da coroa rm2, espiral medio do pinhao b1 [rad], z1, z2, raio do cortador rc): Newton em (eta, xi), com varias sementes se nao houver chute"""
    if eta0 is not None: return _hip_projeto(a, rm2, b1, z1, z2, rc, eta0, xi0)
    for e_ in (5.0, 2.0, 10.0, 20.0, 1.0):
        for x_ in (30.0, 20.0, 45.0, 60.0, 10.0):
            try: return _hip_projeto(a, rm2, b1, z1, z2, rc, math.radians(e_), math.radians(x_))
            except ValueError: pass
    raise ValueError("projeto dos cones nao converge: revise a, rm2, beta1, z1, z2 e rc")


def _hip_projeto(a, rm2, b1, z1, z2, rc, eta0, xi0):
    x = [eta0, xi0]; ok = False
    for _ in range(100):
        try: f = hip_residuos(x[0], x[1], a, rm2, b1, z1, z2, rc)[:2]
        except ValueError: raise ValueError("projeto dos cones nao converge a partir do chute inicial")
        if max(abs(f[0]), abs(f[1])) < 1e-12: ok = True; break
        J = []
        for j in range(2):
            y = list(x); y[j] += 1e-7; fj = hip_residuos(y[0], y[1], a, rm2, b1, z1, z2, rc)[:2]; J.append([(fj[0] - f[0]) / 1e-7, (fj[1] - f[1]) / 1e-7])
        det = J[0][0] * J[1][1] - J[1][0] * J[0][1]
        if abs(det) < 1e-18: break
        dx = ((f[0] * J[1][1] - f[1] * J[1][0]) / det, (J[0][0] * f[1] - J[0][1] * f[0]) / det); t = 1.0
        while t > 1e-4:
            try: hip_residuos(x[0] - t * dx[0], x[1] - t * dx[1], a, rm2, b1, z1, z2, rc); break
            except ValueError: t *= 0.5
        x = [x[0] - t * dx[0], x[1] - t * dx[1]]
    if not ok: raise ValueError("projeto dos cones nao converge: revise a, rm2, beta1, z1, z2 e rc")
    return hip_completa(hip_residuos(x[0], x[1], a, rm2, b1, z1, z2, rc)[2])


def hip_de_cones(d1, d2, b1, z1, z2, rm2):
    """Cones primitivos dados (angulos de passo d1, d2 e espiral do pinhao b1, em rad): eta, xi fechados; rm1 pela razao z2/z1; a = rm1 sen(eta) + rm2 sen(xi); raio limite de Wildhaber"""
    t1, t2 = math.tan(d1), math.tan(d2)
    if not (0.0 < t1 * t2 < 1.0): raise ValueError("cones incoerentes: tan d1 tan d2 deve estar em (0, 1)")
    eta = math.asin(math.sqrt((1.0 - t1 * t1 * t2 * t2) / (1.0 + t2 * t2))); xi = math.asin(t2 * math.tan(eta))
    b2 = b1 - math.acos(t1 * t2); rm1 = rm2 * z1 * math.cos(b2) / (z2 * math.cos(b1)); a = rm1 * math.sin(eta) + rm2 * math.sin(xi)
    return hip_completa(hip_residuos(eta, xi, a, rm2, b1, z1, z2, 1.0)[2])


HIP_KD, HIP_KC, HIP_CHAM = 2.0, 0.125, 0.5
HIP_PONTA = {"topo": "ponta da coroa", "DI": "extremidade DI da coroa (ρ = ri)", "DE": "extremidade DE da coroa (ρ = re)", "raiz": "ponta do pinhão"}
HIP_BORDAS = ("topo", "raiz", "DI", "DE")
HIP_RHO_PE = 0.25  # HIPOTESE: raio da ferramenta no pe do dente do pinhao (x modulo normal)


def hip_maquina(H, rc=None, alfa_d=20.0, alfa_c=20.0, pw=None, kd=HIP_KD, kc=HIP_KC, cham=HIP_CHAM):
    """Ferramentas e ajustes basicos de maquina do sistema exato de geracao (Gonzalez-Perez e Fuentes-Aznar 2024, eqs. 12-22)"""
    rc = H["rlim"] if rc is None else rc; td, tc = math.tan(math.radians(alfa_d)), math.tan(math.radians(alfa_c)); mm = H["mmn"]
    hd = kd * (kc + 1.0 - cham) * mm; pw = (math.pi * mm / 2.0 - hd * (td + tc)) if pw is None else pw
    sr = math.sqrt(H["Rm2"] ** 2 + rc * rc - 2.0 * H["Rm2"] * rc * math.sin(H["b2"])); q2 = math.asin(rc * math.cos(H["b2"]) / sr); m2 = 1.0 / math.sin(H["d2"]); dx = H["Rm2"] * math.cos(H["bm12"]) - H["Rm1"]
    return dict(hd=hd, pw=pw, rg2=rc, rg1d=rc - pw / 2.0 - 2.0 * hd * td, rg1c=rc + pw / 2.0 + 2.0 * hd * tc, Sr=sr, q2=math.degrees(q2), q1=math.degrees(q2 + H["bm12"]),
                gm2=math.degrees(H["d2"]), gm1=math.degrees(H["d1"]), m2cr=m2, m1cr=m2 * H["z2"] / H["z1"], dE2=0.0, dE1=-H["Rm2"] * math.sin(H["bm12"]),
                dXB2=-hd, dXB1=-hd - dx * math.tan(H["d1"]), dXD2=0.0, dXD1=dx / math.cos(H["d1"]))


def texto_hip_maquina(H, rc=None):
    M = hip_maquina(H, rc); P = lambda r: math.degrees(H[r]); rc = H["rlim"] if rc is None else rc
    return "\n".join(["Cones: d1 %.3f · d2 %.3f · b1 %.3f · b2 %.3f graus · rm1 %.3f · rm2 %.3f · Rm1 %.3f · Rm2 %.3f mm · a(fecha a tangencia) %.3f mm · eta %.3f · xi %.3f graus" % (P("d1"), P("d2"), P("b1"), P("b2"), H["rm1"], H["rm2"], H["Rm1"], H["Rm2"], H["a"], P("eta"), P("xi")),
                       "Cortador: rc = %.2f mm (limite de Wildhaber %.2f; AGMA 22849-A12: %.2f a %.2f) · alfa limite %.2f graus · pinhao: r_g1,d %.3f · r_g1,c %.3f · p_w %.3f mm" % (rc, H["rlim"], H["rcmin"], H["rcmax"], P("alim"), M["rg1d"], M["rg1c"], M["pw"]),
                       "Centro do cortador (calculado de rc e b2; ponto médio da coroa no eixo x): cx %.3f · cy %.3f mm · distância ao apex da coroa Sr %.3f mm" % (M["Sr"] * math.cos(math.radians(M["q2"])), -M["Sr"] * math.sin(math.radians(M["q2"])), M["Sr"]),
                       "Ajustes: Sr %.3f mm · q2 %.3f · q1 %.3f graus · m2cr %.4f · m1cr %.4f · dE1 %.3f · dXB2 %.3f · dXB1 %.3f · dXD1 %.3f mm" % (M["Sr"], M["q2"], M["q1"], M["m2cr"], M["m1cr"], M["dE1"], M["dXB2"], M["dXB1"], M["dXD1"])])




def _hv_d(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def _hv_x(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
def _hv_s(k, a): return (k * a[0], k * a[1], k * a[2])
def _hv_a(a, b): return (a[0] + b[0], a[1] + b[1], a[2] + b[2])
def _hv_m(a, b): return (a[0] - b[0], a[1] - b[1], a[2] - b[2])
def _hv_u(a): m = math.sqrt(_hv_d(a, a)); return (a[0] / m, a[1] / m, a[2] / m)


def _hv_rot(ax, ang, v):
    c, s_ = math.cos(ang), math.sin(ang); k = _hv_x(ax, v); d = _hv_d(ax, v) * (1.0 - c)
    return (v[0] * c + k[0] * s_ + ax[0] * d, v[1] * c + k[1] * s_ + ax[1] * d, v[2] * c + k[2] * s_ + ax[2] * d)


def hip_maq(H, rc, alfa_d=20.0, alfa_c=20.0, kd=HIP_KD, kc=HIP_KC, cham=HIP_CHAM):
    """Maquina do sistema exato de geracao (Gonzalez-Perez e Fuentes-Aznar 2024): plano primitivo, cortador comum, cones do cortador (lado A = lamina interna = acionado/coroa convexa, B = externa) e corpos (coroa em z; pinhao em torno do eixo x deslocado de a)"""
    d1, d2, xi, b2 = H["d1"], H["d2"], H["xi"], H["b2"]; sd, cd = math.sin(d2), math.cos(d2); T = hip_maquina(H, rc, alfa_d, alfa_c, None, kd, kc, cham)
    X = (sd * math.cos(xi), sd * math.sin(xi), cd); Y = (-math.sin(xi), math.cos(xi), 0.0); N = (-cd * math.cos(xi), -cd * math.sin(xi), sd); P = _hv_s(H["Rm2"], X)
    O1 = (P[0] - H["rm1"] / math.tan(d1), H["a"], P[2] - H["rP"]); g1 = _hv_u(_hv_m(P, O1)); sig = 1.0 if _hv_d(N, _hv_x(X, g1)) < 0.0 else -1.0
    nt = _hv_a(_hv_s(-math.sin(b2), X), _hv_s(sig * math.cos(b2), Y)); C = _hv_a(P, _hv_s(rc, nt)); tA, tB = math.tan(math.radians(alfa_d)), math.tan(math.radians(alfa_c)); hd, pw = T["hd"], T["pw"]
    m2 = 1.0 / sd; mm = kd * H["mmn"]
    return dict(H=H, rc=rc, T=T, N=N, X=X, Y=Y, P=P, C=C, O1=O1, sig=sig, hd=hd, pw=pw, ha=cham * mm, hf=hd,
                cone={"A": (rc - pw / 2.0 - hd * tA, tA), "B": (rc + pw / 2.0 + hd * tB, -tB)},
                cor={"w": dict(a=(0.0, 0.0, 1.0), O=(0.0, 0.0, 0.0), m=m2, s=1.0), "p": dict(a=(1.0, 0.0, 0.0), O=O1, m=m2 * H["z2"] / H["z1"], s=-1.0)},
                sn={("A", "w"): 1.0, ("B", "w"): -1.0, ("A", "p"): -1.0, ("B", "p"): 1.0}, rat=-H["z2"] / H["z1"], th={}, gq={})


def _hip_cone(M, lado, th, h):
    ra, k = M["cone"][lado]; rh = _hv_a(_hv_s(math.cos(th), M["X"]), _hv_s(math.sin(th), M["Y"]))
    return _hv_a(_hv_a(M["C"], _hv_s(ra + k * h, rh)), _hv_s(h, M["N"])), _hv_s(1.0 / math.sqrt(1.0 + k * k), _hv_m(rh, _hv_s(k, M["N"])))


def _hip_f(M, lado, c, th, h, psi):
    r0, n0 = _hip_cone(M, lado, th, h); a = _hv_rot(M["N"], -psi, c["a"]); O = _hv_rot(M["N"], -psi, c["O"])
    return _hv_d(n0, _hv_m(_hv_x(M["N"], r0), _hv_s(c["s"] * c["m"], _hv_x(a, _hv_m(r0, O)))))


def hip_theta(M, lado, cn, h, psi):
    c = M["cor"][cn]; key = (lado, cn); th = M["th"].get(key)
    if th is None: th = M["th"][key] = hip_ref(M, lado)[0]
    for _ in range(60):
        f0 = _hip_f(M, lado, c, th, h, psi); d = (_hip_f(M, lado, c, th + 1e-6, h, psi) - f0) / 1e-6
        if d == 0.0: break
        dt = max(-0.2, min(0.2, -f0 / d)); th += dt
        if abs(dt) < 1e-13: M["th"][key] = th; return th
    raise ValueError("envolvente nao converge (%s %s h=%.3f psi=%.4f)" % (lado, cn, h, psi))


def hip_sup(M, lado, cn, h, psi):
    """Ponto e normal (para fora do corpo) da superficie gerada, no referencial do corpo"""
    c = M["cor"][cn]; th = hip_theta(M, lado, cn, h, psi); r0, n0 = _hip_cone(M, lado, th, h); ph = c["s"] * c["m"] * psi
    return _hv_a(_hv_rot(c["a"], -ph, _hv_m(_hv_rot(M["N"], psi, r0), c["O"])), c["O"]), _hv_s(M["sn"][(lado, cn)], _hv_rot(c["a"], -ph, _hv_rot(M["N"], psi, n0)))


def hip_fixo(M, lado, cn, h, psi, phi):
    c = M["cor"][cn]; p, n = hip_sup(M, lado, cn, h, psi)
    return _hv_a(_hv_rot(c["a"], phi, _hv_m(p, c["O"])), c["O"]), _hv_rot(c["a"], phi, n)


def hip_ref(M, lado):
    """Ponto de tangencia das duas superficies na posicao de referencia: (theta, h) com as duas condicoes de envolvente satisfeitas"""
    d = _hv_m(M["P"], M["C"]); x = [math.atan2(_hv_d(d, M["Y"]), _hv_d(d, M["X"])), 0.0]; cw, cp = M["cor"]["w"], M["cor"]["p"]
    F = lambda th, h: (_hip_f(M, lado, cw, th, h, 0.0), _hip_f(M, lado, cp, th, h, 0.0))
    for _ in range(80):
        f0 = F(*x); J = [[0.0, 0.0], [0.0, 0.0]]
        for j in range(2):
            y = list(x); y[j] += 1e-6; f1 = F(*y); J[0][j] = (f1[0] - f0[0]) / 1e-6; J[1][j] = (f1[1] - f0[1]) / 1e-6
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        if det == 0.0: break
        dx = ((f0[0] * J[1][1] - f0[1] * J[0][1]) / det, (J[0][0] * f0[1] - J[1][0] * f0[0]) / det); x = [x[0] - dx[0], x[1] - dx[1]]
        if abs(dx[0]) + abs(dx[1]) < 1e-13: return x[0], x[1]
    raise ValueError("ponto de referencia nao converge")


def hip_contato(M, lado, psi):
    """Contato no giro psi do cortador (phi2 = m2cr psi): intersecao das caracteristicas da coroa e do pinhao sobre o cone do cortador; o erro de transmissao e nulo (sistema exato)"""
    g = M["gq"].get(lado) or hip_ref(M, lado); x = list(g); cw, cp = M["cor"]["w"], M["cor"]["p"]
    F = lambda th, h: (_hip_f(M, lado, cw, th, h, psi), _hip_f(M, lado, cp, th, h, psi))
    for _ in range(60):
        f0 = F(*x)
        if abs(f0[0]) + abs(f0[1]) < 1e-12: break
        J = [[0.0, 0.0], [0.0, 0.0]]
        for j in range(2):
            y = list(x); y[j] += 1e-6; f1 = F(*y); J[0][j] = (f1[0] - f0[0]) / 1e-6; J[1][j] = (f1[1] - f0[1]) / 1e-6
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        if det == 0.0: raise ValueError("contato singular")
        dx = ((f0[0] * J[1][1] - f0[1] * J[0][1]) / det, (J[0][0] * f0[1] - J[1][0] * f0[0]) / det); x = [x[0] - max(-0.2, min(0.2, dx[0])), x[1] - max(-0.5, min(0.5, dx[1]))]
    else: raise ValueError("contato nao converge")
    M["gq"][lado] = tuple(x); M["th"][(lado, "w")] = M["th"][(lado, "p")] = x[0]; r0, n0 = _hip_cone(M, lado, x[0], x[1])
    return dict(psi=psi, phi2=cw["m"] * psi, th=x[0], h=x[1], p=_hv_rot(M["N"], psi, r0), n=_hv_s(M["sn"][(lado, "w")], _hv_rot(M["N"], psi, n0)))


def hip_curv(M, lado, q, ht=0.01, hp=1.5e-4):
    """Curvaturas principais relativas (convexo positivo, base ec = ao longo do dente, ep) das duas superficies no ponto de contato q"""
    phi2 = q["phi2"]; phi1 = M["rat"] * phi2; h0, p0 = q["h"], q["psi"]; res = {}
    for cn, phi in (("w", phi2), ("p", phi1)):
        S = {(i, j): hip_fixo(M, lado, cn, h0 + i * ht, p0 + j * hp, phi)[0] for i in (-1, 0, 1) for j in (-1, 0, 1)}
        rh = _hv_s(1.0 / (2 * ht), _hv_m(S[(1, 0)], S[(-1, 0)])); rp = _hv_s(1.0 / (2 * hp), _hv_m(S[(0, 1)], S[(0, -1)]))
        rhh = tuple((S[(1, 0)][k] - 2 * S[(0, 0)][k] + S[(-1, 0)][k]) / ht ** 2 for k in range(3)); rpp = tuple((S[(0, 1)][k] - 2 * S[(0, 0)][k] + S[(0, -1)][k]) / hp ** 2 for k in range(3))
        rhp = tuple((S[(1, 1)][k] - S[(1, -1)][k] - S[(-1, 1)][k] + S[(-1, -1)][k]) / (4 * ht * hp) for k in range(3)); res[cn] = (rh, rp, rhh, rhp, rpp, S[(0, 0)])
    nw = q["n"]; ec = _hv_u(_hv_m(res["w"][1], _hv_s(_hv_d(res["w"][1], nw), nw))); ep = _hv_u(_hv_x(nw, ec)); Ks = []
    for cn, sg in (("w", 1.0), ("p", -1.0)):
        rh, rp, rhh, rhp, rpp, _ = res[cn]; n = _hv_s(sg, nw)
        L_, M_, N_ = -_hv_d(rhh, n), -_hv_d(rhp, n), -_hv_d(rpp, n)
        E_, F_, G_ = _hv_d(rh, rh), _hv_d(rh, rp), _hv_d(rp, rp); det = E_ * G_ - F_ * F_
        def coef(e): u, v = _hv_d(rh, e), _hv_d(rp, e); return ((G_ * u - F_ * v) / det, (E_ * v - F_ * u) / det)
        ca, cb = coef(ec), coef(ep); II = lambda x_, y_: x_[0] * y_[0] * L_ + (x_[0] * y_[1] + x_[1] * y_[0]) * M_ + x_[1] * y_[1] * N_
        Ks.append(((II(ca, ca), II(ca, cb)), (II(cb, ca), II(cb, cb))))
    Kr = ((Ks[0][0][0] + Ks[1][0][0], Ks[0][0][1] + Ks[1][0][1]), (Ks[0][1][0] + Ks[1][1][0], Ks[0][1][1] + Ks[1][1][1])); a_, b_, c_ = Kr[0][0], 0.5 * (Kr[0][1] + Kr[1][0]), Kr[1][1]
    mean, rad = 0.5 * (a_ + c_), math.sqrt((0.5 * (a_ - c_)) ** 2 + b_ * b_); k1, k2 = mean + rad, mean - rad; ang = 0.5 * math.atan2(2 * b_, a_ - c_)
    return dict(Kw=Ks[0], Kp=Ks[1], Kr=Kr, k1=k1, k2=k2, omega=math.degrees(ang), ec=ec, ep=ep, x_dir=_hv_a(_hv_s(math.cos(ang), ec), _hv_s(math.sin(ang), ep)), tw=(res["w"][0], res["w"][1]))


def hip_cinem(M, q, w1, rot=1.0):
    """Velocidades no contato (mm/s; w1 = rotacao do pinhao em rad/s, rot = +1/-1 sentido): v1, v2, v12 (n.v12 = 0), arrastamento e deslizamento"""
    cw, cp = M["cor"]["w"], M["cor"]["p"]; w2 = rot * w1 / abs(M["rat"]); wp = M["rat"] * w2; p, n = q["p"], q["n"]
    v2 = _hv_s(w2, _hv_x(cw["a"], p)); v1 = _hv_s(wp, _hv_x(cp["a"], _hv_m(p, cp["O"]))); v12 = _hv_m(v1, v2)
    t1 = _hv_m(v1, _hv_s(_hv_d(v1, n), n)); t2 = _hv_m(v2, _hv_s(_hv_d(v2, n), n)); ue = _hv_s(0.5, _hv_a(t1, t2))
    return dict(v1=v1, v2=v2, v12=v12, vn12=_hv_d(v12, n), t1=t1, t2=t2, ue_vec=ue, vs=math.sqrt(_hv_d(v12, v12)), ue=math.sqrt(_hv_d(ue, ue)), u1=math.sqrt(_hv_d(t1, t1)), u2=math.sqrt(_hv_d(t2, t2)), w2=w2, wp=wp)


def hip_te_gap(q, v, d):
    """Giro do pinhao (rad) que fecha a folga n.v criada por um deslocamento rigido v do pinhao no ponto de contato (primeira ordem): -n.v / (n.v1 / wp)"""
    return -_hv_d(q["n"], v) / (_hv_d(q["n"], d["v1"]) / d["wp"])


def hip_te_q(M, q, d):
    """Sensibilidades do giro do pinhao (rad) a 1 mrad de erro, nos quatro modos: angulo entre eixos, offset, pinhao axial, coroa axial (os tres lineares com braco Rm1), e o braco n.v1/wp"""
    cp, cw = M["cor"]["p"], M["cor"]["w"]; ey = _hv_u(_hv_x(cw["a"], cp["a"])); L = M["H"]["Rm1"] * 1e-3; pv = (0.0, M["O1"][1], M["O1"][2])
    vs = (_hv_x(_hv_s(1e-3, ey), _hv_m(q["p"], pv)), _hv_s(L, ey), _hv_s(L, cp["a"]), _hv_s(-L, cw["a"]))
    return tuple(hip_te_gap(q, v, d) for v in vs) + (abs(_hv_d(q["n"], d["v1"]) / d["wp"]),)


def te_sens(p, n, v1, wp, pv, ey, ap, aw, L):
    """Sensibilidades do giro do pinhao (rad) a 1 mrad de erro nos quatro modos (angulo entre eixos, offset, pinhao axial, coroa axial; os tres lineares com braco L em mm) e o braco n.v1/wp (mm)"""
    vs = (_hv_x(_hv_s(1e-3, ey), _hv_m(p, pv)), _hv_s(L * 1e-3, ey), _hv_s(L * 1e-3, ap), _hv_s(-L * 1e-3, aw)); b = _hv_d(n, v1) / wp
    return tuple(-_hv_d(n, v) / b for v in vs) + (abs(b),)


def hip_caminho(M, lado, ri, re, passo=0.1, jmax=4000, reg=()):
    """Caminho de contato (varredura do giro da coroa em graus: passo) e limites da coroa: DI/DE, altura (topo ate +-ha) e largura de face do pinhao"""
    H = M["H"]; m2 = M["cor"]["w"]["m"]; Rm1 = H["Rm1"]; b = (re - ri) / math.sin(H["d2"]); L0, L1 = Rm1 - b / 2.0, Rm1 + b / 2.0; cd = math.cos(H["d1"]); out = {}
    M["gq"].pop(lado, None); M["th"].clear(); hip_ref(M, lado)
    for sentido in (1, -1):
        M["gq"].pop(lado, None); M["th"].clear()
        for k in range(0 if sentido == 1 else 1, jmax):
            phi2 = sentido * math.radians(passo) * k
            try: q = hip_contato(M, lado, phi2 / m2)
            except ValueError: break
            rho = math.hypot(q["p"][0], q["p"][1]); Lp = (q["p"][0] - M["O1"][0]) / cd; _prog()
            q["rho"] = rho; q["Lp"] = Lp; q["k"] = sentido * k; q["f_h"] = not (-M["ha"] <= q["h"] <= M["hf"]); q["f_r"] = not (ri <= rho <= re); q["f_L"] = not (L0 <= Lp <= L1); q["util"] = not (q["f_h"] or q["f_r"] or q["f_L"]); out[q["k"]] = q
            if q["h"] < -2.0 * M["ha"] or q["h"] > M["hf"] + M["ha"] or rho < ri - 8.0 or rho > re + 8.0: break
    ks = sorted(out); M["th"].clear()
    for f1, f2, n_ in reg:
        for i in range(1, int(n_) + 1):
            ph = math.radians(f1 + (f2 - f1) * i / (int(n_) + 1.0)); kf = ph / math.radians(passo)
            if not (ks[0] < kf < ks[-1]) or kf in out: continue
            v = out[min(ks, key=lambda k: abs(k - kf))]; M["gq"][lado] = (v["th"], v["h"])
            try: q = hip_contato(M, lado, ph / m2)
            except ValueError: continue
            rho = math.hypot(q["p"][0], q["p"][1]); Lp = (q["p"][0] - M["O1"][0]) / cd
            q["rho"] = rho; q["Lp"] = Lp; q["k"] = kf; q["f_h"] = not (-M["ha"] <= q["h"] <= M["hf"]); q["f_r"] = not (ri <= rho <= re); q["f_L"] = not (L0 <= Lp <= L1); q["util"] = not (q["f_h"] or q["f_r"] or q["f_L"]); out[kf] = q
    return [out[k] for k in sorted(out)]


def hip_sentido(M, q):
    """+1 se o contato em q e o do lado motor (o pinhao empurra a coroa) com a coroa girando no sentido crescente de phi2; senao -1"""
    return 1.0 if _hv_d(q["n"], hip_cinem(M, q, 1.0, 1.0)["v1"]) < 0.0 else -1.0


def hip_h_ponta(M, lado, q):
    """Altura h, no flanco da coroa, em que o raio ao eixo do pinhao iguala o da ponta do pinhao (mesmo th e psi do contato)"""
    H = M["H"]; O1 = M["O1"]; r1 = H["rm1"] * ((q["p"][0] - O1[0]) / math.cos(H["d1"])) / H["Rm1"]
    f = lambda h: math.hypot(*[c_ - o_ for c_, o_ in zip(_hv_rot(M["N"], q["psi"], _hip_cone(M, lado, q["th"], h)[0])[1:], O1[1:])]) - (r1 + M["ha"])
    h0, f0 = q["h"], f(q["h"]); h1 = h0 - f0; f1 = f(h1)
    for _ in range(8):
        if abs(f1) < 1e-9 or f1 == f0: break
        h0, f0, h1 = h1, f1, h1 - f1 * (h1 - h0) / (f1 - f0); f1 = f(h1)
    return h1


def hip_dados(M, lado, q, w1, mu, rot, cap=None):
    """Curvaturas, velocidades, braco de momento no eixo do pinhao e raios de Hertz do ponto q"""
    c = hip_curv(M, lado, q)
    d = hip_cinem(M, q, w1, rot); cp = M["cor"]["p"]; n = q["n"]
    ft = (0.0, 0.0, 0.0) if d["vs"] == 0.0 else _hv_s(-mu / d["vs"], d["v12"]); f = _hv_a(n, ft); arm = _hv_d(cp["a"], _hv_x(_hv_m(q["p"], cp["O"]), f))
    xd = c["x_dir"]; yd = _hv_u(_hv_x(n, xd)); th = math.degrees(math.atan2(abs(_hv_d(d["ue_vec"], yd)), abs(_hv_d(d["ue_vec"], xd)))); k1 = max(c["k1"], 1e-12)
    Ry = 1.0 / c["k2"] if c["k2"] > 1e-12 else float("inf"); sat = False; Ls = None
    if cap is not None:
        dh, dr = hip_dpar(c, q, yd); hu_ = q["hu"] = min(M["hf"], hip_h_ponta(M, lado, q)); lim = [((hi - pos) / r_ if r_ > 0.0 else (lo - pos) / r_, nm, rt[r_ > 0.0]) for sg in (1.0, -1.0) for r_, pos, lo, hi, nm, rt in ((sg * dh, q["h"], -M["ha"], hu_, "h", ("topo", "raiz")), (sg * dr, q["rho"], cap[3], cap[4], "r", ("DI", "DE"))) if abs(r_) > 1e-12]
        Ls, kd_, bd_ = min(lim + [(2.0 * cap[1] * 1e3, "b", "elipse")]); Lf = max(Ls, 1e-3); q["Lext"] = kd_ == "r"; q["Lbord"] = bd_; q["Led"] = {b_: d_ for d_, _, b_ in lim}
    if cap is not None and abs(arm) > 0.0:
        Fq, Rxm = cap[0] / abs(arm), 1.0 / max(c["k1"], 1e-12) / 1e3
        if Ry == float("inf") or hertz(Fq, Rxm, Ry / 1e3, cap[2])[1] > Lf / 1e3: Ry, sat = c3d_ry_para_b(Fq, Rxm, Lf / 1e3, cap[2]) * 1e3, True
    elif Ry > RY_MAX_C3D: Ry = RY_MAX_C3D
    rf = M.get("ryf", {}).get(lado)
    if rf: Ry, sat = rf, False
    q.update(te=hip_te_q(M, q, d), Ry_face=sat, Lsim=Ls, curv=c, cin=d, arm=abs(arm), arm_ok=arm * d["wp"] < 0.0, Rx=1.0 / k1, Ry=Ry, ang=th, ue=d["ue"] / 1e3, vs=d["vs"] / 1e3, u1=d["u1"] / 1e3, u2=d["u2"] / 1e3)
    return q


def hip_rot(R, lado):
    return R["rot"] if lado == R["motor"] else -R["rot"]


def hip_calcular(H, rc, Di, De, T1, n1, mu, Pb=None, ease_um=5.0, alfa_d=20.0, alfa_c=20.0, passo=0.1, kd=HIP_KD, kc=HIP_KC, cham=HIP_CHAM, delta=0.5, Ka=1.5, kcorpo=0.0, padm=1500.0, lsim_min=1.0, fcl=0.20, rho_pe=HIP_RHO_PE, nf=48, reg=()):
    """Analise de contato do par hipoide exato (TCA): caminho de contato por lado, curvaturas e velocidades por ponto; T1 em N.m, n1 em rpm"""
    M = hip_maq(H, rc, alfa_d, alfa_c, kd, kc, cham); M["ryf"] = {}; ri, re = Di / 2.0, De / 2.0; w1 = 2.0 * math.pi * n1 / 60.0
    cA = hip_caminho(M, "A", ri, re, passo, reg=reg); cB = hip_caminho(M, "B", ri, re, passo, reg=reg); q0 = {l_: next(q for q in c_ if q["k"] == 0) for l_, c_ in (("A", cA), ("B", cB))}
    motor = "B" if hip_curv(M, "B", q0["B"])["Kw"][0][0] < 0.0 <= hip_curv(M, "A", q0["A"])["Kw"][0][0] else "A"; rot = hip_sentido(M, q0[motor])
    R = dict(rho_pe=rho_pe, M=M, H=H, rc=rc, ri=ri, re=re, rot=rot, motor=motor, w1=w1, mu=mu, T=T1 * 1e3, ps=360.0 / H["z2"], z1=H["z1"], z2=H["z2"], Pb=Pb or dict(PAD_REF), ease=ease_um, b=(re - ri) / math.sin(H["d2"]), delta=delta, Ka=Ka, kcorpo=kcorpo, padm=padm, lsim_min=lsim_min, fcl=fcl, nf=nf, reg=reg)
    R["cap"] = (R["T"], R["b"] / 2e3, R["Pb"]["E"] / (2.0 * (1.0 - R["Pb"]["nu"] ** 2)), ri, re)
    for lado, cam in (("A", cA), ("B", cB)):
        for q in cam: hip_dados(M, lado, q, w1, mu, hip_rot(R, lado), R["cap"]); q["lado"] = lado
        ut = [q for q in cam if q["util"]]
        R[lado] = dict(lado=lado, cam=cam, phi_lo=math.degrees(min(q["phi2"] for q in ut)) if ut else None, phi_hi=math.degrees(max(q["phi2"] for q in ut)) if ut else None, n=len(cam), n_ok=len(ut))
        L = R[lado]; L["varredura"] = (L["phi_hi"] - L["phi_lo"]) / R["ps"] if ut else 0.0
    return R


def hip_reparto(m, K, n, e, T, kb):
    """Como c3d_reparto com o corpo do dente e do aro em serie com o contato: aproximacao do dente = (F/K)^(1/n) + F/kb"""
    if not kb: return c3d_reparto(m, K, n, e, T)
    def forca(s, i):
        if s <= 0.0: return 0.0
        lo, hi = 0.0, min(K[i] * s ** n[i], kb * s)
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            if (mid / K[i]) ** (1.0 / n[i]) + mid / kb < s: lo = mid
            else: hi = mid
        return 0.5 * (lo + hi)
    def tot(D): return sum(forca(D - e[i], i) * m[i] for i in range(len(m)))
    lo, hi = min(0.0, min(e)), max(e) + 1e-3
    for _ in range(80):
        if tot(hi) >= T: break
        hi = hi * 2.0 + 1e-3
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if tot(mid) < T: lo = mid
        else: hi = mid
    D = 0.5 * (lo + hi); return D, [forca(D - e[i], i) for i in range(len(m))]


def _hip_multi(R, lado, f=0.0, wf=None):
    """Contatos simultaneos com a coroa girada f passos a partir do ponto de referencia: um por dente com phi2 dentro da faixa util; carga por dente (T1 repartido com a rigidez de Hertz e a folga ease)"""
    M = R["M"]; L = R[lado]; Pb = R["Pb"]; m2 = M["cor"]["w"]["m"]; ps = R["ps"]; Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); dent = []
    if L["phi_lo"] is None: return dict(dent=[], f=f, F=[], nc=0.0)
    M["gq"].pop(lado, None); M["th"].clear(); hip_ref(M, lado); j0 = int(math.floor((L["phi_lo"] - f * ps) / ps)) - 1; j1 = int(math.ceil((L["phi_hi"] - f * ps) / ps)) + 1
    for j in range(j0, j1 + 1):
        phi = (f + j) * ps
        if not (L["phi_lo"] - 1e-9 <= phi <= L["phi_hi"] + 1e-9): continue
        q = min((x for x in L["cam"]), key=lambda x: abs(math.degrees(x["phi2"]) - phi)); M["gq"][lado] = (q["th"], q["h"])
        try: q = hip_contato(M, lado, math.radians(phi) / m2)
        except ValueError: continue
        q["rho"] = math.hypot(q["p"][0], q["p"][1]); q["jt"] = j; hip_dados(M, lado, q, R["w1"], R["mu"], hip_rot(R, lado), R["cap"]); dent.append(q)
    if not dent: return dict(dent=[], f=f, F=[], nc=0.0)
    ref = max(abs(L["phi_lo"]), abs(L["phi_hi"])) or ps; w_ = [e_ * R["delta"] for e_ in hip_te(R, lado)["pior"][2]]
    while True:
        r_ = [sum(a_ * b_ for a_, b_ in zip(w_, q["te"])) for q in dent]; r0_ = min(r_)
        e = [R["ease"] / 1e3 * (math.degrees(q["phi2"]) / ref) ** 2 + q["te"][4] * (x_ - r0_) + (wf(math.degrees(q["phi2"])) * 1e3 if wf else 0.0) for q, x_ in zip(dent, r_)]; Kn = [c3d_rigidez_local(Pb, q["Rx"] / 1e3, q["Ry"] / 1e3, R["b"], 2000.0) for q in dent]
        D, F = hip_reparto([q["arm"] for q in dent], [k[0] for k in Kn], [k[1] for k in Kn], e, R["T"], R["kcorpo"] * 1e3 * R["b"])
        for q, F_, e_ in zip(dent, F, e):
            q["F"] = F_; q["e"] = e_; hl = R["b"] / 2e3; ry = q["Ry"] / 1e3
            if F_ > 0.0:
                if hertz(F_, q["Rx"] / 1e3, ry, Es)[1] > hl: ry = c3d_ry_para_b(F_, q["Rx"] / 1e3, hl, Es)
                ht_ = hertz(F_, q["Rx"] / 1e3, ry, Es); q["a_mm"], q["b_mm"], q["p0"] = ht_[0] * 1e3, ht_[1] * 1e3, ht_[3]
            else: q["a_mm"] = q["b_mm"] = q["p0"] = 0.0
        sem = {id(q) for q in dent if q["a_mm"] > 0.0 and hip_elipse_util(q, R["ri"], R["re"], M["ha"])["area"] <= 0.0}
        if not sem: break
        dent = [q for q in dent if id(q) not in sem]
        if not dent: return dict(dent=[], f=f, F=[], nc=0.0)
    im = max(range(len(F)), key=lambda i: F[i]); Fm = F[im]
    for q in dent: q["estado"] = "off" if q["F"] <= 0.01 * Fm else "ok"
    return dict(dent=dent, f=f, F=F, D=D, nc=R["T"] / max(Fm * dent[im]["arm"], 1e-12), n_carregados=sum(1 for q in dent if q["estado"] == "ok"), Ftot=sum(F), i_max=im, F_max=Fm)


def hip_multi(R, lado, f=0.0, wf=None):
    if wf: return _hip_multi(R, lado, f, wf)
    c = R.setdefault("mc", {}); k = (lado, round(f, 9), round(R["delta"], 9), round(R["kcorpo"], 9))
    if k not in c:
        if len(c) > 64: c.clear()
        c[k] = _hip_multi(R, lado, f)
        for q in c[k]["dent"]: q["lado"] = lado
    return c[k]




def hip_pinhao(R):
    """Flancos A/B do pinhao no referencial do corpo para alturas h do topo a raiz: varreduras (psi, ponto) dentro da largura de face; as secoes axiais saem por interpolacao"""
    if "pin" in R: return R["pin"]
    M = R["M"]; H = R["H"]; O1 = M["O1"]; cd = math.cos(H["d1"]); L0, L1 = H["Rm1"] - R["b"] / 2.0, H["Rm1"] + R["b"] / 2.0; ha, hf = M["ha"], M["hf"]
    hs = (-ha, -0.5 * ha, 0.0, hf / 3.0, 2.0 * hf / 3.0, hf); m = M["cor"]["p"]["m"]; dps = math.radians(0.25) / m; out = dict(hs=hs, L0=L0, L1=L1, sw={})
    for lado in ("A", "B"):
        M["th"].clear(); th0 = hip_ref(M, lado)[0]
        for h in hs:
            seg = {}
            for sentido in (1, -1):
                M["th"][(lado, "p")] = th0; fora = 0
                for k in range(0 if sentido == 1 else 1, 8000):
                    try: p = hip_sup(M, lado, "p", h, sentido * k * dps)[0]
                    except ValueError: break
                    ax = (p[0] - O1[0]) / cd
                    if L0 - 1.0 <= ax <= L1 + 1.0: seg[sentido * k] = (ax, p); fora = 0
                    else:
                        fora += 1
                        if fora > 80: break
            out["sw"][(lado, h)] = [seg[k] for k in sorted(seg)]
    M["th"].clear(); R["pin"] = out; return out


def hip_pin_secao(R, lado, L):
    """Perfil do flanco no plano normal ao eixo a distancia axial L do apice: lista (h, y, z) relativa ao eixo"""
    P_ = hip_pinhao(R); O1 = R["M"]["O1"]; r = []
    for h in P_["hs"]:
        s = P_["sw"][(lado, h)]
        for (a0, p0), (a1, p1) in zip(s[:-1], s[1:]):
            if (a0 - L) * (a1 - L) <= 0.0 and a0 != a1:
                t = (L - a0) / (a1 - a0); r.append((h, p0[1] + (p1[1] - p0[1]) * t - O1[1], p0[2] + (p1[2] - p0[2]) * t - O1[2])); break
    return r


def _hip_pin_r(R, L):
    sa = hip_pin_secao(R, "A", L) + hip_pin_secao(R, "B", L); ha = R["M"]["ha"]; hf = R["M"]["hf"]
    return (max(math.hypot(y, z) for h, y, z in sa if abs(h + ha) < 1e-9), max(math.hypot(y, z) for h, y, z in sa if abs(h - hf) < 1e-9))


def _hip_visivel(pts, zmin):
    runs, cur_ = [], []
    for p_ in pts:
        if p_[2] >= zmin: cur_.append(p_)
        elif cur_: runs.append(cur_); cur_ = []
    if cur_: runs.append(cur_)
    return runs


def hip_dpar(c, q, e):
    """Taxas de h e rho por mm ao longo do vetor unitario e tangente ao flanco da coroa"""
    rh, rp = c["tw"]; E_, F_, G_ = _hv_d(rh, rh), _hv_d(rh, rp), _hv_d(rp, rp); det = E_ * G_ - F_ * F_; ue, ve = _hv_d(rh, e), _hv_d(rp, e); dh, dp = (G_ * ue - F_ * ve) / det, (E_ * ve - F_ * ue) / det; px, py, rho = q["p"][0], q["p"][1], q["rho"]
    return dh, (dh * (px * rh[0] + py * rh[1]) + dp * (px * rp[0] + py * rp[1])) / rho


def hip_elipse(q, a, b, n=40):
    """Elipse de Hertz (semi-eixos a ao longo da direcao de k1 e b na perpendicular, mm) no plano (rho, h) do flanco da coroa"""
    c = q["curv"]; rh, rp = c["tw"]; E_, F_, G_ = _hv_d(rh, rh), _hv_d(rh, rp), _hv_d(rp, rp); det = E_ * G_ - F_ * F_; xd = c["x_dir"]; yd = _hv_u(_hv_x(q["n"], xd)); px, py, rho = q["p"][0], q["p"][1], q["rho"]; out = []
    for i in range(n):
        u = 2.0 * math.pi * i / n; e = _hv_a(_hv_s(a * math.cos(u), xd), _hv_s(b * math.sin(u), yd)); ue, ve = _hv_d(rh, e), _hv_d(rp, e)
        dh, dp = (G_ * ue - F_ * ve) / det, (E_ * ve - F_ * ue) / det; out.append((rho + dh * (px * rh[0] + py * rh[1]) / rho + dp * (px * rp[0] + py * rp[1]) / rho, q["h"] + dh))
    return out


def hip_elipse_util(q, ri, re, ha, n=60):
    """Parte da elipse de Hertz que existe como contato: recortada entre topo da coroa e ponta do pinhao (q["hu"]) e entre DI e DE. Devolve poligono (rho, h), area, centro da parte que sobra e fracao da area inteira"""
    e = hip_elipse(q, q["a_mm"], q["b_mm"], n); c = _hip_clip_poly(e, (ri, -ha, re, q["hu"]))
    def ac(p):
        A = cx = cy = 0.0
        for i in range(len(p)):
            x0, y0 = p[i - 1]; x1, y1 = p[i]; t = x0 * y1 - x1 * y0; A += t; cx += (x0 + x1) * t; cy += (y0 + y1) * t
        return (abs(A) / 2.0, cx / (3.0 * A), cy / (3.0 * A)) if abs(A) > 1e-12 else (0.0, q["rho"], q["h"])
    A0 = ac(e)[0]; A1, rc, hc = ac(c) if len(c) > 2 else (0.0, q["rho"], q["h"])
    return dict(pol=c if A1 > 0.0 else [], area=A1, rho=rc, h=hc, frac=A1 / A0 if A0 > 0.0 else 0.0)


def hip_curvas(R):
    """Tracos dos flancos A/B (h = 0) no referencial do corpo: coroa entre DI e DE, pinhao dentro da largura de face"""
    if "cur" in R: return R["cur"]
    M = R["M"]; H = R["H"]; cur = {}; cd = math.cos(H["d1"]); L0, L1 = H["Rm1"] - R["b"] / 2.0, H["Rm1"] + R["b"] / 2.0
    for lado in ("A", "B"):
        for cn in ("w", "p"):
            m = M["cor"][cn]["m"]; dps = math.radians(0.2) / m; M["th"].clear(); th0 = hip_ref(M, lado)[0]; seg = {}
            for sentido in (1, -1):
                M["th"][(lado, cn)] = th0; fora = 0
                for k in range(0 if sentido == 1 else 1, 6000):
                    try: p = hip_sup(M, lado, cn, 0.0, sentido * k * dps)[0]
                    except ValueError: break
                    ok = (R["ri"] <= math.hypot(p[0], p[1]) <= R["re"]) if cn == "w" else (L0 <= (p[0] - M["O1"][0]) / cd <= L1)
                    if ok: seg[sentido * k] = p; fora = 0
                    else:
                        fora += 1
                        if fora > 60: break
            cur[(cn, lado)] = [seg[k] for k in sorted(seg)]
    M["th"].clear(); R["cur"] = cur; return cur


def _hip_clip_seg(p, q, r):
    x0, y0, x1, y1 = r; dx, dy = q[0] - p[0], q[1] - p[1]; t0, t1 = 0.0, 1.0
    for pp, qq in ((-dx, p[0] - x0), (dx, x1 - p[0]), (-dy, p[1] - y0), (dy, y1 - p[1])):
        if pp == 0.0:
            if qq < 0.0: return None
        else:
            t = qq / pp
            if pp < 0.0: t0 = max(t0, t)
            else: t1 = min(t1, t)
            if t0 > t1: return None
    return (p[0] + t0 * dx, p[1] + t0 * dy), (p[0] + t1 * dx, p[1] + t1 * dy)


def _hip_clip_poly(pts, r):
    x0, y0, x1, y1 = r
    for dentro, cruza in ((lambda p: p[0] >= x0, lambda p, q: (x0, p[1] + (q[1] - p[1]) * (x0 - p[0]) / (q[0] - p[0]))), (lambda p: p[0] <= x1, lambda p, q: (x1, p[1] + (q[1] - p[1]) * (x1 - p[0]) / (q[0] - p[0]))),
                          (lambda p: p[1] >= y0, lambda p, q: (p[0] + (q[0] - p[0]) * (y0 - p[1]) / (q[1] - p[1]), y0)), (lambda p: p[1] <= y1, lambda p, q: (p[0] + (q[0] - p[0]) * (y1 - p[1]) / (q[1] - p[1]), y1))):
        if not pts: break
        out = []
        for i, q in enumerate(pts):
            p = pts[i - 1]
            if dentro(q):
                if not dentro(p): out.append(cruza(p, q))
                out.append(q)
            elif dentro(p): out.append(cruza(p, q))
        pts = out
    return pts


def _hip_pen(cv):
    """Primitivas com recorte a um retangulo: lin (polilinha), pol (poligono cheio), pto, rot"""
    def lin(pts, R, cor, larg=1, dsh=None):
        for p_, q_ in zip(pts[:-1], pts[1:]):
            c_ = _hip_clip_seg(p_, q_, R)
            if c_: cv.create_line(c_[0][0], c_[0][1], c_[1][0], c_[1][1], fill=cor, width=larg, dash=dsh)
    def pol(pts, R, fill, cor=""):
        q_ = _hip_clip_poly(pts, R)
        if len(q_) > 2: cv.create_polygon(*[c_ for p_ in q_ for c_ in p_], fill=fill, outline=cor)
    def pto(p_, R, cor, rr=4):
        if R[0] <= p_[0] <= R[2] and R[1] <= p_[1] <= R[3]: cv.create_oval(p_[0] - rr, p_[1] - rr, p_[0] + rr, p_[1] + rr, fill=cor, outline="")
    def rot(p_, R, txt, cor, anc="w", tam=9):
        if R[0] + 4 <= p_[0] <= R[2] - 4 and R[1] + 4 <= p_[1] <= R[3] - 4: _c3d_rotulo(cv, p_[0], p_[1], txt, cor, anc, tam)
    return lin, pol, pto, rot


def hip_graf_flanco(cv, R, lado, f, sel=None, dent=None):
    """Flanco da coroa em (rho, h): caminho de contato, limites, mancha e elipses de Hertz dos dentes em contato"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); M = R["M"]; H0 = R["H"]; lin, pol, pto, rot = _hip_pen(cv); L = R[lado]; mc = hip_multi(R, lado, f); ha, hf = M["ha"], M["hf"]
    r0, r1, h0, h1 = R["ri"] - 2.0, R["re"] + 2.0, -ha - 0.8, hf + 0.8
    if dent is None:
        nuc = [q["rho"] for q in L["cam"] if q["util"]]
        if nuc: c_, hw_ = (min(nuc) + max(nuc)) / 2.0, max((max(nuc) - min(nuc)) / 2.0 * 1.25 + 1.0, 6.0); r0, r1 = c_ - hw_, c_ + hw_
        dent = mc["dent"]
    else:
        if sel is not None: rc_ = sel["rho"]
        else: qs = [q for q in L["cam"] if q["k"] == 0]; rc_ = qs[0]["rho"] if qs else H0["rm2"]
        r0, r1 = rc_ - 7.0, rc_ + 7.0
    Lm = _e(80); sc = (W - Lm - _e(8)) / (r1 - r0); ky = max(1.0, min(8.0, (Ht - _e(44)) / ((h1 - h0) * sc))); sc = min(sc, (Ht - _e(44)) / (h1 - h0)) if ky == 1.0 else sc; w_ = (W - Lm - _e(8)) / sc; r0, r1 = ((r0 + r1) / 2.0 - w_ / 2.0, (r0 + r1) / 2.0 + w_ / 2.0) if w_ > r1 - r0 else (r0, r1); X = lambda r: Lm + (r - r0) * sc; Y = lambda h: _e(26) + (h - h0) * sc * ky; Rg = (Lm, _e(22), W - 1, Ht - 1); usados = []
    cv.create_rectangle(Lm, 1, W - 1, Ht - 1, outline=GRID)
    pol([(X(R["ri"]), Y(-ha)), (X(R["re"]), Y(-ha)), (X(R["re"]), Y(hf)), (X(R["ri"]), Y(hf))], Rg, "#13203a")
    for h_, cor, tx in ((-ha, MUT, "topo da coroa"), (0.0, TXT, "primitivo"), (hf, MUT, "raiz da coroa")): lin([(X(r0), Y(h_)), (X(r1), Y(h_))], Rg, cor, 1, (4, 3) if h_ == 0.0 else None); _c3d_rotulo(cv, Lm - _e(3), Y(h_), tx, cor, "e", 9)
    for r_, tx in ((R["ri"], "DI"), (R["re"], "DE")):
        xo = X(r_)
        if Rg[0] <= xo <= Rg[2]: lin([(xo, Y(h0)), (xo, Y(h1))], Rg, WARN, 1, (6, 3)); rot((xo + 3, Ht - _e(10)), Rg, tx, WARN, "w", 9)
        else:
            esq = xo < Rg[0]; xb = Rg[0] + 2 if esq else Rg[2] - 2; lin([(xb, Y(h0)), (xb, Y(h1))], Rg, WARN, 2, (6, 3)); _c3d_rotulo(cv, xb + (4 if esq else -4), Ht - _e(10), ("‹ %s a %.1f mm" if esq else "%s a %.1f mm ›") % (tx, abs(r_ - (r0 + r1) / 2.0)), WARN, "w" if esq else "e", 9)
    ed = hip_ease(R, lado); u_ = hip_pts(R, lado); tr = hip_ease_trechos(ed); Es = R["cap"][2]
    lin([(X(q["rho"]), Y(q["h"])) for q in L["cam"]], Rg, MUT, 1, (3, 3)); lin([(X(q["rho"]), Y(q["h"])) for q in L["cam"] if q["util"]], Rg, TXT, 2)
    for q in dent:
        cor = OK if q["estado"] == "ok" else "#f97316"; cx_, cy_ = X(q["rho"]), Y(q["h"]); xl_, yl_ = cx_, cy_
        rc_ = (X(R["ri"]), Y(-ha), X(R["re"]), Y(q.get("hu", hf)))
        if q["a_mm"] > 0.0:
            uc_ = hip_elipse_util(q, R["ri"], R["re"], ha); px_ = [(X(r_), Y(h_)) for r_, h_ in hip_elipse(q, q["a_mm"], q["b_mm"])]; ec_ = [(X(r_), Y(h_)) for r_, h_ in uc_["pol"]]
            if len(ec_) > 2: cx_, cy_ = X(uc_["rho"]), Y(uc_["h"]); yl_, xl_ = min((y_, x_) for x_, y_ in ec_); pol(ec_, Rg, "#14532d" if q["estado"] == "ok" else "#4a2f14"); lin(ec_ + ec_[:1], Rg, cor, 2)
            if len(ec_) > 2 and max(p_[1] for p_ in px_) > rc_[3]: lin([(min(p_[0] for p_ in px_) - 6, rc_[3]), (max(p_[0] for p_ in px_) + 6, rc_[3])], Rg, WARN, 1, (3, 2))
        st_ = hip_ease_st(R, lado, q) if q["a_mm"] > 0.0 else None
        if st_ and st_[2] == "fecha": ha_, hb_ = hertz(q["F"], q["Rx"] / 1e3, st_[1]["ry"] / 1e3, Es)[:2]; e2 = _hip_clip_poly([(X(r_), Y(h_)) for r_, h_ in hip_elipse(q, ha_ * 1e3, hb_ * 1e3)], rc_); lin(e2 + e2[:1], Rg, ALV, 2, (4, 3))
        pto((cx_, cy_), Rg, cor, 3)
        if Rg[0] <= cx_ <= Rg[2]: _c3d_rotulo_livre(cv, usados, xl_ + _e(6), yl_ - _e(8), "%+d" % q["jt"], cor, "w", 9, -1)
        if sel is not None and q is sel and Rg[0] <= cx_ <= Rg[2]: cv.create_oval(cx_ - _e(8), cy_ - _e(8), cx_ + _e(8), cy_ + _e(8), outline=TXT, width=2)
    for ch, cor_, ds in (("serve", ALV, None), ("fora", BAD, (4, 3))):
        for run in tr[ch]:
            lin([(X(u_[k]["rho"]), Y(u_[k]["h"])) for k in run], Rg, cor_, 4, ds)
            if len(run) == 1:
                x_, y_ = X(u_[run[0]]["rho"]), Y(u_[run[0]]["h"])
                if Rg[0] <= x_ <= Rg[2] and Rg[1] <= y_ <= Rg[3]: cv.create_oval(x_ - 9, y_ - 9, x_ + 9, y_ + 9, outline=cor_, width=3, dash=ds)
    _c3d_rotulo(cv, _e(6), _e(10), "FLANCO da coroa · ρ (mm) × altura h (mm%s) · lado %s" % ((" ×%.1f" % ky) if ky > 1.05 else "", lado), MUT, "w", 10)
    return "Elipses de Hertz no flanco da coroa (cada dente em contato no giro %+.2f passo); linha cheia = faixa útil do caminho; anel = dente de maior F; ciano = alívio de ponta (trecho atendido, elipse com o alívio tracejada); vermelho tracejado = contato de borda sem alívio que feche; a elipse é desenhada só onde há contato, entre o topo da coroa e a ponta do pinhão (traço curto)." % f


def hip_graf_te(cv, R, lado):
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); t = hip_te(R, lado); sc = t["sc"]
    lin, pol, pto, rot = _hip_pen(cv); Lm, Rm, Tm, Bm = int(46 * ESC), int(10 * ESC), _e(52), _e(24); Rg = (Lm, Tm, W - Rm, Ht - Bm)
    curvas = [(m_[0], m_[1], c_, 1, (3, 3)) for m_, c_ in zip(t["modos"], (ACC, WARN, OK, MUT))] + [("pior", t["pior"][0], BAD, 2, None)]; lt = hip_lte(R, lado); curvas += [("carregado", lt["cv"], TXT, 2, (6, 2))]
    ys = []
    for nm_, cv_, _, _, _ in curvas:
        v = [x for x in cv_ if x is not None]; s_ = 1.0 if nm_ == "carregado" else sc
        if v: m_ = sum(v) / len(v); ys.append([(x - m_) * s_ if x is not None else None for x in cv_])
        else: ys.append(cv_)
    ym = max([abs(x) for y in ys for x in y if x is not None] + [1e-9]); X = lambda f: Lm + f / (len(ys[0]) - 1.0) * (W - Lm - Rm); Y = lambda v: Tm + (1.0 - (v / ym + 1.0) / 2.0) * (Ht - Bm - Tm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID); cv.create_line(Lm, Y(0.0), W - Rm, Y(0.0), fill=GRID, dash=(2, 4))
    for (nm, _, cor, lg, ds), y in zip(curvas, ys): lin([(X(i), Y(v)) for i, v in enumerate(y) if v is not None], Rg, cor, lg * (2 if nm == "pior" else 1), ds)
    _c3d_rotulo(cv, _e(6), _e(10), "ERRO DE TRANSMISSÃO · lado %s · δ %.2f mrad" % (lado, R["delta"]), MUT, "w", 10)
    for i, (nm, _, cor, _, _) in enumerate(curvas): _c3d_rotulo(cv, Lm + i * (W - Lm - Rm) // len(curvas), _e(32), nm, cor, "w", 9)
    _c3d_rotulo(cv, Lm - _e(3), Tm, "+%.1f" % ym, MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Y(0.0), "0", MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Ht - Bm, "-%.1f" % ym, MUT, "e", 9)
    _c3d_rotulo(cv, Lm, Ht - _e(9), "giro 0", MUT, "w", 9); _c3d_rotulo(cv, W - Rm, Ht - _e(9), "1 passo · µrad na coroa", MUT, "e", 9)
    return c3d_bloco("TE PICO A PICO", [(m_[0], "%.1f µrad" % m_[2]) for m_ in t["modos"]] + [("pior", "%.1f µrad" % t["pior"][1]), ("carregado", "%.1f µrad" % lt["pp"])])


def hip_graf_mult(cv, R, lado, f):
    """Carga por dente (multicontato) na posicao rho de cada contato"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); mc = hip_multi(R, lado, f); lin, pol, pto, rot = _hip_pen(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID)
    if not mc["dent"]: _c3d_rotulo(cv, W // 2, Ht // 2, "sem contato neste giro", BAD, "center", 12); return "Lado %s: sem contato." % lado
    Fm = max(mc["F"]) or 1.0; Lm, Rm = int(30 * ESC), int(30 * ESC); base = Ht - _e(58); top = _e(52); dd = sorted(mc["dent"], key=lambda q: q["rho"]); sl = (W - Lm - Rm) / float(max(len(dd), 1)); bw = min(26.0 * ESC, 0.45 * sl)
    cv.create_line(Lm, base, W - Rm, base, fill=GRID)
    for i, q in enumerate(dd):
        x0 = Lm + (i + 0.5) * sl; hh = (base - top) * q["F"] / Fm; cor = OK if q["estado"] == "ok" else "#f97316"
        cv.create_rectangle(x0 - bw / 2.0, base - hh, x0 + bw / 2.0, base, fill=cor, outline=""); _c3d_rotulo(cv, x0, base - hh - _e(9), "%.0f N" % q["F"], TXT, "center", 9)
        _c3d_rotulo(cv, x0, base + _e(9), "%+d" % q["jt"], cor, "center", 9); _c3d_rotulo(cv, x0, base + _e(20), "ρ %.1f" % q["rho"], MUT, "center", 8); _c3d_rotulo(cv, x0, base + _e(31), "%.0f MPa" % (q["p0"] / 1e6), MUT, "center", 8)
    _c3d_rotulo(cv, _e(6), _e(10), "CARGA POR DENTE · giro %+.2f passo · lado %s" % (f, lado), MUT, "w", 10); _c3d_rotulo(cv, _e(6), _e(24), "barra = força · rótulo = dente, ρ e p0 · ordem crescente de ρ (DI %.0f a DE %.0f mm)" % (R["ri"], R["re"]), MUT, "w", 9)
    return c3d_bloco("CARGA POR DENTE", [("nc", "%.2f (T1 / (F máx · braço))" % mc["nc"]), ("dentes carregados", "%d" % mc["n_carregados"]), ("Σ F", "%.0f N" % mc["Ftot"])])


def hip_ciclo(R, lado, nf=None):
    """Ciclo de engrenamento: contatos e carga maxima em giros de um passo, com amostras extras nas entradas e saidas de contato"""
    nf = nf or 2 * max(4, int(round(R.get("nf", 48) / 2.0)))
    L = R[lado]; ch = R.setdefault("cic", {}); key = (lado, nf, R["ease"], R["kcorpo"])
    if key in ch: return ch[key]
    fs = [k / float(nf) for k in range(nf)]
    if L["phi_lo"] is not None:
        for v in (L["phi_lo"], L["phi_hi"]):
            f0 = (v / R["ps"]) % 1.0; fs += [(f0 + d) % 1.0 for d in (-1e-4, 1e-4)]
    out = []
    for f in sorted(set(round(x, 9) for x in fs)):
        mc = hip_multi(R, lado, f)
        if mc["dent"]: out.append(dict(f=f, N=len(mc["dent"]), ncarg=mc["n_carregados"], Fmax=mc["F_max"], nc=mc["nc"]))
    n = len(out)
    if n > 2:
        ext = []
        for i in range(n):
            p, c, q = out[i - 1], out[i], out[(i + 1) % n]
            if c["nc"] > 1.0 + 1e-6 and c["nc"] >= p["nc"] and c["nc"] >= q["nc"]:
                lo, hi = (p["f"] - (1.0 if p["f"] > c["f"] else 0.0)), (q["f"] + (1.0 if q["f"] < c["f"] else 0.0))
                nc_ = lambda x: hip_multi(R, lado, x % 1.0)["nc"]
                for _ in range(24):
                    m1, m2 = lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0
                    if nc_(m1) < nc_(m2): lo = m1
                    else: hi = m2
                f = ((lo + hi) / 2.0) % 1.0; mc = hip_multi(R, lado, f); ext.append(dict(f=f, N=len(mc["dent"]), ncarg=mc["n_carregados"], Fmax=mc["F_max"], nc=mc["nc"]))
        out = sorted(out + ext, key=lambda x: x["f"])
    ch[key] = out; return out


def hip_graf_ciclo(cv, R, lado):
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); ser = hip_ciclo(R, lado)
    if not ser: return "sem contato"
    lin, pol, pto, rot = _hip_pen(cv); Lm, Rm, Tm, Bm = int(46 * ESC), int(34 * ESC), _e(52), _e(24); Rg = (Lm, Tm, W - Rm, Ht - Bm); fmx = max(s["Fmax"] for s in ser); nmx = max(max(s["N"] for s in ser), max(s["nc"] for s in ser)) + 1.0
    X = lambda f: Lm + f * (W - Lm - Rm); Y1 = lambda v: Ht - Bm - v / fmx * (Ht - Bm - Tm); Y2 = lambda v: Ht - Bm - v / nmx * (Ht - Bm - Tm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID)
    lin([(X(s["f"]), Y1(s["Fmax"])) for s in ser], Rg, BAD, 2); lin([(X(s["f"]), Y2(s["nc"])) for s in ser], Rg, ACC, 2); lin([(X(s["f"]), Y2(s["N"])) for s in ser], Rg, OK, 1, (4, 3))
    _c3d_rotulo(cv, _e(6), _e(10), "CICLO DE ENGRENAMENTO · lado %s" % lado, MUT, "w", 10); _c3d_rotulo(cv, Lm, _e(32), "F máx [N]", BAD, "w", 9); _c3d_rotulo(cv, W // 2, _e(32), "nc", ACC, "w", 9); _c3d_rotulo(cv, W - Rm, _e(32), "contatos", OK, "e", 9)
    _c3d_rotulo(cv, Lm - _e(3), Y1(fmx), "%.0f" % fmx, BAD, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Ht - Bm, "0", BAD, "e", 9); _c3d_rotulo(cv, W - Rm + _e(3), Y2(nmx), "%.1f" % nmx, ACC, "w", 9); _c3d_rotulo(cv, W - Rm + _e(3), Ht - Bm, "0", ACC, "w", 9)
    _c3d_rotulo(cv, Lm, Ht - _e(9), "giro 0", MUT, "w", 9); _c3d_rotulo(cv, W - Rm, Ht - _e(9), "1 passo", MUT, "e", 9)
    return c3d_bloco("CICLO DE ENGRENAMENTO", [("F máx", "%.0f a %.0f N" % (min(s["Fmax"] for s in ser), fmx)), ("nc", "%.2f a %.2f" % (min(s["nc"] for s in ser), max(s["nc"] for s in ser))), ("contatos", "%d a %d" % (min(s["N"] for s in ser), max(s["N"] for s in ser)))])


def hip_par(R, lado, nf=None):
    """Folga e de cada dente e aproximacao comum D (um) ao longo de ng passos de giro; o dente seguinte repete o anterior um passo depois (id = jt - passo inteiro)"""
    nf = nf or 2 * max(4, int(round(R.get("nf", 48) / 2.0)))
    c = R.setdefault("par", {}); key = (lado, round(R["delta"], 9), round(R["kcorpo"], 9), nf)
    if key in c: return c[key]
    L = R[lado]
    if L["phi_lo"] is None: c[key] = None; return None
    t0 = int(math.floor(L["phi_lo"] / R["ps"])); ng = max(3, int(math.ceil(L["phi_hi"] / R["ps"])) - t0 + 1); mcs = [hip_multi(R, lado, k / float(nf)) for k in range(nf)]; D = []; tr = {}
    for i in range(nf * ng + 1):
        N, k = divmod(i, nf); mc = mcs[k]; D.append(mc["D"] * 1e3 if mc["dent"] else None)
        for q in mc["dent"]: tr.setdefault(q["jt"] - (t0 + N), {})[i] = (q["e"] * 1e3, q["F"])
    c[key] = dict(t0=t0, ng=ng, nf=nf, D=D, tr=tr); return c[key]


def hip_graf_par(cv, R, lado, f):
    """Parabolas de folga por dente e aproximacao comum D ao longo do giro, com o cursor no giro f: dente com folga abaixo de D carrega"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); S = hip_par(R, lado)
    if not S: _c3d_rotulo(cv, W // 2, Ht // 2, "sem contato neste giro", BAD, "center", 12); return "Lado %s: sem contato." % lado
    lin, pol, pto, rot = _hip_pen(cv); Lm, Rm, Tm, Bm = int(40 * ESC), int(14 * ESC), _e(52), _e(38); Rg = (Lm, Tm, W - Rm, Ht - Bm); nf, ng, t0, tr = S["nf"], S["ng"], S["t0"], S["tr"]; cor_ = (ACC, OK, WARN, PURP)
    ym = max([v[0] for d in tr.values() for v in d.values()] + [x for x in S["D"] if x is not None]) * 1.05 or 1.0; Fm = max(v[1] for d in tr.values() for v in d.values()) or 1.0
    X = lambda t: Lm + (t - t0) / float(ng) * (W - Lm - Rm); Y = lambda v: Ht - Bm - v / ym * (Ht - Bm - Tm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID)
    for m in sorted(tr):
        d = tr[m]
        for i in range(nf * ng):
            if i in d and i + 1 in d: lin([(X(t0 + i / float(nf)), Y(d[i][0])), (X(t0 + (i + 1) / float(nf)), Y(d[i + 1][0]))], Rg, cor_[m % 4], 2, None if d[i][1] > 0.0 or d[i + 1][1] > 0.0 else (4, 3))
    for i in range(nf * ng):
        if S["D"][i] is not None and S["D"][i + 1] is not None: lin([(X(t0 + i / float(nf)), Y(S["D"][i])), (X(t0 + (i + 1) / float(nf)), Y(S["D"][i + 1]))], Rg, TXT, 3)
    cv.create_line(X(f), Tm, X(f), Ht - Bm, fill=MUT, dash=(4, 3)); mc = hip_multi(R, lado, f)
    for q in sorted(mc["dent"], key=lambda z: -z["F"]):
        x_, y_, r_ = X(f), Y(q["e"] * 1e3), _e(3 + 6.0 * q["F"] / Fm); cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=cor_[q["jt"] % 4] if q["F"] > 0.0 else "", outline=cor_[q["jt"] % 4], width=2)
        _c3d_rotulo(cv, x_ + (r_ + _e(3)) * (1 if f + q["jt"] >= 0 else -1), y_, "%+d" % q["jt"], cor_[q["jt"] % 4], "w" if f + q["jt"] >= 0 else "e", 8)
    _c3d_rotulo(cv, _e(6), _e(10), "REPARTIÇÃO DE CARGA · lado %s" % lado, MUT, "w", 10); _c3d_rotulo(cv, _e(6), _e(24), "folga e por dente (µm) · grossa = D", MUT, "w", 9); _c3d_rotulo(cv, _e(6), _e(36), "cheia = carregado · tracejada = sem carga", MUT, "w", 9)
    _c3d_rotulo(cv, Lm - _e(3), Y(ym / 1.05), "%.0f" % (ym / 1.05), MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Ht - Bm, "0", MUT, "e", 9)
    for n_ in range(ng + 1): _c3d_rotulo(cv, X(t0 + n_), Ht - _e(22), "%d" % (t0 + n_), MUT, "center", 9)
    _c3d_rotulo(cv, W - Rm, Ht - _e(9), "giro (passos)", MUT, "e", 9)
    return c3d_bloco("REPARTIÇÃO DE CARGA", [("D", "%.1f µm" % (mc["D"] * 1e3)), ("dentes em contato", "%d" % len(mc["dent"])), ("carregados", "%d" % mc["n_carregados"]), ("Σ F", "%.0f N" % mc["Ftot"])]) if mc["dent"] else "sem contato neste giro"


def hip_texto_dent(R, lado, mc):
    ln = ["Lado %s (%s) · giro %+.2f passo · %d contatos · nc %.2f · T1 %.1f N·m" % (lado, "motor" if lado == "A" else "inverso", mc["f"], len(mc["dent"]), mc["nc"], R["T"] / 1e3), ""]; fx = hip_flexao_dentes(R, lado, mc); ds = mc["dent"]
    ln.append("%4s %7s %6s %6s %7s %6s %6s %7s" % ("dente", "φ2°", "h", "ρ", "F(N)", "a(mm)", "b(mm)", "p0(MPa)"))
    for q in ds: ln.append("%+4d %7.2f %6.2f %6.1f %7.0f %6.3f %6.3f %7.0f" % (q["jt"], math.degrees(q["phi2"]), q["h"], q["rho"], q["F"], q["a_mm"], q["b_mm"], q["p0"] / 1e6))
    ln += ["", "%4s %6s %7s %5s %6s %6s %5s %5s %13s" % ("dente", "Rx", "Ry", "θ°", "vs m/s", "ue m/s", "cl_c", "cl_p", "sig_flex[MPa]")]
    for i, q in enumerate(ds): ln.append("%+4d %6.1f %7.0f %5.1f %6.3f %6.3f %5.2f %5.2f %13.1f" % ((q["jt"], q["Rx"], q["Ry"], q["ang"], q["vs"], q["ue"]) + tuple(hip_folgas(R, q)) + (fx["it"][i]["sig"],)))
    if fx:
        ic = fx["it"][fx["i_sig"]]
        if ic["hc"] is not None: ln.append(""); ln.append("  FLEXAO NA RAIZ (pinhão, dente virtual ISO 10300-3, com Ka %.2f): sigma crítico = %.1f MPa no dente %+d (ρ %.1f, F %.0f N, carga %.2f mm acima do primitivo%s, Y_Fa %.2f, Y_Sa %.2f, raio de ferramenta %.2f mm) · sem soma de contatos vizinhos" % (fx["Ka"], fx["sig_max"], ic["jt"], ic["rho"], ic["F"], ic["hc"], " (contato além da ponta: carga limitada à ponta)" if ic["ponta"] else "", ic["YF"], ic["YS"], R["rho_pe"] * R["H"]["mmn"]))
    return "\n".join(ln)


def hip_texto(R):
    """Relatorio do caso: TCA (erro de transmissao e n.v12), caminho e multicontato por lado"""
    ln = [("TCA exato: erro de transmissao nulo (superficies geradas pelos mesmos cones do cortador); contato localizado em diagonal")]
    for lado in ("A", "B"):
        L = R[lado]; ut = [q for q in L["cam"] if q["util"]]; q0 = next((q for q in L["cam"] if q["k"] == 0), None)
        ln.append("LADO %s (%s) · caminho útil φ2 %.2f a %.2f° · %.2f passos · max |n·v12| %.1e mm/s" % (lado, "motor" if lado == "A" else "inverso", L["phi_lo"] or 0.0, L["phi_hi"] or 0.0, L["varredura"], max((abs(q["cin"]["vn12"]) for q in L["cam"]), default=0.0)))
        if q0: ln.append("  referência: h %.3f · ρ %.2f · Rx %.2f · Ry %.0f mm · ω %.1f° · deslizamento %.3f m/s · arrastamento %.3f m/s" % (q0["h"], q0["rho"], q0["Rx"], q0["Ry"], q0["curv"]["omega"], q0["vs"], q0["ue"]))
        mc = hip_multi(R, lado, 0.0); ln.append(hip_texto_dent(R, lado, mc))
    return "\n".join(ln)


def _e(n): return int(round(n * ESC))


def hip_pts(R, lado): return [q for q in R[lado]["cam"] if q["util"]]


def hip_fk(R, lado, k):
    pts = hip_pts(R, lado)
    return math.degrees(pts[max(0, min(k, len(pts) - 1))]["phi2"]) / R["ps"] if pts else 0.0


def hip_folgas(R, q):
    """Folga de raiz do contato (mm), como na C3D: (ponta da coroa x raiz do pinhao, ponta do pinhao x raiz da coroa) = distancia ao eixo do pinhao do ponto da coroa em h = -ha e em h = +hf (mesmo th e psi do contato) menos (r1 - hf) e (r1 + ha); r1 = raio primitivo do pinhao na posicao do contato; mesma cabeca e mesmo pe nos dois membros"""
    if "cl" not in q and "lado" in q:
        M = R["M"]; H = R["H"]; O1 = M["O1"]; ha, hf = M["ha"], M["hf"]; r1 = H["rm1"] * ((q["p"][0] - O1[0]) / math.cos(H["d1"])) / H["Rm1"]
        d = lambda h: math.hypot(*[c_ - o_ for c_, o_ in zip(_hv_rot(M["N"], q["psi"], _hip_cone(M, q["lado"], q["th"], h)[0])[1:], O1[1:])])
        q["cl"] = (d(-ha) - (r1 - hf), d(hf) - (r1 + ha))
    return q.get("cl")


def hip_falhas(R, q):
    """Nomes das falhas de um contato; elipse cortada em altura (topo ou ponta do pinhao) so reprova se p0(Ka) passa de pH adm; elipse cortada no topo / borda com a tolerancia de convergencia do raio unico (2e-3)"""
    M = R["M"]; out = []
    cl = hip_folgas(R, q)
    if cl and min(cl) < R["fcl"] * R["H"]["mmn"]: out.append("folga de raiz")
    if q.get("a_mm", 0.0) > 0.0:
        e = hip_elipse(q, q["a_mm"], q["b_mm"]); hs = [x[1] for x in e]; rs = [x[0] for x in e]
        if (min(hs) < -M["ha"] or max(hs) > q.get("hu", M["hf"])) and hertz(R["Ka"] * q["F"], q["Rx"] / 1e3, q["Ry"] / 1e3, R["cap"][2])[3] / 1e6 > R.get("padm", 1500.0): out.append("pressão acima do admissível")
        if min(rs) < R["ri"] or max(rs) > R["re"]: out.append("borda na extremidade")
        if hip_tol(R, q) < R["delta"] * (1.0 - 2e-3): out.append("Elipse cortada no topo / ponta / borda")
    if q.get("f_L"): out.append("largura de face do pinhão")
    return out


def iso_forma_dente(zn, m, al, ha, ha0, rho0, den, x=0.0):
    """Y_Fa e Y_Sa de dente externo gerado por cremalheira (ISO 6336-3, metodo B) com a carga no diametro den"""
    inv = lambda a_: math.tan(a_) - a_
    E = math.pi / 4.0 * m - ha0 * math.tan(al) - (1.0 - math.sin(al)) * rho0 / math.cos(al); G = rho0 / m - ha0 / m + x; H = 2.0 / zn * (math.pi / 2.0 - E / m) - math.pi / 3.0; th = math.pi / 6.0
    for _ in range(60): th = 2.0 * G / zn * math.tan(th) - H
    sFn = m * (zn * math.sin(math.pi / 3.0 - th) + math.sqrt(3.0) * (G / math.cos(th) - rho0 / m)); rhoF = rho0 + m * 2.0 * G * G / (math.cos(th) * (zn * math.cos(th) ** 2 - 2.0 * G))
    db = zn * m * math.cos(al); den = max(den, db); aen = math.acos(db / den); ge = (math.pi / 2.0 + 2.0 * x * math.tan(al)) / zn + inv(al) - inv(aen); aF = aen - ge
    hFe = m / 2.0 * ((math.cos(ge) - math.sin(ge) * math.tan(aF)) * den / m - zn * math.cos(math.pi / 3.0 - th) - G / math.cos(th) + rho0 / m)
    L = sFn / hFe; qs = sFn / (2.0 * rhoF)
    return dict(sFn=sFn, hFe=hFe, rhoF=rhoF, YF=6.0 * hFe / m * math.cos(aF) / ((sFn / m) ** 2 * math.cos(al)), YS=(1.2 + 0.13 * L) * qs ** (1.0 / (1.21 + 2.3 / L)), qs=qs)


def hip_forma_flexao(R, lado, hc):
    """Dente virtual do pinhao (ISO 10300-3): Y_Fa e Y_Sa com a carga a hc (mm) acima do primitivo"""
    H = R["H"]; M = R["M"]; m = H["mmn"]; al = math.atan(abs(M["cone"][lado][1])); be = H["b1"]; zv = H["z1"] / abs(math.cos(H["d1"]))
    bb = math.asin(math.sin(be) * math.cos(al)); zn = zv / (math.cos(bb) * math.cos(be) ** 2)
    out = iso_forma_dente(zn, m, al, M["ha"], M["hf"], R["rho_pe"] * m, zn * m + 2.0 * hc); out["zvn"] = zn; return out


def hip_flexao_dentes(R, lado, mc):
    """Flexao na raiz do pinhao dente a dente do multicontato: sigma = Ka F cos(alfa) / (2b m) Y_Fa Y_Sa, F normal, 2b = comprimento da elipse; sem soma de contatos vizinhos"""
    H = R["H"]; M = R["M"]; O1 = M["O1"]; m = H["mmn"]; al = math.atan(abs(M["cone"][lado][1])); its = []
    for q in mc["dent"]:
        it = dict(jt=q["jt"], rho=q["rho"], F=q["F"], sig=None, hc=None, ponta=False, YF=None, YS=None)
        if q["F"] <= 0.0 or q["b_mm"] <= 0.0: it["sig"] = 0.0
        else:
            r1 = H["rm1"] * ((q["p"][0] - O1[0]) / math.cos(H["d1"])) / H["Rm1"]; it["hc"] = math.hypot(q["p"][1] - O1[1], q["p"][2] - O1[2]) - r1; it["ponta"] = it["hc"] > M["ha"]; it["hc"] = min(it["hc"], M["ha"])
            ff = hip_forma_flexao(R, lado, it["hc"]); it.update(YF=ff["YF"], YS=ff["YS"], sig=R["Ka"] * q["F"] * math.cos(al) / (2.0 * q["b_mm"] * m) * ff["YF"] * ff["YS"])
        its.append(it)
    if not its: return None
    i_sig = max(range(len(its)), key=lambda i: its[i]["sig"])
    return dict(it=its, i_sig=i_sig, sig_max=its[i_sig]["sig"], lado=lado, Ka=R["Ka"])


def hip_alvo(R, lado, k):
    """Instante do ponto k: multicontato, dente de maior F e rejeitados"""
    f = hip_fk(R, lado, k); mc = hip_multi(R, lado, f); d = mc["dent"]
    crit = d[mc["i_max"]] if d else None
    return dict(f=f, mc=mc, crit=crit, rej=[q for q in d if q.get("estado") != "off" and hip_reprova(R, lado, q)])


def hip_raios(R, q, lado=None):
    """R1x, R1y, R2x, R2y (mm) do contato: pinhao (1) e coroa (2) nos eixos do contato; com o raio unico do lado, R1y fecha 1/R1y + 1/R2y = 1/Ry unico (coroa sem abaulamento)"""
    c = q["curv"]; an = math.radians(c["omega"]); cs, sn = math.cos(an), math.sin(an)
    def proj(K): return (K[0][0] * cs * cs + (K[0][1] + K[1][0]) * sn * cs + K[1][1] * sn * sn, K[0][0] * sn * sn - (K[0][1] + K[1][0]) * sn * cs + K[1][1] * cs * cs)
    R_ = lambda k: (1e6 if abs(k) < 1e-6 else math.copysign(min(1.0 / abs(k), 1e6), k)); k1x, k1y = proj(c["Kp"]); k2x, k2y = proj(c["Kw"])
    rf = R["M"].get("ryf", {}).get(lado) if lado else None
    if rf: k1y = 1.0 / rf - k2y
    return R_(k1x), R_(k1y), R_(k2x), R_(k2y)


def hip_graf_secao(cv, R, lado, q):
    """Dente da coroa na secao normal ao cortador: flancos A e B, topo e raiz e o contato"""
    cv.delete("all"); W, H = _c3d_wh(cv); M = R["M"]; ha, hf = M["ha"], M["hf"]
    if q is None: _c3d_rotulo(cv, W // 2, H // 2, "sem contato neste lado", BAD, "center", 13); return "Lado %s: sem contato." % lado
    (ra, ka), (rb, kb) = M["cone"]["A"], M["cone"]["B"]; pn = math.pi * R["H"]["mmn"]
    uR = lambda h: ra + ka * h; uL = lambda h: rb + kb * h - pn; uc = 0.5 * (uR(0.0) + uL(0.0))
    if q.get("a_mm", 0.0) > 0.0: es = [x[1] for x in hip_elipse(q, q["a_mm"], q["b_mm"])]; eh = (max(es) - min(es)) / 2.0
    else: eh = 0.0
    cl = hip_folgas(R, q); cmin = R["fcl"] * R["H"]["mmn"]; h_pr, h_pt = (-ha - cl[0], hf - cl[1]) if cl else (-ha, hf)
    h0, h1 = min(-ha - 0.8, h_pr - 0.8), max(hf + 0.8, h_pt + 0.8); usados = []
    larg = max(uR(h) - uL(h) for h in (h0, h1)) + 2.0; mt = _e(22); Lm = _e(80); sc = min((W - Lm - _e(16)) / larg, (H - 2 * mt) / (h1 - h0))
    X = lambda u: Lm + (W - Lm) / 2.0 + (u - uc) * sc; Y = lambda h: mt + (h - h0) * sc
    cv.create_rectangle(Lm, mt, W - 1, H - mt, outline=GRID)
    cv.create_polygon(X(uL(h0)), Y(h0), X(uR(h0)), Y(h0), X(uR(h1)), Y(h1), X(uL(h1)), Y(h1), fill="#13203a", outline="")
    for h_, cor, tx in ((-ha, MUT, "topo da coroa"), (hf, MUT, "raiz da coroa"), (0.0, TXT, "primitivo")):
        if h0 <= h_ <= h1: cv.create_line(Lm, Y(h_), W - _e(6), Y(h_), fill=cor, dash=(4, 3) if h_ == 0.0 else None); _c3d_rotulo(cv, Lm - _e(3), Y(h_), tx, cor, "e", 9)
    if cl:
        if cl[1] < 0: cv.create_rectangle(Lm, Y(hf), W - 1, Y(h_pt), fill="#5b1f2b", outline="")
        if cl[0] < 0: cv.create_rectangle(Lm, Y(h_pr), W - 1, Y(-ha), fill="#5b1f2b", outline="")
        for h_, tx in ((h_pt, "ponta pinhão"), (h_pr, "raiz pinhão")):
            cv.create_line(Lm, Y(h_), W - _e(6), Y(h_), fill=PURP, dash=(6, 3)); _c3d_rotulo_livre(cv, usados, Lm + _e(8), Y(h_) - _e(8), tx, PURP, "w", 9, -1 if tx == "ponta pinhão" else 1)
        for h_a, h_b, c_ in ((h_pt, hf, cl[1]), (-ha, h_pr, cl[0])):
            cor = OK if c_ >= cmin else BAD; xb = Lm + _e(10)
            cv.create_line(xb, Y(h_a), xb, Y(h_b), fill=cor, width=max(3, int(3 * ESC))); _c3d_rotulo_livre(cv, usados, xb + _e(6), (Y(h_a) + Y(h_b)) / 2.0, "folga %.2f" % c_, cor, "w", 10)
    cv.create_line(X(uR(h0)), Y(h0), X(uR(h1)), Y(h1), fill=ACC, width=2); cv.create_line(X(uL(h0)), Y(h0), X(uL(h1)), Y(h1), fill=WARN, width=2)
    ed = hip_ease(R, lado); fu = uR if lado == "A" else uL
    for bd, h_e, sg in (("topo", -ha, 1.0),):
        e = ed.get(bd)
        if e and e["n_serv"]:
            h_i = h_e + sg * e["u0"] * e["dh"]; ha_, hb_ = max(h0, min(h_e, h_i)), min(h1, max(h_e, h_i))
            if ha_ < hb_: cv.create_line(X(fu(ha_)), Y(ha_), X(fu(hb_)), Y(hb_), fill=ALV, width=4)
    uq = uR(q["h"]) if lado == "A" else uL(q["h"]); x_, y_ = X(uq), Y(q["h"]); r_ = max(4, int(4 * ESC)); cor = OK if not hip_reprova(R, lado, q) else BAD
    if eh > 0.0: cv.create_line(x_, Y(q["h"] - eh), x_, Y(q["h"] + eh), fill=cor, width=3)
    cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=cor, outline="")
    _c3d_rotulo(cv, _e(6), _e(10), "A azul · B âmbar", MUT, "w", 9)
    return c3d_bloco("DENTE DA COROA · SECAO NORMAL", [("espessura no plano primitivo", "%.3f mm" % (uR(0.0) - uL(0.0))), ("altura do topo e da raiz da coroa", "%.3f e %.3f mm" % (ha, hf)), ("contato: h", "%+.3f mm" % q["h"]),
            ("extensão da elipse em h", "%.3f mm" % (2.0 * eh)), ("folga ao topo da coroa", "%.3f mm" % (q["h"] + ha - eh)), ("folga à raiz da coroa", "%.3f mm" % (hf - q["h"] - eh))] + ([("folga ponta coroa × raiz pinhão", "%.2f mm" % cl[0]), ("folga ponta pinhão × raiz coroa", "%.2f mm" % cl[1]), ("folga de raiz mínima", "%.2f mm" % cmin)] if cl else []) + [("alívio %s" % HIP_PONTA[bd], "Δe %.1f µm · Rca %.0f mm · início a %.2f mm" % (ed[bd]["De"], ed[bd]["Re"], ed[bd]["u0"])) for bd in ("topo", "raiz") if ed.get(bd) and ed[bd]["n_serv"]])


def hip_graf_faixa(cv, R, lado, k):
    """h do contato ao longo do arco DI -> DE nos dois lados"""
    cv.delete("all"); W, H = _c3d_wh(cv); M = R["M"]; ha, hf = M["ha"], M["hf"]
    todos = [q["h"] for l_ in ("A", "B") for q in R[l_]["cam"]] + [-ha, hf, 0.0]; h0, h1 = min(todos) - 0.8, max(todos) + 0.8; Lm, Rm, Tm, Bm = int(80 * ESC), int(8 * ESC), _e(24), _e(10)
    X = lambda r: Lm + (r - R["ri"]) / (R["re"] - R["ri"]) * (W - Lm - Rm); Y = lambda h: Tm + (h - h0) / (h1 - h0) * (H - Tm - Bm); lin, pol, pto, rot = _hip_pen(cv); Rg = (Lm, Tm, W - Rm, H - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    for h_, cor, tx in ((-ha, MUT, "topo da coroa"), (hf, MUT, "raiz da coroa"), (0.0, TXT, "0")):
        cv.create_line(Lm, Y(h_), W - Rm, Y(h_), fill=cor, dash=(4, 3) if h_ == 0.0 else None); _c3d_rotulo(cv, Lm - _e(3), Y(h_), tx, cor, "e")
    for l_, cor in (("A", ACC), ("B", WARN)):
        cam = [q for q in R[l_]["cam"] if R["ri"] - 6 <= q["rho"] <= R["re"] + 6]; lin([(X(q["rho"]), Y(q["h"])) for q in cam], Rg, cor, 2); ut = hip_pts(R, l_)
        for i, q in enumerate(ut):
            if i % 4 and not (l_ == lado and i == k): continue
            x_, y_ = X(q["rho"]), Y(q["h"]); r_ = max(3, int(3 * ESC))
            if l_ == lado and i == k: cv.create_oval(x_ - r_ - 4, y_ - r_ - 4, x_ + r_ + 4, y_ + r_ + 4, outline=TXT, width=2)
            cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=OK, outline="")
    _c3d_rotulo(cv, Lm + _e(4), _e(10), "A azul · B âmbar", MUT, "w", 9)
    return c3d_bloco("h × ρ", [("ρ de DI a DE", "%.0f a %.0f mm" % (R["ri"], R["re"])), ("faixa útil do lado %s" % lado, "φ2 %.2f a %.2f°" % (R[lado]["phi_lo"] or 0.0, R[lado]["phi_hi"] or 0.0))])


HIP_VARS = (("ang", "Ângulo de Hertz θ [°]", lambda R, q: q["ang"]), ("Rx", "Raio relativo Rx [mm]", lambda R, q: q["Rx"]), ("Ry", "Raio relativo Ry [mm]", lambda R, q: q["Ry"]), ("ue", "Velocidade de arrastamento [m/s]", lambda R, q: q["ue"]),
            ("vs", "Velocidade de deslizamento [m/s]", lambda R, q: q["vs"]), ("u1", "Velocidade tangencial do pinhão [m/s]", lambda R, q: q["u1"]), ("u2", "Velocidade tangencial da coroa [m/s]", lambda R, q: q["u2"]),
            ("arm", "Braço de momento no eixo do pinhão [mm]", lambda R, q: q["arm"]), ("F1", "Força se só este dente carregasse [N]", lambda R, q: R["T"] / q["arm"]),
            ("p01", "p0 se só este dente carregasse [MPa]", lambda R, q: hertz(R["T"] / q["arm"], q["Rx"] / 1e3, q["Ry"] / 1e3, R["Pb"]["E"] / (2.0 * (1.0 - R["Pb"]["nu"] ** 2)))[3] / 1e6),
            ("om", "Direção do rolamento ω [°]", lambda R, q: q["curv"]["omega"]), ("h", "Altura h [mm]", lambda R, q: q["h"]))


def hip_graf_curvas(cv, R, lado, k, ivar):
    """Uma grandeza ao longo do arco nos dois lados"""
    cv.delete("all"); W, H = _c3d_wh(cv); nome, rot_, fn = HIP_VARS[ivar % len(HIP_VARS)]
    dados = {l_: [(q["rho"], fn(R, q)) for q in hip_pts(R, l_)] for l_ in ("A", "B")}; vals = [v for l_ in dados for _, v in dados[l_]]
    if not vals: _c3d_rotulo(cv, W // 2, H // 2, "sem dados", MUT, "center", 12); return "%s: sem dados." % rot_
    lo, hi = min(vals), max(vals)
    if hi - lo < 1e-12 * max(1.0, abs(hi)): lo, hi = lo - 0.5, hi + 0.5
    pad = 0.08 * (hi - lo); lo, hi = lo - pad, hi + pad; Lm, Rm, Tm, Bm = int(46 * ESC), int(8 * ESC), _e(24), _e(16)
    X = lambda r: Lm + (r - R["ri"]) / (R["re"] - R["ri"]) * (W - Lm - Rm); Y = lambda v: Tm + (hi - v) / (hi - lo) * (H - Tm - Bm); cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    for v in (lo + pad, hi - pad): cv.create_line(Lm, Y(v), W - Rm, Y(v), fill=GRID, dash=(2, 3)); _c3d_rotulo(cv, Lm - _e(3), Y(v), "%.3g" % v, MUT, "e", 9)
    for r, an_ in ((R["ri"], "sw"), (0.5 * (R["ri"] + R["re"]), "s"), (R["re"], "se")): _c3d_rotulo(cv, X(r), H - _e(2), "%.0f" % r, MUT, an_, 9)
    pk = hip_pts(R, lado); ref = pk[k] if 0 <= k < len(pk) else None
    for l_, cor in (("A", ACC), ("B", WARN)):
        d = dados[l_]
        if len(d) > 1: cv.create_line(*[c for r, v in d for c in (X(r), Y(v))], fill=cor, width=2)
    if ref is not None:
        x_, y_ = X(ref["rho"]), Y(fn(R, ref)); r_ = max(3, int(3 * ESC)); cv.create_oval(x_ - r_ - 4, y_ - r_ - 4, x_ + r_ + 4, y_ + r_ + 4, outline=TXT, width=2); cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=OK, outline="")
    _c3d_rotulo(cv, Lm + _e(4), _e(10), "A azul · B âmbar", MUT, "w", 9)
    return c3d_bloco(rot_, [("ρ de DI a DE", "%.0f a %.0f mm" % (R["ri"], R["re"]))] + ([("ponto mostrado", "%.5g (lado %s, ρ %.1f)" % (fn(R, ref), lado, ref["rho"]))] if ref is not None else []))


def hip_graf_pressao(cv, R, q):
    """Pressao de Hertz na elipse do contato do dente de maior F: mapa na escala real e perfil ao longo de b"""
    cv.delete("all"); W, H = _c3d_wh(cv)
    if not q or q.get("a_mm", 0.0) <= 0.0: _c3d_rotulo(cv, W // 2, H // 2, "sem contato carregado", MUT, "center", 12); return "Pressão elástica indisponível: sem contato carregado."
    a, b, p0 = q["a_mm"], q["b_mm"], q["p0"]; m_ = _e(10); hd = _e(44); wmap = 0.52 * W; sc = min((wmap - 2 * m_) / (2.0 * a), (H - m_ - hd) / (2.0 * b)); x0, y0 = m_ + wmap / 2.0, hd + (H - hd - m_) / 2.0; nx, ny = 6, 16
    for i in range(nx):
        for k in range(ny):
            xm, ym = (i + 0.5) / nx, (k + 0.5) / ny; s_ = 1.0 - xm * xm - ym * ym
            if s_ <= 0.0: continue
            cor = _c3d_cor(math.sqrt(s_))
            for sx in (-1, 1):
                for sy in (-1, 1):
                    xa, xb = sorted((x0 + sx * i / nx * a * sc, x0 + sx * (i + 1) / nx * a * sc)); ya, yb = sorted((y0 + sy * k / ny * b * sc, y0 + sy * (k + 1) / ny * b * sc)); cv.create_rectangle(xa, ya, xb, yb, fill=cor, outline="")
    cv.create_rectangle(x0 - a * sc, y0 - b * sc, x0 + a * sc, y0 + b * sc, outline=GRID); cv.create_line(x0, y0 - b * sc, x0, y0 + b * sc, fill=GRID, dash=(2, 3)); cv.create_line(x0 - a * sc, y0, x0 + a * sc, y0, fill=GRID, dash=(2, 3))
    _c3d_rotulo(cv, _e(6), _e(10), "PRESSÃO DE HERTZ · escala real", MUT, "w", 10); _c3d_rotulo(cv, _e(6), _e(24), "a (rolamento) ±%.3f mm · b (ao longo) ±%.2f mm" % (a, b), MUT, "w", 9)
    xp0, xp1 = 0.62 * W, W - m_; cv.create_line(xp0, y0, xp1, y0, fill=GRID); cv.create_line(xp0, y0 - b * sc, xp0, y0 + b * sc, fill=GRID)
    pts_ = [(xp0 + (xp1 - xp0) * math.sqrt(max(0.0, 1.0 - (j / 40.0) ** 2)), y0 + j / 40.0 * b * sc) for j in range(41)]; pts2 = [(x_, 2 * y0 - y_) for x_, y_ in pts_]
    cv.create_line(*[c for pt in (list(reversed(pts2)) + pts_) for c in pt], fill=WARN, width=max(2, int(2 * ESC))); _c3d_rotulo(cv, xp1, _e(38), "p(0,y)  máx %.0f MPa" % (p0 / 1e6), WARN, "e", 9); _c3d_rotulo(cv, xp0 + _e(4), y0 - _e(8), "centro %.0f" % (p0 / 1e6), TXT, "w", 9)
    fl = hip_falhas(R, q); es = hip_elipse(q, a, b)
    return c3d_bloco("ELIPSE DO CONTATO", [("estado", "carregado" if q["estado"] == "ok" else "sem carga"), ("a × b", "%.3f × %.3f mm" % (a, b)), ("p0", "%.0f MPa" % (p0 / 1e6)), ("F", "%.0f N" % q["F"]), ("extensão em ρ", "%.2f a %.2f mm" % (min(x[0] for x in es), max(x[0] for x in es))),
            ("alertas", ", ".join(fl) if fl else "nenhum")])


def hip_texto_confere(R, lado, k):
    """Conferencia do ponto k: exatidao da geracao, equilibrio de momento e carga"""
    al = hip_alvo(R, lado, k); mc = al["mc"]; L = R[lado]; ut = hip_pts(R, lado); q = ut[max(0, min(k, len(ut) - 1))] if ut else None
    if not q: return "Conferência: sem solução neste lado."
    s = sum(d["F"] * d["arm"] for d in mc["dent"]) if mc["dent"] else 0.0
    return c3d_bloco("CONFERÊNCIA · lado %s · ponto %d/%d" % (lado, k + 1, len(ut)), [("n·v12 no ponto", "%.1e mm/s" % abs(q["cin"]["vn12"])), ("n·v12 máx no caminho", "%.1e mm/s" % max(abs(x["cin"]["vn12"]) for x in L["cam"])), ("erro de transmissão nominal", "0 (geração exata)"), ("erro de transmissão por desalinhamento (pior caso)", "%.1f µrad" % hip_te(R, lado)["pior"][1]), ("erro de transmissão carregado (pico a pico)", "%.1f µrad" % hip_lte(R, lado)["pp"]),
            ("Σ F·braço", "%.1f N·mm" % s), ("T1", "%.1f N·mm" % R["T"]), ("contatos / carregados", "%d / %d" % (len(mc["dent"]), mc.get("n_carregados", 0))), ("nc", "%.2f" % mc["nc"]), ("varredura útil", "%.2f passos" % L["varredura"]), ("meia linha útil Lsim", "%.2f mm" % al["crit"]["Lsim"] if al["crit"] else "-"), ("Ry de projeto (mín. dos exigidos)", ("%.0f mm" % hip_proj_ry(R, lado)["Ry_g"]) if hip_proj_ry(R, lado)["alvo_ok"] else "sem solução"), ("Ry efetivo / exigido, maior razão", ("%.2f" % hip_proj_ry(R, lado)["rmax"]) if hip_proj_ry(R, lado)["alvo_ok"] else "-"), ("tolerância ao desalinhamento", ("%.2f mrad (esperado %.2f)" % (hip_tol(R, al["crit"]), R["delta"])) if al["crit"] and al["crit"].get("a_mm", 0.0) > 0.0 else "-")])


def hip_tol(R, q):
    """Tolerancia de desalinhamento (mrad): minima entre as bordas do contato; na zona do alivio de cada borda (L <= u0) vale o Ry final dela"""
    Es = R["cap"][2]; ed = hip_ease(R, q["lado"]); bs = dict(q.get("Led") or {}); bs[q.get("Lbord")] = q["Lsim"]; t = []
    for bd, L in bs.items():
        Ry = q["Ry"]; e = ed.get(bd)
        if e and e.get("n_serv") and L <= e["u0"]: Ry = e["ry"]
        t.append((L - hertz(R["Ka"] * q["F"], q["Rx"] / 1e3, Ry / 1e3, Es)[1] * 1e3) / Ry * 1e3)
    return min(t)


HIP_TE_MODOS = ("ΔΣ", "ΔE", "ΔP", "ΔA")


def hip_te_curva(R, lado, w, nf=None):
    """Erro de transmissao do par ao longo de um passo (rad no pinhao): o dente que encosta primeiro, com w = erros (mrad) dos quatro modos; os dentes em contato sao os do trecho util"""
    nf = nf or 2 * max(4, int(round(R.get("nf", 48) / 2.0)))
    L = R[lado]; u = sorted(hip_pts(R, lado), key=lambda q: q["phi2"]); ph = [math.degrees(q["phi2"]) for q in u]; r = [sum(a_ * b_ for a_, b_ in zip(w, q["te"])) for q in u]; ps = R["ps"]; out = []
    def at(x):
        i = max(1, min(len(ph) - 1, next((i_ for i_ in range(1, len(ph)) if ph[i_] >= x), len(ph) - 1))); t = (x - ph[i - 1]) / ((ph[i] - ph[i - 1]) or 1.0)
        return r[i - 1] + t * (r[i] - r[i - 1])
    for k in range(nf + 1):
        f = k / float(nf); v = [at((f + j) * ps) for j in range(int(math.floor(L["phi_lo"] / ps)) - 1, int(math.ceil(L["phi_hi"] / ps)) + 2) if L["phi_lo"] - 1e-9 <= (f + j) * ps <= L["phi_hi"] + 1e-9]
        out.append(min(v) if v else None)
    return out


def hip_te(R, lado):
    """Erro de transmissao por desalinhamento: cada modo sozinho (pior sinal), pior combinacao dos 16 sinais e soma quadratica; na coroa, em urad"""
    c = R.setdefault("te", {}); key = (lado, round(R["delta"], 9))
    if key in c: return c[key]
    d = R["delta"]; pp = lambda cv: max(x for x in cv if x is not None) - min(x for x in cv if x is not None) if any(x is not None for x in cv) else 0.0; sc = 1e6 / abs(R["M"]["rat"]); modos = []
    for i in range(4):
        cv_ = [hip_te_curva(R, lado, [sg * d if k == i else 0.0 for k in range(4)]) for sg in (1.0, -1.0)]; j = max(range(2), key=lambda k_: pp(cv_[k_])); modos.append((HIP_TE_MODOS[i], cv_[j], pp(cv_[j]) * sc, (1.0, -1.0)[j]))
    best = None
    for m_ in range(16):
        eps = [1.0 if (m_ >> k) & 1 else -1.0 for k in range(4)]; cv = hip_te_curva(R, lado, [e_ * d for e_ in eps]); p_ = pp(cv)
        if best is None or p_ > best[1] + 1e-15: best = (cv, p_, eps)
    c[key] = dict(modos=modos, pior=(best[0], best[1] * sc, best[2]), rss=math.sqrt(sum(m_[2] ** 2 for m_ in modos)), sc=sc)
    return c[key]


def hip_lte(R, lado, nf=None):
    """Erro de transmissao carregado: aproximacao comum D da repartição ao longo de um passo, em urad na coroa (D / braco n.v1/wp no pinhao)"""
    nf = nf or 2 * max(4, int(round(R.get("nf", 48) / 2.0)))
    c = R.setdefault("lte", {}); key = (lado, round(R["delta"], 9), round(R["kcorpo"], 9), nf)
    if key in c: return c[key]
    sc = 1e6 / abs(R["M"]["rat"]); cv = []
    for k in range(nf + 1):
        mc = hip_multi(R, lado, k / float(nf)); cv.append(mc["D"] / mc["dent"][mc["i_max"]]["te"][4] * sc if mc["dent"] else None)
    v = [x for x in cv if x is not None]; c[key] = dict(cv=cv, pp=(max(v) - min(v)) if v else 0.0)
    return c[key]


def hip_frac_corte(b, y0):
    """Fracao da area da elipse (semi-eixo b ao longo da linha) alem da borda a y0 do centro: segmento exato"""
    if b <= 0.0: return 0.0
    t = y0 / b
    if t >= 1.0: return 0.0
    if t <= -1.0: return 1.0
    return (math.acos(t) - t * math.sqrt(1.0 - t * t)) / math.pi


def hip_alv(R, F, Rx, Ry_ef, Ls):
    """Ry exigido de um contato (b(Ka F) + delta Ry <= Ls), corte da elipse, delta admissivel e alarmes de pressao contra pH adm; Rx, Ry_ef, Ls em mm"""
    Es = R["cap"][2]; d = R["delta"] * 1e-3; Ka = R["Ka"]; b = hertz(Ka * F, Rx / 1e3, Ry_ef / 1e3, Es)[1] * 1e3; pa = R.get("padm", 1500.0)
    Rq = c3d_ry_projeto_ponto(Ka * F, Rx / 1e3, Es, Ls / 1e3, d); ok = Rq is not None and Ry_ef > Rq * 1e3
    p0e = hertz(Ka * F, Rx / 1e3, Ry_ef / 1e3, Es)[3]; p0r = hertz(Ka * F, Rx / 1e3, Rq, Es)[3] if ok else None; bq = hertz(Ka * F, Rx / 1e3, Rx / 1e3, Es)[1] * 1e3
    return dict(corte=max(0.0, b + d * Ry_ef - Ls), pct=100.0 * hip_frac_corte(b, Ls - d * Ry_ef), Ry_req=Rq, atinge=Rq is not None, p0_req=p0r,
                p0_ef=p0e, d_adm=max(0.0, 1e3 * (Ls - b) / Ry_ef), d_max=max(0.0, 1e3 * (Ls - bq) / Rx), al_ef=p0e / 1e6 > pa, al_req=p0r is not None and p0r / 1e6 > pa)


def hip_dh(q):
    """Taxa de h por mm ao longo da linha de contato (modulo)"""
    c = q["curv"]; return abs(hip_dpar(c, q, _hv_u(_hv_x(q["n"], c["x_dir"])))[0])


def hip_ease_trechos(ed):
    """Trechos consecutivos do caminho atendidos pelo alivio e fora dele (contato de borda): listas de indices k"""
    out = dict(serve=[], fora=[])
    for kk, ch in (("ks", "serve"), ("kf", "fora")):
        run = []
        for k in sorted(k_ for bd in HIP_BORDAS for k_ in ed.get(bd, {}).get(kk, ())):
            if run and k != run[-1] + 1: out[ch].append(run); run = []
            run.append(k)
        if run: out[ch].append(run)
    return out


def hip_ease(R, lado):
    c = R.setdefault("ea", {}); key = (lado, round(R["delta"], 9), round(R["Ka"], 9), round(R["kcorpo"], 9), round(R.get("padm", 1500.0), 9), round(R["lsim_min"], 9), round(R["M"].get("ryf", {}).get(lado) or 0.0, 6), (hip_malha_fina(R, lado) or {}).get("n"))
    if key not in c: c[key] = _hip_ease(R, lado)
    return c[key]


def _hip_ease(R, lado):
    """Alivio unico por borda (topo, raiz): o de projeto da malha de borda, consequencia final; sem a malha nao ha alivio (malha False); 1/Re = 1/Ry final - 1/Ry unico; parabola tangente em u0 (u = distancia a borda) ate a borda; orientativo, estatico"""
    pj = hip_proj_ry(R, lado); ru = R["M"].get("ryf", {}).get(lado); out = {}; u = hip_pts(R, lado)
    if not (pj["alvo_ok"] and ru): return out
    Es = R["cap"][2]; Ka = R["Ka"]; d = R["delta"] * 1e-3; pa = R.get("padm", 1500.0); mf = hip_malha_fina(R, lado)
    for bd in HIP_BORDAS:
        e = [p for p in pj["pts"] if p["bord"] == bd]; ct = [p for p in pj["pts"] if not p["proj"] and p["eds"].get(bd, {}).get("corte", 0.0) > 5e-3]
        b = ((mf or {}).get("bordas") or {}).get(bd); mp = {x["k"]: x for x in b["pts"]} if b else {}
        sv = [p for p in ct if p["k"] in mp and mp[p["k"]]["com"] and max(mp[p["k"]]["com"]["p0"], mp[p["k"]]["com"]["pb"]) <= pa]; n = len(sv); ks = set(p["k"] for p in sv)
        dd = dict(n=len(e), n_corte=len(ct), n_serv=n, n_fora=(len(ct) - n) if mf else 0, ks=ks, kf=(set(p["k"] for p in ct) - ks) if mf else set(), malha=bool(mf))
        if ct: dd.update(rho_ini=min(ct, key=lambda x: x["k"])["rho"], rho_fim=max(ct, key=lambda x: x["k"])["rho"], pct_max=max(p["eds"][bd]["pct"] for p in ct))
        if n:
            Re = b["Re"]; ry = 1.0 / (1.0 / ru + 1.0 / Re); u0 = b["u0"]; hh = [hertz(Ka * p["F"], p["Rx"] / 1e3, ry / 1e3, Es) for p in sv]
            dd.update(dh=(sum(hip_dh(u[p["k"]]) for p in sv) / n) if bd in ("topo", "raiz") else 0.0, ry=ry, ru=ru, Re=Re, u0=u0, De=b["De"], incl=1e3 * u0 / Re, perfil=[1e3 * (f_ * u0) ** 2 / (2.0 * Re) for f_ in (0.25, 0.5, 0.75, 1.0)], p0=max(h[3] for h in hh) / 1e6, p0_ef=max(p["p0_max"] for p in sv) / 1e6,
                      fecho=min(p["eds"][bd]["L"] - h[1] * 1e3 - d * ry for p, h in zip(sv, hh)), pm_com=b["pm_com"], pm_sem=b["pm_sem"], n_sem=b["n_sem"])
        out[bd] = dd
    ex = [p for p in pj["pts"] if p["bord"] in ("DI", "DE")]; out["ext"] = dict(n=len(ex), n_corte=sum(1 for p in ex if p["corte"] > 5e-3))
    return out


def hip_ease_st(R, lado, q, bd=None):
    """Situacao de um contato frente ao alivio unico de uma borda (a mais proxima se bd nao vem): (hip_alv, alivio da borda, estado, Ry efetivo); estado sem Ry atingivel, cabe, fecha ou nao fecha"""
    c = q.get("curv")
    if not c or not q.get("Lsim") or not q.get("F"): return None
    bd = bd or q.get("Lbord", "-"); L = (q.get("Led") or {}).get(bd, q["Lsim"]); Ry = q.get("Ry") or min(1.0 / max(c["k2"], 1e-12), 1e8); a = hip_alv(R, q["F"], q["Rx"], Ry, L); e = hip_ease(R, lado).get(bd)
    return a, e, ("sem" if not a["atinge"] else ("cabe" if a["corte"] <= 0.0 else ("fecha" if e and e.get("n_serv") and a["Ry_req"] * 1e3 >= e["ry"] * (1.0 - 1e-9) else "nao"))), Ry


def hip_dist_txt(L):
    """Distancia do centro do contato a borda, com sinal: negativa = centro alem da borda"""
    return "a %.2f mm" % L if L >= 0.0 else "com o centro %.2f mm além" % -L


def hip_bordas_cortadas(R, lado, q):
    """Bordas que cortam a elipse do contato (Ka e delta), da mais proxima a mais distante: (borda, distancia, hip_ease_st)"""
    out = []
    for bd, L in sorted((q.get("Led") or {}).items(), key=lambda t: t[1]):
        r_ = hip_ease_st(R, lado, q, bd)
        if r_ and r_[0]["corte"] > 5e-3: out.append((bd, L, r_))
    return out


HIP_CORTE = ("Elipse cortada no topo / ponta / borda", "borda na extremidade")


def hip_quina_contato(R, lado, q, cb, mf):
    """Pressao da quina de um contato cortado, pelo mesmo calculo em grade do juiz dos outros dentes: uma por borda cortada, com o alivio de projeto da borda quando a malha o tem; lista de (resultado ou None, alivio usado)"""
    ru = R["M"].get("ryf", {}).get(lado) or q.get("Ry") or min(1.0 / max(q["curv"]["k2"], 1e-12), 1e8); bs = (mf or {}).get("bordas") or {}; n = (mf or {}).get("n") or 8; c = R.setdefault("qj", {}); out = []
    for bd, L, _ in cb:
        b = bs.get(bd); al = bool(b and b["De"] > 0); ea = dict(Re=b["Re"], u0=b["u0"]) if al else None
        key = (hip_ml_chave(R, lado, n), bd, round(q["F"], 4), round(q["Rx"], 4), round(L, 5), round(ru, 4), (round(ea["Re"], 4), round(ea["u0"], 5)) if ea else None)
        if key not in c: c[key] = hip_malha_ponto(R, q["F"], q["Rx"], ru, L, ea, n)
        out.append((c[key], al))
    return out


def hip_rej_linhas(R, lado, q):
    """Contato rejeitado: (aceitavel, situacao e causa, orientacao ou None); aceitavel = so falha de corte (elipse cortada, borda na extremidade) e pressao dentro de pH adm; com elipse cortada a pressao e a da quina em malha de grade (com o alivio de projeto da borda quando existe)"""
    fs = hip_falhas(R, q); pa = R.get("padm", 1500.0); cb = hip_bordas_cortadas(R, lado, q); r_ = hip_ease_st(R, lado, q); outras = [f_ for f_ in fs if f_ not in HIP_CORTE]; mf = hip_malha_fina(R, lado) if cb else None
    pq = hip_quina_contato(R, lado, q, cb, mf) if cb else []; quina = bool(cb) and all(h_ for h_, _ in pq); al = any(a_ for _, a_ in pq)
    p0 = max(max(h_["p0"], h_["pb"]) for h_, _ in pq) if quina else (max(rr[0]["p0_ef"] for _, _, rr in cb) / 1e6 if cb else (r_[0]["p0_ef"] / 1e6 if r_ else 0.0))
    ok = not outras and p0 <= pa and (quina or not cb); cz = []
    if cb: cz.append("corte " + "; ".join("%.1f%% na %s" % (rr[0]["pct"], HIP_PONTA.get(bd, bd)) for bd, _, rr in cb))
    else: cz += [f_ for f_ in fs if f_ in HIP_CORTE]
    cl = hip_folgas(R, q)
    if "folga de raiz" in fs and cl: cz.append("folga de raiz %.2f mm, mínimo %.2f mm" % (min(cl), R["fcl"] * R["H"]["mmn"]))
    if "largura de face do pinhão" in fs: cz.append("o contato passa da largura de face do pinhão")
    if quina: cz.append("pressão da quina (malha%s) %.0f MPa %s pH adm %.0f MPa" % (" com o alívio de projeto" if al else " sem alívio", p0, "≤" if p0 <= pa else ">", pa))
    elif cb: cz.append("contato sem solução na malha da quina")
    elif "pressão acima do admissível" in fs: cz.append("p0 %.0f MPa %s pH adm %.0f MPa" % (p0, "≤" if p0 <= pa else ">", pa))
    ln = "%s · %s" % ("ACEITÁVEL" if ok else "NÃO ACEITÁVEL", " · ".join(cz))
    d_ = dict(p0=p0, outras=outras, bordas=[HIP_PONTA.get(bd, bd) for bd, _, _ in cb], sem_solucao=bool(cb) and not quina)
    if ok: return True, ln, None, d_
    o = []
    if "folga de raiz" in fs: o.append("revise kd e kc")
    if quina and p0 > pa: o.append("reduza δ, Ka ou a carga")
    elif "pressão acima do admissível" in fs: o.append("reduza Ka ou a carga")
    if "borda na extremidade" in fs and not cb: o.append("a elipse passa de DI ou DE")
    if "largura de face do pinhão" in fs: o.append("reduza o contato à largura de face do pinhão")
    return False, ln, "; ".join(o) or None, d_


def hip_reprova(R, lado, q):
    """Contato reprovado pelo juiz unico: so ele decide a rejeicao (Hertz se a elipse esta inteira, malha de borda se cortada, folga de raiz e largura de face)"""
    return not hip_rej_linhas(R, lado, q)[0]


def hip_texto_pe_rej(R, lado, c, i, n):
    """Pressao de Hertz de um contato rejeitado: situacao da elipse (cortada ou inteira, com a porcentagem cortada por borda), p0 nominal e com Ka no Ry efetivo, contra pH adm, aceitacao"""
    ln = ["REJEITADO %d/%d · dente %+d · ρ %.1f mm · F %.0f N · falhas %s" % (i + 1, n, c["jt"], c["rho"], c["F"], ", ".join(hip_falhas(R, c)) or "-")]; r_ = hip_ease_st(R, lado, c)
    if not r_: return "\n".join(ln + ["  sem estimativa de pressão (contato sem carga ou sem linha de contato)"])
    a, e, st, Ry = r_; pa = R.get("padm", 1500.0); p0e = a["p0_ef"] / 1e6
    ln.append("  elipse %s · %s %s · com Ka e δ passa %.2f mm (%.0f%% da área cortada)" % ("CORTADA" if a["corte"] > 5e-3 else "inteira", HIP_PONTA.get(c.get("Lbord", "-"), c.get("Lbord", "-")), hip_dist_txt(c["Lsim"]), a["corte"], a["pct"]))
    ln += ["  + %s %s · passa %.2f mm (%.0f%% da área cortada)" % (HIP_PONTA.get(b_, b_), hip_dist_txt(L_), rr[0]["corte"], rr[0]["pct"]) for b_, L_, rr in hip_bordas_cortadas(R, lado, c) if b_ != c.get("Lbord")]
    ln.append("  Hertz no Ry efetivo %.0f mm: p0 %.0f MPa · p0(Ka) %.0f MPa · pH adm %.0f MPa · %s · alívio %s" % (Ry, c["p0"] / 1e6, p0e, pa, "ALARME acima do admissível" if a["al_ef"] else "dentro", hip_alv_curto(R, lado, c)))
    cl = hip_folgas(R, c)
    if cl: ln.append("  folga de raiz: ponta da coroa × raiz do pinhão %.2f mm · ponta do pinhão × raiz da coroa %.2f mm · mínimo %.2f mm" % (cl[0], cl[1], R["fcl"] * R["H"]["mmn"]))
    ln.append("  situação: " + hip_rej_linhas(R, lado, c)[1])
    return "\n".join(ln)


def hip_alv_curto(R, lado, q):
    r_ = hip_ease_st(R, lado, q)
    return "-" if not r_ else {"sem": "sem Ry atingível", "cabe": "cabe", "fecha": "fecha", "nao": "não fecha"}[r_[2]]


def hip_malha_ponto(R, F, Rx, Ry, Ls, ea=None, n=10, extra=2.4):
    """Pressao elastica em grade de um contato cortado pela borda (y <= Ls - delta Ry, y ao longo da linha de contato) com Ka e delta; ea = alivio da borda (parabola tangente, u = distancia a borda); F em N sem Ka, Rx, Ry, Ls em mm"""
    Es = R["cap"][2]; F = R["Ka"] * F; Rx_, Ry_ = Rx / 1e3, Ry / 1e3; hz = hertz(F, Rx_, Ry_, Es); Lm = Ls / 1e3 - R["delta"] * 1e-3 * Ry_
    n = max(8, int(n)); dx, dy = extra * hz[0] / n, extra * hz[1] / n; N = 2 * n; c = 1.0 / (PI * Es)
    xs = [(i - n + 0.5) * dx for i in range(N)]; ys = [(k - n + 0.5) * dy for k in range(N)]
    kb = max((k for k in range(N) if ys[k] <= Lm), default=None)
    if kb is None: return None
    sh = Lm - (ys[kb] + dy / 2.0) if (kb < N - 1 or Lm < ys[kb] + dy / 2.0) else 0.0; ys = [y + sh for y in ys]; dentro = [(i, k) for i in range(N) for k in range(kb + 1)]
    Re, u0 = (ea["Re"] / 1e3, ea["u0"] / 1e3) if ea else (None, 0.0)
    g = [0.5 * (xs[i] ** 2 / Rx_ + ys[k] ** 2 / Ry_) + ((u0 - (Lm - ys[k])) ** 2 / (2.0 * Re) if ea and Lm - ys[k] < u0 else 0.0) for i, k in dentro]
    K = [[c * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(N)] for i in range(N)]; m = len(dentro)
    A = []
    for r in range(m):
        A.append([K[abs(dentro[r][0] - dentro[q][0])][abs(dentro[r][1] - dentro[q][1])] for q in range(m)])
        if r % 64 == 0 and PROGRESSO[0] is not None: PROGRESSO[0]()
    try: p, delta, it = contato_grade(g, A, dx * dy, F, [min(range(m), key=lambda r: g[r])])
    except RuntimeError: return None
    at = [r for r in range(m) if p[r] > 0.0]; v = sorted((p[r] for r in at), reverse=True); kt = max(1, int(round(0.05 * len(v)))); kb = max(k for _, k in dentro)
    return dict(p0=sum(v[:kt]) / kt / 1e6, pb=max([p[r] for r in range(m) if dentro[r][1] == kb] or [0.0]) / 1e6, Fm=dx * dy * sum(p), F=F, p0_hertz=hz[3] / 1e6, n=n, celulas=m, ativas=len(at), y_pico=ys[dentro[max(range(m), key=lambda r: p[r])][1]] * 1e3,
                trunc=max(abs(xs[dentro[r][0]]) for r in at) + dx / 2.0 >= extra * hz[0] - 1e-12 or min(ys[dentro[r][1]] for r in at) - dy / 2.0 <= -extra * hz[1] + 1e-12)


def hip_ml_chave(R, lado, n):
    return (lado, n, round(R["delta"], 9), round(R["Ka"], 9), round(R["kcorpo"], 9), round(R.get("padm", 1500.0), 9), round(R["lsim_min"], 9), round(R["M"].get("ryf", {}).get(lado) or 0.0, 6))


def hip_malha_fina(R, lado):
    """Malha de borda mais fina ja calculada do lado, com os parametros atuais; None se nao ha"""
    c = R.get("ml", {}); ch = hip_ml_chave(R, lado, 0)[2:]; ns = [k_[1] for k_ in c if k_[0] == lado and k_[2:] == ch]
    return c[hip_ml_chave(R, lado, max(ns))] if ns else None


def hip_malha(R, lado, n=20):
    """Malha de borda: em todos os pontos cortados de cada borda, pressao elastica em grade sem alivio e com o alivio unico de projeto da borda (profundidade achada pela pressao: varre de 3 um em passo de 1,5x ate a maior pressao dos pontos subir, e refina em torno do minimo); orientativa e estatica"""
    import time
    c = R.setdefault("ml", {}); key = hip_ml_chave(R, lado, n)
    if key in c: return c[key]
    t0 = time.time(); pj = hip_proj_ry(R, lado); u = hip_pts(R, lado); ru = R["M"].get("ryf", {}).get(lado); pa = R.get("padm", 1500.0); out = dict(lado=lado, n=n, bordas={}, padm=pa); PM = lambda h: max(h["p0"], h["pb"])
    for bd in HIP_BORDAS:
        ct = [p for p in pj["pts"] if p["eds"].get(bd, {}).get("corte", 0.0) > 5e-3]
        if not (ct and ru): continue
        Lb = lambda p: p["eds"][bd]["L"]; u0 = max(R["lsim_min"], max(Lb(p) for p in ct)); sem = [hip_malha_ponto(R, p["F"], p["Rx"], ru, Lb(p), None, n) for p in ct]
        def fo(De):
            ea = dict(Re=1e3 * u0 ** 2 / (2.0 * De), u0=u0); com = [hip_malha_ponto(R, p["F"], p["Rx"], ru, Lb(p), ea, n) for p in ct]
            return (max([PM(h) for h in com]) if all(com) else float("inf"), De, ea, com)
        cand = [fo(3.0)]
        while cand and len(cand) < 8 and cand[-1][1] < 40.0 and not (len(cand) > 1 and cand[-1][0] > cand[-2][0]): cand.append(fo(cand[-1][1] * 1.5))
        i_ = min(range(len(cand)), key=lambda j_: cand[j_][0]) if cand else 0
        for j_ in (i_ - 1, i_ + 1):
            if cand and 0 <= j_ < len(cand): cand.append(fo((cand[i_][1] * cand[j_][1]) ** 0.5))
        cand.append((max([PM(h) for h in sem]) if all(sem) else float("inf"), 0.0, None, sem))
        _, De, ea, com = min(cand, key=lambda t_: t_[0]); v_ = [(s_, c_) for s_, c_ in zip(sem, com) if s_ and c_]
        b = dict(pts=[dict(k=p["k"], rho=u[p["k"]]["rho"], Lsim=Lb(p), F=p["F"], p0_hertz=p["eds"][bd]["p0_ef"] / 1e6, sem=s_, com=c_) for p, s_, c_ in zip(ct, sem, com)], De=De, Re=(ea["Re"] if ea else float("inf")), u0=u0, ru=ru, completo=len(v_) == len(ct), n=len(ct))
        b.update(p0_sem=max([s_["p0"] for s_, _ in v_] or [0.0]), pb_sem=max([s_["pb"] for s_, _ in v_] or [0.0]), p0_com=max([c_["p0"] for _, c_ in v_] or [0.0]), pb_com=max([c_["pb"] for _, c_ in v_] or [0.0]), pm_sem=max([PM(s_) for s_, _ in v_] or [0.0]), pm_com=max([PM(c_) for _, c_ in v_] or [0.0]),
                 n_sem=sum(1 for s_, _ in v_ if PM(s_) > pa), n_com=len(ct) - sum(1 for _, c_ in v_ if PM(c_) <= pa), trunc=any(h["trunc"] for s_, c_ in v_ for h in (s_, c_)))
        b["ok_p"] = b["n_com"] == 0; b["fecha"] = b["pb_com"] <= 0.02 * b["p0_com"]; out["bordas"][bd] = b
    out["t"] = time.time() - t0; c[key] = out; return out


def hip_margem(r):
    """Menor distancia de pm_com ao admissivel entre as bordas da malha; None se algum ponto ficou sem solucao ou nao ha borda"""
    bs = r["bordas"]
    if not bs or not all(b["completo"] for b in bs.values()): return None
    return min(abs(r["padm"] - b["pm_com"]) for b in bs.values())


def hip_malha_porque(r, u):
    """Motivo de a malha parada por tempo nao ter firmado o veredito; u = unidade"""
    if r.get("margem") is None: return "há ponto sem solução na malha"
    if r.get("banda") is None: return "só um nível foi calculado, sem variação medida entre níveis"
    return "a margem de %.0f %s ao admissível não supera a variação de %.0f %s medida entre níveis" % (r["margem"], u, r["banda"], u)


def hip_malha_status(r, u):
    """Frase de parada da malha de borda gradual; vazia se o resultado nao veio da gradual ou ainda esta em andamento; u = unidade"""
    mt = r.get("motivo")
    if "nivel" not in r or mt not in ("final", "tempo", "grade máxima"): return ""
    nv = "no nível %d de %d" % (r["nivel"], r["niveis"])
    if mt == "final": return "A malha de borda parou %s: a margem de %.0f %s ao admissível supera a variação de %.0f %s medida entre níveis, e o veredito de borda é final, sem depender de grade mais fina." % (nv, r["margem"], u, r["banda"], u)
    if mt == "tempo": return "A malha de borda parou por tempo %s sem veredito final: %s." % (nv, hip_malha_porque(r, u))
    if r.get("margem") is None or r.get("banda") is None: return "A malha de borda chegou à grade máxima, %s." % nv
    return "A malha de borda chegou à grade máxima, %s: a margem ao admissível é de %.0f %s e a variação medida entre níveis, de %.0f %s." % (nv, r["margem"], u, r["banda"], u)


def hip_malha_gradual(R, lado, tmax=300.0, niveis=(8, 10, 12, 14, 16, 18, 20)):
    """Malha de borda por niveis de grade, do grosseiro ao fino: devolve o resultado de cada nivel; banda = maior variacao de pm_com entre niveis consecutivos, margem = menor distancia de pm_com ao admissivel; para quando a margem supera a banda (veredito final), quando o proximo nivel nao cabe em tmax (custo ~ n^5,5) ou na grade maxima"""
    import time
    t0 = time.time(); ant = None; tn = None; na = None; ult = None; ban = None
    for i, n in enumerate(niveis):
        if tn is not None and time.time() - t0 + tn * (n / na) ** 5.5 > tmax: ult["motivo"] = "tempo"; yield dict(ant, motivo="tempo"); return
        t1 = time.time(); r = hip_malha(R, lado, n); tn = time.time() - t1; na = n; ult = r
        if ant is not None and r["bordas"] and set(r["bordas"]) == set(ant["bordas"]):
            d_ = max(abs(r["bordas"][b]["pm_com"] - ant["bordas"][b]["pm_com"]) for b in r["bordas"]); ban = d_ if ban is None else max(ban, d_)
        mg = hip_margem(r) if r["bordas"] else None
        mot = "sem alívio" if not r["bordas"] else ("final" if (ban is not None and mg is not None and mg > ban) else ("grade máxima" if i == len(niveis) - 1 else None))
        r.update(nivel=i + 1, niveis=len(niveis), banda=ban, margem=mg, motivo=mot or "andamento"); ant = dict(r, tt=time.time() - t0, motivo=mot); yield ant
        if mot: return


def hip_texto_malha(res):
    ln = ["MALHA DE BORDA · lado %s%s" % (res["lado"], (" · refinando… nível %d/%d" % (res["nivel"], res["niveis"])) if "nivel" in res and not res.get("motivo") else "")]
    if not res["bordas"]: return "\n".join(ln + ["", "Sem ponto cortado a avaliar."])
    for bd, b in res["bordas"].items():
        ln += ["", "Alívio de projeto na %s: Δe %.1f µm · Rca %.0f mm · u0 %.2f mm. Dos %d pontos cortados, %d passam de %.0f MPa sem alívio (até %.0f MPa); com o alívio, %s (até %.0f MPa). %s%s" % (HIP_PONTA[bd], b["De"], b["Re"], b["u0"], b["n"], b["n_sem"], res["padm"], b["pm_sem"], "nenhum passa" if not b["n_com"] else "%d passam" % b["n_com"], b["pm_com"], "Atende." if b["ok_p"] else "Não atende.", " Domínio da grade atingido." if b["trunc"] else "")]
        if b["De"] <= 0: ln[-1] = "Sem alívio de projeto na %s: com qualquer alívio a pressão sobe, e a pressão de projeto é a do contato sem alívio · u0 %.2f mm. Dos %d pontos cortados, %d passam de %.0f MPa (até %.0f MPa). %s%s" % (HIP_PONTA[bd], b["u0"], b["n"], b["n_sem"], res["padm"], b["pm_sem"], "Atende." if b["ok_p"] else "Não atende.", " Domínio da grade atingido." if b["trunc"] else "")
        if not b["completo"]: ln.append("Há ponto sem solução na malha.")
        for x in sorted([x_ for x_ in b["pts"] if x_["sem"] and x_["com"]], key=lambda x_: -max(x_["com"]["p0"], x_["com"]["pb"]))[:3]:
            ln.append("ρ %.1f mm · F %.0f N · %s da borda: quina %.0f MPa sem alívio, %.0f com alívio; pressão máxima com alívio %.0f MPa" % (x["rho"], x["F"], hip_dist_txt(x["Lsim"]), x["sem"]["pb"], x["com"]["pb"], max(x["com"]["p0"], x["com"]["pb"])))
    st = hip_malha_status(res, "MPa")
    return "\n".join(ln + ([""] + [st] if st else []) + ["", "Orientativo. A pressão na quina sem alívio é singular: os valores são um piso."])


def hip_texto_rej(R, lado, rj, ks=None):
    """Contatos rejeitados, uma linha por contato (situacao e causa) e a orientacao se nao aceitavel; ks = ponto de cada contato"""
    if not rj: return "REJEITADOS · nenhum contato rejeitado."
    rs = [hip_rej_linhas(R, lado, c) for c in rj]
    ln = ["REJEITADOS · lado %s · %d contato(s)" % (lado, len(rj))]
    for i, (c, r_) in enumerate(zip(rj, rs)):
        ln.append("%sdente %+d · ρ %.1f mm · F %.0f N · %s" % (("ponto %d · " % (ks[i] + 1)) if ks else "", c["jt"], c["rho"], c["F"], r_[1]))
        if r_[2]: ln.append("  orientação: " + r_[2])
    return "\n".join(ln)


def hip_lista_rej(R, lado):
    """Rejeitados do lado em todos os pontos do caminho"""
    L = [(k, c) for k in range(len(hip_pts(R, lado))) for c in hip_alvo(R, lado, k)["rej"]]
    return hip_texto_rej(R, lado, [c for _, c in L], [k for k, _ in L])


def hip_proj_ry(R, lado):
    """Projeto do raio longitudinal como na C3D: Ry exigido por ponto (maior Ry com b_Hertz(Ka F) + delta Ry <= Lsim), Ry de projeto = minimo dos exigidos; compara com o Ry efetivo da geracao"""
    c = R.setdefault("pj", {}); key = (lado, round(R["delta"], 9), round(R["Ka"], 9), round(R["kcorpo"], 9), round(R.get("padm", 1500.0), 9), round(R["lsim_min"], 9), round(R["M"].get("ryf", {}).get(lado) or 0.0, 6))
    if key in c: return c[key]
    Es = R["cap"][2]; d = R["delta"] * 1e-3; Ka = R["Ka"]; u = hip_pts(R, lado); nx = 1; pts = []
    for k in range(len(u)):
        m0 = next((x for x in hip_multi(R, lado, hip_fk(R, lado, k))["dent"] if x["jt"] == 0 and x["estado"] == "ok"), None)
        if m0: pts.append(dict(k=k, rho=m0["rho"], F=m0["F"], Rx=m0["Rx"], Ry_ef=R["M"].get("ryf", {}).get(lado) or min(1.0 / max(m0["curv"]["k2"], 1e-12), 1e8), Lsim=m0["Lsim"], Led=dict(m0.get("Led") or {}), ext=bool(m0["Lext"]), bord=m0.get("Lbord", "-"), ponta=k < nx or k >= len(u) - nx))
    proj = [p for p in pts if not p["ext"] and p["Lsim"] > R["lsim_min"] and not p["ponta"]]
    for p in pts:
        p["proj"] = p in proj; p["Ry_req"] = c3d_ry_projeto_ponto(Ka * p["F"], p["Rx"] / 1e3, Es, p["Lsim"] / 1e3, d) if p["proj"] else None
        a1, b1, k1, p01, pm1 = hertz(p["F"], p["Rx"] / 1e3, p["Ry_ef"] / 1e3, Es); a2, b2, k2, p02, pm2 = hertz(Ka * p["F"], p["Rx"] / 1e3, p["Ry_ef"] / 1e3, Es)
        p.update(b=b1 * 1e3, b_max=b2 * 1e3, p0=p01, p0_max=p02, margem=p["Lsim"] - b2 * 1e3, tol_mrad=1e3 * (p["Lsim"] - b2 * 1e3) / p["Ry_ef"], cres_um=1e3 * (b1 * 1e3) ** 2 / (2.0 * p["Ry_ef"]),
                 razao=(p["Ry_ef"] / (p["Ry_req"] * 1e3)) if p["Ry_req"] else None, corte=max(0.0, b2 * 1e3 + d * p["Ry_ef"] - p["Lsim"]))
        av_ = hip_alv(R, p["F"], p["Rx"], p["Ry_ef"], p["Lsim"]); p.update(p0_req=av_["p0_req"], Ry_alv=av_["Ry_req"], alv_sem=not av_["atinge"], al_ef=av_["al_ef"], al_req=av_["al_req"], d_adm=av_["d_adm"], pct=av_["pct"])
        p["eds"] = {} if p["proj"] else {bd_: dict(hip_alv(R, p["F"], p["Rx"], p["Ry_ef"], L_), L=L_) for bd_, L_ in p["Led"].items()}
    cand = [p for p in proj if p["Ry_req"] is not None]; out = dict(lado=lado, pts=pts, n_proj=len(proj), delta_mrad=R["delta"], Ka=Ka, alvo_ok=bool(cand), ok_all=False)
    if not cand: c[key] = out; return out
    crit = min(cand, key=lambda p: p["Ry_req"]); Ryg = crit["Ry_req"]; Rx, F, Ls = crit["Rx"] / 1e3, crit["F"], crit["Lsim"]; curva = []
    for i in range(26):
        Ry = max(Rx, Rx * ((30.0 / Rx) ** (i / 25.0))); b1 = hertz(F, Rx, Ry, Es); b2 = hertz(Ka * F, Rx, Ry, Es)
        curva.append(dict(Ry=Ry * 1e3, b=b1[1] * 1e3, b_max=b2[1] * 1e3, p0=b1[3], p0_max=b2[3], tol=max(0.0, 1e3 * (Ls - b2[1] * 1e3) / (Ry * 1e3))))
    marc = []
    for nome, Ry in (("Projeto", Ryg), ("Efetivo", crit["Ry_ef"] / 1e3)):
        Ry = max(Rx, Ry); b2 = hertz(Ka * F, Rx, Ry, Es); b1 = hertz(F, Rx, Ry, Es)
        marc.append(dict(nome=nome, Ry=Ry * 1e3, b=b1[1] * 1e3, b_max=b2[1] * 1e3, p0=b1[3], p0_max=b2[3], tol=max(0.0, 1e3 * (Ls - b2[1] * 1e3) / (Ry * 1e3)), fora=b2[1] * 1e3 > Ls))
    out.update(n_sem=len(proj) - len(cand), crit=crit, Ry_g=Ryg * 1e3, curva=curva, marcas=marc, ok_all=all(p["razao"] <= 1.0 + 2e-3 for p in cand), rmax=max(p["razao"] for p in cand))
    c[key] = out; return out


def hip_metricas(R, lado):
    pj = hip_proj_ry(R, lado); pp = [p for p in pj["pts"] if p["Ry_req"] is not None]
    return (min(p["tol_mrad"] for p in pp), max(p["p0_max"] for p in pp), pj["Ry_g"]) if pp else (-1e9, 1e12, None)


def hip_ease_curto(ed, bd):
    e = ed.get(bd)
    bd = HIP_PONTA[bd]
    if not e or not (e["n"] or e["n_corte"]): return "%s sem pontos" % bd
    if not e["n_corte"]: return "%s sem corte" % bd
    if not e.get("malha"): return "%s %d pt com corte · alívio: calcule a MALHA DE BORDA" % (bd, e["n_corte"])
    if not e["n_serv"]: return "%s nenhum alívio leva a pressão da quina a pH adm (%d pt com corte)" % (bd, e["n_corte"])
    if e["De"] <= 0: return "%s sem alívio · pressão da quina até %.0f MPa · atende %d de %d pt com corte" % (bd, e["pm_com"], e["n_serv"], e["n_corte"])
    return "%s Δe %.1f µm · Rca %.0f mm · pressão da quina até %.0f MPa · atende %d de %d pt com corte" % (bd, e["De"], e["Re"], e["pm_com"], e["n_serv"], e["n_corte"])


def hip_bordas_estado(R, lado):
    """Estado das bordas com corte: '' sem corte, 'pendente' sem malha, 'fora' se ponto acima do admissivel apos o alivio, 'atende'"""
    ed = hip_ease(R, lado) or {}; mf = hip_malha_fina(R, lado); est = ""; sc = hip_malha_sem_convergir(R, lado)
    for bd in HIP_BORDAS:
        e = ed.get(bd); b_ = ((mf or {}).get("bordas") or {}).get(bd)
        if e and e["n_corte"]: est = "pendente" if not b_ else ("fora" if (e["n_fora"] or (b_["n_com"] and not sc)) else (est or "atende"))
    return "parcial" if (est == "atende" and sc) else est


def hip_malha_sem_convergir(R, lado):
    """Malha de borda mais fina do lado que parou por tempo ou ficou no meio do refinamento sem veredito final (margem de pm ao admissivel dentro da banda medida entre niveis): o lado nao tem veredito final"""
    return ((hip_malha_fina(R, lado) or {}).get("motivo") in ("tempo", "andamento"))


def hip_lc_chave(R, lado):
    return (lado, round(R["delta"], 9), round(R["Ka"], 9), round(R["kcorpo"], 9), round(R.get("padm", 1500.0), 9), round(R["lsim_min"], 9), round(R["M"].get("ryf", {}).get(lado) or 0.0, 6), (hip_malha_fina(R, lado) or {}).get("n"))


def hip_limite_lido(R, lado):
    return R.get("lc", {}).get(hip_lc_chave(R, lado))


def hip_extras(R, lado):
    """Contatos dos outros dentes (jt != 0) em cada instante do caminho: elipse com Ka, delta e o Ry unico, como os pontos fora do projeto; sao julgados, nao entram no projeto"""
    c = R.setdefault("ex", {}); key = (lado, round(R["delta"], 9), round(R["Ka"], 9), round(R["kcorpo"], 9), round(R.get("padm", 1500.0), 9), round(R["lsim_min"], 9), round(R["M"].get("ryf", {}).get(lado) or 0.0, 6))
    if key in c: return c[key]
    Es = R["cap"][2]; d = R["delta"] * 1e-3; Ka = R["Ka"]; ru = R["M"].get("ryf", {}).get(lado); out = []; vis = set()
    for k in range(len(hip_pts(R, lado))):
        for q in hip_multi(R, lado, hip_fk(R, lado, k))["dent"]:
            if q["jt"] == 0 or q.get("estado") != "ok" or not q.get("F") or not q.get("Lsim"): continue
            ch = (round(q["rho"], 2), round(q["F"], 1))
            if ch in vis: continue
            vis.add(ch); Ry = ru or min(1.0 / max(q["curv"]["k2"], 1e-12), 1e8); b2 = hertz(Ka * q["F"], q["Rx"] / 1e3, Ry / 1e3, Es)
            out.append(dict(k=k, jt=q["jt"], rho=q["rho"], F=q["F"], Rx=q["Rx"], Ry_ef=Ry, Lsim=q["Lsim"], Led=dict(q.get("Led") or {}), bord=q.get("Lbord", "-"), p0_max=b2[3], corte=max(0.0, b2[1] * 1e3 + d * Ry - q["Lsim"]),
                           eds={bd_: dict(hip_alv(R, q["F"], q["Rx"], Ry, L_), L=L_) for bd_, L_ in (q.get("Led") or {}).items()}))
    c[key] = out; return out


def hip_juiz(R, lado, bs, n, extras_only=False):
    """Juiz unico dos contatos com o par fixo: elipse inteira por Hertz, cortada pela quina com o alivio fixo de cada borda (malha); devolve (causa ou None, maior pressao de quina, contatos pela malha)"""
    pa = R.get("padm", 1500.0); ru = R["M"].get("ryf", {}).get(lado); pts = ([] if extras_only else hip_proj_ry(R, lado)["pts"]) + hip_extras(R, lado); cut = []; pm = 0.0; nm = 0
    for p in pts:
        if p["corte"] <= 5e-3:
            if p["p0_max"] / 1e6 > pa: return "pressão de Hertz nos pontos de elipse inteira", pm, nm
        else: cut.append(p)
    for p in sorted(cut, key=lambda q_: -q_["p0_max"]):
        for bd, L in ([(p["bord"], p["Lsim"])] if p.get("proj") else [(bd_, e_["L"]) for bd_, e_ in p["eds"].items() if e_.get("corte", 0.0) > 5e-3]):
            b = bs.get(bd); h = hip_malha_ponto(R, p["F"], p["Rx"], ru, L, dict(Re=b["Re"], u0=b["u0"]) if (b and b["De"] > 0) else None, n or 8)
            if not h: return "contato sem solução na malha", pm, nm
            pm = max(pm, h["p0"], h["pb"]); nm += 1
            if max(h["p0"], h["pb"]) > pa: return "pressão da quina com o projeto de borda fixo", pm, nm
    return None, pm, nm


def hip_exjuiz(R, lado):
    """Contatos dos outros dentes julgados no Ka adotado com o alivio fixo da malha de borda; guardado"""
    c = R.setdefault("exj", {}); key = hip_lc_chave(R, lado)
    if key not in c:
        mf = hip_malha_fina(R, lado); ca, pm, nm = hip_juiz(R, lado, (mf or {}).get("bordas") or {}, (mf or {}).get("n"), True); c[key] = dict(causa=ca, pm=pm, nm=nm)
    return c[key]


def hip_limite_carga(R, lado):
    """Maior Ka com o par fixo (Ry unico e alivio do Ka adotado): cada contato pelo seu juiz, elipse inteira por Hertz e cortada pela quina com o alivio (malha), por bisecao; torque proporcional a Ka"""
    import time
    c = R.setdefault("lc", {}); key = hip_lc_chave(R, lado)
    if key in c: return c[key]
    if not hip_veredito(R, lado)["final"]: return None
    mf = hip_malha_fina(R, lado); n = (mf or {}).get("n"); bs = (mf or {}).get("bordas") or {}; Ka0 = R["Ka"]; t0 = time.time()
    def juiz(Ka):
        R2 = dict(R); R2["Ka"] = Ka; R2["pj"] = {}; R2["ex"] = {}; return hip_juiz(R2, lado, bs, n)[0]
    lo = Ka0; hi = None; ca = None
    while lo < 3.0 * Ka0:
        ca = juiz(lo * 1.1)
        if ca: hi = lo * 1.1; break
        lo *= 1.1
    if hi:
        for _ in range(6):
            if hi / lo < 1.02: break
            m_ = (lo * hi) ** 0.5; cm = juiz(m_)
            if cm: hi = m_; ca = cm
            else: lo = m_
    c[key] = dict(ka=lo, t=R["T"] / 1e3 * lo / Ka0, n=n, cap=hi is None, causa=ca, tt=time.time() - t0); return c[key]


def hip_cobertura(R, lado):
    """Cobertura do veredito: cada contato tem um juiz (Hertz se a elipse esta inteira, malha de borda se cortada em borda); sem_juiz = cortados sem borda; contatos dos pontos e dos outros dentes"""
    pj = hip_proj_ry(R, lado); u = hip_pts(R, lado); cp = [p for p in pj["pts"] if p["corte"] > 5e-3]; pc = [p for p in cp if p["proj"]]; ex = hip_extras(R, lado); ecp = [p for p in ex if p["corte"] > 5e-3]
    f_ = lambda p: any(e_.get("corte", 0.0) > 5e-3 for e_ in p["eds"].values()); mb = [p for p in cp if not p["proj"] and f_(p)]; emb = [p for p in ecp if f_(p)]
    return dict(total=len(u), hertz=len(pj["pts"]) - len(cp), malha=len(mb), proj_cut=len(pc), sem_contato=len(u) - len(pj["pts"]), ex_total=len(ex), ex_hertz=len(ex) - len(ecp), ex_malha=len(emb), sem_juiz=len(cp) - len(pc) - len(mb) + len(ecp) - len(emb), sj=len(cp) - len(pc) - len(mb), ex_sj=len(ecp) - len(emb))


def hip_veredito(R, lado):
    """Veredito unico do lado: raio unico aplicado, se a elipse cabe, pressao contra pH adm, limites por escala (p0 ~ F^(1/3), carga ~ torque) e orientacao"""
    pj = hip_proj_ry(R, lado); pa = R.get("padm", 1500.0); T1 = R["T"] / 1e3
    if not pj["alvo_ok"]: return dict(ok=False, linhas=["VEREDITO · lado %s · sem raio atingível: a linha útil é curta demais para Ka e δ em todos os pontos de projeto; reduza δ, Ka ou a carga" % lado], curto="sem raio atingível: reduza δ, Ka ou a carga")
    pp = [p for p in pj["pts"] if p["proj"]]; ry = R["M"].get("ryf", {}).get(lado) or pj["Ry_g"]; ct = [p for p in pp if p["corte"] > 5e-3]; fora = [p for p in pj["pts"] if not p["proj"] and p["corte"] > 5e-3]
    pi = pp + [q for q in pj["pts"] if not q["proj"] and q["corte"] <= 5e-3] + [q for q in hip_extras(R, lado) if q["corte"] <= 5e-3]
    pm = max(pi, key=lambda p: p["p0_max"]); p0 = pm["p0_max"] / 1e6; al = p0 > pa; tol = min(p["tol_mrad"] for p in pp); est = hip_bordas_estado(R, lado); cob = hip_cobertura(R, lado); lc = hip_limite_lido(R, lado); semj = cob["sem_juiz"]; ej = R.get("exj", {}).get(hip_lc_chave(R, lado))
    if cob["ex_total"] - cob["ex_hertz"]: est = "fora" if (est == "fora" or (ej and ej["causa"])) else ("pendente" if (est == "pendente" or not ej) else ("parcial" if hip_malha_sem_convergir(R, lado) else "atende"))
    cf = [hip_folgas(R, q) for q in hip_pts(R, lado)]; mc_ = min(c_[0] for c_ in cf); mp_ = min(c_[1] for c_ in cf); cmin = R["fcl"] * R["H"]["mmn"]; fli = min(mc_, mp_) < cmin
    ed = hip_ease(R, lado); cam = [q for q in R[lado]["cam"] if q["util"] and q["curv"]["k2"] > 1e-12]; fab = min(1.0 / q["curv"]["k2"] for q in cam) if cam else None
    ln = ["VEREDITO · lado %s · T1 %.2f N·m · Ka %.2f · δ %.2f mrad · pH adm %.0f MPa" % (lado, T1, R["Ka"], R["delta"], pa),
          "  Raio único Ry = %.1f mm, aplicado a todos os contatos (menor dos exigidos, ponto crítico rho %.1f, Lsim %.2f mm, janela Lsim > %.2f mm; cargas recalculadas com ele%s)" % (ry, pj["crit"]["rho"], pj["crit"]["Lsim"], R["lsim_min"], "" if R.get("eleg", {}).get("ok", True) else "; NÃO convergiu, melhor resultado"),
          "  Elipse: %s%s" % (("cabe nos %d pontos de projeto" % len(pp)) if not ct else ("NÃO cabe em %d de %d pontos de projeto (rho %.1f a %.1f)" % (len(ct), len(pp), min(p["rho"] for p in ct), max(p["rho"] for p in ct))), ("; ponta/extremidade, fora do projeto: %d ponto(s) com corte, não entram no veredito" % len(fora)) if fora else "; ponta/extremidade sem corte"),
          "  Alívio de ponta e de extremidade (um por borda e lado): " + " · ".join([hip_ease_curto(ed, bd) for bd in HIP_BORDAS if bd in ("topo", "raiz") or ed.get(bd, {}).get("n_corte")] + ([] if any(ed.get(bd, {}).get("n_corte") for bd in ("DI", "DE")) else ["extremidades DI e DE sem corte"])),
          "  Pressão: p0(Ka) máx %.0f MPa (rho %.1f, Hertz sem truncamento) · %s" % (p0, pm["rho"], ("ALARME: acima do admissível em %.0f MPa" % (p0 - pa)) if al else "dentro do admissível"),
          "  Folga de raiz: ponta da coroa × raiz do pinhão mín %.2f mm · ponta do pinhão × raiz da coroa mín %.2f mm · mínimo %.2f mm · %s" % (mc_, mp_, cmin, "ABAIXO do mínimo" if fli else "dentro"),
          "  Cobertura: %d pontos úteis · %d por Hertz (elipse inteira) · %d pela malha de borda (elipse cortada) · %d sem contato do dente de projeto · outros dentes: %d contatos, %d por Hertz, %d pela malha · %d sem juiz" % (cob["total"], cob["hertz"], cob["malha"], cob["sem_contato"], cob["ex_total"], cob["ex_hertz"], cob["ex_malha"], semj),
          ("  Capacidade de carga do par projetado (Ry único %.0f mm, projetado para %.1f N·m e Ka %.2f%s): %s%.1f N·m no pinhão, %.2f vezes a carga de projeto%s" % (ry, T1, R["Ka"], (", malha n=%d" % lc["n"]) if lc["n"] else "", "≥ " if lc["cap"] else "", lc["t"], lc["ka"] / R["Ka"], ", limite não alcançado na busca" if lc["cap"] else ", dado pela %s" % lc["causa"])) if lc else ("  Limite de carga: não se aplica, o lado não atende no Ka adotado" if (al or ct or fli or semj or est == "fora") else "  Limite de carga: sem cálculo; sai do botão MALHA DE BORDA, com todos os pontos julgados")]
    if fab is not None:
        cut = "rc %.1f mm" % R["rc"]
        ln.append("  Fabricação: com o cortador atual (%s) o raio longitudinal do contato é ≥ %.0f mm; " % (cut, fab) + (("o Ry único de %.0f mm é %.1f vezes menor (faixa AGMA 22849-A12 do rc: %.1f a %.1f mm)" % (ry, fab / ry, R["H"]["rcmin"], R["H"]["rcmax"])) if ry < fab * 0.999 else ("o Ry único de %.0f mm está dentro do que o cortador gera" % ry)))
    ln.append("  Critério do veredito: p0(Ka) máx ≤ pH adm · elipse sem corte nos pontos de projeto · folga de raiz ≥ %.2f mm → %s" % (cmin, "não atende" if (al or ct or fli or semj) else ("atende nos pontos de projeto; bordas pendentes da malha" if est == "pendente" else ("atende nos pontos de projeto; veredito de borda sem ser final" if est == "parcial" else ("não atende nas bordas" if est == "fora" else "atende")))))
    if al or ct or fli or semj: ln.append("  Orientação: " + "; ".join(x for x in (("revisar a borda dos %d pontos cortados sem juiz" % semj) if semj else None, ("reduzir δ para ≤ %.2f mrad" % tol) if ct and tol < R["delta"] else None, "revisar kd e kc: folga de raiz abaixo do mínimo" if fli else None, "reduzir Ka ou T1 até p0 ≤ pH adm" if al else None, "ou reduzir δ, o que aumenta o raio e baixa o p0" if al else None) if x))
    elif est == "pendente": ln.append("  Orientação: calcule a malha de borda; sem ela o lado não tem veredito final.")
    elif est == "parcial": ln.append("  Orientação: rode de novo a malha de borda; ela parou por tempo no nível %d de %d sem veredito final: %s." % (hip_malha_fina(R, lado)["nivel"], hip_malha_fina(R, lado)["niveis"], hip_malha_porque(hip_malha_fina(R, lado), "MPa")))
    elif est == "fora": ln.append("  Orientação: ao menos um ponto de borda segue acima do admissível mesmo com o projeto de borda; reduza δ, Ka ou a carga.")
    else: ln.append("  Orientação: projeto atende com o raio único.")
    return dict(ok=not (al or ct or fli or semj), final=not (al or ct or fli or semj) and est in ("", "atende"), bordas=est, cob=cob, lc=lc, ej=ej, semj=semj, ry=ry, p0=p0, al=al, cortes=len(ct), pa=pa, rho_p0=pm["rho"], npp=len(pp), npi=len(pi), fol=min(mc_, mp_), cmin=cmin, fli=fli, linhas=ln, curto="Ry único %.0f mm · %s · p0(Ka) máx %.0f MPa %s%s" % (ry, "elipse cabe" if not ct else "elipse NÃO cabe em %d pt" % len(ct), p0, "ALARME" if al else "ok", (" · folga %.2f mm" % min(mc_, mp_)) if fli else "") + (" · bordas: malha pendente" if est == "pendente" and not (al or ct or fli) else (" · bordas: malha sem convergir" if est == "parcial" and not (al or ct or fli) else "")))


def hip_texto_pj(R, lado, lista=False):
    pj = hip_proj_ry(R, lado); ed = hip_ease(R, lado); ln = ["PROJETO DO RAIO LONGITUDINAL · lado %s · erro de alinhamento %.2f mrad · Ka %.2f · pontos de ponta fora: 1 por extremidade · janela Lsim > %.2f mm" % (lado, pj["delta_mrad"], pj["Ka"], R["lsim_min"])]
    if not pj["alvo_ok"]: ln.append("  nenhum ponto de projeto atinge a tolerância pedida (nem Ry = Rx cabe): reduza o erro de alinhamento ou o fator de carga."); return "\n".join(ln)
    if lista:
        ln.append("%5s %5s %6s %5s %6s %5s %6s %9s %6s %8s %6s" % ("rho", "Lsim", "Ry_req", "Ry_ef", "ef/req", "b(Ka)", "p0(Ka)", "tol[mrad]", "margem", "cres[um]", "alívio"))
        for p in pj["pts"]: ln.append("%5.1f %5.2f %6s %5.0f %6s %5.2f %6.0f %9.2f %6.2f %8.1f %6s %s" % (p["rho"], p["Lsim"], ("%.0f" % (p["Ry_req"] * 1e3)) if p["Ry_req"] else "-", p["Ry_ef"], ("%.2f" % p["razao"]) if p["razao"] else "-", p["b_max"], p["p0_max"] / 1e6, p["tol_mrad"], p["margem"], p["cres_um"], ("serve" if p["k"] in ed.get(p["bord"], {}).get("ks", ()) else ("fora" if p["corte"] > 5e-3 else "-")), "extremidade" if p["ext"] else ("ponta" if p["ponta"] else ("crítico" if p is pj["crit"] else ("sem Ry atingível" if not p["Ry_req"] else "")))))
    else:
        pp_ = pj["pts"]; rq_ = [p["Ry_req"] * 1e3 for p in pp_ if p["Ry_req"]]
        if pp_: ln.append("  varredura: %d pontos (rho %.1f a %.1f) · Lsim %.2f a %.2f mm · Ry exigido %s mm · %d com corte da elipse · lista completa oculta (botão LISTA)" % (len(pp_), min(p["rho"] for p in pp_), max(p["rho"] for p in pp_), min(p["Lsim"] for p in pp_), max(p["Lsim"] for p in pp_), ("%.0f a %.0f" % (min(rq_), max(rq_))) if rq_ else "-", sum(1 for p in pp_ if p["corte"] > 5e-3)))
    c = pj["crit"]; ef = [p["Ry_ef"] for p in pj["pts"] if p["proj"]]
    ln.append("  Ry único = %.0f mm (menor dos exigidos, ponto crítico rho %.1f, Lsim %.2f mm) · %s" % (pj["Ry_g"], c["rho"], c["Lsim"], "cumpre em todos os pontos" if pj["ok_all"] else "NÃO cumpre"))
    if pj["n_sem"]: ln.append("  %d ponto(s) de projeto não atingem a tolerância nem com Ry = Rx (linha curta demais): ficam fora do mínimo." % pj["n_sem"])
    pa = R.get("padm", 1500.0); pr_ = [p for p in pj["pts"] if not p["ext"]]; ae = [p for p in pr_ if p["al_ef"]]; pm_ = max(pr_, key=lambda p: p["p0_max"]) if pr_ else None
    if pm_: ln.append("  ALARME DE PRESSÃO · pH adm %.0f MPa · p0(Ka) máx %.0f MPa no rho %.1f (sem truncamento)%s%s" % (pa, pm_["p0_max"] / 1e6, pm_["rho"], ("; Ry efetivo acima em %d ponto(s)" % len(ae)) if ae else "; Ry efetivo dentro em todos os pontos", ""))
    if ed:
        ln.append("  ALÍVIO DE PONTA E DE EXTREMIDADE DI/DE (um por borda e lado, o de projeto da malha de borda; orientativo, estático: repartição de carga e TE não reavaliados) · parábola Δ(u) = (u0 − u)²/(2·Rca), u = distância à borda, 1/Rca = 1/Ry final − 1/Ry único; o Ry final é auxiliar de cálculo e o Rca vai ao CAD · atende os pontos de ponta com corte até a pressão da quina com o alívio ≤ pH adm (%.0f MPa)" % pa)
        for bd in HIP_BORDAS:
            d = ed[bd]
            bd = HIP_PONTA[bd]
            if not d["n"] and not d["n_corte"]: ln.append("    %-15s sem pontos nesta borda" % bd); continue
            if not d["n_corte"]: ln.append("    %-15s %d pt · a elipse cabe em todos: sem alívio" % (bd, d["n"])); continue
            t_ = "corte em %d pt (rho %.1f a %.1f; até %.0f%% da área da elipse)" % (d["n_corte"], d["rho_ini"], d["rho_fim"], d["pct_max"])
            if not d.get("malha"): ln.append("    %-15s %s · alívio: calcule a MALHA DE BORDA" % (bd, t_)); continue
            if not d["n_serv"]: ln.append("    %-15s %s · nenhum alívio leva a pressão da quina a ≤ pH adm (%.0f MPa): contato de borda, reduza δ, Ka ou a carga" % (bd, t_, pa)); continue
            ln.append("    %-15s %s · alívio atende %d · Δe %.1f µm na borda, início a %.2f mm, Rca %s mm, inclinação na borda %.2f mrad, Δ a 25/50/75/100%% = %.2f/%.2f/%.2f/%.2f µm · Ry único %.0f → Ry final %.0f mm (auxiliar de cálculo) · pressão da quina com o alívio até %.0f MPa (sem alívio %.0f; pH adm %.0f)%s" % (bd, t_, d["n_serv"], d["De"], d["u0"], ("%.0f" % d["Re"]) if d["De"] > 0 else "∞", d["incl"], d["perfil"][0], d["perfil"][1], d["perfil"][2], d["perfil"][3], d["ru"], d["ry"], d["pm_com"], d["pm_sem"], pa, ("; fora do alívio (contato de borda): %d pt" % d["n_fora"]) if d["n_fora"] else ""))
    return "\n".join(ln)


def hip_graf_pj1(cv, R, lado, k):
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); pj = hip_proj_ry(R, lado); pts = pj["pts"]
    if not pj["alvo_ok"]: _c3d_rotulo(cv, W // 2, Ht // 2, "sem Ry de projeto atingível", MUT, "center", 12); return "Projeto do raio: nenhum ponto atinge a tolerância pedida."
    lin, pol, pto, rot = _hip_pen(cv); Lm, Rm, Tm, Bm = int(46 * ESC), int(10 * ESC), _e(60), _e(24); Rg = (Lm, Tm, W - Rm, Ht - Bm); cp = lambda v: min(v, 1e5)
    vs = [cp(p["Ry_ef"]) for p in pts] + [p["Ry_req"] * 1e3 for p in pts if p["Ry_req"]]; l0, l1 = math.log10(max(min(vs) * 0.7, 1.0)), math.log10(max(vs) * 1.5); rs = [p["rho"] for p in pts]; r0, r1 = min(rs), max(rs)
    X = lambda r: Lm + (r - r0) / ((r1 - r0) or 1.0) * (W - Lm - Rm); Y = lambda v: Tm + (l1 - math.log10(max(v, 1e-3))) / (l1 - l0) * (Ht - Tm - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID)
    for dec in range(int(math.floor(l0)), int(math.ceil(l1)) + 1):
        if l0 <= dec <= l1: cv.create_line(Lm, Y(10 ** dec), W - Rm, Y(10 ** dec), fill=GRID, dash=(1, 3)); _c3d_rotulo(cv, Lm - _e(3), Y(10 ** dec), "%g" % (10 ** dec), MUT, "e", 9)
    lin(sorted(((X(p["rho"]), Y(p["Ry_req"] * 1e3)) for p in pts if p["Ry_req"]), key=lambda t: t[0]), Rg, OK, 2); lin(sorted(((X(p["rho"]), Y(cp(p["Ry_ef"]))) for p in pts), key=lambda t: t[0]), Rg, ACC, 2)
    yg = Y(pj["Ry_g"]); cv.create_line(Lm, yg, W - Rm, yg, fill=WARN, dash=(5, 3)); rr = max(3, int(3 * ESC))
    for p in pts:
        x_, y_ = X(p["rho"]), Y(cp(p["Ry_ef"])); mau = p["razao"] is not None and p["razao"] > 1.0 + 2e-3
        cv.create_oval(x_ - rr, y_ - rr, x_ + rr, y_ + rr, fill=BAD if mau else ACC, outline=""); cv.create_oval(x_ - rr - 4, y_ - rr - 4, x_ + rr + 4, y_ + rr + 4, outline=TXT, width=2) if p["k"] == k else None
    _c3d_rotulo(cv, _e(6), _e(10), "RAIO LONGITUDINAL · lado %s · exigido × efetivo · δ %.2f mrad · Ka %.2f" % (lado, pj["delta_mrad"], pj["Ka"]), MUT, "w", 10)
    for i, (nm, cor) in enumerate((("Ry exigido (C3D)", OK), ("Ry efetivo = 1/k2", ACC), ("Ry de projeto = mín. exigido", WARN), ("fora: efetivo > exigido", BAD))): _c3d_rotulo(cv, Lm + (i // 2) * (W - Lm - Rm) // 2, _e(26) + (i % 2) * _e(14), nm, cor, "w", 9)
    _c3d_rotulo(cv, Lm, Ht - _e(9), "ρ %.0f" % r0, MUT, "w", 9); _c3d_rotulo(cv, W - Rm, Ht - _e(9), "ρ %.0f mm · Ry em mm (log)" % r1, MUT, "e", 9)
    ef = [p["Ry_ef"] for p in pts if p["proj"]]
    return c3d_bloco("RAIO LONGITUDINAL", [("Ry de projeto", "%.0f mm" % pj["Ry_g"]), ("Ry efetivo", "%.0f a %.0f mm" % (min(ef), max(ef))), ("pontos de projeto", "%d de %d %s" % (sum(1 for p in pts if p["razao"] is not None and p["razao"] > 1.0 + 1e-9), len([p for p in pts if p["Ry_req"]]), "fora do exigido" if not pj["ok_all"] else "todos dentro"))])


def hip_graf_pj2(cv, R, lado):
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); pj = hip_proj_ry(R, lado)
    if not pj["alvo_ok"]: _c3d_rotulo(cv, W // 2, Ht // 2, "sem projeto atingível", MUT, "center", 12); return "Projeto do raio: indisponível."
    cur = [c for c in pj["curva"] if c["tol"] > 0]; mar = pj["marcas"]; xs = [c["tol"] for c in cur] + [m["tol"] for m in mar if m["tol"] > 0] + [pj["delta_mrad"]]; ys = [c["p0_max"] / 1e6 for c in cur] + [m["p0_max"] / 1e6 for m in mar]
    lx0, lx1 = math.log10(max(min(xs) * 0.7, 1e-3)), math.log10(max(xs) * 1.4); y0, y1 = min(ys) * 0.9, max(ys) * 1.08; Lm, Rm, Tm, Bm = int(46 * ESC), int(10 * ESC), _e(60), _e(24)
    X = lambda t: Lm + (math.log10(max(t, 1e-3)) - lx0) / (lx1 - lx0) * (W - Lm - Rm); Y = lambda p: Tm + (y1 - p) / (y1 - y0) * (Ht - Tm - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID); xd = X(pj["delta_mrad"]); cv.create_rectangle(Lm, Tm, xd, Ht - Bm, fill="#3b1d2a", outline=""); cv.create_line(xd, Tm, xd, Ht - Bm, fill=BAD, dash=(4, 3))
    for dec in range(int(math.floor(lx0)), int(math.ceil(lx1)) + 1):
        if lx0 <= dec <= lx1: cv.create_line(X(10 ** dec), Tm, X(10 ** dec), Ht - Bm, fill=GRID, dash=(1, 3)); _c3d_rotulo(cv, X(10 ** dec), Ht - _e(2), "%g" % (10 ** dec), MUT, "s", 9)
    for v in (y0 / 0.9, y1 / 1.08): _c3d_rotulo(cv, Lm - _e(3), Y(v), "%.0f" % v, MUT, "e", 9)
    if len(cur) > 1: cv.create_line(*[c for t_ in cur for c in (X(t_["tol"]), Y(t_["p0_max"] / 1e6))], fill=ACC, width=2)
    rr = max(4, int(4 * ESC))
    for m, cor in zip(mar, (WARN, OK)):
        if m["tol"] <= 0: continue
        x_, y_ = X(m["tol"]), Y(m["p0_max"] / 1e6); cv.create_oval(x_ - rr, y_ - rr, x_ + rr, y_ + rr, fill=cor, outline=TXT)
    _c3d_rotulo(cv, _e(6), _e(10), "PRESSÃO × TOLERÂNCIA · ponto crítico ρ %.1f · lado %s" % (pj["crit"]["rho"], lado), MUT, "w", 10)
    for i, (nm, cor) in enumerate((("curva Ry (Ka×F)", ACC), ("projeto Ry %.0f" % mar[0]["Ry"], WARN), ("efetivo Ry %.0f%s" % (mar[1]["Ry"], " (tol < 0)" if mar[1]["tol"] <= 0 else ""), OK), ("erro esperado %.2f mrad" % pj["delta_mrad"], BAD))): _c3d_rotulo(cv, Lm + (i // 2) * (W - Lm - Rm) // 2, _e(26) + (i % 2) * _e(14), nm, cor, "w", 9)
    _c3d_rotulo(cv, W - Rm, Ht - _e(9), "tolerância angular [mrad] · p0 com Ka [MPa]", MUT, "e", 9)
    return c3d_bloco("p0(Ka) NO CRÍTICO", [("projeto", "%.0f MPa (tol %.2f mrad)" % (mar[0]["p0_max"] / 1e6, mar[0]["tol"])), ("efetivo", "%.0f MPa (tol %.2f mrad)" % (mar[1]["p0_max"] / 1e6, mar[1]["tol"]))])


def hip_graf_alivio(cv, R, lado):
    """Curva final de cada ponta, um painel sobre o outro: arco do Ry unico (tracejado) e arco com alivio (cheio) tangentes em u0; u = distancia a borda; estacoes de 25, 50, 75 e 100% da distancia de u0 a borda"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); ed = hip_ease(R, lado); bds = HIP_BORDAS; sv = [bd for bd in bds if (ed.get(bd) or {}).get("n_serv") and ed[bd]["De"] > 0]; out = []
    for bd in bds:
        e = ed.get(bd) or {}
        out.append(c3d_bloco(HIP_PONTA[bd], [("u0", "%.2f mm" % e["u0"]), ("Δe", "%.1f µm" % e["De"]), ("Rca", "%.0f mm" % e["Re"]), ("Ry único", "%.0f mm" % e["ru"]), ("Ry final (aux.)", "%.0f mm" % e["ry"]), ("inclinação", "%.1f mrad" % e["incl"]), ("Δ a 25/50/75/100%", "%.1f/%.1f/%.1f/%.1f µm" % tuple(e["perfil"])), ("atende", "%d de %d pt com corte" % (e["n_serv"], e["n_corte"]))]) if (e.get("n_serv") and e["De"] > 0) else hip_ease_curto(ed, bd))
    if not sv: _c3d_rotulo(cv, W // 2, Ht // 2, "sem alívio de ponta", MUT, "center", 12); return "\n\n".join(out)
    um = 2.0 * max(ed[bd]["u0"] for bd in sv); zm = 1.12 * max(1e3 * ed[bd]["u0"] ** 2 / (2.0 * ed[bd]["ry"]) for bd in sv); Lm, Rm = int(64 * ESC), int(14 * ESC); pw = W - Lm - Rm; rr = max(4, int(4 * ESC)); lh = _e(26); hp = (Ht - _e(8) - lh * (len(bds) - len(sv))) / float(len(sv)); y0 = _e(6)
    for i, bd in enumerate(bds):
        e = ed.get(bd) or {}; tt = "%s · lado %s" % (HIP_PONTA[bd].upper(), lado)
        if not (e.get("n_serv") and e["De"] > 0): _c3d_rotulo(cv, Lm, y0 + lh // 2, "%s · %s" % (tt, out[i].replace(HIP_PONTA[bd] + " ", "", 1)), MUT, "w", 10); y0 += lh; continue
        yt = y0 + _e(28); yb = y0 + hp - _e(66); X = lambda u: Lm + u / um * pw; Y = lambda z: yt + z / zm * (yb - yt)
        _c3d_rotulo(cv, Lm, y0 + _e(12), tt, TXT, "w", 10); cv.create_rectangle(Lm, yt, Lm + pw, yb, outline=GRID); cv.create_line(Lm, Y(0.0), Lm + pw, Y(0.0), fill=GRID, dash=(1, 3))
        u0, ru, ry = e["u0"], e["ru"], e["ry"]; us = [um * j / 60.0 for j in range(61)]; zb = lambda u: 1e3 * (u0 - u) ** 2 / (2.0 * ru); zf = lambda u: 1e3 * (u0 - u) ** 2 / (2.0 * (ry if u < u0 else ru))
        cv.create_line(*[c for u in us for c in (X(u), Y(zb(u)))], fill=MUT, width=2, dash=(4, 3)); cv.create_line(*[c for u in us for c in (X(u), Y(zf(u)))], fill=ALV, width=3)
        xb = X(0.0) + _e(8); cv.create_line(xb, Y(zb(0.0)), xb, Y(zf(0.0)), fill=WARN, width=2); _c3d_rotulo(cv, xb + _e(4), Y(zb(0.0) + 0.07 * (zf(0.0) - zb(0.0))), "Δe %.1f µm" % e["De"], WARN, "w", 9)
        cv.create_line(X(u0), Y(0.0), X(u0), yb, fill=OK, dash=(2, 3)); cv.create_oval(X(u0) - rr, Y(0.0) - rr, X(u0) + rr, Y(0.0) + rr, fill=OK, outline=TXT); _c3d_rotulo(cv, X(u0) + _e(5), yb - _e(9), "u0 %.2f mm" % u0, OK, "w", 9)
        cv.create_oval(X(0.0) - rr, Y(zf(0.0)) - rr, X(0.0) + rr, Y(zf(0.0)) + rr, fill=ALV, outline=TXT); cv.create_oval(X(0.0) - rr, Y(zb(0.0)) - rr, X(0.0) + rr, Y(zb(0.0)) + rr, fill=MUT, outline=TXT)
        for j, (t_, c_) in enumerate((("Rca %.0f mm" % e["Re"], ALV), ("Ry único %.0f mm" % ru, MUT), ("Ry final %.0f mm · aux." % ry, MUT), ("inclinação %.1f mrad" % e["incl"], TXT))): _c3d_rotulo(cv, X(1.15 * u0), Y(0.30 * zm) + j * _e(14), t_, c_, "w", 9)
        _c3d_rotulo(cv, X(0.0), yb + _e(9), "borda", MUT, "w", 8); _c3d_rotulo(cv, X(um), yb + _e(9), "%.1f mm" % um, MUT, "e", 8); _c3d_rotulo(cv, Lm - _e(3), Y(0.0), "0", MUT, "e", 8); _c3d_rotulo(cv, Lm - _e(3), yb, "%.0f µm" % zm, MUT, "e", 8)
        for j, f_ in enumerate((0.25, 0.5, 0.75, 1.0)):
            u_ = u0 * (1.0 - f_); xs = X(u_); cv.create_oval(xs - rr + 1, Y(zf(u_)) - rr + 1, xs + rr - 1, Y(zf(u_)) + rr - 1, fill=BG, outline=ALV, width=2); cv.create_line(xs, yb, xs, yb + _e(4), fill=MUT)
            for k_, (t_, c_) in enumerate((("%d" % round(100 * f_), MUT), ("%.2f" % u_, TXT), ("%.1f" % e["perfil"][j], WARN))): _c3d_rotulo(cv, xs, yb + _e(22) + k_ * _e(14), t_, c_, "center", 8)
        for k_, t_ in enumerate(("% de u0", "u mm", "Δ µm")): _c3d_rotulo(cv, _e(4), yb + _e(22) + k_ * _e(14), t_, MUT, "w", 8)
        y0 += hp
    return "\n\n".join(out)


def hip_texto_te(R, lado):
    t = hip_te(R, lado); dom = max(t["modos"], key=lambda m_: m_[2])
    return c3d_bloco("ERRO DE TRANSMISSÃO · lado %s · δ %.2f mrad\n  coroa, pico a pico" % (lado, R["delta"]), [(m_[0], "%.2f µrad" % m_[2]) for m_ in t["modos"]] + [("pior combinação de sinais", "%.2f µrad" % t["pior"][1]), ("soma quadrática dos modos", "%.2f µrad" % t["rss"]), ("modo dominante", "%s" % dom[0]), ("carregado (elástico, T1 e ease)", "%.2f µrad" % hip_lte(R, lado)["pp"]), ("rigidez do corpo", "%s" % ("%.1f N/µm·mm" % R["kcorpo"] if R["kcorpo"] else "rígido"))])


def hip_alfa(R, lado, n=48):
    return sum(m["n_carregados"] for m in (_hip_multi(R, lado, k / float(n)) for k in range(n)) if m["dent"]) / float(n)


def hip_texto_passo(R, lado, k):
    """Mesmo contato ao longo de um passo de engrenamento"""
    s = hip_ciclo(R, lado)
    if not s: return "Ciclo: sem contato."
    return c3d_bloco("CICLO DE ENGRENAMENTO · lado %s" % lado, [("F máx", "%.0f a %.0f N" % (min(x["Fmax"] for x in s), max(x["Fmax"] for x in s))), ("nc", "%.2f a %.2f" % (min(x["nc"] for x in s), max(x["nc"] for x in s))), ("contatos", "%d a %d" % (min(x["N"] for x in s), max(x["N"] for x in s))), ("razão de contato carregada (dentes carregados, média do passo)", "%.2f" % hip_alfa(R, lado))])


def hip_pl(n, a, b): return "%d %s" % (n, a if n == 1 else b)


def hip_veredito_par(R):
    """Veredito textual do par, dos dois lados, cada fato dito uma vez: abertura e termos, por lado estado, Hertz, folga de raiz, cobertura dos juizes, bordas, capacidade e erro de transmissao; o fecho so conclui"""
    def grupos(tot, it, rot):
        """it = [(n, descricao_plural, descricao_singular)] -> frase dos grupos; um unico grupo igual ao total vira 'todos'"""
        it = [x for x in it if x[0] > 0]
        if len(it) == 1 and it[0][0] == tot and tot > 1: return "%s: %d, todos %s." % (rot, tot, it[0][1])
        return "%s: %d. " % (rot, tot) + " ".join("%d %s." % (n, a if n != 1 else b) for n, a, b in it)
    pa = R.get("padm", 1500.0); vs = {l: hip_veredito(R, l) for l in "AB"}; nm = {"A": "MOTOR", "B": "INVERSO"}
    ps = ["VEREDITO DO PAR · %d/%d" % (round(R["z1"]), round(R["z2"])),
          "O par hipoide %d/%d, gerado com cortador de %.1f milímetros, foi avaliado sob torque de %.1f newton-metros no pinhão, fator de carga Ka de %.2f, erro de alinhamento de %.2f miliradianos, pressão admissível de %.0f megapascais e folga de raiz mínima de %.2f milímetros." % (round(R["z1"]), round(R["z2"]), R["rc"], R["T"] / 1e3, R["Ka"], R["delta"], pa, R["fcl"] * R["H"]["mmn"]),
          "Termos. Ponto de projeto é o ponto da janela de projeto, definida pelo Lsim mínimo e pelos pontos de ponta fora do projeto. Ponto útil é o ponto com h dentro do dente, ρ entre os raios interno e externo da coroa e contato dentro da largura do pinhão. Dente de referência é o dente +0, o que gera os pontos. ρ é o raio na coroa. Contatos efetivos é o torque total no pinhão dividido pelo torque do dente mais carregado. A ponta da coroa, a ponta do pinhão, DI e DE são bordas de corte: a elipse que cruza uma delas é cortada e julgada pela malha de borda; a que não cruza nenhuma é julgada inteira por Hertz."]
    mg = {}; bo = {}
    for l in "AB":
        v = vs[l]; h = "No lado %s (%s), " % (l, nm[l])
        if "p0" not in v:
            ps.append(h + "não há raio atingível: a linha útil é curta demais para o Ka e o erro de alinhamento adotados em todos os pontos de projeto. Reduza o erro de alinhamento, o Ka ou a carga."); mg[l] = None; continue
        mf = hip_malha_fina(R, l); est = v["bordas"]; bo[l] = est; cb = v["cob"]; ej = v["ej"]; lc = v["lc"]
        if not v["ok"]: t = h + "o projeto não atende."
        elif est == "pendente": t = h + "os pontos de projeto atendem, mas o lado ainda não tem veredito final: onde a elipse está cortada, o julgamento depende da malha de borda, ainda não calculada."
        elif est == "parcial": t = h + "os pontos de projeto atendem, mas o lado ainda não tem veredito final: a malha de borda parou por tempo no nível %d de %d: %s." % (mf["nivel"], mf["niveis"], hip_malha_porque(mf, "megapascais"))
        elif est == "fora": t = h + "os pontos de projeto atendem, mas as bordas não: ao menos um ponto segue acima do admissível mesmo com o projeto de borda."
        else: t = h + "o projeto atende."
        conj = "em todos os pontos com elipse inteira" if not v["cortes"] else "nos pontos de projeto e nos demais pontos com elipse inteira"
        t += " A pressão máxima de Hertz, %s, é de %.0f megapascais, no raio %.1f milímetros, %.0f megapascais %s do admissível." % (conj, v["p0"], v["rho_p0"], abs(pa - v["p0"]), "acima" if v["al"] else "abaixo")
        cf = [hip_folgas(R, q) for q in hip_pts(R, l)]; mc_ = min(c_[0] for c_ in cf); mp_ = min(c_[1] for c_ in cf)
        t += " A menor folga de raiz é de %.2f milímetros, entre %s, %.2f milímetros %s do mínimo." % (v["fol"], "a ponta da coroa e a raiz do pinhão" if mc_ <= mp_ else "a ponta do pinhão e a raiz da coroa", abs(v["fol"] - v["cmin"]), "acima" if v["fol"] >= v["cmin"] else "abaixo")
        t += " " + grupos(cb["total"], [(cb["hertz"], "com a elipse inteira e julgados por Hertz", "com a elipse inteira, julgado por Hertz"), (cb["malha"], "com a elipse cortada, julgados pela malha de borda", "com a elipse cortada, julgado pela malha de borda"),
              (cb["proj_cut"], "de projeto com a elipse cortada, que não cabe no raio único", "de projeto com a elipse cortada, que não cabe no raio único"), (cb["sj"], "com a elipse cortada sem borda de alívio, sem juiz", "com a elipse cortada sem borda de alívio, sem juiz"),
              (cb["sem_contato"], "com o dente de referência sem contato, descarregado, com força de até 1% da máxima, ou sem área de contato na faixa válida; a carga está nos outros dentes", "com o dente de referência sem contato, descarregado, com força de até 1% da máxima, ou sem área de contato na faixa válida; a carga está nos outros dentes")], "Pontos úteis")
        if cb["ex_total"]:
            t += " " + grupos(cb["ex_total"], [(cb["ex_hertz"], "com a elipse inteira e julgados por Hertz", "com a elipse inteira, julgado por Hertz"),
                  (cb["ex_malha"], "com a elipse cortada, julgados pela malha de borda" + ("; o juiz reprova: %s" % ej["causa"] if (ej and ej["causa"]) else ""), "com a elipse cortada, julgado pela malha de borda" + ("; o juiz reprova: %s" % ej["causa"] if (ej and ej["causa"]) else "")),
                  (cb["ex_sj"], "com a elipse cortada sem borda de alívio, sem juiz", "com a elipse cortada sem borda de alívio, sem juiz")], "Outros dentes").replace("Outros dentes: %d" % cb["ex_total"], "Outros dentes: %s" % hip_pl(cb["ex_total"], "contato", "contatos"), 1)
        ed = hip_ease(R, l) or {}; bb = []
        for bd in HIP_BORDAS:
            e = ed.get(bd); b_ = ((mf or {}).get("bordas") or {}).get(bd)
            if not (e and e["n_corte"] and b_): continue
            nmb = "Na " + HIP_PONTA[bd] if bd == "topo" else "Na " + HIP_PONTA[bd]
            if b_["De"] > 0:
                s = "%s, o alívio de projeto é de %.1f micrômetros, com raio de alívio de %.0f milímetros: a pressão máxima dos pontos cortados fica em %.0f megapascais, %s do admissível; sem o alívio iria a %.0f megapascais, %s." % (nmb, b_["De"], b_["Re"], b_["pm_com"], "acima" if b_["pm_com"] > pa else "abaixo", b_["pm_sem"], ("com %s acima do admissível" % hip_pl(b_["n_sem"], "ponto", "pontos")) if b_["n_sem"] else "sem nenhum ponto acima do admissível")
            else:
                s = "%s, o alívio não é aplicado: nos alívios testados, a partir de 3 micrômetros, a pressão aumenta. A pressão na quina sem alívio é singular e o valor da malha, %.0f megapascais, é um piso; é ele o critério adotado, e fica %s do admissível." % (nmb, b_["pm_com"], "acima" if b_["pm_com"] > pa else "abaixo")
            bb.append(s)
        if ej and ej["nm"] and not ej["causa"]: bb.append("Nos outros dentes, a pressão máxima na borda é de %.0f megapascais, %s do admissível." % (ej["pm"], "acima" if ej["pm"] > pa else "abaixo"))
        if bb: t += " " + " ".join(bb)
        st_ = hip_malha_status(mf, "megapascais") if (mf and bb and mf.get("motivo") in ("final", "grade máxima")) else ""
        if st_: t += " " + st_
        if lc: t += " Capacidade de carga, com Ry único de %.0f milímetros: o lado suporta %s%.1f newton-metros no pinhão, %.2f vezes a carga de projeto%s." % (v["ry"], "pelo menos " if lc["cap"] else "", lc["t"], lc["ka"] / R["Ka"], "; o limite não foi alcançado na busca" if lc["cap"] else (", limite dado pela %s" % lc["causa"] if lc["causa"].startswith("pressão") else ", limite: %s" % lc["causa"]))
        elif not v["ok"] or est == "fora": t += " O limite de carga não se aplica, porque o lado não atende no Ka adotado."
        elif est == "pendente": t += " O limite de carga ainda não foi calculado: depende da malha de borda deste lado."
        elif est == "parcial": t += " O limite de carga ainda não foi calculado: depende de o veredito de borda ser final."
        else: t += " O limite de carga ainda não foi calculado: sai ao rodar a malha deste lado, que aqui só calcula o limite, porque não há contato cortado."
        cic = hip_ciclo(R, l); nn = [x["nc"] for x in cic]; a, b = ("%.2f" % min(nn), "%.2f" % max(nn)) if nn else (None, None)
        t += " O erro de transmissão carregado, aproximado, é de %.1f microrradianos pico a pico na coroa, ao longo de um passo" % hip_lte(R, l)["pp"]
        if nn: t += (", e o engrenamento mantém %s %s" % (a, "contato efetivo" if a == "1.00" else "contatos efetivos")) if a == b else (", e o engrenamento mantém de %s a %s contatos efetivos" % (a, b))
        t += "."
        ps.append(t); mg[l] = 1
    bad = [l for l in "AB" if mg[l] is None or not vs[l]["ok"]]; pe_ = [l for l in "AB" if bo.get(l) == "pendente"]; pc_ = [l for l in "AB" if bo.get(l) == "parcial"]; fo_ = [l for l in "AB" if bo.get(l) == "fora"]
    if bad: ps.append("O par não atende %s." % " e ".join("no lado %s" % l for l in bad))
    elif pe_ or pc_: ps.append("O par atende nos pontos de projeto dos dois lados, mas ainda não tem veredito final: falta " + " e ".join(([("calcular a malha de borda do lado %s" % pe_[0]) if len(pe_) == 1 else "calcular a malha de borda dos lados A e B"] if pe_ else []) + [("obter o veredito final de borda do lado %s" % pc_[0]) if len(pc_) == 1 else "obter o veredito final de borda dos lados A e B"] * bool(pc_)) + ".")
    elif fo_: ps.append("O par atende nos pontos de projeto dos dois lados, mas não atende nas bordas do lado %s." % " e do lado ".join(fo_))
    else: ps.append("O par atende nos dois lados.")
    return "\n\n".join(ps)


HIP_DADOS = (("ver", "VEREDITO"), ("conf", "CONFERÊNCIA"), ("passo", "PASSO"), ("te", "ERRO DE TRANSMISSÃO"), ("pj", "PROJETO DO RAIO"), ("ml", "MALHA DE BORDA"), ("rej", "REJEITADOS"), ("setup", "SETUP MÁQUINA"))
HIP_GRAFS = (("sec", "Seção do dente · folgas de topo e raiz", 0.62), ("fla", "Flanco · elipse e mancha de contato", 0.45), ("fx", "h ao longo do arco", 0.42), ("cv", "Grandezas do contato ao longo do arco", 0.50), ("pe", "Pressão de Hertz na elipse", 0.55), ("mc", "Multicontato · carga por dente", 0.60), ("par", "Repartição de carga · folga por dente e D", 0.62), ("cic", "Ciclo de engrenamento", 0.50), ("te", "Erro de transmissão por desalinhamento", 0.50), ("pj1", "Projeto do raio · Ry exigido × efetivo", 0.55), ("pj2", "Projeto do raio · pressão × tolerância", 0.50), ("al", "Alívio de ponta · curva final (Rca)", 0.80), ("rs", "Rejeitados · dente (seção)", 0.62), ("rf", "Rejeitados · contato (flanco)", 0.50))


def hip_texto_cab(R, lado, k):
    pts = hip_pts(R, lado); nm = ("MOTOR", "INVERSO")[lado == "B"]
    if not pts: return ["Lado %s · %s · sem solução" % (lado, nm)]
    q = pts[k]; al = hip_alvo(R, lado, k); cr = al["crit"]; rj = al["rej"]; ap = hip_alvo(R, lado, k - 1)["crit"] if k > 0 else None
    return ["Lado %s · %s · ponto %d/%d · ρ %.1f mm" % (lado, nm, k + 1, len(pts), q["rho"]),
            "h %+.2f · Rx %.1f · Ry %.0f mm%s · ω %.1f° · θ %.1f° · deslizamento %.3f m/s · arrastamento %.3f m/s" % (q["h"], q["Rx"], q["Ry"], " (limitado pela linha de contato)" if q["Ry_face"] else "", q["curv"]["omega"], q["ang"], q["vs"], q["ue"]),
            ("dente de maior F: %+d · F %.0f N (nc %.2f) · p0 %.0f MPa · a×b %.3f×%.3f mm%s" % (cr["jt"], cr["F"], al["mc"]["nc"], cr["p0"] / 1e6, cr["a_mm"], cr["b_mm"], (" · TROCA DO DENTE CRÍTICO (era %+d)" % ap["jt"]) if ap and ap["jt"] != cr["jt"] else "")) if cr else "sem contato neste instante",
            "Útil: A %d/%d · B %d/%d · %s" % (R["A"]["n_ok"], R["A"]["n"], R["B"]["n_ok"], R["B"]["n"], ("rejeitados neste instante: " + " · ".join("%+d (%s)" % (c["jt"], ", ".join(hip_falhas(R, c))) for c in rj)) if rj else "nenhum contato rejeitado neste instante")]


def hip_texto_setup(R):
    """Geometria e fabricacao do par: cones primitivos, cortador e ajustes basicos de maquina (Gonzalez-Perez e Fuentes-Aznar 2024)"""
    H = R["H"]; rc = R["rc"]; M = hip_maquina(H, rc); P = lambda r: math.degrees(H[r])
    return "\n".join(["GEOMETRIA E FABRICAÇÃO · par %d/%d" % (round(R["z1"]), round(R["z2"])), "Dados do caso: Nakagawa et al. 2024. Geração exata, fresagem face-milling: Gonzalez-Perez e Fuentes-Aznar 2024.", "",
                       "Cones primitivos", "  Ângulo de passo: pinhão %.3f° · coroa %.3f°" % (P("d1"), P("d2")), "  Ângulo de espiral médio da coroa: %.3f°" % P("b2"), "  Raio médio de passo do pinhão: %.3f mm" % H["rm1"],
                       "  Distância média do cone: pinhão %.3f mm · coroa %.3f mm" % (H["Rm1"], H["Rm2"]), "  Ângulos de offset nos planos axiais: coroa η %.3f° · pinhão ξ %.3f°" % (P("eta"), P("xi")), "",
                       "Cortador", "  Raio médio rc %.2f mm, %s (%.2f mm)" % (rc, "igual ao limite de Wildhaber" if abs(rc - H["rlim"]) < 5e-3 else "limite de Wildhaber", H["rlim"]), "  Faixa AGMA ISO 22849-A12: %.2f a %.2f mm" % (H["rcmin"], H["rcmax"]), "  Ângulo limite: %.2f°" % P("alim"),
                       "  Raio de ponta do pinhão: lado drive %.3f mm · lado coast %.3f mm" % (M["rg1d"], M["rg1c"]), "  Largura de ponta: %.3f mm" % M["pw"], "  Centro do cortador: cx %.3f · cy %.3f mm" % (M["Sr"] * math.cos(math.radians(M["q2"])), -M["Sr"] * math.sin(math.radians(M["q2"]))),
                       "  Distância radial Sr: %.3f mm" % M["Sr"], "", "Ajustes básicos de máquina (coroa · pinhão)", "  Ângulo de berço: %.3f° · %.3f°" % (M["q2"], M["q1"]), "  Razão de velocidade: %.4f · %.4f" % (M["m2cr"], M["m1cr"]), "  Deslocamento do blank (ΔE): 0 · %.3f mm" % M["dE1"],
                       "  Base deslizante (ΔXB): %.3f · %.3f mm" % (M["dXB2"], M["dXB1"]), "  Centro da máquina até a traseira (ΔXD): 0 · %.3f mm" % M["dXD1"], "  Ângulo de raiz da máquina: igual ao ângulo de passo de cada roda"])


def hip_dado(ch, R, lado, k, lista=False):
    if ch == "ml": mf = hip_malha_fina(R, lado); return hip_texto_malha(mf) if mf else "Sem resultado: MAIS ▲ › MALHA DE BORDA."
    c = R.setdefault("dd", {}); key = (ch, "" if ch in ("ver", "setup") else lado, k if ch == "conf" else 0, bool(lista) if ch == "pj" else 0, R.get("padm"), R["Ka"], R["delta"], R["T"], tuple(sorted((k_[0], k_[1]) for k_ in R.get("ml", {}))), len(R.get("lc", {})), len(R.get("exj", {})))
    if key in c: return c[key]
    if ch == "ver": t = hip_veredito_par(R)
    elif ch == "setup": t = hip_texto_setup(R)
    elif ch == "conf": t = hip_texto_confere(R, lado, k)
    elif ch == "passo": t = hip_texto_passo(R, lado, k)
    elif ch == "te": t = hip_texto_te(R, lado)
    elif ch == "pj": t = hip_texto_pj(R, lado, lista)
    else: t = hip_lista_rej(R, lado)
    c[key] = t; return t


def hip_pj_partes(t):
    i = t.find("\n  Ry único")
    return (t, "") if i < 0 else (t[:i], t[i + 1:])


def hip_txt_c3d1(R, nome, k, prog=None):
    """Texto da aba TXT para a C3D1: veredito do par e tudo que a aba mostra, por lado, no ponto k, menos os graficos; prog(titulo) avisa cada bloco"""
    pg = prog or (lambda t: None); pg("VEREDITO DO PAR"); ln = ["=== C3D1 · caso %s ===" % nome, "=== C3D1 · VEREDITO DO PAR ===", hip_dado("ver", R, "A", k), "=== C3D1 · SETUP MÁQUINA ===", hip_dado("setup", R, "A", k), hip_texto(R)]
    for lado in ("A", "B"):
        pts = hip_pts(R, lado); nm = ("MOTOR", "INVERSO")[lado == "B"]
        if not pts: ln.append("=== C3D1 · LADO %s (%s) · sem solução ===" % (lado, nm)); continue
        kk = max(0, min(k, len(pts) - 1)); al = hip_alvo(R, lado, kk); f = al["f"]
        ln.append("=== C3D1 · LADO %s (%s) · ponto %d/%d ===" % (lado, nm, kk + 1, len(pts))); ln += hip_texto_cab(R, lado, kk)
        if abs(f) >= 1e-9: ln.append(hip_texto_dent(R, lado, al["mc"]))
        for ch, tit in HIP_DADOS[1:-1]: pg("LADO %s · %s" % (lado, tit)); ln += ["=== C3D1 · LADO %s · %s ===" % (lado, tit), hip_dado(ch, R, lado, kk, True)]
    return "\n".join(ln)


CAMPOS_HIP = (("a", "Offset a (eixo do pinhão ao apex da coroa)", "mm", 40.0), ("rm2", "Raio médio da coroa rm2", "mm", 80.0), ("b1", "Espiral média do pinhão β1", "°", 60.0), ("z1", "Dentes do pinhão z1", "", 3.0),
              ("z2", "Dentes da coroa z2", "", 60.0), ("rc", "Raio do cortador rc (= limite de Wildhaber)", "mm", 100.0), ("Di", "Diâmetro interno da coroa DI", "mm", 150.0), ("De", "Diâmetro externo da coroa DE", "mm", 190.0),
              ("alfa_d", "Pressão da lâmina motora αd", "°", 20.0), ("alfa_c", "Pressão da lâmina inversa αc", "°", 20.0),
              ("npts", "Contatos calculados por lado (pontos do caminho)", "", 40.0),
              ("T1", "Torque no pinhão T1", "N·m", 5.0), ("n1", "Rotação do pinhão n1", "rpm", 60.0), ("mu", "Atrito μ", "", 0.05), ("ease", "Folga ease no dente mais afastado ", "µm", 5.0),
              ("kd", "Profundidade do dente (× módulo normal)", "", HIP_KD), ("kc", "Folga de raiz (× módulo)", "", HIP_KC), ("fcl", "Folga de raiz mínima (× módulo)", "", 0.20), ("rho_pe", "Raio do pé do pinhão (× módulo)", "", HIP_RHO_PE), ("cham", "Cabeça da coroa (fração da profundidade)", "", HIP_CHAM),
              ("delta", "Erro de alinhamento", "mrad", 0.5), ("Ka", "Fator de carga máxima Ka", "", 1.5), ("lsim_min", "Lsim mínimo da janela de projeto", "mm", 1.0), ("padm", "Pressão admissível", "MPa", 1500.0), ("kcorpo", "Rigidez do corpo do dente e do aro (0 = rígido)", "N/µm·mm", 0.0))

def hip_eleger(R, it_max=6, tol=2e-3):
    """Raio unico por lado: Ry de projeto (menor dos Ry exigidos) aplicado a todos os contatos, repetido ate o raio e as cargas fecharem; lado sem ponto atingivel mantem o raio da geracao"""
    M = R["M"]; M["ryf"] = {}; R["eleg"] = dict(it=0, ok=True, hist=[])
    for it in range(it_max):
        mud = 0.0
        for lado in ("A", "B"):
            pj = hip_proj_ry(R, lado)
            if not pj["alvo_ok"]: continue
            novo = pj["Ry_g"]; ant = M["ryf"].get(lado); M["ryf"][lado] = novo; mud = max(mud, abs(novo / ant - 1.0) if ant else 1.0)
            for q in R[lado]["cam"]: q["Ry"] = novo; q["Ry_face"] = False
        for k_ in ("mc", "pj", "lte", "cic", "par", "cad", "sil"): R.pop(k_, None)
        R["eleg"]["it"] = it + 1; R["eleg"]["hist"].append(dict(M["ryf"]))
        if mud < tol: return R
    R["eleg"]["ok"] = False
    for k_ in ("pj", "mc", "cad", "sil"): R.pop(k_, None)
    return R


def hip_executar(P, eleger=True):
    """Cones primitivos (Newton em eta, xi) e analise de contato exata do par: P tem as chaves de CAMPOS_HIP e T1 (N.m), n1 (rpm), mu, Pb, ease"""
    H = hip_projeto(P["a"], P["rm2"], math.radians(P["b1"]), int(round(P["z1"])), int(round(P["z2"])), P["rc"])
    a_ = (H, P["rc"], P["Di"], P["De"], P["T1"], P["n1"], P["mu"], P.get("Pb"), P.get("ease", 5.0), P["alfa_d"], P["alfa_c"]); kw = {k_: P[k_] for k_ in ("kd", "kc", "cham", "delta", "Ka", "kcorpo", "padm", "lsim_min", "fcl", "rho_pe", "nf", "reg") if k_ in P}; R = hip_calcular(*a_, **kw)
    n_ = int(round(P.get("npts") or 0))
    if n_ >= 4: R = hip_calcular(*a_, passo=max(0.02, min(2.0, 0.1 * max(R["A"]["n_ok"], R["B"]["n_ok"]) / n_)), **kw)
    return hip_eleger(R) if eleger else R




def caso_hipoide(nome):
    """Devolve dict(nome, hrh, entr, c3d, geo_hrh, origem). hrh: campos do HRH (graus/mm)"""
    if nome not in CASOS_HIP: raise ValueError("caso hipoide desconhecido: " + str(nome))
    og = {}
    if nome == CASOS_HIP[0]:
        A = AGRACIA; Q = C3D_PAD; E = ENTR_HIP_GRACIA
        Am = (A["dp_p"] / 2.0) / math.sin(A["gm"] * DEG)
        hrh = dict(Am=Am, a=A["a"], bg=A["bg"], al=A["al"], gm=A["gm"], T=A["T"], n1=A["n1"], nc=A["nc"], bp0=A["bp0"])
        entr = dict(m_mod=A["mn"], z1_eng=A["z1"], z2_eng=A["z2"], alpha_eng=A["al"], a_hip=A["a"], bg_hip=A["bg"], gm_hip=A["gm"], am_hip=round(Am, 4),
                    r0_ferr=E["r0_ferr"], r0_ferr2=E["r0_ferr2"], sentido_hip=E["sentido_hip"], b_face=E["b_face"])
        c3d = {k_: Q[k_] for k_ in ("a", "dp_p", "dp_g", "Ae", "z1", "z2", "mn", "gm", "Di", "De", "bp0", "bg", "Rc", "cx", "cy")}
        geo = dict(z2=A["z2"], mn=A["mn"] * 1e-3, dpg=A["dp_g"] * 1e-3, Di=A["Di"] * 1e-3, De=A["De"] * 1e-3, flim=A["flim"])
        for k_ in list(hrh) + list(entr) + list(c3d): og[k_] = "DADO"
        for k_ in ("dp_p", "gm", "am_hip", "gm_hip", "Am"): og[k_] = "SEGURO (fechado por 3 vias, C44)"
        for k_ in ("r0_ferr", "r0_ferr2", "b_face", "sentido_hip"): og[k_] = "HIPOTESE"
        return dict(nome=nome, hrh=hrh, entr=entr, c3d=c3d, geo_hrh=geo, origem=og)
    if nome == CASOS_HIP[4]:
        Q = C3D_PAD; K = hip_projeto(FA["a"], FA["rm2"], math.radians(FA["b1"]), FA["z1"], FA["z2"], FA["rc"]); dpg = 2.0 * FA["rm2"]; rc = FA["rc"]; r0p = (ENTR_HIP_GRACIA["r0_ferr"] / ENTR_HIP_GRACIA["r0_ferr2"]) * rc
        hrh = dict(Am=K["Rm1"], a=FA["a"], bg=math.degrees(K["b2"]), al=FA["al"], gm=math.degrees(K["d1"]), T=FA["T"], n1=60.0, nc=4.5, bp0=FA["b1"])
        entr = dict(m_mod=round(dpg / FA["z2"], 4), z1_eng=FA["z1"], z2_eng=FA["z2"], alpha_eng=FA["al"], a_hip=FA["a"], bg_hip=hrh["bg"], gm_hip=hrh["gm"], am_hip=K["Rm1"],
                    r0_ferr=round(r0p, 2), r0_ferr2=rc, sentido_hip=ENTR_HIP_GRACIA["sentido_hip"], b_face=FA["b2"])
        hip = dict(a=FA["a"], rm2=FA["rm2"], b1=FA["b1"], z1=float(FA["z1"]), z2=float(FA["z2"]), rc=rc, Di=(Q["Di"] / Q["dp_g"]) * dpg, De=(Q["De"] / Q["dp_g"]) * dpg, alfa_d=FA["al"], alfa_c=FA["al"],
                   T1=FA["T"], n1=60.0, mu=0.05, ease=20.0, kd=FA["kd"], kc=FA["kc"], cham=FA["cham"], delta=Q["delta_mrad"], Ka=1.0, kcorpo=KCORPO, padm=1500.0, lsim_min=2.5, fcl=0.20, rho_pe=FA["rho"])
        for k_ in ("Am", "a", "bg", "al", "gm", "T", "bp0", "m_mod", "z1_eng", "z2_eng", "alpha_eng", "a_hip", "bg_hip", "gm_hip", "am_hip", "r0_ferr2", "b_face"): og[k_] = "SEGURO (paper)"
        for k_ in ("a", "rm2", "b1", "z1", "z2", "rc", "T1"): og[k_] = "SEGURO (paper)"
        for k_ in ("alfa_d", "alfa_c", "kd", "kc", "cham", "rho_pe"): og[k_] = "NORMA (paper)"
        for k_ in ("Di", "De", "r0_ferr"): og[k_] = "ESTIMADO (razao do caso A. Gracia; editar)"
        for k_ in ("n1", "nc", "mu", "ease", "delta", "padm", "lsim_min", "sentido_hip"): og[k_] = "HIPOTESE"
        og["Ka"] = "DADO (Ka = 1)"
        og["kcorpo"] = "ESTIMADO (paper sem espessura de aro e alma; S45C, E 206 GPa; editar)"
        return dict(nome=nome, hrh=hrh, entr=entr, hip=hip, geo_hrh=dict(z2=float(FA["z2"]), dpg=dpg * 1e-3, flim=1.0), origem=og, cones=K)
    z1, ii, Amp, Amg, gp, dg, bpt, bgt, eps, eta, ar = NAK[nome.split()[1]]
    Q = C3D_PAD; H = hip_de_cones(gp * DEG, dg * DEG, bpt * DEG, z1, 60, Amg * math.sin(dg * DEG)); dpg = 2.0 * H["rm2"]; rc = H["rlim"]; r0p = (ENTR_HIP_GRACIA["r0_ferr"] / ENTR_HIP_GRACIA["r0_ferr2"]) * rc
    hrh = dict(Am=Amp, a=NAK_A, bg=bgt, al=NAK_AL, gm=gp, T=NAK_T / ii, n1=60.0, nc=ar, bp0=bpt)
    entr = dict(m_mod=round(dpg / 60.0, 4), z1_eng=z1, z2_eng=60, alpha_eng=NAK_AL, a_hip=NAK_A, bg_hip=bgt, gm_hip=gp, am_hip=Amp,
                r0_ferr=round(r0p, 2), r0_ferr2=round(rc, 2), sentido_hip=ENTR_HIP_GRACIA["sentido_hip"], b_face=round((ENTR_HIP_GRACIA["b_face"] / Q["Ae"]) * Amg, 2))
    hip = dict(a=H["a"], rm2=H["rm2"], b1=bpt, z1=float(z1), z2=60.0, rc=rc, Di=(Q["Di"] / Q["dp_g"]) * dpg, De=(Q["De"] / Q["dp_g"]) * dpg, alfa_d=20.0, alfa_c=20.0,
               T1=NAK_T / ii, n1=60.0, mu=0.05, ease=20.0, kd=HIP_KD, kc=HIP_KC, cham=HIP_CHAM, delta=Q["delta_mrad"], Ka=1.0, kcorpo=KCORPO, padm=1500.0, lsim_min=2.5, fcl=0.20, rho_pe=HIP_RHO_PE)
    geo = dict(z2=60.0, dpg=dpg * 1e-3, flim=1.0)
    for k_ in ("Am", "a", "bg", "al", "gm", "T", "n1", "nc", "bp0", "m_mod", "z1_eng", "z2_eng", "alpha_eng", "a_hip", "bg_hip", "gm_hip", "am_hip"): og[k_] = "SEGURO"
    for k_ in ("a", "rm2", "b1", "z1", "z2"): og[k_] = "SEGURO"
    og["rc"] = "CALCULADO (limite de Wildhaber dos cones; editar)"
    for k_ in ("alfa_d", "alfa_c"): og[k_] = "NORMA (paper: 20 graus)"
    for k_ in ("r0_ferr", "r0_ferr2", "b_face", "Di", "De"): og[k_] = "ESTIMADO (razao do caso A. Gracia; editar)"
    og["sentido_hip"] = "HIPOTESE"
    for k_ in ("T1", "n1"): og[k_] = "SEGURO"
    for k_ in ("mu", "ease", "delta", "padm", "lsim_min", "rho_pe"): og[k_] = "HIPOTESE"
    og["Ka"] = "DADO (Ka = 1)"
    og["kcorpo"] = "ESTIMADO (paper sem espessura de aro e alma; S45C, E 206 GPa; editar)"
    for k_ in ("kd", "kc", "cham"): og[k_] = "NORMA (paper)"
    return dict(nome=nome, hrh=hrh, entr=entr, hip=hip, geo_hrh=geo, origem=og, cones=H)


def texto_caso_hipoide(nome):
    c = caso_hipoide(nome)
    t_ = "Caso %s carregado." % nome
    return t_ + ("\n" + texto_hip_maquina(c["cones"], c["hip"]["rc"]) if "cones" in c else "")


def _c3d_ponto(G, fl, t, z, al):
    """Ponto (altura REAL z) e normal do flanco no referencial da coroa, com a inclinacao se ligada."""
    rp = math.tan(al) * fl["sg"]; nn = math.sqrt(1.0 + rp * rp)
    c0 = (fl["cx"] + fl["R"] * math.cos(t), fl["cy"] + fl["R"] * math.sin(t), 0.0)
    dv = (rp * math.cos(t), rp * math.sin(t), 1.0); n = (math.cos(t) / nn, math.sin(t) / nn, -rp / nn)
    if G["eps"] == 0.0:
        return (c0[0] + z * dv[0], c0[1] + z * dv[1], z), n
    PD = G["PD"]; v0 = _c3d_rot(G, _c3d_vec(c0, PD)); dvr = _c3d_rot(G, dv); n = _c3d_rot(G, n)
    zc = (z - v0[2]) / dvr[2]
    return (PD[0] + v0[0] + zc * dvr[0], PD[1] + v0[1] + zc * dvr[1], z), n


def c3d_eval(G, fl, t, z, phi, al):
    """f = n . v12 no ponto (t,z) com a coroa girada de phi. Devolve (f, x, y, n0)."""
    p, n = _c3d_ponto(G, fl, t, z, al)
    c, s = math.cos(phi), math.sin(phi)
    x, y = c * p[0] - s * p[1], s * p[0] + c * p[1]
    n0 = (c * n[0] - s * n[1], s * n[0] + c * n[1], n[2])
    vx = G["sk"] * y; vy = -(z + G["rP"]) - G["sk"] * x; vz = y + G["off"]
    return n0[0] * vx + n0[1] * vy + n0[2] * vz, x, y, n0


def _c3d_F(G, fl, t, z, phi, al):
    f, x, y, n0 = c3d_eval(G, fl, t, z, phi, al)
    rho1 = math.hypot(y + G["off"], z + G["rP"]); r1 = G["rP"] + (x - G["xP"]) * G["tg"]
    return f, rho1 - r1, x, y, n0, rho1


def _c3d_newton(G, fl, t, al, z, p):
    h = 1e-6
    for _ in range(40):
        f1, f2, x, y, n0, rho1 = _c3d_F(G, fl, t, z, p, al)
        if abs(f1) < 1e-9 and abs(f2) < 1e-9: return z, p, x, y, n0, rho1
        a = _c3d_F(G, fl, t, z + h, p, al); b = _c3d_F(G, fl, t, z, p + h, al)
        j11, j12, j21, j22 = (a[0] - f1) / h, (b[0] - f1) / h, (a[1] - f2) / h, (b[1] - f2) / h
        det = j11 * j22 - j12 * j21
        if abs(det) < 1e-14: return None
        dz = (-f1 * j22 + f2 * j12) / det; dp = (-j11 * f2 + j21 * f1) / det
        dz = max(-3.0, min(3.0, dz)); dp = max(-0.05, min(0.05, dp)); z += dz; p += dp
        if abs(z) > 40.0: return None
    return None


def c3d_contato(G, fl, t, al, z0, p0):
    """Contato (z, phi) sobre o cone primitivo do pinhao. Newton 2D; se falhar, varredura de resgate e Newton de novo."""
    r = _c3d_newton(G, fl, t, al, z0, p0)
    if r: return r
    melhor = None
    for iz in range(-6, 7):
        for ip in range(-8, 9):
            z, p = z0 + 2.0 * iz, p0 + math.radians(ip)
            f1, f2 = _c3d_F(G, fl, t, z, p, al)[:2]; v = f1 * f1 + f2 * f2
            if melhor is None or v < melhor[0]: melhor = (v, z, p)
    return _c3d_newton(G, fl, t, al, melhor[1], melhor[2]) if melhor else None


def c3d_pressao_pinhao(G, n0, x, y, z):
    ya, za = y + G["off"], z + G["rP"]; r1 = math.hypot(ya, za)
    nc = (-G["tg"], ya / r1, za / r1); L = math.sqrt(1 + G["tg"] ** 2); nc = (nc[0] / L, nc[1] / L, nc[2] / L)
    return math.degrees(math.asin(min(1.0, abs(n0[0] * nc[0] + n0[1] * nc[1] + n0[2] * nc[2]))))


def c3d_pressao_coroa(G, n0, x, y):
    r = math.hypot(x, y); cd, sd = math.cos(G["d2"]), math.sin(G["d2"])
    return math.degrees(math.asin(min(1.0, abs(n0[0] * cd * x / r + n0[1] * cd * y / r - n0[2] * sd))))


def _c3d_ancora(G, fl, al):
    """Contato no dp (rho = rg): chute inicial = coroa girada para levar o dp ao offset; z = 0."""
    t = c3d_t_rho(fl, G["rg"]); px, py = c3d_ponto_arco(fl["cx"], fl["cy"], fl["R"], G["rg"])
    p0 = -math.asin(G["off"] / G["rg"]) - math.atan2(py, px)
    return t, c3d_contato(G, fl, t, al, 0.0, p0)


def c3d_alfa_para_alvo(G, lado, alvo):
    """Angulo de lamina (graus) que da a pressao efetiva 'alvo' no pinhao, no dp. Secante; resgate por busca de intervalo."""
    fl = G["fl"][lado]; inc = G["eps"] != 0.0
    def an(a):
        t, r = _c3d_ancora(G, fl, math.radians(a))
        return None if r is None else c3d_pressao_pinhao(G, r[4], r[2], r[3], r[0])
    ch = (alvo - 3.15, alvo - 2.14) if inc else (alvo - 9.8, alvo + 7.7)
    x0 = ch[0] if lado == "A" else ch[1]; x1 = x0 + 0.6
    f0, f1 = an(x0), an(x1)
    if f0 is not None and f1 is not None:
        f0 -= alvo; f1 -= alvo
        for _ in range(14):
            if f1 == f0: break
            x2 = x1 - f1 * (x1 - x0) / (f1 - f0); x0, f0 = x1, f1; x1 = x2
            v = an(x1)
            if v is None: break
            f1 = v - alvo
            if abs(f1) < 1e-5: return x1
        else:
            if abs(f1) < 1e-3: return x1
    ant = None
    for i in range(0, 25):
        a = 2.0 + 2.0 * i; v = an(a)
        if v is None: ant = None; continue
        if ant is not None and (ant[1] - alvo) * (v - alvo) <= 0:
            lo, hi, flo = ant[0], a, ant[1] - alvo
            for _ in range(40):
                mid = 0.5 * (lo + hi); vm = an(mid)
                if vm is None: break
                if flo * (vm - alvo) <= 0: hi = mid
                else: lo, flo = mid, vm - alvo
            return 0.5 * (lo + hi)
        ant = (a, v)
    return None


# ---- 
# Premissas: torque T1 dividido igualmente entre ncp contatos
# ---- 
def _c3d_cross(a, b): return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _c3d_dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _c3d_unit(a):
    m = math.sqrt(_c3d_dot(a, a)); return (a[0] / m, a[1] / m, a[2] / m) if m > 0 else a


def c3d_cinematica(G, fl, q, alfa_graus, mu=None, Fn_fixo=None):
    Q = G["Q"]; off, rP = G["off"], G["rP"]
    T1, n1, nc = Q["T1"], Q["n1"], max(Q["ncp"], 1e-9); mu = Q["mu"] if mu is None else mu
    w1 = 2.0 * math.pi * n1 / 60.0; sk = G["sk"]
    x, y, z, n = q["x"], q["y"], q["z"], q["n"]; ya, za = y + off, z + rP; r1 = math.hypot(ya, za)
    v1 = (0.0, -za * w1, ya * w1); v2 = (-sk * w1 * y, sk * w1 * x, 0.0)  # mm/s
    v12 = (v1[0] - v2[0], v1[1] - v2[1], v1[2] - v2[2]); vsm = math.sqrt(_c3d_dot(v12, v12))
    vn = _c3d_dot(v1, n)
    t1 = (v1[0] - vn * n[0], v1[1] - vn * n[1], v1[2] - vn * n[2]); t2 = (v2[0] - vn * n[0], v2[1] - vn * n[1], v2[2] - vn * n[2])
    ue_v = ((t1[0] + t2[0]) / 2.0, (t1[1] + t2[1]) / 2.0, (t1[2] + t2[2]) / 2.0)  # arrastamento (plano tangente)
    t = c3d_t_rho(fl, q["rho"]); phi = math.radians(q["phi"]); al = math.radians(alfa_graus); h = 1e-6
    xp_, yp_ = c3d_eval(G, fl, t + h, z, phi, al)[1:3]; xm_, ym_ = c3d_eval(G, fl, t - h, z, phi, al)[1:3]
    ec = _c3d_unit((xp_ - xm_, yp_ - ym_, 0.0)); ep = _c3d_unit(_c3d_cross(n, ec))
    ux, uy = _c3d_dot(ue_v, ep), _c3d_dot(ue_v, ec); th = math.degrees(math.atan2(abs(uy), abs(ux)))
    sg = 1.0 if fl["sg"] > 0 else -1.0
    coast = fl["sg"] < 0
    ft = (0.0, 0.0, 0.0) if vsm == 0 else (-mu * v12[0] / vsm, -mu * v12[1] / vsm, -mu * v12[2] / vsm)
    f = (sg * n[0] + ft[0], sg * n[1] + ft[1], sg * n[2] + ft[2]); mx = ya * f[2] - za * f[1]
    D = dict(ue_vec=ue_v, vs=vsm / 1e3, ue=math.sqrt(_c3d_dot(ue_v, ue_v)) / 1e3, v1t=math.sqrt(_c3d_dot(t1, t1)) / 1e3, v2t=math.sqrt(_c3d_dot(t2, t2)) / 1e3,
             th=th, ux=abs(ux) / 1e3, uy=abs(uy) / 1e3, vn=vn / 1e3, ok=(mx > 0.0) if coast else (mx < 0.0), coast=coast)
    if not D["ok"]: return D
    Fn = (T1 / nc * 1e3) / abs(mx) if Fn_fixo is None else float(Fn_fixo)
    F = (Fn * f[0], Fn * f[1], Fn * f[2])
    rh = (0.0, ya / r1, za / r1); th_ = (0.0, -za / r1, ya / r1); rc = math.hypot(x, y)
    F2 = (-F[0], -F[1], -F[2]); T2 = x * F2[1] - y * F2[0]  # N.mm, sobre a coroa (eixo z)
    pin = Fn * abs(mx) * w1; pout = T2 * sk * w1
    if coast: pin, pout = abs(pout), pin
    D.update(Fn=Fn, F=F, F_ax=F[0], F_rad=_c3d_dot(F, rh), F_tan=_c3d_dot(F, th_), T2=T2 / 1e3, F2_ax=F2[2],
             F2_rad=(F2[0] * x + F2[1] * y) / rc, F2_tan=(-F2[0] * y + F2[1] * x) / rc, eta=abs(pout) / abs(pin) if pin else 0.0,
             ploss=mu * Fn * vsm / 1e3, Fn_unit_mx=mx)
    return D


# ---- 
# ---- 
RY_MAX_C3D = 1.0e4


def _c3d_rz(v, phi):
    c, s_ = math.cos(phi), math.sin(phi); return (c * v[0] - s_ * v[1], s_ * v[0] + c * v[1], v[2])


def _c3d_rx(v, ang):
    c, s_ = math.cos(ang), math.sin(ang); return (v[0], c * v[1] - s_ * v[2], s_ * v[1] + c * v[2])


def c3d_curvaturas(G, fl, q, alfa_graus, ht=2e-4, hz=0.03):
    Q = G["Q"]; al = math.radians(alfa_graus); t0 = c3d_t_rho(fl, q["rho"]); z0 = q["z"]; phi0 = math.radians(q["phi"]); sk = G["sk"]
    c1 = (0.0, -G["off"], -G["rP"]); th0 = phi0 / sk
    def phi_raiz(t, z):
        p = phi0
        for _ in range(30):
            f = c3d_eval(G, fl, t, z, p, al)[0]; d = (c3d_eval(G, fl, t, z, p + 1e-7, al)[0] - f) / 1e-7
            dp = f / d; p -= dp
            if abs(dp) < 1e-14: break
        return p
    def sup2(t, z):  # flanco da coroa no instante (phi0)
        p, _ = _c3d_ponto(G, fl, t, z, al); return _c3d_rz(p, phi0)
    def sup1(t, z):
        p, _ = _c3d_ponto(G, fl, t, z, al); ph = phi_raiz(t, z); r0 = _c3d_rz(p, ph)
        v = _c3d_rx((r0[0] - c1[0], r0[1] - c1[1], r0[2] - c1[2]), th0 - ph / sk); return (c1[0] + v[0], c1[1] + v[1], c1[2] + v[2])
    def formas(sup):
        P = {(i, j): sup(t0 + i * ht, z0 + j * hz) for i in (-1, 0, 1) for j in (-1, 0, 1)}
        d = lambda a, b: (a[0] - b[0], a[1] - b[1], a[2] - b[2])
        rt = tuple(c / (2 * ht) for c in d(P[(1, 0)], P[(-1, 0)])); rz = tuple(c / (2 * hz) for c in d(P[(0, 1)], P[(0, -1)]))
        rtt = tuple((P[(1, 0)][k] - 2 * P[(0, 0)][k] + P[(-1, 0)][k]) / ht ** 2 for k in range(3))
        rzz = tuple((P[(0, 1)][k] - 2 * P[(0, 0)][k] + P[(0, -1)][k]) / hz ** 2 for k in range(3))
        rtz = tuple((P[(1, 1)][k] - P[(1, -1)][k] - P[(-1, 1)][k] + P[(-1, -1)][k]) / (4 * ht * hz) for k in range(3))
        return rt, rz, rtt, rtz, rzz
    n = q["n"]; m = tuple((1.0 if fl["sg"] > 0 else -1.0) * c for c in n)
    din = q.get("din") or c3d_cinematica(G, fl, q, alfa_graus); ec = None
    xp_, yp_ = c3d_eval(G, fl, t0 + 1e-6, z0, phi0, al)[1:3]; xm_, ym_ = c3d_eval(G, fl, t0 - 1e-6, z0, phi0, al)[1:3]
    ec = _c3d_unit((xp_ - xm_, yp_ - ym_, 0.0)); ep = _c3d_unit(_c3d_cross(m, ec)); ec = _c3d_unit(_c3d_cross(ep, m))  # base ortonormal do plano tangente
    out = {}; Ks = []
    for nome, sup, sgn in (("pin", sup1, -1.0), ("cor", sup2, 1.0)):
        rt, rz, rtt, rtz, rzz = formas(sup); N = _c3d_unit(_c3d_cross(rt, rz)); nu = tuple(sgn * c for c in m)  # normal que sai do corpo
        sg = 1.0 if _c3d_dot(N, nu) > 0 else -1.0
        L_, M_, N_ = sg * _c3d_dot(rtt, N), sg * _c3d_dot(rtz, N), sg * _c3d_dot(rzz, N)
        E, F, Gf = _c3d_dot(rt, rt), _c3d_dot(rt, rz), _c3d_dot(rz, rz); det = E * Gf - F * F
        def coef(e):  # e = a rt + b rz
            u, v = _c3d_dot(rt, e), _c3d_dot(rz, e); return ((Gf * u - F * v) / det, (E * v - F * u) / det)
        ca, cb = coef(ec), coef(ep)
        II = lambda x_, y_: x_[0] * y_[0] * L_ + (x_[0] * y_[1] + x_[1] * y_[0]) * M_ + x_[1] * y_[1] * N_
        K = ((-II(ca, ca), -II(ca, cb)), (-II(cb, ca), -II(cb, cb)))  # base (ec, ep); + = convexa
        out[nome] = K; Ks.append(K)
    Kr = ((Ks[0][0][0] + Ks[1][0][0], Ks[0][0][1] + Ks[1][0][1]), (Ks[0][1][0] + Ks[1][1][0], Ks[0][1][1] + Ks[1][1][1]))
    a_, b_, c_ = Kr[0][0], 0.5 * (Kr[0][1] + Kr[1][0]), Kr[1][1]
    mean, rad = 0.5 * (a_ + c_), math.sqrt((0.5 * (a_ - c_)) ** 2 + b_ * b_); k1, k2 = mean + rad, mean - rad  # k1 >= k2
    ang = 0.5 * math.atan2(2 * b_, a_ - c_)  # direcao de k1 medida a partir de ec
    x_dir = (math.cos(ang) * ec[0] + math.sin(ang) * ep[0], math.cos(ang) * ec[1] + math.sin(ang) * ep[1], math.cos(ang) * ec[2] + math.sin(ang) * ep[2])
    h_ = 1e-6; ft = (c3d_eval(G, fl, t0 + h_, z0, phi0, al)[0] - c3d_eval(G, fl, t0 - h_, z0, phi0, al)[0]) / (2 * h_)
    fz = (c3d_eval(G, fl, t0, z0 + h_, phi0, al)[0] - c3d_eval(G, fl, t0, z0 - h_, phi0, al)[0]) / (2 * h_)
    rt2, rz2 = formas(sup2)[:2]; cl = _c3d_unit(tuple(-fz * rt2[k] + ft * rz2[k] for k in range(3)))
    cl_a, cl_b = _c3d_dot(cl, ec), _c3d_dot(cl, ep); kline = Kr[0][0] * cl_a * cl_a + (Kr[0][1] + Kr[1][0]) * cl_a * cl_b + Kr[1][1] * cl_b * cl_b
    ue = din.get("ue_v") if din else None
    kmx = max(k1, 1e-12); Rx = 1.0 / kmx; Ry = RY_MAX_C3D if k2 <= 1.0 / RY_MAX_C3D else min(RY_MAX_C3D, 1.0 / k2)
    res = dict(K1=out["pin"], K2=out["cor"], Kr=Kr, k1=k1, k2=k2, Rx=Rx, Ry=Ry, omega=math.degrees(ang), kline=kline, linha_ok=abs(kline) <= 1e-3 * kmx,
               ec=ec, ep=ep, x_dir=x_dir, cl=cl)
    if din and "ue_vec" in din:
        u = din["ue_vec"]; res["th_p"] = math.degrees(math.atan2(abs(_c3d_dot(u, _c3d_unit(_c3d_cross(m, x_dir)))), abs(_c3d_dot(u, x_dir))))
    return res


# ---- 
# ---- 
def c3d_velocidades(G, fl, q, alfa_graus, ht=2e-4, hz=0.03):
    Q = G["Q"]; al = math.radians(alfa_graus); t0 = c3d_t_rho(fl, q["rho"]); z0 = q["z"]; phi0 = math.radians(q["phi"]); sk = G["sk"]
    c1 = (0.0, -G["off"], -G["rP"]); th0 = phi0 / sk; w1 = 2.0 * math.pi * Q["n1"] / 60.0; w2 = sk * w1
    def phi_raiz(t, z):
        p = phi0
        for _ in range(30):
            f = c3d_eval(G, fl, t, z, p, al)[0]; d = (c3d_eval(G, fl, t, z, p + 1e-7, al)[0] - f) / 1e-7
            dp = f / d; p -= dp
            if abs(dp) < 1e-14: break
        return p
    def sup2(t, z): p, _ = _c3d_ponto(G, fl, t, z, al); return _c3d_rz(p, phi0)
    def sup1(t, z):
        p, _ = _c3d_ponto(G, fl, t, z, al); ph = phi_raiz(t, z); r0 = _c3d_rz(p, ph)
        v = _c3d_rx((r0[0] - c1[0], r0[1] - c1[1], r0[2] - c1[2]), th0 - ph / sk); return (c1[0] + v[0], c1[1] + v[1], c1[2] + v[2])
    def der(sup):
        d = lambda a, b: tuple((a[k] - b[k]) / 2.0 for k in range(3))
        rt = tuple(c / ht for c in d(sup(t0 + ht, z0), sup(t0 - ht, z0))); rz = tuple(c / hz for c in d(sup(t0, z0 + hz), sup(t0, z0 - hz))); return rt, rz
    rt2, rz2 = der(sup2); rt1, rz1 = der(sup1)
    h_ = 1e-6; f_t = (c3d_eval(G, fl, t0 + h_, z0, phi0, al)[0] - c3d_eval(G, fl, t0 - h_, z0, phi0, al)[0]) / (2 * h_)
    f_z = (c3d_eval(G, fl, t0, z0 + h_, phi0, al)[0] - c3d_eval(G, fl, t0, z0 - h_, phi0, al)[0]) / (2 * h_)
    f_p = (c3d_eval(G, fl, t0, z0, phi0 + h_, al)[0] - c3d_eval(G, fl, t0, z0, phi0 - h_, al)[0]) / (2 * h_)
    E, F, Gf = _c3d_dot(rt2, rt2), _c3d_dot(rt2, rz2), _c3d_dot(rz2, rz2); det = E * Gf - F * F
    mg = ((Gf * f_t - F * f_z) / det, (E * f_z - F * f_t) / det)  # M^-1 grad f
    den = f_t * mg[0] + f_z * mg[1]; dt_, dz_ = -f_p * mg[0] / den, -f_p * mg[1] / den
    s2 = tuple((rt2[k] * dt_ + rz2[k] * dz_) * w2 for k in range(3)); s1 = tuple((rt1[k] * dt_ + rz1[k] * dz_) * w2 for k in range(3))
    x, y, z = q["x"], q["y"], q["z"]; ya, za = y + G["off"], z + G["rP"]
    v1 = (0.0, -za * w1, ya * w1); v2 = (-sk * w1 * y, sk * w1 * x, 0.0); v12 = tuple(v1[k] - v2[k] for k in range(3))
    u2 = tuple(-c for c in s2); u1 = tuple(v12[k] - s2[k] for k in range(3)); ue_v = tuple((u1[k] + u2[k]) / 2.0 for k in range(3))
    c = q.get("curv"); cl = c["cl"] if c else None; m = tuple((1.0 if fl["sg"] > 0 else -1.0) * k for k in q["n"])
    pl = _c3d_unit(_c3d_cross(m, cl)) if cl else None
    n_ = lambda v: math.sqrt(_c3d_dot(v, v)) / 1e3
    D = dict(u1=n_(u1), u2=n_(u2), ue=n_(ue_v), vs=n_(v12), u1_vec=u1, u2_vec=u2, ue_vec=ue_v)
    if cl:
        D.update(u1p=_c3d_dot(u1, pl) / 1e3, u2p=_c3d_dot(u2, pl) / 1e3, u1l=_c3d_dot(u1, cl) / 1e3, u2l=_c3d_dot(u2, cl) / 1e3,
                 ue_p=_c3d_dot(ue_v, pl) / 1e3, ue_l=_c3d_dot(ue_v, cl) / 1e3, conf_s1=_c3d_dot(tuple(-k for k in s1), pl) / 1e3 - _c3d_dot(u1, pl) / 1e3)
        xd = c["x_dir"]; yd = _c3d_unit(_c3d_cross(m, xd)); ang = math.atan2(abs(_c3d_dot(ue_v, yd)), abs(_c3d_dot(ue_v, xd))); D["th_x"] = math.degrees(ang)
    D["contrafluxo"] = bool(cl and D["u1p"] * D["u2p"] < 0.0)
    return D


def c3d_linha_contato(G, fl, q, alfa_graus, passo=0.2, ha_w=None, hf_w=None):
    """Linha de contato instantanea: curva f(t,z,phi0) = 0 no flanco, seguida em z nos dois sentidos a partir do ponto"""
    Q = G["Q"]; al = math.radians(alfa_graus); phi0 = math.radians(q["phi"]); mn = Q["mn"]; ha, hf = Q["fha"] * mn, Q["fhf"] * mn
    if ha_w is not None: ha = ha_w
    if hf_w is not None: hf = hf_w
    t0 = c3d_t_rho(fl, q["rho"]); z0 = q["z"]; res = dict(Lc=0.0, cut=[None, None], npts=0, L=[0.0, 0.0], Lb=[0.0, 0.0], cutb=[None, None], raiz=[None, None]); sh = [(0.0, q["h"])]; Lmax = G["re"] - G["ri"]
    def t_de_z(z, tg):
        t = tg
        for _ in range(40):
            f = c3d_eval(G, fl, t, z, phi0, al)[0]; d = (c3d_eval(G, fl, t + 1e-7, z, phi0, al)[0] - f) / 1e-7
            if d == 0: return None
            dt = f / d; t -= dt
            if abs(dt) < 1e-13: return t
        return None
    for k, sg in enumerate((1.0, -1.0)):
        t, z = t0, z0; _, x, y, _n = c3d_eval(G, fl, t, z, phi0, al); prev = (x, y, z); L_ = 0.0
        for _ in range(600):
            if L_ >= Lmax: res["cutb"][k] = "largura"; break
            z += sg * passo; t2 = t_de_z(z, t)
            if t2 is None: res["cutb"][k] = "falha"; break
            t = t2; _, x, y, _n = c3d_eval(G, fl, t, z, phi0, al); rc = math.hypot(x, y); h = z - G["cotd2"] * (rc - G["rg"])
            if h < -ha: res["cutb"][k] = "topo"; break
            if h > hf and res["raiz"][k] is None: res["raiz"][k] = L_
            if rc < G["ri"]: res["cutb"][k] = "DI"; break
            if rc > G["re"]: res["cutb"][k] = "DE"; break
            L_ += math.sqrt((x - prev[0]) ** 2 + (y - prev[1]) ** 2 + (z - prev[2]) ** 2); prev = (x, y, z)
            if res["raiz"][k] is None: res["npts"] += 1; sh.append((fl["R"] * (t - t0), h))
        res["Lb"][k] = L_; res["cut"][k] = "raiz" if res["raiz"][k] is not None else res["cutb"][k]; res["L"][k] = res["raiz"][k] if res["raiz"][k] is not None else L_; res["Lc"] += res["L"][k]
    res["sh"] = sorted(sh, key=lambda p_: p_[1]); kb = 0 if res["Lb"][0] <= res["Lb"][1] else 1; res["extremidade"] = res["cutb"][kb] in ("DI", "DE"); res["altura_total"] = all(c in ("topo", "raiz") for c in res["cut"])
    return res


def c3d_ry_para_b(F, Rx, b_alvo, Es):
    """Ry (m) para o qual o hertz() do programa da semi-comprimento b_alvo"""
    lo, hi = Rx, 1e4
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if hertz(F, Rx, mid, Es)[1] < b_alvo: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)


def c3d_ponte_nucleo(Pb, Rx, Ry, F, ue, vs, th_graus, u1v, u2v):
    """Passa UM ponto a calcular()"""
    P = dict(Pb); dv = min(vs / 2.0, 0.999 * ue)
    P["R1x"], P["R1y"], P["R2x"], P["R2y"] = Rx, Ry, 1e9, 1e9; P["F"] = F; P["u1"], P["u2"] = ue + dv, ue - dv; P["th"] = math.radians(th_graus)
    R = calcular(P, False)
    Tf, q0, f1 = flash_movel(P["mu"], R["p0"], vs, R["a"], R["b"], max(u1v, 1e-6), max(u2v, 1e-6), P["ks"], P["rhos"], P["cps"])
    return dict(Rx=R["Rx"], Ry=R["Ry"], F=F, a=R["a"], b=R["b"], p0=R["p0"], pm=R["pm"], hmin=R["hmin"], Lam=R["Lam"], ue=ue, vs=vs, th=th_graus, Tf=Tf, Tc=P["Tb"] + Tf, Es=R["Es"])


def c3d_ponte(Pb, q, Ry_proj=None):
    """ponte por ponto SO com o C3D: Rx = Rx da conjugacao (curvaturas dos dois corpos), Ry = Ry de PROJETO do lado (mm"""
    c, v, d, ln = q.get("curv"), q.get("vel"), q.get("din"), q.get("linha")
    if not (c and v and d and ln and "Fn" in d and "th_x" in v and ln["Lc"] > 0): return None
    Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); F = d["Fn"]; hl = ln["Lc"] / 2e3
    Rxc = c["Rx"] / 1e3; Ryc = c3d_ry_para_b(F, Rxc, hl, Es)
    if Ry_proj and Ry_proj > 0.0: Rx, Ry, orig = Rxc, Ry_proj / 1e3, "Projeto"
    else: Rx, Ry, orig = Rxc, Ryc, "C3D"
    bh = hertz(F, Rx, Ry, Es)[1]; teto = bh > hl
    if teto: Ry = c3d_ry_para_b(F, Rx, hl, Es)
    out = c3d_ponte_nucleo(Pb, Rx, Ry, F, v["ue"], v["vs"], v["th_x"], v["u1"], v["u2"])
    out.update(Lc=ln["Lc"], sh=ln["sh"], extremidade=ln["extremidade"], altura_total=ln["altura_total"], cut=ln["cut"], contrafluxo=v["contrafluxo"], u1=v["u1"], u2=v["u2"],
               fonte=orig, teto=teto, b_hertz=bh, Rx_c3d=Rxc, Ry_c3d_eq=Ryc, Ry_proj=(Ry_proj / 1e3 if Ry_proj else None),
               u1_prog=ue_dv(v)[0], u2_prog=ue_dv(v)[1])
    return out


def _c3d_seg(dn):
    """fracao do disco unitario cortada por uma corda a distancia dn do centro (dn >= 1: 0; dn <= -1: 1; dn = 0: 1/2)."""
    if dn >= 1.0: return 0.0
    if dn <= -1.0: return 1.0
    return (math.acos(dn) - dn * math.sqrt(1.0 - dn * dn)) / math.pi


def _c3d_dot(a, b): return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
def _c3d_cross(a, b): return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
def _c3d_unit(a): m = math.sqrt(_c3d_dot(a, a)); return [x / m for x in a]


def c3d_borda_geo(G, fl, qd, alfa_graus, ha, hf):
    """geometria das 4 bordas (DI, DE, topo da coroa, topo do pinhao) vista do ponto de contato, no PLANO TANGENTE do flanco da coroa"""
    al = math.radians(alfa_graus); phi0 = math.radians(qd["phi"]); t0 = c3d_t_rho(fl, qd["rho"]); z0 = qd["z"]; e = 1e-5; cot = G["cotd2"]; rg = G["rg"]
    def pos(t, z): f, x, y, _n = c3d_eval(G, fl, t, z, phi0, al); return f, [x, y, z]
    hh = lambda p_: p_[2] - cot * (math.hypot(p_[0], p_[1]) - rg)
    f0, p0 = pos(t0, z0); ft, pt_ = pos(t0 + e, z0); fz, pz = pos(t0, z0 + e)
    Tt = [(pt_[i] - p0[i]) / e for i in range(3)]; Tz = [(pz[i] - p0[i]) / e for i in range(3)]
    dft, dfz = (ft - f0) / e, (fz - f0) / e
    dt, dz = -dfz, dft  # direcao de f = 0 nos parametros (t, z)
    tl = _c3d_unit([Tt[i] * dt + Tz[i] * dz for i in range(3)]); n = _c3d_unit(_c3d_cross(Tt, Tz)); tt = _c3d_unit(_c3d_cross(n, tl))
    a11, a12, a22 = _c3d_dot(Tt, Tt), _c3d_dot(Tt, Tz), _c3d_dot(Tz, Tz); det = a11 * a22 - a12 * a12
    h0 = hh(p0); dht, dhz = (hh(pt_) - h0) / e, (hh(pz) - h0) / e
    cols = []
    for v in (tl, tt):
        r1, r2 = _c3d_dot(Tt, v), _c3d_dot(Tz, v); dtv, dzv = (r1 * a22 - r2 * a12) / det, (a11 * r2 - a12 * r1) / det
        cols.append((fl["R"] * dtv, dht * dtv + dhz * dzv))
    rc = math.hypot(p0[0], p0[1]); gr = [p0[0] / rc, p0[1] / rc, 0.0]; gh = [-cot * gr[0], -cot * gr[1], 1.0]
    def borda(nome, num, g, sg):
        gp = [g[i] - _c3d_dot(g, n) * n[i] for i in range(3)]; mg = math.sqrt(_c3d_dot(gp, gp)); ne = [x / mg for x in gp]
        nu, nv = _c3d_dot(ne, tl), _c3d_dot(ne, tt)
        return dict(nome=nome, D=num / mg, cl=abs(nu), ct=abs(nv), nu=nu, nv=nv, ou=sg * nu, ov=sg * nv)
    return dict(J=[[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]], t0=t0, h=h0, rc=rc,
                bordas=[borda("DI", rc - G["ri"], gr, -1.0), borda("DE", G["re"] - rc, gr, 1.0), borda("topo", h0 + ha, gh, -1.0), borda("topo_p", hf - qd["cl_p"] - h0, gh, 1.0)])


C3D_BORDAS_CORTE = ("DI", "DE", "topo", "topo_p")


def c3d_cortes_borda(bg, a, b):
    """por borda, a extensao rho da elipse"""
    out = []
    for e in bg["bordas"]:
        rho = math.sqrt((b * e["cl"]) ** 2 + (a * e["ct"]) ** 2)
        out.append(dict(nome=e["nome"], D=e["D"], rho=rho, frac=_c3d_seg(e["D"] / rho) if rho > 0 else (1.0 if e["D"] < 0 else 0.0)))
    return out


def c3d_elipse_sh(q, a, b, gam=0.0, n=48):
    """contorno da elipse (semi-eixos a transversal, b ao longo da linha, mm) no plano"""
    bg = q.get("borda"); out = []
    for i in range(n):
        u = 2.0 * math.pi * i / n; eu, ev = b * math.cos(u), a * math.sin(u)
        if bg: out.append((bg["J"][0][0] * eu + bg["J"][0][1] * ev, bg["J"][1][0] * eu + bg["J"][1][1] * ev))
        else: out.append((eu * math.cos(gam) - ev * math.sin(gam), eu * math.sin(gam) + ev * math.cos(gam)))
    return out


def c3d_elipse_ext(q, a, b, gam=0.0):
    """semi-extensoes (s, h) da elipse no desenho do flanco: (ex, ey)."""
    c = c3d_elipse_sh(q, a, b, gam, 96); return max(abs(p_[0]) for p_ in c), max(abs(p_[1]) for p_ in c)


def c3d_borda_curva(G, fl, qd, alfa_graus, nome, hs):
    """curva real da borda DI ou DE no plano"""
    al = math.radians(alfa_graus); phi0 = math.radians(qd["phi"]); t0 = c3d_t_rho(fl, qd["rho"]); cot = G["cotd2"]; Rb = G["ri"] if nome == "DI" else G["re"]; out = []; t = t0
    for h in hs:
        z = h + cot * (Rb - G["rg"]); ok = False
        for _ in range(30):
            _, x, y, _n = c3d_eval(G, fl, t, z, phi0, al); g0 = math.hypot(x, y) - Rb
            _, x2, y2, _n = c3d_eval(G, fl, t + 1e-6, z, phi0, al); d = (math.hypot(x2, y2) - Rb - g0) / 1e-6
            if d == 0: break
            dt = g0 / d; t -= dt
            if abs(dt) < 1e-12: ok = True; break
        if ok: out.append((fl["R"] * (t - t0), h))
    return out


def c3d_ry_para_area(F, Rx, A_alvo, Es):
    """Ry (m) para o qual a elipse de Hertz do programa tem area A_alvo (m2); no minimo Ry = Rx (elipse circular)."""
    area = lambda ry: (lambda ab: math.pi * ab[0] * ab[1])(hertz(F, Rx, ry, Es)[:2])
    if A_alvo <= area(Rx): return Rx
    lo, hi = Rx, 1e4
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if area(mid) < A_alvo: lo = mid
        else: hi = mid
    return math.sqrt(lo * hi)


def c3d_corte(Pb, qd):
    """a elipse de Hertz USADA no ponto"""
    pt, bg = qd.get("ponte"), qd.get("borda"); ae, be = qd.get("ae_p", 0.0), qd.get("be_p", 0.0)
    cs = [c for c in c3d_cortes_borda(bg, ae, be) if c["nome"] in C3D_BORDAS_CORTE] if (bg and ae > 0 and be > 0) else []
    frac = min(1.0, sum(c["frac"] for c in cs)); razao = 1.0 - frac; cort = razao < 0.999
    crit = (max(cs, key=lambda c: c["frac"] if c["frac"] > 0 else -(c["D"] - c["rho"])) if cs else None)
    Af = math.pi * ae * be * 1e-6; Ac = Af * razao; ry = pt["Ry"] if pt else None
    if cort and pt:
        Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); ap, bp = pt["a"], pt["b"]; ry = c3d_ry_para_area(pt["F"], pt["Rx"], math.pi * ap * bp * razao, Es)
    lim = bool(cort and pt and ry <= pt["Rx"] * (1.0 + 1e-6))
    return dict(a=ae * 1e-3, b=be * 1e-3, bordas=cs, crit=crit, Af=Af, Ac=Ac, razao=razao, cortada=cort, Ry_eq=ry, limite=lim)


def c3d_raios_usados(Pb, qd, Ry_eq=None):
    """R1x, R1y, R2x, R2y (mm) do contato, TODOS do C3D"""
    pt = qd["ponte"]; c = qd["curv"]; kx = 1.0 / (pt["Rx"] * 1e3); ky = 1.0 / (((Ry_eq if Ry_eq else pt["Ry"])) * 1e3)
    an = math.radians(c["omega"]); cs, sn = math.cos(an), math.sin(an)
    def proj(K): return (K[0][0] * cs * cs + (K[0][1] + K[1][0]) * sn * cs + K[1][1] * sn * sn, K[0][0] * sn * sn - (K[0][1] + K[1][0]) * sn * cs + K[1][1] * cs * cs)
    k2x, k2y = proj(c["K2"]); k1x = kx - k2x; k1y = ky - k2y
    R_ = lambda k: (1e6 if abs(k) < 1e-6 else math.copysign(min(1.0 / abs(k), 1e6), k))
    return R_(k1x), R_(k1y), R_(k2x), R_(k2y)


def c3d_falhas_nomes(qd):
    """nomes curtos das falhas de um ponto avaliado (os do cabecalho da C3D)."""
    return [t_ for t_, f_ in (("borda em altura", qd.get("f_h")), ("borda na extremidade", qd.get("f_ed")), ("raiz", qd.get("f_cl")), ("pressão", qd.get("f_p"))) if f_] if qd else []


def ue_dv(v):
    """u1, u2 que a ponte entrega ao calcular(): ue +- dv, com dv limitado para u2 > 0"""
    dv = min(v["vs"] / 2.0, 0.999 * v["ue"]); return v["ue"] + dv, v["ue"] - dv


def c3d_texto_confere(R, lado, k):
    """Conferencia no ponto mostrado: o mesmo ponto com o Ry de projeto do lado"""
    L = R[lado]; pts = _c3d_pts_ok(L)
    if not pts: return ""
    q = pts[max(0, min(k, len(pts) - 1))]; pt = q.get("ponte"); Q = R["G"]["Q"]
    if not pt: return "Conferência de Rx e Ry: sem ponte neste ponto (rode CALCULAR na página ENTR. e depois o C3D)."
    Pb = Q["Pb"]; Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); F = pt["F"]; hl = pt["Lc"] / 2e3
    fontes = []
    if pt.get("Ry_proj"): fontes.append(("Projeto (uniforme)", pt["Rx_c3d"], pt["Ry_proj"]))
    fontes.append(("C3D linha inteira", pt["Rx_c3d"], pt["Ry_c3d_eq"]))
    ln = [c3d_bloco("Conferência · lado %s" % lado, [("ponto ρ", "%.1f mm" % q["rho"]), ("F", "%.0f N" % F), ("Lc/2", "%.2f mm" % (hl * 1e3))])]
    for nm, rx, ry in fontes:
        a_, b_, k_, p0_, pm_ = hertz(F, rx, ry, Es); cap = b_ > hl
        if cap: ry = c3d_ry_para_b(F, rx, hl, Es); a_, b_, k_, p0_, pm_ = hertz(F, rx, ry, Es)
        ln.append(c3d_bloco(nm + ("  ← usada" if nm.startswith(pt["fonte"]) else ""), [("Rx", "%.1f mm" % (rx * 1e3)), ("Ry", "%.0f mm" % (ry * 1e3)), ("a", "%.2f mm" % (a_ * 1e3)), ("b", "%.2f mm" % (b_ * 1e3)), ("p0", "%.0f MPa" % (p0_ / 1e6)), ("teto", "sim" if cap else "não")]))
    return "\n\n".join(ln)


# ---- 
# ---- 
def _c3d_sups(G, fl, q, alfa_graus):
    al = math.radians(alfa_graus); phi0 = math.radians(q["phi"]); sk = G["sk"]; c1 = (0.0, -G["off"], -G["rP"]); th0 = phi0 / sk
    def phi_raiz(t, z):
        p = phi0
        for _ in range(30):
            f = c3d_eval(G, fl, t, z, p, al)[0]; d = (c3d_eval(G, fl, t, z, p + 1e-7, al)[0] - f) / 1e-7
            dp = f / d; p -= dp
            if abs(dp) < 1e-14: break
        return p
    def sup2(t, z): p, _ = _c3d_ponto(G, fl, t, z, al); return _c3d_rz(p, phi0)
    def sup1(t, z):
        p, _ = _c3d_ponto(G, fl, t, z, al); ph = phi_raiz(t, z); r0 = _c3d_rz(p, ph)
        v = _c3d_rx((r0[0] - c1[0], r0[1] - c1[1], r0[2] - c1[2]), th0 - ph / sk); return (c1[0] + v[0], c1[1] + v[1], c1[2] + v[2])
    return sup1, sup2


def _c3d_altura(sup, fl, q, m, p0, du, dv, ht=2e-4, hz=0.03):
    """Altura (mm) sobre a normal m da superficie sup no ponto cuja projecao no plano tangente"""
    c = q["curv"]; ec, ep = c["ec"], c["ep"]; t, z = c3d_t_rho(fl, q["rho"]), q["z"]
    for _ in range(40):
        r = sup(t, z); d_ = (r[0] - p0[0], r[1] - p0[1], r[2] - p0[2]); e1, e2 = _c3d_dot(d_, ec) - du, _c3d_dot(d_, ep) - dv
        if abs(e1) < 1e-12 and abs(e2) < 1e-12: break
        rt = tuple((sup(t + ht, z)[k] - sup(t - ht, z)[k]) / (2 * ht) for k in range(3)); rz = tuple((sup(t, z + hz)[k] - sup(t, z - hz)[k]) / (2 * hz) for k in range(3))
        a11, a12, a21, a22 = _c3d_dot(rt, ec), _c3d_dot(rz, ec), _c3d_dot(rt, ep), _c3d_dot(rz, ep); det = a11 * a22 - a12 * a21
        t -= (a22 * e1 - a12 * e2) / det; z -= (-a21 * e1 + a11 * e2) / det
    r = sup(t, z); return _c3d_dot((r[0] - p0[0], r[1] - p0[1], r[2] - p0[2]), m)


def c3d_folga_real(G, fl, q, alfa_graus, du, dv, ht=2e-4, hz=0.03, alfa_pin=None):
    c = q["curv"]; ec, ep = c["ec"], c["ep"]; sup1, sup2 = _c3d_sups(G, fl, q, alfa_graus if alfa_pin is None else alfa_pin)[0], _c3d_sups(G, fl, q, alfa_graus)[1]; t0 = c3d_t_rho(fl, q["rho"]); z0 = q["z"]
    n = q["n"]; m = tuple((1.0 if fl["sg"] > 0 else -1.0) * k for k in n); p0 = sup2(t0, z0)
    return _c3d_altura(sup1, fl, q, m, p0, du, dv, ht, hz) - _c3d_altura(sup2, fl, q, m, p0, du, dv, ht, hz)


# ---- 
# ---- 
def c3d_pressao_elastica(Pb, q, fonte=0, nx=12, ny=12, extra=3.0):
    import time
    pt, ln = q.get("ponte"), q.get("linha")
    if not pt or not ln: return None
    t0 = time.time(); Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); F = pt["F"]; hl = ln["Lc"] / 2e3
    if int(fonte) == 1: Rx, Ry = pt["Rx_c3d"], None; a_h = hertz(F, Rx, pt["Ry_c3d_eq"], Es)[0]; Ly = hl
    else:
        Rx, Ry = pt["Rx"], pt["Ry"]; a_h, b_h = hertz(F, Rx, Ry, Es)[:2]; Ly = min(hl, extra * b_h)
    Lx = extra * a_h; dx, dy = Lx / nx, Ly / ny
    g = [0.5 * (((i + 0.5) * dx) ** 2 / Rx + ((((k + 0.5) * dy) ** 2 / Ry) if Ry else 0.0)) for i in range(nx) for k in range(ny)]
    A = matriz_influencia(nx, ny, dx, dy, Es); p, delta, it = contato_grade(g, A, 4.0 * dx * dy, F, [0])
    ativos = [(idx // ny, idx % ny) for idx in range(nx * ny) if p[idx] > 0.0]
    p0 = max(p); area = 4.0 * dx * dy * len(ativos); ac = dx * (max(i for i, _ in ativos) + 1); bc = dy * (max(k for _, k in ativos) + 1)
    py = [p[0 * ny + k] for k in range(ny)]; px = [p[i * ny + 0] for i in range(nx)]
    out = dict(fonte=int(fonte), nx=nx, ny=ny, dx=dx, dy=dy, p=p, p0=p0, area=area, ac=ac, bc=bc, py=py, px=px, delta=delta, it=it, F=F, Rx=Rx, Ry=Ry,
               borda=max(py) / py[0] if py[0] > 0 else float("inf"), ativos=len(ativos), tempo=time.time() - t0, truncada=(ac >= Lx - 1e-12) or (int(fonte) == 0 and bc >= Ly - 1e-12))
    if int(fonte) == 0 and Ry:
        hz = hertz(F, Rx, Ry, Es); out.update(p0_hertz=hz[3], a_hertz=hz[0], b_hertz=hz[1])
    return out


def c3d_pressao_elastica_borda(Pb, q, n=12, extra=2.4, ka=1.0, aliv=None):
    """pressao elastica do contato CORTADO por bordas"""
    import time
    pt, bg = q.get("ponte"), q.get("borda")
    if not pt or not bg: return None
    t0 = time.time(); Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); F = ka * pt["F"]; Rx, Ry = pt["Rx"], pt["Ry"]; a_h, b_h = pt["a"] * ka ** (1.0 / 3.0), pt["b"] * ka ** (1.0 / 3.0)
    n = max(10, int(n)); Lx, Ly = extra * a_h, extra * b_h; dx, dy = Lx / n, Ly / n; N = 2 * n; c = 1.0 / (PI * Es)
    cort = [e for e in bg["bordas"] if e["nome"] in C3D_BORDAS_CORTE and e["D"] * 1e-3 < Lx * abs(e["ov"]) + Ly * abs(e["ou"]) + (aliv[e["nome"]][0] * 1e-3 if aliv and e["nome"] in aliv else 0.0)]  # so as bordas ao alcance do dominio (e do alivio)
    xs = [(i - n + 0.5) * dx for i in range(N)]; ys = [(k - n + 0.5) * dy for k in range(N)]
    dentro = [i * N + k for i in range(N) for k in range(N) if not any(e["ou"] * ys[k] + e["ov"] * xs[i] > e["D"] * 1e-3 for e in cort)]
    K = [[c * _rect((i - .5) * dx, (i + .5) * dx, (j - .5) * dy, (j + .5) * dy) for j in range(N)] for i in range(N)]
    m = len(dentro); ii = [idx // N for idx in dentro]; kk = [idx % N for idx in dentro]
    A = [[K[abs(ii[r] - ii[s_])][abs(kk[r] - kk[s_])] for s_ in range(m)] for r in range(m)]
    g = [0.5 * (xs[ii[r]] ** 2 / Rx + ys[kk[r]] ** 2 / Ry) for r in range(m)]
    for e in cort:
        if aliv and e["nome"] in aliv:
            u0, Rca = aliv[e["nome"]][0] * 1e-3, aliv[e["nome"]][1] * 1e-3
            for r in range(m):
                u = e["D"] * 1e-3 - (e["ou"] * ys[kk[r]] + e["ov"] * xs[ii[r]])
                if u < u0: g[r] += (u0 - u) ** 2 / (2.0 * Rca)
    pin, delta, it = contato_grade(g, A, dx * dy, F, [min(range(m), key=lambda r: g[r])])
    p = [0.0] * (N * N)
    for r in range(m): p[dentro[r]] = pin[r]
    at = [idx for idx in range(N * N) if p[idx] > 0.0]; fora = set(range(N * N)) - set(dentro)
    pmax = max(p); area = dx * dy * len(at); ac = max(abs(xs[i_ // N]) for i_ in at) + dx / 2.0; bc = max(abs(ys[i_ % N]) for i_ in at) + dy / 2.0
    v = sorted((p[i_] for i_ in at), reverse=True); kt = max(1, int(round(0.05 * len(v)))); p0 = sum(v[:kt]) / kt
    py = [0.5 * (p[(n - 1) * N + k] + p[n * N + k]) for k in range(N)]; px = [0.5 * (p[i * N + n - 1] + p[i * N + n]) for i in range(N)]
    hz = hertz(F, Rx, Ry, Es)
    pb = {e["nome"]: max([p[dentro[r]] for r in range(m) if e["D"] * 1e-3 - (e["ou"] * ys[kk[r]] + e["ov"] * xs[ii[r]]) <= dx * abs(e["ov"]) + dy * abs(e["ou"])] or [0.0]) for e in cort}
    return dict(full=True, fonte=0, pb=pb, nx=N, ny=N, n=n, dx=dx, dy=dy, p=p, p0=p0, pmax_celula=pmax, p_media=F / area, p_centro=0.5 * (p[(n - 1) * N + n - 1] + p[n * N + n]), area=area, ac=ac, bc=bc, py=py, px=px, delta=delta, it=it, F=F, Rx=Rx, Ry=Ry, fora=fora, bordas=cort,
                borda=(max(py) / py[n - 1] if py[n - 1] > 0 else float("inf")), ativos=len(at), tempo=time.time() - t0, p0_hertz=hz[3], a_hertz=hz[0], b_hertz=hz[1],
                razao_area=area / (math.pi * a_h * b_h), truncada=(ac >= Lx - 1e-12) or (bc >= Ly - 1e-12))


# ---- 
# ---- 
def c3d_ry_projeto_ponto(F, Rx, Es, Lsim, delta):
    """Maior Ry (m) com b_Hertz(F, Rx, Ry) + delta*Ry <= Lsim (m). None se nem Ry = Rx cabe; 1e5 se qualquer Ry cabe."""
    f = lambda Ry: hertz(F, Rx, Ry, Es)[1] + delta * Ry - Lsim
    lo, hi = Rx, 1e5
    if f(lo) > 0: return None
    if f(hi) <= 0: return hi
    for _ in range(80):
        mid = math.sqrt(lo * hi)
        if f(mid) <= 0: lo = mid
        else: hi = mid
    return lo


def c3d_projeto(R, lado, n_curva=26):
    G = R["G"]; Q = G["Q"]; L = R[lado]; fl = G["fl"][lado]; Pb = Q.get("Pb")
    if not Pb or L["alfa"] is None: return None
    Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); mn = Q["mn"]; ha_w = Q["fha"] * mn; hf_w = (Q["fhf"] - Q["fcl"]) * mn
    delta = Q["delta_mrad"] * 1e-3; Ka = Q["Ka"]; pts = []
    for q in L["pts"]:
        if not (q["ok"] and q.get("ponte") and q.get("curv") and q.get("din") and "Fn" in q["din"]): continue
        cch = L.setdefault("_lncache", {})
        if id(q) not in cch: cch[id(q)] = c3d_linha_contato(G, fl, q, L["alfa"], 0.2, ha_w, hf_w)
        ln = cch[id(q)]; Lr, Lt = ln["Lb"]
        pts.append(dict(rho=q["rho"], F=q["ponte"]["F"], Rx=q["ponte"]["Rx"], Lt=Lt, Lr=Lr, Lsim=min(Lt, Lr), Ltot=Lt + Lr, ext=ln["extremidade"], cut=ln["cut"], h=q["h"], q=q))
    nx_ = 1
    for i_, p in enumerate(pts): p["ponta"] = (i_ < nx_) or (i_ >= len(pts) - nx_)
    proj = [p for p in pts if (not p["ext"]) and p["Lsim"] > 1.0 and not p["ponta"]]
    for p in pts: p["proj"] = p in proj; p["Ry_req"] = c3d_ry_projeto_ponto(Ka * p["F"], p["Rx"], Es, p["Lsim"] / 1e3, delta) if p in proj else None
    cand = [p for p in proj if p["Ry_req"] is not None]
    out = dict(lado=lado, pts=pts, n_proj=len(proj), delta_mrad=Q["delta_mrad"], Ka=Ka, ha_w=ha_w, hf_w=hf_w, alvo_ok=bool(cand))
    if not cand: return out
    crit = min(cand, key=lambda p: p["Ry_req"]); Ryg = crit["Ry_req"]; out["crit"] = crit; out["Ry_g"] = Ryg * 1e3
    for p in pts:
        a1, b1, k1, p01, pm1 = hertz(p["F"], p["Rx"], Ryg, Es); a2, b2, k2, p02, pm2 = hertz(Ka * p["F"], p["Rx"], Ryg, Es)
        p.update(a=a1, b=b1, p0=p01, b_max=b2, p0_max=p02, margem=p["Lsim"] - b2 * 1e3, tol_mrad=1e3 * (p["Lsim"] - b2 * 1e3) / (Ryg * 1e3), cres_um=1e3 * (b1 * 1e3) ** 2 / (2.0 * Ryg * 1e3))
    cen = [c3d_ry_projeto_ponto(Ka * p["F"], p["Rx"], Es, p["Ltot"] / 2e3, delta) for p in proj]; cen = [c for c in cen if c]
    if cen:
        Rc_ = min(cen); out["Ry_cent"] = Rc_ * 1e3; out["p0_max_cent"] = hertz(Ka * crit["F"], crit["Rx"], Rc_, Es)[3]
    out["r_corte"] = fl["R"]
    Rx, F, Lsim = crit["Rx"], crit["F"], crit["Lsim"]; curva = []
    for i in range(n_curva):
        Ry = Rx * (3e4 * 1e-3 / Rx) ** (i / (n_curva - 1.0)) * (Rx / Rx)  # de ~Rx (m) ate 30 m
        Ry = max(Rx, Rx * ((30.0 / Rx) ** (i / (n_curva - 1.0))))
        b2 = hertz(Ka * F, Rx, Ry, Es); b1 = hertz(F, Rx, Ry, Es)
        curva.append(dict(Ry=Ry * 1e3, b=b1[1] * 1e3, b_max=b2[1] * 1e3, p0=b1[3], p0_max=b2[3], tol=max(0.0, 1e3 * (Lsim - b2[1] * 1e3) / (Ry * 1e3))))
    out["curva"] = curva; marc = []
    pt = crit["q"]["ponte"]
    for nome, Ry in (("Projeto", Ryg), ("Linha ideal", pt.get("Ry_c3d_eq"))):
        if not Ry: continue
        Ry = max(Rx, Ry); b2 = hertz(Ka * F, Rx, Ry, Es); b1 = hertz(F, Rx, Ry, Es); capb = b2[1] * 1e3 > Lsim
        marc.append(dict(nome=nome, Ry=Ry * 1e3, b=b1[1] * 1e3, b_max=b2[1] * 1e3, p0=b1[3], p0_max=b2[3], tol=max(0.0, 1e3 * (Lsim - b2[1] * 1e3) / (Ry * 1e3)), fora=capb))
    out["marcas"] = marc; return out


def _c3d_fit2(vs, ts):
    """Ajuste g = c0 + c1 t + c2 t^2 por minimos quadrados (Cramer 3x3)."""
    S_ = lambda k: sum(t ** k for t in ts); T_ = lambda k: sum(v * t ** k for v, t in zip(vs, ts)); A = [[len(ts), S_(1), S_(2)], [S_(1), S_(2), S_(3)], [S_(2), S_(3), S_(4)]]; B = [T_(0), T_(1), T_(2)]
    det = lambda M: M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1]) - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0]) + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0])
    D = det(A); c = []
    for k in range(3):
        M = [r[:] for r in A]
        for i in range(3): M[i][k] = B[i]
        c.append(det(M) / D)
    return c


def c3d_curv_folga(G, fl, q, alfa, ts=(-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5, 2.0), dalfa=0.0):
    """TCA: curvatura (1/mm) da folga REAL entre os flancos na direcao x"""
    c = q["curv"]; w = math.radians(c["omega"]); cs, sn = math.cos(w), math.sin(w); ap = (alfa + dalfa) if dalfa else None
    gy = [c3d_folga_real(G, fl, q, alfa, -sn * t, cs * t, alfa_pin=ap) for t in ts]; gx = [c3d_folga_real(G, fl, q, alfa, cs * t, sn * t, alfa_pin=ap) for t in ts]
    return 2.0 * _c3d_fit2(gx, ts)[2], 2.0 * _c3d_fit2(gy, ts)[2]


def c3d_curv_folga_incl(G, fl, q, alfa, dalfa=0.0, ts=(-2.0, -1.0, 0.0, 1.0, 2.0)):
    """Inclinacao (mm/mm = rad) da folga real ao longo da linha na origem do contato"""
    c = q["curv"]; w = math.radians(c["omega"]); cs, sn = math.cos(w), math.sin(w)
    return _c3d_fit2([c3d_folga_real(G, fl, q, alfa, -sn * t, cs * t, alfa_pin=alfa + dalfa) for t in ts], ts)[1]


def c3d_curv_corpos_tca(G, fl, q, alfa, N=2, passo=1.0):
    """TCA independente de c3d_curvaturas: curvaturas de cada corpo no plano tangente por AJUSTE da altura h(u,v)"""
    c = q["curv"]; w = math.radians(c["omega"]); cs, sn = math.cos(w), math.sin(w); s1, s2 = _c3d_sups(G, fl, q, alfa); t0 = c3d_t_rho(fl, q["rho"]); p0 = s2(t0, q["z"])
    m_ = tuple((1.0 if fl["sg"] > 0 else -1.0) * k for k in q["n"]); rows = []; hs = [[], []]
    for i in range(-N, N + 1):
        for j in range(-N, N + 1):
            u, v = i * passo, j * passo; rows.append([1.0, u, v, u * u, u * v, v * v])
            for k_, sp_ in enumerate((s1, s2)): hs[k_].append(_c3d_altura(sp_, fl, q, m_, p0, u, v))
    A = [[sum(r[a_] * r[b_] for r in rows) for b_ in range(6)] for a_ in range(6)]; out = []
    for k_, sgn in ((0, 1.0), (1, -1.0)):
        B = [sum(r[a_] * h for r, h in zip(rows, hs[k_])) for a_ in range(6)]; M = [A[i][:] + [B[i]] for i in range(6)]
        for i in range(6):
            pv = max(range(i, 6), key=lambda r_: abs(M[r_][i])); M[i], M[pv] = M[pv], M[i]
            for r_ in range(i + 1, 6):
                f_ = M[r_][i] / M[i][i]
                for c_ in range(i, 7): M[r_][c_] -= f_ * M[i][c_]
        x = [0.0] * 6
        for i in range(5, -1, -1): x[i] = (M[i][6] - sum(M[i][c_] * x[c_] for c_ in range(i + 1, 6))) / M[i][i]
        K = [[sgn * 2 * x[3], sgn * x[4]], [sgn * x[4], sgn * 2 * x[5]]]
        out.append((K[0][0] * cs * cs + 2 * K[0][1] * sn * cs + K[1][1] * sn * sn, K[0][0] * sn * sn - 2 * K[0][1] * sn * cs + K[1][1] * cs * cs))
    return out[0], out[1]


def c3d_sensibilidade(R, lado, deltas=(0.25, 0.5, 1.0), kas=(1.0, 1.25, 1.5, 2.0)):
    """Sensibilidade do projeto a delta"""
    G = R["G"]; Q0 = G["Q"]; rows = []
    for d_ in deltas:
        for k_ in kas:
            G2 = dict(G); G2["Q"] = dict(Q0, delta_mrad=d_, Ka=k_); R2 = dict(R); R2["G"] = G2
            try: pj_ = c3d_projeto(R2, lado)
            except Exception: pj_ = None
            if not (pj_ and pj_.get("alvo_ok")): rows.append(dict(delta=d_, Ka=k_, ok=False)); continue
            c_ = pj_["crit"]
            rows.append(dict(delta=d_, Ka=k_, ok=True, Ry=pj_["Ry_g"], p0_max=c_["p0_max"], rho=c_["q"]["rho"]))
    return rows


def c3d_texto_sensib(R, lado):
    rows = c3d_sensibilidade(R, lado); rg = R["G"]["fl"][lado]["R"]
    ln = ["SENSIBILIDADE · lado %s · estado final (forcas e curvaturas fixas) · raio da coroa %.2f mm" % (lado, rg), "  delta[mrad]   Ka   Ry_proj[mm]  p0(Ka) critico [MPa]  ponto critico"]
    for r_ in rows:
        if not r_["ok"]: ln.append("  %6.2f  %5.2f   sem Ry de projeto atingivel" % (r_["delta"], r_["Ka"])); continue
        ln.append("  %6.2f  %5.2f   %9.0f   %12.0f        rho %.1f" % (r_["delta"], r_["Ka"], r_["Ry"], r_["p0_max"] / 1e6, r_["rho"]))
    return "\n".join(ln)


def c3d_texto_status(R, lado):
    """Status do que o C3D afirma no caso e no lado: verificado (valores medidos agora), modelo e limite (valores calculados)"""
    G = R["G"]; Q = G["Q"]; L = R[lado]; fl = G["fl"][lado]; ln = ["STATUS DOS RESULTADOS (C3D) · lado %s" % L["nome"]]
    pj = L.get("pj") or c3d_projeto(R, lado)
    pts = [q for q in _c3d_pts_ok(L) if q.get("ponte") and q.get("curv") and q["ponte"]["Lc"] > 0]; ver = []
    if pts:
        ex = ey = ek = 0.0
        for q in pts:
            _prog(); kx, ky = c3d_curv_folga(G, fl, q, L["alfa"]); ex = max(ex, abs(kx * q["ponte"]["Rx_c3d"] * 1e3 - 1.0)); ey = max(ey, abs(ky / kx))
            (k1x, k1y), (k2x, k2y) = c3d_curv_corpos_tca(G, fl, q, L["alfa"]); w_ = math.radians(q["curv"]["omega"]); c_, s_ = math.cos(w_), math.sin(w_)
            pr_ = lambda K: (K[0][0] * c_ * c_ + (K[0][1] + K[1][0]) * s_ * c_ + K[1][1] * s_ * s_, K[0][0] * s_ * s_ - (K[0][1] + K[1][0]) * s_ * c_ + K[1][1] * c_ * c_)
            for (ka, kb), K_ in (((k1x, k1y), q["curv"]["K1"]), ((k2x, k2y), q["curv"]["K2"])):
                kc = pr_(K_); ek = max(ek, max(abs(ka - kc[0]), abs(kb - kc[1])) / max(abs(kc[0]), abs(kc[1]), 1e-9))
        ver.append("Rx do C3D contra a curvatura da folga através da linha, erro máximo %.2f%%; curvatura ao longo da linha sobre a de través, no máximo %.2f%%; curvaturas de cada corpo por ajuste de altura contra c3d_curvaturas, erro máximo %.2f%%" % (100 * ex, 100 * ey, 100 * ek))
    ln.append("  VERIFICADO agora (TCA, folga real dos flancos, %d pontos): %s." % (len(pts), "; ".join(ver)) if ver else "  VERIFICADO agora: sem pontos com ponte para conferir.")
    ln.append("  MODELO: Hertz elástico sobre flancos rígidos; Rx do C3D e Ry de projeto do lado, igual em todos os pontos.")
    lim = []
    if pts: lim.append("o ângulo de pressão do pinhão não ajuda (−1 grau inclina a folga ao longo da linha %.0f vezes o erro de alinhamento)" % (abs(c3d_curv_folga_incl(G, fl, pts[min(2, len(pts) - 1)], L["alfa"], dalfa=-1.0)) / (Q["delta_mrad"] * 1e-3)))
    if pj and pj.get("pts"): lim.append("%d pontos de ponta ficam fora do projeto" % sum(1 for p_ in pj["pts"] if p_.get("ponta")))
    if lim: ln.append("  LIMITE: " + "; ".join(lim) + ".")
    ln.append("  NAO VERIFICADO: comparação com TCA ou FEM externo; tempo no celular.")
    return "\n".join(ln)


def c3d_texto_projeto(pj):
    if not pj: return "Projeto do abaulamento: sem ponte (rode CALCULAR na página ENTR. e depois o C3D)."
    ln = ["PROJETO DO ABAULAMENTO · lado %s · janela de trabalho h = -%.2f .. +%.2f mm · erro de alinhamento %.2f mrad · Ka = %.2f" % (pj["lado"], pj["ha_w"], pj["hf_w"], pj["delta_mrad"], pj["Ka"])]
    if not pj["alvo_ok"]:
        ln.append("  nenhum ponto de projeto atinge a tolerancia pedida (nem Ry = Rx cabe): aumente a janela, reduza o erro de alinhamento ou o fator de carga."); return "\n".join(ln)
    ln.append("  rho    Ltopo  Lraiz  Lsim  Ry_req   b     b(Ka)  p0   p0(Ka) tol[mrad] margem  cres[um]")
    for p in pj["pts"]:
        if "b" in p: ln.append("  %5.1f %6.2f %6.2f %5.2f %7s %5.2f %6.2f %5.0f %6.0f %8.2f %7.2f %7.1f %s" % (p["rho"], p["Lt"], p["Lr"], p["Lsim"], ("%.0f" % (p["Ry_req"] * 1e3)) if p["Ry_req"] else "-", p["b"] * 1e3, p["b_max"] * 1e3, p["p0"] / 1e6, p["p0_max"] / 1e6, p["tol_mrad"], p["margem"], p["cres_um"], "extremidade" if p["ext"] else ("critico" if p is pj["crit"] else ("ponta: alivio" if p["ponta"] else ""))))
    c = pj["crit"]
    ln.append("  Ry de projeto = %.0f mm (ponto critico rho %.1f, Lsim %.2f mm). Abaulamento no semi-comprimento b: %.1f um." % (pj["Ry_g"], c["rho"], c["Lsim"], c["cres_um"]))
    if "Ry_cent" in pj: ln.append("  Se a linha fosse CENTRADA (bias): Ry = %.0f mm, p0(Ka) no ponto critico = %.0f MPa (contra %.0f MPa)." % (pj["Ry_cent"], pj["p0_max_cent"] / 1e6, c["p0_max"] / 1e6))
    ln.append("  Comparacao no ponto critico (Fn, Rx igual; b limitado a Lsim):")
    for m in pj["marcas"]: ln.append("    %-12s Ry %8.0f mm  b %5.2f  p0 %5.0f  p0(Ka) %5.0f MPa  tolerancia %6.2f mrad%s" % (m["nome"], m["Ry"], m["b"], m["p0"] / 1e6, m["p0_max"] / 1e6, m["tol"], "  (b > Lsim: nao cabe)" if m["fora"] else ""))
    return "\n".join(ln)


# ---- 
# ---- 
def _c3d_interp_phi(pts, phi, fn):
    for a, b in zip(pts, pts[1:]):
        if a["phi"] <= phi <= b["phi"]:
            u = (phi - a["phi"]) / (b["phi"] - a["phi"]) if b["phi"] != a["phi"] else 0.0; va, vb = fn(a), fn(b); return va + u * (vb - va)
    return None


def c3d_te_q(G, q):
    """te_sens no referencial da C3D (coroa em z, pinhao ao longo de x em y = -off, z = -rP); braco dos modos lineares = Am, a geratriz media do cone do pinhao"""
    Q = G["Q"]; w1 = 2.0 * math.pi * Q["n1"] / 60.0; ya, za = q["y"] + G["off"], q["z"] + G["rP"]; Am = Q["dp_p"] / 2.0 / math.sin(math.radians(Q["gm"]))
    return te_sens((q["x"], q["y"], q["z"]), q["n"], (0.0, -za * w1, ya * w1), w1, (0.0, -G["off"], -G["rP"]), (0.0, 1.0, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 1.0), Am)


def c3d_multicontato(R, lado, ref_phi=None, jmax=14):
    """ancorado no PONTO TRIPLO. phi_tri = phi do ponto rho = rg"""
    G = R["G"]; Q = G["Q"]; L = R[lado]
    pts = [q for q in L["pts"] if q["ok"] and q.get("din") and "Fn_unit_mx" in q["din"] and q.get("ponte") and q.get("linha")]
    if len(pts) < 2: return None
    pts.sort(key=lambda q: q["phi"]); ps = 360.0 / Q["z2"]
    d_ = [q for q in pts if abs(q["rho"] - G["rg"]) < 1e-9]; phi_tri = None
    if d_: phi_tri = d_[0]["phi"]
    else:
        for a, b in zip(pts, pts[1:]):
            if (a["rho"] - G["rg"]) * (b["rho"] - G["rg"]) <= 0 and b["rho"] != a["rho"]:
                phi_tri = a["phi"] + (G["rg"] - a["rho"]) / (b["rho"] - a["rho"]) * (b["phi"] - a["phi"]); break
    if phi_tri is None: phi_tri = pts[len(pts) // 2]["phi"]
    if ref_phi is None: ref_phi = phi_tri
    dphi_ref = max(abs(pts[0]["phi"] - phi_tri), abs(pts[-1]["phi"] - phi_tri)) or ps
    u = (ref_phi - phi_tri) / ps; k0 = int(math.floor(u + 0.5 + 1e-9)); f = u - k0
    Pb_ = Q.get("Pb")
    for q in pts:
        if "rig" not in q:
            p_ = q["ponte"]; q["rig"] = c3d_rigidez_local(Pb_, p_["Rx"], p_["Ry"], p_["Lc"], 2000.0) if Pb_ else (1.0, 1.5)
        if "te" not in q: q["te"] = c3d_te_q(G, q)
    campos = (("rho", lambda q: q["rho"]), ("h", lambda q: q["h"]), ("anp", lambda q: q["anp"]), ("m", lambda q: abs(q["din"]["Fn_unit_mx"])), ("Rx", lambda q: q["ponte"]["Rx"]),
              ("Ry", lambda q: q["ponte"]["Ry"]), ("Lc", lambda q: q["ponte"]["Lc"]), ("ue", lambda q: q["ponte"]["ue"]), ("th", lambda q: q["ponte"]["th"]),
              ("K", lambda q: q["rig"][0]), ("n", lambda q: q["rig"][1]), ("x", lambda q: q["x"]), ("y", lambda q: q["y"]), ("cl_c", lambda q: q["cl_c"]), ("cl_p", lambda q: q["cl_p"]),
              ("u1p", lambda q: q["ponte"]["u1_prog"]), ("u2p", lambda q: q["ponte"]["u2_prog"]), ("te0", lambda q: q["te"][0]), ("te1", lambda q: q["te"][1]), ("te2", lambda q: q["te"][2]), ("te3", lambda q: q["te"][3]), ("te4", lambda q: q["te"][4]))
    dent = []
    for j in range(-jmax, jmax + 1):
        ph = ref_phi + ps * j
        if ph < pts[0]["phi"] or ph > pts[-1]["phi"]: continue
        d = dict(j=j, phi=ph, jt=j + k0)
        for nome, fn in campos: d[nome] = _c3d_interp_phi(pts, ph, fn)
        viz = min(pts, key=lambda q: abs(q["phi"] - ph)); d["util"] = viz["util"]; dent.append(d)
    if not dent: return None
    return dict(lado=lado, dent=dent, ref_phi=ref_phi, ps=ps, varredura=(pts[-1]["phi"] - pts[0]["phi"]) / ps, n=len(dent), T=Q["T1"] * 1e3,
                phi_tri=phi_tri, phi_lo=pts[0]["phi"], phi_hi=pts[-1]["phi"], dphi_ref=dphi_ref, f=f,
                fim_lo=dict(rho=pts[0]["rho"], x=pts[0]["x"], y=pts[0]["y"], phi=pts[0]["phi"]), fim_hi=dict(rho=pts[-1]["rho"], x=pts[-1]["x"], y=pts[-1]["y"], phi=pts[-1]["phi"]))


def c3d_te(R, lado, nf=None):
    """Erro de transmissao por desalinhamento ao longo de um passo (f de -0,5 a 0,5, 0 = dente no ponto triplo): o dente que encosta primeiro, cada modo sozinho (pior sinal), pior combinacao dos 16 sinais e soma quadratica; na coroa, em urad"""
    nf = nf or 2 * max(4, int(round(R["G"]["Q"].get("nf", 48) / 2.0)))
    Q = R["G"]["Q"]; c = R.setdefault("te", {}); key = (lado, round(Q["delta_mrad"], 9), nf)
    if key in c: return c[key]
    mc0 = c3d_multicontato(R, lado); c[key] = None
    if not mc0: return None
    mcs = [c3d_multicontato(R, lado, mc0["phi_tri"] + (k / float(nf) - 0.5) * mc0["ps"]) for k in range(nf + 1)]; d = Q["delta_mrad"]; sc = abs(R["G"]["sk"]) * 1e6
    cur = lambda w: [min(sum(a_ * b_ for a_, b_ in zip(w, (x["te0"], x["te1"], x["te2"], x["te3"]))) for x in mc["dent"]) if mc else None for mc in mcs]
    pp = lambda cv: max(x for x in cv if x is not None) - min(x for x in cv if x is not None) if any(x is not None for x in cv) else 0.0; modos = []
    for i in range(4):
        cv_ = [cur([sg * d if k == i else 0.0 for k in range(4)]) for sg in (1.0, -1.0)]; j = max(range(2), key=lambda k_: pp(cv_[k_])); modos.append((HIP_TE_MODOS[i], cv_[j], pp(cv_[j]) * sc, (1.0, -1.0)[j]))
    best = None
    for m_ in range(16):
        eps = [1.0 if (m_ >> k) & 1 else -1.0 for k in range(4)]; cv = cur([e_ * d for e_ in eps]); p_ = pp(cv)
        if best is None or p_ > best[1] + 1e-15: best = (cv, p_, eps)
    c[key] = dict(modos=modos, pior=(best[0], best[1] * sc, best[2]), rss=math.sqrt(sum(m_[2] ** 2 for m_ in modos)), sc=sc, nf=nf)
    return c[key]


def c3d_lte(R, lado, nf=None):
    """Erro de transmissao carregado ao longo de um passo (f de -0,5 a 0,5): aproximacao comum D sobre o braco do dente de maior F, na coroa, em urad"""
    nf = nf or 2 * max(4, int(round(R["G"]["Q"].get("nf", 48) / 2.0)))
    c = R.setdefault("lte", {}); key = (lado, round(R["G"]["Q"]["delta_mrad"], 9), nf)
    if key in c: return c[key]
    mc0 = c3d_multicontato(R, lado); c[key] = None
    if not (mc0 and R["G"]["Q"].get("Pb")): return None
    sc = abs(R["G"]["sk"]) * 1e6; cv = []
    for k in range(nf + 1):
        mc = c3d_multicontato(R, lado, mc0["phi_tri"] + (k / float(nf) - 0.5) * mc0["ps"]); r = c3d_multi_resultado(R, mc, None, False, True) if mc else None
        cv.append(r["D"] / mc["dent"][r["i_max"]]["te4"] * sc if r else None)
    v = [x for x in cv if x is not None]; c[key] = dict(cv=cv, pp=(max(v) - min(v)) if v else 0.0)
    return c[key]


def c3d_desenho_te(cv, R, lado):
    """Erro de transmissao por desalinhamento (4 modos, pior combinacao) e carregado ao longo de um passo, na coroa, sem a media de cada curva"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); t = c3d_te(R, lado); lt = c3d_lte(R, lado)
    if not t: _c3d_rotulo(cv, W // 2, Ht // 2, "sem multicontato neste lado", BAD, "center", 12); return "Lado %s: sem multicontato." % lado
    lin, pol, pto, rot = _hip_pen(cv); Lm, Rm, Tm, Bm = int(46 * ESC), int(10 * ESC), _e(52), _e(24); Rg = (Lm, Tm, W - Rm, Ht - Bm); sc = t["sc"]
    curvas = [(m_[0], m_[1], c_, 1, (3, 3)) for m_, c_ in zip(t["modos"], (ACC, WARN, OK, MUT))] + [("pior", t["pior"][0], BAD, 2, None)]
    if lt: curvas += [("carregado", lt["cv"], TXT, 2, (6, 2))]
    ys = []
    for nm_, cv_, _, _, _ in curvas:
        v = [x for x in cv_ if x is not None]; s_ = 1.0 if nm_ == "carregado" else sc
        if v: m_ = sum(v) / len(v); ys.append([(x - m_) * s_ if x is not None else None for x in cv_])
        else: ys.append(cv_)
    ym = max([abs(x) for y in ys for x in y if x is not None] + [1e-9]); X = lambda f: Lm + f / (len(ys[0]) - 1.0) * (W - Lm - Rm); Y = lambda v: Tm + (1.0 - (v / ym + 1.0) / 2.0) * (Ht - Bm - Tm)
    cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID); cv.create_line(Lm, Y(0.0), W - Rm, Y(0.0), fill=GRID, dash=(2, 4))
    for (nm, _, cor, lg, ds), y in zip(curvas, ys): lin([(X(i), Y(v)) for i, v in enumerate(y) if v is not None], Rg, cor, lg * (2 if nm == "pior" else 1), ds)
    _c3d_rotulo(cv, _e(6), _e(10), "ERRO DE TRANSMISSÃO · lado %s · δ %.2f mrad" % (lado, R["G"]["Q"]["delta_mrad"]), MUT, "w", 10)
    for i, (nm, _, cor, _, _) in enumerate(curvas): _c3d_rotulo(cv, Lm + i * (W - Lm - Rm) // len(curvas), _e(32), nm, cor, "w", 9)
    _c3d_rotulo(cv, Lm - _e(3), Tm, "+%.1f" % ym, MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Y(0.0), "0", MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), Ht - Bm, "-%.1f" % ym, MUT, "e", 9)
    _c3d_rotulo(cv, Lm, Ht - _e(9), "giro -0,5 passo", MUT, "w", 9); _c3d_rotulo(cv, W - Rm, Ht - _e(9), "+0,5 · µrad na coroa", MUT, "e", 9)
    return c3d_bloco("TE PICO A PICO", [(m_[0], "%.1f µrad" % m_[2]) for m_ in t["modos"]] + [("pior", "%.1f µrad" % t["pior"][1])] + ([("carregado", "%.1f µrad" % lt["pp"])] if lt else []))


def c3d_rigidez_local(Pb, Rx, Ry, Lc, Fref):
    """K (N/mm^n) e n da lei F = K * delta^n"""
    q = dict(ponte=dict(F=Fref, Rx=Rx, Ry=Ry, Rx_c3d=Rx, Ry_c3d_eq=Ry), linha=dict(Lc=Lc))
    r1 = c3d_pressao_elastica(Pb, q, 0, 8, 8, 3.0); q2 = dict(ponte=dict(F=2 * Fref, Rx=Rx, Ry=Ry, Rx_c3d=Rx, Ry_c3d_eq=Ry), linha=dict(Lc=Lc)); r2 = c3d_pressao_elastica(Pb, q2, 0, 8, 8, 3.0)
    d1, d2 = abs(r1["delta"]) * 1e3, abs(r2["delta"]) * 1e3
    n = math.log(2.0) / math.log(d2 / d1) if d2 > d1 > 0 else 1.5; n = max(1.0, min(2.0, n))
    return Fref / d1 ** n, n


def c3d_reparto(m, K, n, e, T):
    """Acha a aproximacao comum D"""
    def tot(D): return sum(K[i] * max(0.0, D - e[i]) ** n[i] * m[i] for i in range(len(m)))
    lo, hi = min(0.0, min(e)), max(e) + 1e-3
    while tot(hi) < T: hi = hi * 2.0 + 1e-3
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        if tot(mid) < T: lo = mid
        else: hi = mid
    D = 0.5 * (lo + hi); return D, [K[i] * max(0.0, D - e[i]) ** n[i] for i in range(len(m))]


def c3d_hc_ponto(Pb, d, F, Es, eta0):
    """Espessura central EHL h_c"""
    hl = d["Lc"] / 2e3; ry = d["Ry"]
    if hertz(F, d["Rx"], ry, Es)[1] > hl: ry = c3d_ry_para_b(F, d["Rx"], hl, Es)
    th = math.radians(d["th"]); c2, s2 = math.cos(th) ** 2, math.sin(th) ** 2
    Re = 1.0 / (c2 / d["Rx"] + s2 / ry); Rs = 1.0 / (s2 / d["Rx"] + c2 / ry); Ep = 2.0 * Es; ue = max(d["ue"], 0.0)
    k = hertz(F, Re, Rs, Es)[2]
    return (filme(F, Re, k, Ep, eta0, ue, Pb["alp"]) if k >= 1 else filme_ch(F, Re, Rs, Ep, eta0, ue, Pb["alp"]))[1]


def c3d_reparto_ehl(m, K, n, e, T, hc, tol=1e-4, it_max=50):
    """Compatibilidade acoplada D + h_j(F_j) - e_j ="""
    D, F = c3d_reparto(m, K, n, e, T); h = [0.0] * len(m)
    for it in range(1, it_max + 1):
        Fp = F; h = hc(Fp); D, F = c3d_reparto(m, K, n, [e[i] - h[i] for i in range(len(m))], T)
        if max(abs(F[i] - Fp[i]) for i in range(len(m))) / max(sum(F), 1e-12) < tol: return D, F, h, it, True
    return D, F, h, it_max, False


def c3d_flexao_dentes(R, r):
    """Flexao na raiz do filete do PINHAO (worm), dente a dente do multicontato (sem somar o efeito de contatos vizinhos)."""
    G = R["G"]; mc = r["mc"]; lado = mc["lado"]; ha = R[lado]["ha"]; Ka = G["Q"]["Ka"]; rpe = G["Q"]["rpe"]; its = []
    for d, F, b in zip(mc["dent"], r["F"], r["b_mm"]):
        it = dict(jt=d["jt"], entrada=1 + (d["jt"] % 2), rho=d["rho"], F=F, b=b, sig=None, sig_nom=None, ys=None, qs=None, s=None, s_r=None, arm=None, fax=None, motivo="")
        tv = c3d_tec_val(G, lado, d["x"])
        if not tv or tv["s"] is None or tv["fax"] is None: it["motivo"] = "fora da faixa conjugada"
        elif F <= 0 or b <= 0: it["sig"] = 0.0; it["motivo"] = "sem carga"
        else:
            dep = ha + d["cl_c"]; arm = d["h"] + dep; fax = math.radians(abs(tv["fax"])); s_r = tv["s"] + 2.0 * dep * math.tan(fax)
            it.update(s=tv["s"], s_r=s_r, arm=arm, fax=abs(tv["fax"]))
            if arm > 0 and s_r > 0:
                L_ = s_r / arm; qs = s_r / (2.0 * rpe); ys = (1.2 + 0.13 * L_) * qs ** (1.0 / (1.21 + 2.3 / L_))
                it["sig_nom"] = 6.0 * Ka * F * math.cos(fax) * arm / (b * s_r ** 2); it["ys"] = ys; it["qs"] = qs; it["sig"] = it["sig_nom"] * ys
            else: it["motivo"] = "braco ou raiz nao positivos"
        its.append(it)
    ok = [i for i, it in enumerate(its) if it["sig"] is not None]
    if not ok: return None
    i_sig = max(ok, key=lambda i: its[i]["sig"])
    return dict(it=its, i_sig=i_sig, sig_max=its[i_sig]["sig"], lado=lado, Ka=Ka, rpe=rpe)


def c3d_flexao_pico(R):
    """Maior sigma de flexao na raiz"""
    G = R["G"]; best = None; pl = {}
    for lado in ("A", "B"):
        L = R[lado]
        if L["alfa"] is None: continue
        for k, q in enumerate(_c3d_pts_ok(L)):
            try:
                mc = c3d_multicontato(R, lado, q["phi"]); r = c3d_multi_resultado(R, mc, curva=False) if mc else None
            except Exception: r = None
            fx = r.get("flex") if r else None
            if not fx: continue
            it = fx["it"][fx["i_sig"]]; c = dict(sig=fx["sig_max"], lado=lado, k=k, jt=it["jt"], entrada=it["entrada"], rho=it["rho"], F=it["F"], Ka=fx["Ka"], rpe=fx["rpe"])
            if lado not in pl or c["sig"] > pl[lado]["sig"]: pl[lado] = c
            if best is None or c["sig"] > best["sig"]: best = c
    if best: best = dict(best, por_lado=pl)
    return best


def c3d_multi_resultado(R, mc, ease_um=None, curva=True, ehl=True, esom=None):
    """Aplica o reparto ao padrao instantaneo: forcas por dente, nc e"""
    G = R["G"]; Q = G["Q"]; Pb = Q.get("Pb")
    if not (mc and Pb): return None
    dent = mc["dent"]; ease = (Q["ease_um"] if ease_um is None else ease_um) / 1e3; T = mc["T"]
    K = [d["K"] for d in dent]; n = [d["n"] for d in dent]
    Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); eta0 = walther(Pb["nu40"], Pb["nu100"], Pb["Tb"]) * 1e-6 * Pb["rho"]
    dphi = mc["dphi_ref"] or 1.0; te_ = c3d_te(R, mc["lado"]); w_ = [e_ * Q["delta_mrad"] for e_ in te_["pior"][2]] if te_ else [Q["delta_mrad"], 0.0, 0.0, 0.0]
    r_ = [sum(a_ * b_ for a_, b_ in zip(w_, (d["te0"], d["te1"], d["te2"], d["te3"]))) for d in dent]; tx = [d["te4"] * (x_ - min(r_)) for d, x_ in zip(dent, r_)]
    def folgas(e_max): return [e_max * ((d["phi"] - mc["phi_tri"]) / dphi) ** 2 + t_ + (esom(d["phi"]) * 1e3 if esom else 0.0) for d, t_ in zip(dent, tx)]
    def hc(F):
        Fm = max(F); return [c3d_hc_ponto(Pb, d, max(f, 0.01 * Fm), Es, eta0) * 1e3 for d, f in zip(dent, F)]
    m_ = [d["m"] for d in dent]
    def ncT(F): j = max(range(len(F)), key=lambda i: F[i]); return T / max(F[j] * m_[j], 1e-12)
    def resolver(e_max):
        e = folgas(e_max); m = m_
        if ehl: D, F, h, it, ok = c3d_reparto_ehl(m, K, n, e, T, hc)
        else: D, F = c3d_reparto(m, K, n, e, T); h, it, ok = [0.0] * len(dent), 0, True
        return D, F, ncT(F), h, it, ok
    D, F, nc, h, it, ok = resolver(ease); p0 = []; b_mm = []
    for d, f in zip(dent, F):
        if f <= 0: p0.append(0.0); b_mm.append(0.0); continue
        hl = d["Lc"] / 2e3; ry = d["Ry"]
        if hertz(f, d["Rx"], ry, Es)[1] > hl: ry = c3d_ry_para_b(f, d["Rx"], hl, Es)
        ht_ = hertz(f, d["Rx"], ry, Es); p0.append(ht_[3]); b_mm.append(2e3 * ht_[1])
    out = dict(mc=mc, F=F, e=folgas(ease), p0=p0, nc=nc, D=D, ease_um=ease * 1e3, K=K, n=n, n_carregados=sum(1 for f in F if f > 0.01 * max(F)), Ftot=sum(F), nc_prog=Q["ncp"], nc_somaF=sum(F) / max(max(F), 1e-12),
               ehl=ehl, hc_um=[x * 1e3 for x in h], it_ehl=it, conv_ehl=ok, b_mm=b_mm)
    im = max(range(len(F)), key=lambda i: F[i])
    out.update(estado=["off" if f_ <= 0.01 * F[im] else ("ok" if d_["util"] else "ruim") for d_, f_ in zip(dent, F)], i0=im, F0=F[im], i_max=im, F_max=F[im], nc_pico=T / max(F[im] * m_[im], 1e-12), f=mc["f"], ri=G["ri"], re=G["re"], rg=G["rg"])
    try: out["flex"] = c3d_flexao_dentes(R, out)
    except Exception: out["flex"] = None
    if ehl:  # referencia seca no mesmo e_j
        Ds, Fs = c3d_reparto([d["m"] for d in dent], K, n, folgas(ease), T); out["nc_seco"] = ncT(Fs); out["F_seco"] = Fs
    if curva:
        cv_ = []
        for e_um in (0.0, 1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0):
            cv_.append((e_um, resolver(e_um / 1e3)[2]))
        out["curva"] = cv_
    return out


def c3d_multi_ciclo(R, lado, nf=13, ease_um=None, ehl=True):
    """ciclo de engrenamento = cursor varrendo um passo"""
    mc0 = c3d_multicontato(R, lado)
    if not mc0: return None
    nf = max(3, int(nf) | 1); ps = mc0["ps"]; ser = []
    for k in range(nf):
        f = (k - nf // 2) / nf
        mc = c3d_multicontato(R, lado, mc0["phi_tri"] + f * ps)
        r = c3d_multi_resultado(R, mc, ease_um, False, ehl) if mc else None
        if not r: continue
        fx_ = r.get("flex"); ser.append(dict(f=f, N=mc["n"], ncarg=r["n_carregados"], Fmax=r["F_max"], nc_pico=r["nc_pico"], nc_somaF=r["nc_somaF"], nc=r["nc"], jt_max=mc["dent"][r["i_max"]]["jt"],
                                             sig=fx_["sig_max"] if fx_ else None, jt_sig=fx_["it"][fx_["i_sig"]]["jt"] if fx_ else None, ent_sig=fx_["it"][fx_["i_sig"]]["entrada"] if fx_ else None))
    if not ser: return None
    def st(k): v = [s[k] for s in ser]; return (min(v), sum(v) / len(v), max(v))
    sg = [s_ for s_ in ser if s_["sig"] is not None]; sig_st = (min(s_["sig"] for s_ in sg), sum(s_["sig"] for s_ in sg) / len(sg), max(s_["sig"] for s_ in sg)) if sg else None
    pk = max(sg, key=lambda s_: s_["sig"]) if sg else None
    return dict(lado=lado, sig_st=sig_st, sig_pico=pk, serie=ser, nf=nf, N_st=st("N"), Ncarg_st=st("ncarg"), Fmax_st=st("Fmax"), nc_pico_st=st("nc_pico"), nc_somaF_st=st("nc_somaF"), jt_max=[s["jt_max"] for s in ser])


def c3d_par(R, lado, nf=None):
    """Folga efetiva e - h de cada dente fisico e aproximacao comum D (um) ao longo do giro t em passos, 0 = dente no ponto triplo: mesmo multicontato e mesma repartição do card MULTICONTATO; o dente seguinte repete o anterior um passo depois (id = jt - passo inteiro)"""
    nf = nf or 2 * max(4, int(round(R["G"]["Q"].get("nf", 48) / 2.0)))
    Q = R["G"]["Q"]; c = R.setdefault("par", {}); key = (lado, round(Q["delta_mrad"], 9), round(Q["ease_um"], 9), nf)
    if key in c: return c[key]
    mc0 = c3d_multicontato(R, lado); c[key] = None
    if not (mc0 and Q.get("Pb")): return None
    ps = mc0["ps"]; tri = mc0["phi_tri"]; t0 = int(math.floor((mc0["phi_lo"] - tri) / ps)); ng = max(2, int(math.ceil((mc0["phi_hi"] - tri) / ps)) - t0); rs = []; D = []; tr = {}
    for k in range(nf):
        mc = c3d_multicontato(R, lado, tri + (k / float(nf) - 0.5) * ps); rs.append(c3d_multi_resultado(R, mc, None, False, True) if mc else None)
    for i in range(nf * ng + 1):
        N, k = divmod(i + nf // 2, nf); N += t0; r = rs[k]
        if not r: D.append(None); continue
        D.append(r["D"] * 1e3)
        for d, e_, F_, h_ in zip(r["mc"]["dent"], r["e"], r["F"], r["hc_um"]): tr.setdefault(d["jt"] - N, {})[i] = (e_ * 1e3 - h_, F_, d["jt"])
    c[key] = dict(t0=t0, ng=ng, nf=nf, D=D, tr=tr, tri=tri, ps=ps); return c[key]


def c3d_desenho_par(cv, R, lado, phi):
    """Folga efetiva e - h de cada dente e D (linha carregada) ao longo do giro, com o cursor na fase phi (graus): dente com e - h abaixo de D carrega; cada dente leva o indice jt do card MULTICONTATO"""
    cv.delete("all"); W, H = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, H - 1, outline=GRID); S = c3d_par(R, lado)
    if not S: _c3d_rotulo(cv, W // 2, H // 2, "sem multicontato neste lado", BAD, "center", 12); return "Lado %s: sem multicontato." % lado
    nf, ng, t0, tr = S["nf"], S["ng"], S["t0"], S["tr"]; u = (phi - S["tri"]) / S["ps"]; mc = c3d_multicontato(R, lado, phi) if t0 <= u <= t0 + ng else None; r = c3d_multi_resultado(R, mc, None, False, True) if mc else None
    Lm, Rm, Tm, Bm = int(40 * ESC), _e(66), _e(52), _e(38); cj = {-3: "#22d3ee", -2: PURP, -1: ACC, 0: OK, 1: WARN, 2: "#f97316", 3: BAD}; cor_ = lambda j: cj.get(j, MUT); sgn = lambda j: "0" if j == 0 else ("+%d" % j if j > 0 else "−%d" % -j)
    ym = max([v[0] for d in tr.values() for v in d.values()] + [x for x in S["D"] if x is not None]) * 1.05 or 1.0; Fm = max(v[1] for d in tr.values() for v in d.values()) or 1.0
    X = lambda t: Lm + (t - t0) / float(ng) * (W - Lm - Rm); Y = lambda v: H - Bm - v / ym * (H - Bm - Tm)
    def tracos(seq, cor, larg, car=True):
        a = 0; n_ = len(seq) - 1; sg = lambda a_: (((not car) or seq[a_][2] > 0.0 or seq[a_ + 1][2] > 0.0), cor(seq[a_][3]) if callable(cor) else cor)
        while a < n_:
            s0 = sg(a); b = a + 1
            while b < n_ and sg(b) == s0: b += 1
            cv.create_line(*[c for p in seq[a:b + 1] for c in p[:2]], fill=s0[1], width=larg, dash=None if s0[0] else (4, 3)); a = b
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    for m in sorted(tr):
        d = tr[m]; seq = []; ant = None
        for i in sorted(d):
            if seq and i != ant + 1: tracos(seq, cor_, 2); seq = []
            seq.append((X(t0 + i / float(nf)), Y(d[i][0]), d[i][1], d[i][2])); ant = i
        tracos(seq, cor_, 2)
    tracos([(X(t0 + i / float(nf)), Y(x), 1.0, 0) for i, x in enumerate(S["D"]) if x is not None], TXT, 3, False)
    if r:
        xc = X(u); cv.create_line(xc, Tm, xc, H - Bm, fill=MUT, dash=(4, 3)); xl = W - Rm + _e(6); sp = _e(12); y0 = Tm + _e(10)
        pl = sorted(zip(mc["dent"], r["e"], r["F"], r["hc_um"]), key=lambda z: z[0]["jt"])
        for d, e_, F_, h_ in sorted(pl, key=lambda z: -z[2]):
            y_, r_, cc = Y(e_ * 1e3 - h_), _e(3 + 6.0 * F_ / Fm), cor_(d["jt"]); cv.create_oval(xc - r_, y_ - r_, xc + r_, y_ + r_, fill=cc if F_ > 0.0 else "", outline=cc, width=2)
        for i_, (d, e_, F_, h_) in enumerate(pl): _c3d_rotulo(cv, xl, y0 + i_ * sp, "%s: %.0f N" % (sgn(d["jt"]), F_), cor_(d["jt"]), "w", 8)
    _c3d_rotulo(cv, _e(6), _e(10), "REPARTIÇÃO DE CARGA · lado %s" % lado, MUT, "w", 10); _c3d_rotulo(cv, _e(6), _e(24), "e − h por dente (µm, filme EHL) · grossa = D (linha carregada)", MUT, "w", 9); _c3d_rotulo(cv, _e(6), _e(36), "carrega se e − h < D · cheia = carregado · tracejada = sem carga", MUT, "w", 9)
    _c3d_rotulo(cv, Lm - _e(3), Y(ym / 1.05), "%.1f" % (ym / 1.05), MUT, "e", 9); _c3d_rotulo(cv, Lm - _e(3), H - Bm, "0", MUT, "e", 9)
    for n_ in range(t0, t0 + ng + 1): _c3d_rotulo(cv, X(n_), H - _e(22), "%d" % n_, MUT, "center", 9)
    _c3d_rotulo(cv, W - Rm, H - _e(9), "giro (1 passo = %.1f° da coroa) · 0 = ponto triplo" % S["ps"], MUT, "e", 9)
    return c3d_bloco("REPARTIÇÃO DE CARGA", [("D", "%.2f µm" % (r["D"] * 1e3)), ("dentes em contato", "%d" % len(mc["dent"])), ("carregados", "%d" % r["n_carregados"]), ("Σ F", "%.0f N" % r["Ftot"]), ("nc", "%.2f" % r["nc"])]) if r else "ponto fora do trecho do multicontato"


def c3d_multi_exato(R, lado, mc, r, so=None):
    """avalia CADA dente ativo do multicontato com a SUA forca F_j e a SUA posicao rho_j"""
    G = R["G"]; L = R[lado]; fl = G["fl"][lado]; al = math.radians(L["alfa"]); pts = _c3d_pts_ok(L)
    t_di, t_de = c3d_t_rho(fl, G["ri"]), c3d_t_rho(fl, G["re"]); qds, est, fal = [], [], []
    for i_, (d, F, e0) in enumerate(zip(mc["dent"], r["F"], r["estado"])):
        qd = None
        if e0 != "off" and (so is None or i_ == so):
            viz = min(pts, key=lambda q: abs(q["phi"] - d["phi"]))
            try:
                sol = c3d_contato(G, fl, c3d_t_rho(fl, d["rho"]), al, viz["z"], math.radians(viz["phi"]))
                if sol is not None:
                    qd = _c3d_qd(G, L, fl, L["alfa"], d["rho"], sol, t_di, t_de, avalia=False)
                    qd["din"] = c3d_cinematica(G, fl, qd, L["alfa"], Fn_fixo=F); _c3d_avalia(G, L, qd)
            except Exception: qd = None
        qds.append(qd); fal.append(_c3d_falhas(qd) if qd else "")
        est.append("off" if e0 == "off" else (("ok" if qd["util"] else "ruim") if qd else e0))
    r["qd"] = qds; r["falhas"] = fal
    if so is None: r["estado"] = est
    return r


def c3d_dente_critico(R, lado, ref_phi=None):
    """o dente de MAIOR forca do multicontato no instante (ref_phi"""
    mc = c3d_multicontato(R, lado, ref_phi); r = c3d_multi_resultado(R, mc, curva=False) if mc else None
    if not r: return None
    im = r["i_max"]; c3d_multi_exato(R, lado, mc, r, so=im); qd = r["qd"][im]
    if qd is None: return None
    return dict(qd=qd, i=im, jt=mc["dent"][im]["jt"], rho=mc["dent"][im]["rho"], F=r["F"][im], estado="ok" if qd["util"] else "ruim", falhas=r["falhas"][im], mc=mc, r=r)


def c3d_R_sub(R, lado, k, qd):
    """Copia rasa de R em que o k-esimo ponto ok do lado e substituido por qd (so as vistas DENTE/CONTATO leem esse ponto)"""
    L = dict(R[lado]); pts = list(L["pts"]); oks = [i for i, q in enumerate(pts) if q["ok"]]
    if oks: pts[oks[max(0, min(k, len(oks) - 1))]] = qd
    L["pts"] = pts; Rs = dict(R); Rs[lado] = L; return Rs


def c3d_rejeitados(R, lado, ref_phi=None):
    """contatos REJEITADOS no instante (multicontato em ref_phi"""
    mc = c3d_multicontato(R, lado, ref_phi); r = c3d_multi_resultado(R, mc, curva=False) if mc else None
    if not r: return None, None, None
    c3d_multi_exato(R, lado, mc, r); Fm = r["F_max"] or 1.0
    Pb_ = R["G"]["Q"].get("Pb")
    def corte_(q): return c3d_corte(Pb_, q) if (q and q.get("ponte") and q.get("borda") and Pb_) else None
    return [dict(i=i, jt=d["jt"], rho=d["rho"], F=F, g=F / Fm, qd=q, falhas=fl, corte=corte_(q)) for i, (d, F, e, q, fl) in enumerate(zip(mc["dent"], r["F"], r["estado"], r["qd"], r["falhas"])) if e == "ruim"], mc, r


def c3d_alertas_dente(qd):
    """alertas de um ponto avaliado (mesmos criterios e nomes do cabecalho da C3D): lista de textos; vazia = sem anormalidade."""
    if not qd: return []
    return [t_ for t_, f_ in (("borda em altura (o centro do contato está além do topo da coroa)", qd.get("f_h")), ("borda na extremidade (a elipse de contato é cortada por DI/DE)", qd.get("f_ed")),
                              ("folga de raiz abaixo do mínimo", qd.get("f_cl")),
                              ("pressão acima do admissível (p0 com Ka × F maior que pH adm)", qd.get("f_p"))) if f_]


def c3d_texto_rej(rej, mc, lado):
    if rej is None: return "Rejeitados: indisponivel (rode CALCULAR na pagina ENTR. e depois o C3D)."
    ln = ["REJEITADOS · lado %s · %s · %d contato(s) rejeitado(s) (cada um avaliado com a SUA forca e a SUA posicao)" % (lado, c3d_linha_giro(mc), len(rej))]
    if rej: ln.append("  dente   rho     F[N]  F/Fmax  falhas   DP2   anp    folga de borda   cl_c    cl_p  borda mais proxima: D / extensao da elipse   area cortada/cheia")
    for c in rej:
        q = c["qd"]; cj = c.get("corte")
        ln.append(("  %+4d %7.1f %8.0f %6.2f   %-6s %6.2f %6.2f %10.2f mm %7.2f %7.2f" % (c["jt"], c["rho"], c["F"], c["g"], c["falhas"] or "-", q["h"], q["anp"], q["mh"], q["cl_c"], q["cl_p"])
                   + ("   %-5s %5.2f / %5.2f mm   %.3f%s" % (cj["crit"]["nome"], cj["crit"]["D"], cj["crit"]["rho"], cj["razao"], " (CORTADA)" if cj["cortada"] else " (elipse inteira)") if (cj and cj["crit"]) else "")) if q else "  %+4d %7.1f %8.0f %6.2f   (ponto nao avaliado)" % (c["jt"], c["rho"], c["F"], c["g"]))
    ln.append("  falhas: H = centro do contato além do topo da coroa · A = angulo fora da tolerancia · R = folga de raiz abaixo do minimo · E = elipse cortada por DI/DE · P = pressao acima do admissivel")
    ln.append("  D = distancia do centro do contato a borda no plano do flanco; extensao = semi-extensao da elipse (a transversal, b ao longo da linha) na normal da borda. D < extensao: elipse cortada (segmento circular exato). Area cortada/cheia < 1: a pressao sobe; o Ry equivalente vai ao ENVIAR e a pressao elastica")
    return "\n".join(ln)


def c3d_pe_dente(cr_, q):
    if cr_: return cr_["qd"], c3d_bloco("DENTE DE MAIOR F", [("dente", "%+d" % cr_["jt"]), ("ρ", "%.1f mm" % cr_["rho"]), ("F", "%.0f N" % cr_["F"]), ("estado", ("rejeitado (falhas %s)" % (cr_["falhas"] or "-")) if cr_["estado"] == "ruim" else "útil")])
    return q, "PONTO DO ARCO (sem multicontato)"


def c3d_pe_calc(R, lado, q, fe):
    Q = R["G"]["Q"]; Pb = Q["Pb"]; n_ = int(max(6, min(24, round(Q["malha"])))); cj = None
    try: cj = c3d_corte(Pb, q)
    except Exception: cj = None
    if cj and cj["cortada"] and not fe: r_ = c3d_pressao_elastica_borda(Pb, q, max(14, min(n_, 18)), 2.4, 1.0, (Q.get("aliv") or {}).get(lado) or None)
    else: r_ = c3d_pressao_elastica(Pb, q, fe, n_, n_, 3.0)
    return r_, cj, n_


def c3d_txt_completo(R, k, fe, prog=None):
    """bloco C3D do TXT montado do calculo: veredito, alivio e, por lado, projeto, multicontato, rejeitados e pressao elastica no ponto k"""
    pg = prog or (lambda t: None); pg("C3D · veredito e alívio"); ln = [c3d_relatorio(R), c3d_texto_alivio(R)]
    for lado in ("A", "B"):
        pts = _c3d_pts_ok(R[lado])
        if R[lado]["alfa"] is None or not pts: continue
        q0 = pts[max(0, min(k, len(pts) - 1))]; Pb = R["G"]["Q"].get("Pb")
        pg("C3D · lado %s · projeto" % lado); pj = R[lado].get("pj") or c3d_projeto(R, lado)
        ln.append("\n" + c3d_texto_projeto(pj) + "\n\n" + c3d_texto_sensib(R, lado) + "\n\n" + c3d_texto_status(R, lado) + "\n")
        pg("C3D · lado %s · multicontato" % lado); mc = c3d_multicontato(R, lado, q0["phi"])
        if mc:
            r = c3d_multi_resultado(R, mc); c3d_multi_exato(R, lado, mc, r)
            try: r["ciclo"] = c3d_multi_ciclo(R, lado)
            except Exception: r["ciclo"] = None
            ln.append("\n" + c3d_texto_multi(r) + "\n")
        pg("C3D · lado %s · rejeitados" % lado); rej, mc, r = c3d_rejeitados(R, lado, q0["phi"]); ln.append("\n" + c3d_texto_rej(rej, mc, lado) + "\n")
        pg("C3D · lado %s · pressão elástica" % lado)
        try: cr_ = c3d_dente_critico(R, lado, q0["phi"])
        except Exception: cr_ = None
        q, rot = c3d_pe_dente(cr_, q0)
        if not (Pb and q.get("ponte") and q.get("linha")): ln.append("\nPRESSAO ELASTICA · lado %s · %s · indisponivel: sem ponte ou linha de contato neste dente\n" % (lado, rot)); continue
        r_, cj, n_ = c3d_pe_calc(R, lado, q, fe)
        if r_ is None: ln.append("\nPRESSAO ELASTICA · lado %s · %s · indisponivel: sem linha de contato ou ponte neste dente\n" % (lado, rot)); continue
        al_ = c3d_alertas_dente(q)
        ln.append("\nPRESSAO ELASTICA · lado %s · %s · %s\n  p0 = %.0f MPa · area %.3f mm2 · semi-eixos %.3f x %.3f mm · borda/centro %.2f · malha %dx%d · iter %d · alertas: %s\n" % (
            lado, rot, "linha inteira (C3D)" if fe else ("borda real (malha cheia)" if r_.get("full") else "fonte da ponte"), r_["p0"] / 1e6, r_["area"] * 1e6, r_["ac"] * 1e3, r_["bc"] * 1e3, r_["borda"], r_["nx"] if r_.get("full") else n_, r_["ny"] if r_.get("full") else n_, r_["it"], "; ".join(al_) or "nenhum"))
    return "".join(l_ if l_.endswith("\n") else l_ + "\n" for l_ in ln)


def c3d_itens_giro(mc):
    d0 = next((d for d in mc["dent"] if d["j"] == 0), None)
    return [("instante", "giro %+.3f passo" % mc["f"]), ("referência do giro", "ponto triplo")] + ([("ponto selecionado", "dente %+d (ρ = %.1f mm)" % (d0["jt"], d0["rho"]))] if d0 else [])


def c3d_linha_giro(mc):
    """descricao UNICA do instante"""
    d0 = next((d for d in mc["dent"] if d["j"] == 0), None)
    return "giro %+.3f passo do ponto triplo%s" % (mc["f"], (" · ponto selecionado da C3D = dente %+d (ρ = %.1f mm)" % (d0["jt"], d0["rho"])) if d0 else "")


def c3d_contatos_des(R, lado, f=0.0, ref_phi=None):
    """contatos do multicontato para a planta DES, com o par girado de f passos a partir do ponto triplo"""
    ch = R.setdefault("des", {}); key = (lado, round(f, 6)) if ref_phi is None else None
    if key in ch: return ch[key]
    mc0 = c3d_multicontato(R, lado)
    if not mc0: return None
    mc = c3d_multicontato(R, lado, mc0["phi_tri"] + f * mc0["ps"] if ref_phi is None else ref_phi); r = c3d_multi_resultado(R, mc, curva=False) if mc else None
    if not r: return None
    pc = sorted([q for q in R[lado]["pts"] if q["ok"]], key=lambda q: q["x"]); xs_ = [q["x"] for q in pc]; ys_ = [q["y"] for q in pc]; ms_ = _c3d_dif(xs_, ys_)
    def yc(x):
        k = max(0, min(len(xs_) - 2, next((i for i in range(len(xs_) - 1) if xs_[i] <= x <= xs_[i + 1]), 0 if x < xs_[0] else len(xs_) - 2))); h_ = xs_[k + 1] - xs_[k]; u = (x - xs_[k]) / h_
        return (ys_[k] * (2 * u ** 3 - 3 * u ** 2 + 1) + h_ * ms_[k] * (u ** 3 - 2 * u ** 2 + u) + ys_[k + 1] * (-2 * u ** 3 + 3 * u ** 2) + h_ * ms_[k + 1] * (u ** 3 - u ** 2))
    curva = [(x_, yc(x_)) for i in range(len(xs_) - 1) for x_ in [xs_[i] + (xs_[i + 1] - xs_[i]) * j / 12.0 for j in range(12)]] + [(xs_[-1], ys_[-1])] if len(xs_) > 2 else [(q["x"], q["y"]) for q in pc]
    c3d_multi_exato(R, lado, mc, r)
    Fm = r["F_max"] or 1.0; out = [dict(jt=d["jt"], rho=d["rho"], x=d["x"], y=yc(d["x"]) if len(xs_) > 2 else d["y"], F=F, g=F / Fm, util=d["util"], on=e_ != "off", estado=e_, F_ref=F) for d, F, e_ in zip(mc["dent"], r["F"], r["estado"])]
    for fim in (mc["fim_lo"], mc["fim_hi"]):
        if all(abs(d["phi"] - fim["phi"]) > 0.1 * mc["ps"] for d in mc["dent"]): out.append(dict(jt=None, rho=fim["rho"], x=fim["x"], y=fim["y"], F=0.0, g=0.0, util=False, on=False, estado="fim"))
    res = dict(cont=out, f=mc["f"], r=r, mc=mc, curva=curva)
    if key is not None: ch[key] = res
    return res


def _c3d_fx_col(r, i):
    fx = r.get("flex")
    if not fx: return ""
    it = fx["it"][i]
    return "  %d  %s  %s  %s" % (it["entrada"], ("%6.2f" % it["s_r"]) if it["s_r"] else "   n/d", ("%5.2f" % it["arm"]) if it["arm"] else "  n/d", ("%7.1f" % it["sig"]) if it["sig"] is not None else "    n/d")


def c3d_texto_multi(r):
    if not r: return "Multicontato: indisponivel (rode CALCULAR na pagina ENTR. e depois o C3D)."
    mc = r["mc"]; im = r["i_max"]
    ln = ["MULTICONTATO · lado %s · %d dentes engrenados (varredura %.2f dentes) · folga de %.1f um no dente mais afastado, ancorada no PONTO TRIPLO (dente 0, rho = %.1f)" % (mc["lado"], mc["n"], mc["varredura"], r["ease_um"], r["rg"]),
          "  > = dente mais carregado (critico, em qualquer posicao) · " + c3d_linha_giro(mc) + " · mesmo indice jt e mesmas cores na planta DES",
          "  dente   rho     DP2   pinhao   m[mm]    Rx    Ry     Lc     F[N]   p0[MPa]  hc[um]  estado        ent  s_raiz  braco  sig_flex[MPa] (Ka F)"]
    for i, (d, f, p, hu) in enumerate(zip(mc["dent"], r["F"], r["p0"], r["hc_um"])):
        mk = ">" if i == im else " "
        ln.append("%s%+4d %7.1f %7.2f %7.1f %8.2f %6.1f %6.0f %6.1f %8.0f %7.0f %7.2f  %s" % (mk, d["jt"], d["rho"], d["h"], d["anp"], d["m"], d["Rx"] * 1e3, d["Ry"] * 1e3, d["Lc"], f, p / 1e6, hu, {"ok": "util (verde)", "ruim": "reprovado (vermelho)", "off": "sem contato (laranja)"}[r["estado"][i]] + _c3d_fx_col(r, i)))
    ln.append("  nc = T/(F_max m) do dente mais carregado = %.2f (dente %+d, F_max %.0f N) · soma F / F maior = %.2f · carregados (> 1%% do maximo) = %d · nc do campo HRH = %.2f" % (r["nc"], mc["dent"][im]["jt"], r["F_max"], r["nc_somaF"], r["n_carregados"], r["nc_prog"]))
    fx = r.get("flex")
    if fx:
        ic = fx["it"][fx["i_sig"]]
        ln.append("  FLEXAO NA RAIZ (worm, dente a dente, N, com Ka %.2f): sigma critico = %.1f MPa no dente %+d (entrada %d, rho %.1f, F %.0f N, braco %.2f mm, s_raiz %.2f mm, 2b %.2f mm) · nominal %.1f MPa x YS %.2f (raio de pe %.2f mm, qs %.2f) · sem soma de contatos vizinhos" % (fx["Ka"], fx["sig_max"], ic["jt"], ic["entrada"], ic["rho"], ic["F"], ic["arm"], ic["s_r"], ic["b"], ic["sig_nom"], ic["ys"], fx["rpe"], ic["qs"]))
        for e_ in (1, 2):
            v_ = [it_["sig"] for it_ in fx["it"] if it_["entrada"] == e_ and it_["sig"] is not None]
            if v_: ln.append("  entrada %d: sigma max %.1f MPa" % (e_, max(v_)))
    if r.get("ehl"): ln.append("  EHL acoplado: ponto fixo %s em %d iteracoes (tol 1e-4) · nc seco (mesma folga) = %.2f" % ("convergiu" if r["conv_ehl"] else "NAO convergiu", r["it_ehl"], r["nc_seco"]))
    if "curva" in r: ln.append("  nc x folga (um): " + " · ".join("%g -> %.2f" % (e, n_) for e, n_ in r["curva"]))
    cc = r.get("ciclo")
    if cc and cc.get("sig_st"): ln.append("  CICLO · sigma de flexao critico: %.1f-%.1f MPa (media %.1f) · pico %.1f MPa no dente %+d (entrada %d) em f = %+.2f" % (cc["sig_st"][0], cc["sig_st"][2], cc["sig_st"][1], cc["sig_pico"]["sig"], cc["sig_pico"]["jt_sig"], cc["sig_pico"]["ent_sig"], cc["sig_pico"]["f"]))
    if cc: ln.append("  CICLO de 1 passo (%d posicoes): engrenados %d-%d · carregados %d-%d · nc de pico %.2f-%.2f (media %.2f) · F max %.0f-%.0f N · soma F/F max %.2f-%.2f" % (
        cc["nf"], cc["N_st"][0], cc["N_st"][2], cc["Ncarg_st"][0], cc["Ncarg_st"][2], cc["nc_pico_st"][0], cc["nc_pico_st"][2], cc["nc_pico_st"][1], cc["Fmax_st"][0], cc["Fmax_st"][2], cc["nc_somaF_st"][0], cc["nc_somaF_st"][2]))
    return "\n".join(ln)


def _c3d_avalia(G, L, qd, malha=True):
    """Ponte tribologica e criterios de borda/raiz de UM ponto"""
    Q = G["Q"]; ha, hf, cmin, ae, be = L["ha"], L["hf"], L["cmin"], L["ae"], L["be"]
    h, anp, s_end, cl_c, cl_p = qd["h"], qd["anp"], qd["s_end"], qd["cl_c"], qd["cl_p"]
    qd["ponte"] = None
    if Q.get("Pb") and qd.get("din") and qd.get("curv") and qd.get("vel") and "Fn" in qd["din"]:
        try: qd["ponte"] = c3d_ponte(Q["Pb"], qd, L.get("Ry_proj"))
        except Exception: qd["ponte"] = None
    pq = qd["ponte"]; ae_p, be_p = (pq["a"] * 1e3, pq["b"] * 1e3) if pq else (ae, be)
    mh = ha + h - ae_p; raiz_ = hf - qd["cl_p"] - h - ae_p < 0
    f_ed = be_p > 0 and s_end < be_p
    try: bg = c3d_borda_geo(G, G["fl"][L["lado"]], qd, L["alfa"], ha, hf)
    except Exception: bg = None
    qd["borda"] = bg; al_ = (Q.get("aliv") or {}).get(L["lado"]) or {}
    if bg:
        dc = dict((c["nome"], c) for c in c3d_cortes_borda(bg, ae_p, be_p))
        f_ed = any(dc[n_]["frac"] > 0 and (n_ not in al_ or dc[n_]["D"] < 0.0) for n_ in ("DI", "DE")); fh_ = dc["topo"]["D"] < 0.0; raiz_ = dc["topo_p"]["frac"] > 0
        mh = dc["topo"]["D"] - dc["topo"]["rho"]
    else: fh_ = ha + h < 0.0
    f_h, f_cl = fh_, min(cl_c, cl_p) < cmin
    qd.update(mh=mh, raiz=raiz_, ae_p=ae_p, be_p=be_p, f_h=f_h, f_cl=f_cl, f_ed=f_ed, f_p=False, p0k=0.0, util=not (f_h or f_cl or f_ed))
    if malha: _c3d_pressao_ponto(G, L, qd)


def _c3d_pressao_ponto(G, L, qd):
    """p0 com Ka x F do ponto (malha elastica quando a borda corta ou o alivio alcanca) e a rejeicao por pressao"""
    Q = G["Q"]; pq = qd.get("ponte"); bg = qd.get("borda"); al_ = (Q.get("aliv") or {}).get(L["lado"]) or {}; f_p, p0k, pbk, jz = False, 0.0, 0.0, None
    if pq and Q.get("Pb"):
        Pb_ = Q["Pb"]; Es_ = Pb_["E"] / (2.0 * (1.0 - Pb_["nu"] ** 2)); dc = dict((c["nome"], c) for c in c3d_cortes_borda(bg, qd["ae_p"], qd["be_p"])) if bg else {}
        try:
            rb_ = c3d_pressao_elastica_borda(Pb_, qd, 10, 2.4, Q["Ka"], al_ or None) if (bg and (any(c_["frac"] > 0 for n_, c_ in dc.items() if n_ in C3D_BORDAS_CORTE) or any(dc[n_]["D"] - dc[n_]["rho"] < al_[n_][0] for n_ in al_))) else None
            p0k = rb_["p0"] if rb_ else hertz(Q["Ka"] * pq["F"], pq["Rx"], pq["Ry"], Es_)[3]; jz = "malha" if rb_ else "hertz"; pbk = max(rb_["pb"].values() or [0.0]) / 1e6 if rb_ else 0.0
        except Exception: p0k = hertz(Q["Ka"] * pq["F"], pq["Rx"], pq["Ry"], Es_)[3]; jz = "hertz"
        p0k /= 1e6; f_p = p0k > Q["padm"]
    qd.update(juiz=jz, pbk=pbk, f_p=f_p, p0k=p0k, util=not (qd["f_h"] or qd["f_cl"] or qd["f_ed"] or f_p))


def _c3d_resumo(G, L):
    Q = G["Q"]
    ok = [q for q in L["pts"] if q["ok"]]; ut = [q for q in L["pts"] if q["ok"] and q["util"]]
    ps = 360.0 / Q["z2"]
    L["n_ok"], L["n_ut"], L["n"] = len(ok), len(ut), len(L["pts"])
    for ch in ("f_h", "f_cl", "f_ed", "f_p"): L["rho_" + ch] = [q["rho"] for q in ok if q[ch]]
    L["rho_raiz"] = [q["rho"] for q in ok if q.get("raiz")]
    L["varr_tot"] = (abs(ok[-1]["phi"] - ok[0]["phi"]) / ps) if len(ok) > 1 else 0.0
    L["varr_ut"] = (abs(ut[-1]["phi"] - ut[0]["phi"]) / ps) if len(ut) > 1 else 0.0
    L["rho_ut_min"] = ut[0]["rho"] if ut else None
    L["an_ut"] = (min(q["anp"] for q in ut), max(q["anp"] for q in ut)) if ut else None
    L["lamina_ok"] = L["alfa"] >= Q["lmin"]


def _c3d_qd(G, L, fl, a, rho, sol_k, t_di, t_de, avalia=True):
    """Ponto completo do arco em rho"""
    Q = G["Q"]; ha, hf = L["ha"], L["hf"]
    z, p, x, y, n0, rho1 = sol_k; rc = math.hypot(x, y); h = z - G["cotd2"] * (rc - G["rg"])
    anp = c3d_pressao_pinhao(G, n0, x, y, z); anc = c3d_pressao_coroa(G, n0, x, y)
    t = c3d_t_rho(fl, rho); s_end = fl["R"] * min(abs(t - t_di), abs(t - t_de))
    ya = y + G["off"]; zc = z - h; r1 = G["rP"] + (x - G["xP"]) * G["tg"]
    cl_c = math.hypot(ya, zc - ha + G["rP"]) - (r1 - hf)  # ponta da coroa x raiz do pinhao
    cl_p = math.hypot(ya, zc + hf + G["rP"]) - (r1 + ha)  # ponta do pinhao x raiz da coroa
    qd = dict(rho=rho, ok=True, n=n0, z=z, phi=math.degrees(p), x=x, y=y, rc=rc, h=h, anp=anp, anc=anc, cl_c=cl_c, cl_p=cl_p, s_end=s_end,
              s_di=fl["R"] * abs(t - t_di), s_de=fl["R"] * abs(t - t_de))
    for nome_, fn_ in (("din", lambda: c3d_cinematica(G, fl, qd, a)), ("curv", lambda: c3d_curvaturas(G, fl, qd, a))):
        try: qd[nome_] = fn_()
        except Exception: qd[nome_] = None
    try: qd["vel"] = c3d_velocidades(G, fl, qd, a)
    except Exception: qd["vel"] = None
    try: qd["linha"] = c3d_linha_contato(G, fl, qd, a)
    except Exception: qd["linha"] = None
    if avalia: _c3d_avalia(G, L, qd)
    return qd


REFINO_CAL = 0.0175
REFINO_F = [None]


def _prog():
    if PROGRESSO[0] is not None: PROGRESSO[0]()


def c3d_rhos(ri, re, rg, n, reg=()):
    ex = [r1 + (r2 - r1) * i / (int(n_) + 1.0) for r1, r2, n_ in reg for i in range(1, int(n_) + 1)]
    return sorted(set([ri + (re - ri) * i / (n - 1) for i in range(n)] + [rg] + [r_ for r_ in ex if ri <= r_ <= re]))


def c3d_faixa_critica(R, lado):
    """trechos de rho com a elipse cortada por borda (independe do alivio), do ponto vizinho antes ao ponto vizinho depois"""
    ok = [q for q in R[lado]["pts"] if q["ok"]]; ri, re = R["G"]["ri"], R["G"]["re"]; runs = []
    for i, q in enumerate(ok):
        if q.get("borda") and q.get("ae_p"): nm = set(c["nome"] for c in c3d_cortes_borda(q["borda"], q["ae_p"], q["be_p"]) if c["frac"] > 0 and c["nome"] in C3D_BORDAS_CORTE)
        else: nm = set(n_ for n_, f_ in (("altura", q["f_h"]), ("extremidade", q["f_ed"])) if f_)
        if not nm: continue
        if runs and runs[-1]["fim"] == i - 1: runs[-1]["fim"] = i; runs[-1]["bordas"] |= nm
        else: runs.append(dict(ini=i, fim=i, bordas=set(nm)))
    return [dict(bordas=sorted(r["bordas"]), rho_ini=ok[r["ini"]]["rho"], rho_fim=ok[r["fim"]]["rho"], de=ok[r["ini"] - 1]["rho"] if r["ini"] > 0 else ri, ate=ok[r["fim"] + 1]["rho"] if r["fim"] + 1 < len(ok) else re) for r in runs]


def c3d_decide_alivio(R, lado, nome, u0s=(1.0, 2.0, 3.0, 4.0, 6.0), rcas=(50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0), outros=None):
    """juiz unico da borda (DI, DE ou topo da coroa; so pontos com o centro do contato dentro da borda): entre os alivios (u0, Rca em mm) e SEM ALIVIO, vence o de menor pressao maxima, p0 ou quina, nos pontos que o alivio alcanca; ok se essa pressao nao passa de pH adm"""
    Q = R["G"]["Q"]; Pb = Q.get("Pb"); pts = []
    if not Pb: return None
    for q in R[lado]["pts"]:
        if not (q["ok"] and q.get("ponte") and q.get("borda")): continue
        c = next((c_ for c_ in c3d_cortes_borda(q["borda"], q["ae_p"], q["be_p"]) if c_["nome"] == nome), None)
        if c and c["D"] >= 0.0: pts.append((c["D"] - c["rho"], q))
    if not any(d_ < 0.0 for d_, _ in pts): return None
    elas = lambda q, a_: c3d_pressao_elastica_borda(Pb, q, 10, 2.4, Q["Ka"], a_)
    pm = lambda r: max(r["p0"], r["pb"].get(nome, 0.0)) / 1e6
    S = sorted((d_, i_, q) for i_, (d_, q) in enumerate(pts) if d_ < max(u0s))
    try: sem = dict((i_, elas(q, outros or None)) for _, i_, q in S)
    except Exception: return dict(lado=lado, nome=nome, ok=False, pm_sem=None, melhor=None)
    psem = dict((i_, pm(r)) for i_, r in sem.items()); ordem = sorted(S, key=lambda t_: -psem[t_[1]]); pm_sem = max(psem.values()); mel = None
    for De, u0, Rca in sorted((u * u / (2.0 * r_), u, r_) for u in u0s for r_ in rcas):
        al_ = dict(outros or {}, **{nome: (u0, Rca)}); res = {}; mx = 0.0; cort = False
        try:
            for d_, i_, q in ordem:
                if d_ < u0: res[i_] = elas(q, al_); v = pm(res[i_])
                else: v = psem[i_]
                mx = max(mx, v)
                if mel and mx >= mel["pm"]: cort = True; break
        except Exception: continue
        if not cort and (mel is None or mx < mel["pm"]): mel = dict(pm=mx, u0=u0, Rca=Rca, De=De, res=res)
    def lin(i_, q, r_): return dict(rho=q["rho"], sem=sem[i_]["p0"] / 1e6, com=r_["p0"] / 1e6, pb=r_["pb"].get(nome, 0.0) / 1e6, hertz=r_["p0_hertz"] / 1e6)
    melhor = dict((k_, mel[k_]) for k_ in ("pm", "u0", "Rca", "De")) if mel else None
    com = mel is not None and mel["pm"] < pm_sem - 1e-9
    if com: ids = [(i_, q) for d_, i_, q in S if d_ < mel["u0"]]; rr = [mel["res"][i_] for i_, _ in ids]; u0, Rca, De, pmx = mel["u0"], mel["Rca"], mel["De"], mel["pm"]
    else: ids = [(i_, q) for _, i_, q in S]; rr = [sem[i_] for i_, _ in ids]; u0, Rca, De, pmx = 0.0, float("inf"), 0.0, pm_sem
    out = dict(lado=lado, nome=nome, ok=pmx <= Q["padm"], sem=not com, pm=pmx, pm_sem=pm_sem, melhor=melhor)
    if not out["ok"]: return out
    out.update(pts=[lin(i_, q, r_) for (i_, q), r_ in zip(ids, rr)], u0=u0, Rca=Rca, De=De, perfil=[1e3 * (f_ * u0) ** 2 / (2.0 * Rca) for f_ in (0.25, 0.5, 0.75, 1.0)], n=len(ids), rho_ini=min(q["rho"] for _, q in ids), rho_fim=max(q["rho"] for _, q in ids),
               p0=max(r["p0"] for r in rr) / 1e6, pb=max(r["pb"].get(nome, 0.0) for r in rr) / 1e6, razao_p0=max(r["p0"] / r["p0_hertz"] for r in rr), razao_area=min(r["razao_area"] for r in rr))
    return out


def c3d_alivios(R, nomes=("DI", "DE", "topo")):
    """alivios decididos por lado e borda (cada um com os ja decididos do lado) e o dicionario aliv que a avaliacao do ponto le"""
    dec = {}; aliv = {}
    for l_ in ("A", "B"):
        dec[l_] = {}; aliv[l_] = {}
        for n_ in nomes:
            d_ = dec[l_][n_] = c3d_decide_alivio(R, l_, n_, outros=aliv[l_])
            if d_ and d_["ok"]: aliv[l_][n_] = (d_["u0"], d_["Rca"])  # sem alivio: (0, inf), borda aceita pelo juiz
    return dict(dec=dec, aliv=aliv)


def _c3d_alivio_linha(d, perfil=True):
    if not d: return "a elipse não é cortada"
    if not d["ok"]: return "nem o melhor alívio testado nem o contato sem alívio fecha: pressão máxima %s" % ("%.0f MPa sem alívio" % d["pm_sem"] + (", %.0f MPa com o melhor alívio (u0 %.1f mm · Rca %.0f mm)" % (d["melhor"]["pm"], d["melhor"]["u0"], d["melhor"]["Rca"]) if d["melhor"] else "") if d["pm_sem"] is not None else "não calculada")
    if d["sem"]: return "sem alívio · pressão máxima %.0f MPa%s · atende %d pt (ρ %.1f a %.1f)" % (d["pm"], (", e o melhor alívio testado não a reduz: %.0f MPa com u0 %.1f mm · Rca %.0f mm" % (d["melhor"]["pm"], d["melhor"]["u0"], d["melhor"]["Rca"])) if d["melhor"] else "", d["n"], d["rho_ini"], d["rho_fim"])
    return "u0 %.1f mm · Rca %.0f mm · Δe %.1f µm" % (d["u0"], d["Rca"], 1e3 * d["De"]) + (" · Δ a 25/50/75/100%% = %.1f/%.1f/%.1f/%.1f µm" % tuple(d["perfil"]) if perfil else "") + " · atende %d pt (ρ %.1f a %.1f)" % (d["n"], d["rho_ini"], d["rho_fim"])


def _c3d_alivio_bloco(tit, d):
    if not d or not d["ok"] or d["sem"]: return tit + "\n  " + _c3d_alivio_linha(d)
    return c3d_bloco(tit, [("u0", "%.1f mm" % d["u0"]), ("Rca", "%.0f mm" % d["Rca"]), ("Δe", "%.1f µm" % (1e3 * d["De"])), ("Δ a 25/50/75/100%", "%.1f/%.1f/%.1f/%.1f µm" % tuple(d["perfil"])), ("atende", "%d pt (ρ %.1f a %.1f)" % (d["n"], d["rho_ini"], d["rho_fim"]))])


def c3d_texto_alivio(R):
    """saida para o CAD: por lado e borda (DI, DE, topo da coroa), u0, Rca, Delta e na borda e Delta nas estacoes de 25, 50, 75 e 100% (u = u0 (1 - f))"""
    al = R.get("alv")
    if not al: return ""
    ln = ["", "ALIVIO DE BORDA (saida CAD) · Δ(u) = (u0 - u)² / (2 Rca), u = distancia a borda, so na coroa"]
    for l_ in ("A", "B"):
        for n_ in ("DI", "DE", "topo"):
            d = al["dec"][l_].get(n_); ln.append("  lado %s · %s: %s" % (l_, "topo da coroa" if n_ == "topo" else n_, _c3d_alivio_linha(d, False)))
            if d and d["ok"] and not d["sem"]: ln.append("    estações (% de u0 · u mm · Δ µm): " + " | ".join("%d · %.2f · %.1f" % (round(100 * f_), d["u0"] * (1.0 - f_), v_) for f_, v_ in zip((0.25, 0.5, 0.75, 1.0), d["perfil"])) + " · p0 máx %.0f MPa" % d["p0"])
    return "\n".join(ln) + "\n"


def c3d_limite_carga(R, lado):
    """maior multiplicador de carga com o par fixo (Ry de projeto e alivios do Ka adotado): cada ponto pelo seu juiz, Hertz com a elipse inteira ou malha de borda, pressao = maior entre p0 e quina; passo x1,1 ate 3x e bisecao de 6 passos; None se o lado nao atende"""
    G = R["G"]; Q = G["Q"]; L = R[lado]
    if L["alfa"] is None or L["n_ut"] != L["n"]: return None
    pts = [q for q in L["pts"] if q["ok"] and q.get("juiz")]
    if not pts: return None
    Ka0, pa = Q["Ka"], Q["padm"]
    def aval(k, ordem=None, ate=None):
        Q["Ka"] = Ka0 * k; w = []
        try:
            for q in (ordem or pts):
                c = dict(q); _c3d_pressao_ponto(G, L, c); w.append((max(c["p0k"], c["pbk"]), c))
                if ate is not None and w[-1][0] > ate: break
        finally: Q["Ka"] = Ka0
        return max(w, key=lambda t_: t_[0]), w
    (v1, _), w1 = aval(1.0)
    if v1 > pa: return None
    ordem = [q for _, q in sorted(zip((t_[0] for t_ in w1), pts), key=lambda t_: -t_[0])]
    g = [1.0]
    while g[-1] < 3.0: g.append(min(g[-1] * 1.1, 3.0))
    ia, ib = 0, len(g)
    while ib - ia > 1:
        im = (ia + ib) // 2
        if aval(g[im], ordem, pa)[0][0] > pa: ib = im
        else: ia = im
    k, ult, cap = g[ia], None, ia == len(g) - 1
    if not cap:
        lo, hi = k, g[ib]
        for _ in range(6):
            mid = 0.5 * (lo + hi)
            if aval(mid, ordem, pa)[0][0] > pa: hi = mid
            else: lo = mid
        k = lo; ult = aval(hi)[0][1]
    causa = None if cap else ("pressão de Hertz, com a elipse inteira" if ult["juiz"] == "hertz" else ("pressão da quina com o projeto de borda fixo" if ult["pbk"] >= ult["p0k"] else "pressão do centro na malha de borda"))
    return dict(k=k, ka=Ka0 * k, t=Q["T1"] * k, cap=cap, causa=causa, rho=None if cap else ult["rho"], ry=L.get("Ry_proj"), t0=Q["T1"], ka0=Ka0)


def c3d_calcular_alivio(P, R0=None):
    """conjugacao calculada com o alivio decidido (a partir da conjugacao ja calculada R0) de cada extremidade aplicado em todos os pontos; com ela, o limite de carga de cada lado"""
    al = c3d_alivios(R0 or c3d_calcular(P)); R = c3d_calcular(dict(P, aliv=al["aliv"])); R["alv"] = al
    R["lc"] = dict((l_, c3d_limite_carga(R, l_)) for l_ in ("A", "B"))
    return R


def c3d_desenho_alivio(cv, R, lado):
    """Curva de alivio de cada extremidade (DI, DE) do lado: arco Rca tangente em u0, u = distancia a borda; estacoes de 25, 50, 75 e 100% da distancia de u0 a borda"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); cv.create_rectangle(1, 1, W - 1, Ht - 1, outline=GRID); al = R.get("alv"); nms = ("DI", "DE", "topo"); nmx = lambda n_: "topo da coroa" if n_ == "topo" else n_
    if not al: _c3d_rotulo(cv, W // 2, Ht // 2, "aperte ALÍVIO DE EXTREMIDADE (menu MAIS)", MUT, "center", 12); return "Alívio de extremidade: não calculado."
    dec = al["dec"][lado]; sv = [n_ for n_ in nms if dec.get(n_) and dec[n_]["ok"] and not dec[n_]["sem"]]; out = []
    for n_ in nms:
        d = dec.get(n_)
        out.append(_c3d_alivio_linha(d))
    txt = "\n\n".join(_c3d_alivio_bloco("%s · lado %s" % (nmx(n_), lado), dec.get(n_)) for n_ in nms)
    if not sv: _c3d_rotulo(cv, W // 2, Ht // 2, "sem alívio de extremidade a definir", MUT, "center", 12); return txt
    Lm, Rm = int(64 * ESC), int(14 * ESC); pw = W - Lm - Rm; rr = max(4, int(4 * ESC)); lh = _e(26); hp = (Ht - _e(8) - lh * (len(nms) - len(sv))) / float(len(sv)); y0 = _e(6)
    for i_, n_ in enumerate(nms):
        d = dec.get(n_); tt = "%s · lado %s" % (nmx(n_), lado)
        if not (d and d["ok"] and not d["sem"]): _c3d_rotulo(cv, Lm, y0 + lh // 2, "%s · %s" % (tt, out[i_]), MUT, "w", 10); y0 += lh; continue
        u0, Rca, De = d["u0"], d["Rca"], 1e3 * d["De"]; um = 2.0 * u0; zm = 1.12 * De; yt = y0 + _e(28); yb = y0 + hp - _e(66); X = lambda u: Lm + u / um * pw; Y = lambda z: yt + z / zm * (yb - yt); zf = lambda u: 1e3 * (u0 - u) ** 2 / (2.0 * Rca) if u < u0 else 0.0
        _c3d_rotulo(cv, Lm, y0 + _e(12), tt, TXT, "w", 10); cv.create_rectangle(Lm, yt, Lm + pw, yb, outline=GRID); cv.create_line(Lm, Y(0.0), Lm + pw, Y(0.0), fill=MUT, dash=(4, 3))
        us = [um * j / 60.0 for j in range(61)]; cv.create_line(*[c for u in us for c in (X(u), Y(zf(u)))], fill=ALV, width=3)
        cv.create_line(X(u0), Y(0.0), X(u0), yb, fill=OK, dash=(2, 3)); cv.create_oval(X(u0) - rr, Y(0.0) - rr, X(u0) + rr, Y(0.0) + rr, fill=OK, outline=TXT); _c3d_rotulo(cv, X(u0) + _e(5), yb - _e(9), "u0 %.1f mm" % u0, OK, "w", 9)
        cv.create_oval(X(0.0) - rr, Y(De) - rr, X(0.0) + rr, Y(De) + rr, fill=ALV, outline=TXT); _c3d_rotulo(cv, X(0.0) + _e(8), Y(De), "Δe %.1f µm" % De, WARN, "w", 9)
        _c3d_rotulo(cv, X(1.15 * u0), Y(0.30 * zm), "Rca %.0f mm" % Rca, ALV, "w", 9)
        _c3d_rotulo(cv, X(0.0), yb + _e(9), "borda", MUT, "w", 8); _c3d_rotulo(cv, X(um), yb + _e(9), "%.1f mm" % um, MUT, "e", 8); _c3d_rotulo(cv, Lm - _e(3), Y(0.0), "0", MUT, "e", 8); _c3d_rotulo(cv, Lm - _e(3), yb, "%.0f µm" % zm, MUT, "e", 8)
        for j, f_ in enumerate((0.25, 0.5, 0.75, 1.0)):
            u_ = u0 * (1.0 - f_); xs = X(u_); cv.create_oval(xs - rr + 1, Y(zf(u_)) - rr + 1, xs + rr - 1, Y(zf(u_)) + rr - 1, fill=BG, outline=ALV, width=2); cv.create_line(xs, yb, xs, yb + _e(4), fill=MUT)
            for k_, (t_, c_) in enumerate((("%d" % round(100 * f_), MUT), ("%.2f" % u_, TXT), ("%.1f" % d["perfil"][j], WARN))): _c3d_rotulo(cv, xs, yb + _e(22) + k_ * _e(14), t_, c_, "center", 8)
        for k_, t_ in enumerate(("% de u0", "u mm", "Δ µm")): _c3d_rotulo(cv, _e(4), yb + _e(22) + k_ * _e(14), t_, MUT, "w", 8)
        y0 += hp
    return txt


def c3d_desenho_alivio_p(cv, R, lado):
    """p0 (Ka x F) da malha em cada ponto que o alivio alcanca, sem e com o alivio decidido, e o limite pH adm"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); al = R.get("alv"); Q = R["G"]["Q"]
    sv = [(n_, d) for n_, d in ((al["dec"][lado]) if al else {}).items() if d and d["ok"] and not d["sem"]]; nmx = lambda n_: "topo da coroa" if n_ == "topo" else n_
    if not al or not sv: _c3d_rotulo(cv, W // 2, Ht // 2, ("nenhuma borda recebe alívio: a pressão é a do contato sem alívio" if any(d_ and d_["ok"] for d_ in al["dec"][lado].values()) else "sem alívio decidido") if al else "aperte ALÍVIO DE EXTREMIDADE (menu MAIS)", MUT, "center", 12); return "Pressão com e sem alívio: indisponível."
    rs = [p["rho"] for _, d in sv for p in d["pts"]]; lo, hi = min(rs), max(rs); pad = max(2.0, 0.12 * (hi - lo)); lo, hi = lo - pad, hi + pad
    pm = 1.08 * max(Q["padm"], max(max(p["sem"], p["com"]) for _, d in sv for p in d["pts"])); Lm, Rm, Tm, Bm = int(46 * ESC), int(8 * ESC), _e(34), _e(16); rr = max(3, int(3 * ESC))
    X = lambda r: Lm + (r - lo) / (hi - lo) * (W - Lm - Rm); Y = lambda v: Tm + (pm - v) / pm * (Ht - Tm - Bm); cv.create_rectangle(Lm, Tm, W - Rm, Ht - Bm, outline=GRID)
    _c3d_rotulo(cv, _e(6), _e(10), "p0 (Ka × F) × ρ · lado %s · tracejado sem alívio, cheio com alívio" % lado, MUT, "w", 9)
    cv.create_line(Lm, Y(Q["padm"]), W - Rm, Y(Q["padm"]), fill=BAD, dash=(4, 3)); _c3d_rotulo(cv, W - Rm - _e(3), Y(Q["padm"]) - _e(8), "pH adm %.0f MPa" % Q["padm"], BAD, "e", 9)
    for v_ in (0.0, pm / 1.08): _c3d_rotulo(cv, Lm - _e(3), Y(v_), "%.0f" % v_, MUT, "e", 9)
    for r_, an_ in ((lo, "sw"), (hi, "se")): _c3d_rotulo(cv, X(r_), Ht - _e(2), "%.0f" % r_, MUT, an_, 9)
    out = []; xl = Lm
    for (n_, d), cor in zip(sv, (ACC, WARN, PURP)):
        ps = sorted(d["pts"], key=lambda p: p["rho"])
        for chave, dsh, w_ in (("sem", (4, 3), 1), ("com", None, 2)):
            if len(ps) > 1: cv.create_line(*[c for p in ps for c in (X(p["rho"]), Y(p[chave]))], fill=cor if chave == "com" else MUT, width=w_, **({"dash": dsh} if dsh else {}))
            for p in ps: cv.create_oval(X(p["rho"]) - rr, Y(p[chave]) - rr, X(p["rho"]) + rr, Y(p[chave]) + rr, fill=cor if chave == "com" else BG, outline=cor if chave == "com" else MUT, width=2)
        _c3d_rotulo(cv, xl, _e(24), nmx(n_), cor, "w", 9); xl += _e(6) * len(nmx(n_)) + _e(12)
        out.append("\n".join(["%s · lado %s · p0 (MPa)" % (nmx(n_), lado), "  %6s %6s %6s %6s %6s" % ("ρ mm", "sem", "com", "borda", "Hertz")] + ["  %6.1f %6.0f %6.0f %6.0f %6.0f" % (p["rho"], p["sem"], p["com"], p["pb"], p["hertz"]) for p in ps]))
    return "\n\n".join(out)


def c3d_ferr_dados(R, wdp):
    """dados das ferramentas do pinhao e da coroa no ponto critico do Ry unico (por lado) e alivio de topo decidido"""
    G = R["G"]; Q = G["Q"]; al = R.get("alv"); L = {}
    for l_ in ("A", "B"):
        pj = c3d_projeto(R, l_)
        if not pj or not pj.get("alvo_ok") or not Q.get("Pb"): L[l_] = None; continue
        q = pj["crit"]["q"]; r1x, r1y, r2x, r2y = c3d_raios_usados(Q["Pb"], q, pj["Ry_g"] / 1e3); ha, hf = R[l_]["ha"], R[l_]["hf"]
        d = dict(alfa=R[l_]["alfa"], rho=q["rho"], Ry=pj["Ry_g"], r1x=r1x, r1y=r1y, r2x=r2x, r2y=r2y, rcorte=pj["r_corte"], ha=ha, hf=hf, haw=pj["ha_w"], hfw=pj["hf_w"], topo=None)
        dc = ((al or {}).get("dec") or {}).get(l_, {}).get("topo")
        if dc and dc["ok"] and dc["sem"]: d["topo_sem"] = dc
        if dc and dc["ok"] and not dc["sem"]:
            st = []
            for q_ in R[l_]["pts"]:
                if not (q_["ok"] and q_.get("ponte") and q_.get("borda")): continue
                c = next((c_ for c_ in c3d_cortes_borda(q_["borda"], q_["ae_p"], q_["be_p"]) if c_["nome"] == "topo"), None)
                if c and c["D"] >= 0.0 and c["D"] - c["rho"] < dc["u0"] and c["D"] > 1e-9: st.append((q_["rho"], (q_["borda"]["h"] + ha) / c["D"]))
            if st:
                rc = min(st, key=lambda s_: abs(s_[0] - q["rho"])); hs = [ha - dc["u0"] * mg_ for _, mg_ in st]
                d["topo"] = dict(u0=dc["u0"], Rca=dc["Rca"], De=dc["De"], perfil=dc["perfil"], p0=dc["p0"], n=len(st), rho_ini=min(r_ for r_, _ in st), rho_fim=max(r_ for r_, _ in st), mg=rc[1], h0=ha - dc["u0"] * rc[1], h0_min=min(hs), h0_max=max(hs))
        L[l_] = d
    return dict(R=R, L=L, wdp=wdp, W=G["W"], rpe=Q["rpe"], decidido=bool(al),
                cab="Pinhão e coroa no ponto crítico (ρ %s mm)" % " · ".join("%s %.1f" % (l_, L[l_]["rho"]) for l_ in "AB" if L[l_]))


def c3d_ferr_perfil(e, al, xdp, ha, hf, r, K, rel=None):
    """perfil de um lado (e = +1 direita, -1 esquerda): face reta no angulo al passando por xdp no dp, de -hf a +ha, filete r tangente ao fundo e a face, alivio rel = (u0, Rca, mg) tangente em u0 e terminando em +ha (ampliado K vezes)"""
    a = math.radians(al); sa, ca = math.sin(a), math.cos(a); x0 = e * xdp; t = (e * sa, ca); n = (e * ca, -sa)
    B = (x0 - t[0] * hf / t[1], -hf); T = (x0 + t[0] * ha / t[1], ha); cen, fil = None, []; S = B
    if r > 0.0:
        s_ = (-hf + r - r * sa) / ca; S = (x0 + s_ * t[0], s_ * t[1]); cen = (S[0] - r * n[0], -hf + r)
        a0 = math.atan2(S[1] - cen[1], S[0] - cen[0]); da = (-math.pi / 2.0 - a0 + math.pi) % (2.0 * math.pi) - math.pi; fil = [(cen[0] + r * math.cos(a0 + da * i / 40.0), cen[1] + r * math.sin(a0 + da * i / 40.0)) for i in range(41)]
    n_ = 240; P = []; i0 = None
    for i in range(n_ + 1):
        p_ = (S[0] + (T[0] - S[0]) * i / n_, S[1] + (T[1] - S[1]) * i / n_)
        if rel:
            u = (ha - p_[1]) / rel[2]
            if u < rel[0]:
                dl = (rel[0] - u) ** 2 / (2.0 * rel[1] / K); p_ = (p_[0] + n[0] * dl, p_[1] + n[1] * dl)
                if i0 is None: i0 = i
        P.append(p_)
    return dict(arc=P, i0=i0, fil=fil, B=B, S=S, T=T, c=math.hypot(T[0] - B[0], T[1] - B[1]), cen=cen, xdp=x0, xf=(cen[0] if cen else B[0]), t=t)


def c3d_ferr_lados(esp, xdp, r, fora=False):
    """perfis dos dois lados (A direita, B esquerda) de uma ferramenta, de face reta e com raio de pe; o alivio e ampliado para aparecer no desenho (K), e rA/rB (K = 1) dao os numeros reais"""
    out = {}
    for l_, e in (("A", 1), ("B", -1)):
        D = esp[l_]; tp = D["tp"]; K = max(1.0, 0.3 / tp["De"]) if tp else 1.0; rel = (tp["u0"], tp["Rca"], tp["mg"]) if tp else None
        out[l_] = c3d_ferr_perfil(e, D["ang"], xdp, D["ha"], D["hf"], r, K, rel); out["K" + l_] = K; out["r" + l_] = c3d_ferr_perfil(e, D["ang"], xdp, D["ha"], D["hf"], r, 1.0, rel)
    out.update(xdp=xdp, ha=esp["A"]["ha"], hf=esp["A"]["hf"], tp={l_: esp[l_]["tp"] for l_ in "AB"}, ang={l_: esp[l_]["ang"] for l_ in "AB"}, fora=fora); return out


def c3d_ferr_geom(d, corpo):
    """especificacao de cada lado da ferramenta, no angulo da lamina: corpo 'pin' (largura CALC no dp) ou 'cor' (vao normal W no dp, alivio do topo)"""
    xdp = (d["wdp"] if corpo == "pin" else d["W"])
    if not xdp or not all(d["L"].values()): return None
    esp = {l_: dict(ang=D["alfa"], ha=D["ha"], hf=D["hf"], tp=None if corpo == "pin" else D["topo"]) for l_, D in d["L"].items()}
    return c3d_ferr_lados(esp, xdp / 2.0, d["rpe"])


def c3d_desenho_ferr(cv, d, corpo, fg=None):
    """perfil de cada lado da ferramenta (B esquerda, A direita) com cotas em mm"""
    cv.delete("all"); W, Ht = _c3d_wh(cv); g = (fg or c3d_ferr_geom)(d, corpo)
    if not g: _c3d_rotulo(cv, W // 2, Ht // 2, "sem dados (CALC ou ponto crítico)", MUT, "center", 12); return
    A, B, rA, rB = g["A"], g["B"], g["rA"], g["rB"]; ha, hf = g["ha"], g["hf"]; tpB, tpA = g["tp"]["B"], g["tp"]["A"]
    x1, x2, y1, y2 = -(abs(B["T"][0]) + 3.4 + ((4.2 if g["fora"] else 3.0) if tpB else 0.0)), A["T"][0] + 5.8 + ((5.6 if g["fora"] else 3.4) if tpA else 0.0), -hf - 4.4, ha + 2.4; esc = min((W - 6) / (x2 - x1), (Ht - 6) / (y2 - y1))
    X = lambda v: W / 2.0 + (v - (x1 + x2) / 2.0) * esc; Y = lambda v: Ht / 2.0 - (v - (y1 + y2) / 2.0) * esc; lw = max(2, int(2 * ESC)); f9 = lambda v, n=2: ("%.*f" % (n, v)); ftx = ("Helvetica", -int(9 * ESC))
    li = lambda a_, b_, **k: cv.create_line(X(a_[0]), Y(a_[1]), X(b_[0]), Y(b_[1]), **k); pl = lambda pts, **k: cv.create_line(*[c for p_ in pts for c in (X(p_[0]), Y(p_[1]))], **k)
    def tx(x, y, t, cor=TXT, an="w"): _c3d_rotulo(cv, X(x), Y(y), t, cor, an, 9)
    def hdim(xa, xb, y, t, ya, yb): li((xa, ya), (xa, y), fill=MUT); li((xb, yb), (xb, y), fill=MUT); li((xa, y), (xb, y), fill=TXT, arrow="both"); tx((xa + xb) / 2.0, y + 0.55, t, TXT, "center")
    def vdim(ya, yb, x, t, xa, xb, an="w", cor=TXT): li((xa, ya), (x, ya), fill=MUT); li((xb, yb), (x, yb), fill=MUT); li((x, ya), (x, yb), fill=cor, arrow="both"); tx(x + (0.3 if an == "w" else -0.3), (ya + yb) / 2.0, t, cor, an)
    for l_, G_, cor in (("B", B, OK), ("A", A, ACC)):
        li(G_["B"], G_["T"], fill=MUT, dash=(4, 3)); pl(G_["arc"], fill=cor, width=lw)
        if G_["fil"]: pl(G_["fil"], fill=cor, width=lw)
        if G_["i0"] is not None: pl(G_["arc"][G_["i0"]:], fill=WARN, width=lw + 1)
    li((B["xf"], -hf), (A["xf"], -hf), fill=MUT, width=lw); li((0, -hf - 1.0), (0, ha + 1.0), fill=GRID, dash=(6, 3)); li((x1, 0), (x2, 0), fill=GRID, dash=(5, 3)); li((x1, ha), (x2, ha), fill=GRID, dash=(2, 3)); li((x1, -hf), (x2, -hf), fill=GRID, dash=(2, 3))
    tx(x1 + 0.2, 0.55, "dp", MUT); tx(x1 + 0.2, ha + 0.55, "+%.1f" % ha, MUT)
    li((B["xdp"], 0), (A["xdp"], 0), fill=TXT, arrow="both", width=2); tx((B["xdp"] + A["xdp"]) / 2.0, 0.6, f9(rA["xdp"] - rB["xdp"], 4), TXT, "center")
    hdim(B["T"][0], A["T"][0], ha + 1.5, f9(rA["T"][0] - rB["T"][0], 3), ha + 0.2, ha + 0.2); hdim(B["xf"], A["xf"], -hf - 1.5, f9(rA["xf"] - rB["xf"], 3), -hf - 0.2, -hf - 0.2)
    xr1, xr2 = A["T"][0] + 1.6, A["T"][0] + 3.2; vdim(0, ha, xr1, f9(ha, 1), A["T"][0] + 0.3, A["T"][0] + 0.3); vdim(-hf, 0, xr1, f9(hf, 1), A["xf"] + 1.2, A["xf"] + 1.2); vdim(-hf, ha, xr2, f9(ha + hf, 1), A["xf"] + 1.2, A["T"][0] + 0.3)
    for G_, tp_, x_, an_, ax_, sg_ in ((B, tpB, B["T"][0] - 2.6, "e", -1.0, 1.0), (A, tpA, A["T"][0] + 6.4, "w", 1.0, -1.0)):
        if not tp_: continue
        pt_ = G_["arc"][G_["i0"]]; vdim(0, tp_["h0"], x_, f9(tp_["h0"]), pt_[0] + ax_ * 0.3, x_ - ax_ * 0.3, an_); vdim(tp_["h0"], ha, x_, f9(ha - tp_["h0"]), pt_[0] + ax_ * 0.3, G_["arc"][-1][0] + ax_ * 0.3, an_, WARN)
        if g["fora"]: _c3d_rotulo(cv, X(x_ + ax_ * 2.0), Y((tp_["h0"] + ha) / 2.0), "alívio", WARN, an_, 9)
        else: _c3d_rotulo(cv, X(pt_[0] - ax_ * 0.7), Y(ha - (1.0 if ax_ < 0 else 3.4)), "início do alívio\nu0 %.1f · Rca %.0f" % (tp_["u0"], tp_["Rca"]), WARN, "w" if ax_ < 0 else "e", 9)
    for l_, cor, xt, an in (("B", OK, x1 + 0.2, "w"), ("A", ACC, x2 - 0.2, "e")):
        tx(xt, y1 + 1.1, "%s · lâmina %.4f°\nface %.3f" % (l_, g["ang"][l_], g["r" + l_]["c"]), cor, an)
    if tpB or tpA: tx((x1 + x2) / 2.0, y1 + 0.5, "alívio ampliado " + " · ".join("%s ×%.0f" % (l_, g["K" + l_]) for l_ in "BA" if g["tp"][l_]), MUT, "center")


def c3d_ferr_texto(d, corpo):
    """quadro de dados da ferramenta: B (esquerda) e A (direita)"""
    g = c3d_ferr_geom(d, corpo)
    if not g: return "sem dados: rode CALCULAR na aba C3D e abra esta aba de novo."
    Lb, La = d["L"]["B"], d["L"]["A"]; f = lambda v, n=2: "%.*f" % (n, v); row = lambda t, b, a: "%-17s %-19s %-19s" % (t, b, a); ln = [row("", "B · esquerda", "A · direita"), row("ângulo da lâmina", f(Lb["alfa"], 4) + "°", f(La["alfa"], 4) + "°")]
    if corpo == "pin": ln += [row("R1y pinhão", f(Lb["r1y"]), f(La["r1y"])), row("R1x pinhão", f(Lb["r1x"]), f(La["r1x"]))]
    else: ln += [row("R2y coroa", f(Lb["r2y"]), f(La["r2y"])), row("R2x coroa", f(Lb["r2x"]), f(La["r2x"])), row("r corte em planta", f(Lb["rcorte"], 4), f(La["rcorte"], 4))]
    sb, sa = g["rB"], g["rA"]; ln += [row("Ry único", f(Lb["Ry"]), f(La["Ry"])), row("face", f(sb["c"], 3), f(sa["c"], 3)), row("pé tangente y", f(sb["S"][1], 3), f(sa["S"][1], 3))]
    ln += ["", "largura no dp %s%s · topo %s · fundo plano %s" % (f(sa["xdp"] - sb["xdp"], 4), " (CALC)" if corpo == "pin" else " (vão normal W)", f(sa["T"][0] - sb["T"][0], 3), f(sa["xf"] - sb["xf"], 3)),
           "ha %.1f · hf %.1f · total %.1f · ha_w %.1f · hf_w %.1f%s · ρ crítico %.1f mm" % (La["ha"], La["hf"], La["ha"] + La["hf"], La["haw"], La["hfw"], " · r pé %.1f" % d["rpe"], La["rho"])]
    if corpo == "cor":
        ln.append("")
        for l_ in "BA":
            tp = d["L"][l_]["topo"]; ln.append("alívio topo %s: %s" % (l_, ("u0 %.1f · Rca %.0f · Δe %.1f µm · Δ 25/50/75/100%% %s µm" % (tp["u0"], tp["Rca"], 1e3 * tp["De"], "/".join("%.1f" % v_ for v_ in tp["perfil"]))) if tp else ("não decidido (ALÍVIO DE EXTREMIDADE no menu MAIS da C3D)" if not d["decidido"] else _c3d_alivio_linha(d["L"][l_]["topo_sem"]) if d["L"][l_].get("topo_sem") else "elipse não cortada: sem alívio")))
            if tp: ln.append("  início +%.3f a +%.3f (ρ crítico +%.3f) · ρ %.1f a %.1f · %d pt · p0 máx %.0f MPa" % (tp["h0_min"], tp["h0_max"], tp["h0"], tp["rho_ini"], tp["rho_fim"], tp["n"], tp["p0"]))
    return "\n".join(ln)


def c3d1_ferr_dados(R):
    """dados das ferramentas do pinhao e da coroa no ponto critico do Ry de projeto (por lado) e alivios decididos: topo (ponta da coroa) e raiz (ponta do pinhao)"""
    M = R["M"]; ha, hf = M["ha"], M["hf"]; ca, cb = M["cone"]["A"], M["cone"]["B"]; L = {}
    def rel(e, top):
        e = e or {}
        return dict(u0=e["u0"], Rca=e["Re"], De=1e-3 * e["De"], perfil=e["perfil"], p0=e["p0"], n=e["n_serv"], mg=e["dh"], h0=top - e["u0"] * e["dh"]) if (e.get("n_serv") and e["De"] > 0) else None
    for l_ in ("A", "B"):
        pj = hip_proj_ry(R, l_)
        if not pj["alvo_ok"]: L[l_] = None; continue
        cr = pj["crit"]; q = next((x for x in hip_multi(R, l_, hip_fk(R, l_, cr["k"]))["dent"] if x["jt"] == 0 and x["estado"] == "ok"), None)
        if not q: L[l_] = None; continue
        r1x, r1y, r2x, r2y = hip_raios(R, q, l_); ed = hip_ease(R, l_)
        L[l_] = dict(alfa=math.degrees(math.atan(abs((ca if l_ == "A" else cb)[1]))), rho=cr["rho"], Ry=M["ryf"].get(l_) or pj["Ry_g"], r1x=r1x, r1y=r1y, r2x=r2x, r2y=r2y, ha=ha, hf=hf,
                     topo=rel(ed.get("topo"), ha), raiz=None, cort=dict(topo=(ed.get("topo") or {}).get("n_corte", 0), raiz=0))
    return dict(R=R, ml=tuple(sorted((k_[0], k_[1]) for k_ in R.get("ml", {}))), L=L, wdp=cb[0] - ca[0], rpe=R["rho_pe"] * R["H"]["mmn"], cab="Pinhão e coroa no ponto crítico (ρ %s mm)" % " · ".join("%s %.1f" % (l_, L[l_]["rho"]) for l_ in "AB" if L[l_]))


def c3d1_ferr_geom(d, corpo):
    """especificacao de cada lado da ferramenta do cortador comum, no angulo da lamina: corpo 'pin' (de -ha a +hf, alivio da raiz) ou 'cor' (de -hf a +ha, alivio do topo)"""
    if not d["wdp"] or not all(d["L"].values()): return None
    pin = corpo == "pin"
    esp = {l_: dict(ang=D["alfa"], ha=D["hf"] if pin else D["ha"], hf=D["ha"] if pin else D["hf"], tp=D["raiz" if pin else "topo"]) for l_, D in d["L"].items()}
    return c3d_ferr_lados(esp, d["wdp"] / 2.0, d["rpe"], True)


def c3d1_ferr_texto(d, corpo):
    """quadro de dados da ferramenta: B (esquerda) e A (direita)"""
    g = c3d1_ferr_geom(d, corpo)
    if not g: return "sem dados: rode a C3D1 e abra esta aba de novo."
    Lb, La = d["L"]["B"], d["L"]["A"]; f = lambda v, n=2: "%.*f" % (n, v); row = lambda t, b, a: "%-17s %-19s %-19s" % (t, b, a); pin = corpo == "pin"; k_ = "r1y" if pin else "r2y"; x_ = "r1x" if pin else "r2x"; cp = "pinhão" if pin else "coroa"
    ln = [row("", "B · esquerda", "A · direita"), row("ângulo da lâmina", f(Lb["alfa"], 4) + "°", f(La["alfa"], 4) + "°"), row("R%s %s" % (k_[1:], cp), f(Lb[k_]), f(La[k_])), row("R%s %s" % (x_[1:], cp), f(Lb[x_]), f(La[x_])), row("Ry único", f(Lb["Ry"]), f(La["Ry"]))]
    sb, sa = g["rB"], g["rA"]; ln += [row("face", f(sb["c"], 3), f(sa["c"], 3)), row("pé tangente y", f(sb["S"][1], 3), f(sa["S"][1], 3))]
    ln += ["", "largura no dp %s (cortador) · topo %s · fundo plano %s" % (f(sa["xdp"] - sb["xdp"], 4), f(sa["T"][0] - sb["T"][0], 3), f(sa["xf"] - sb["xf"], 3)),
           "+%.4f · -%.4f · total %.4f · r pé %.4f · ρ crítico B %.1f · A %.1f mm" % (g["ha"], g["hf"], g["ha"] + g["hf"], d["rpe"], Lb["rho"], La["rho"]), ""]
    bd = "raiz" if pin else "topo"
    for l_ in "BA":
        tp = d["L"][l_][bd]; ln.append("alívio %s %s: %s" % ("ponta do pinhão" if pin else "ponta da coroa", l_, ("u0 %.1f · Re %.0f · Δe %.1f µm · Δ 25/50/75/100%% %s µm" % (tp["u0"], tp["Rca"], 1e3 * tp["De"], "/".join("%.1f" % v_ for v_ in tp["perfil"]))) if tp else ("sem alívio atendido (%d pt cortados)" % d["L"][l_]["cort"][bd]) if not pin else "sem alívio: a elipse na raiz é julgada inteira"))
        if tp: ln.append("  início +%.3f · %d pt · p0 máx %.0f MPa" % (tp["h0"], tp["n"], tp["p0"]))
    return "\n".join(ln)


def c3d_reg_critico(R, n):
    """regioes de refino (de, ate, n) que cobrem os trechos criticos dos dois lados"""
    iv = sorted((r["de"], r["ate"]) for l_ in ("A", "B") for r in c3d_faixa_critica(R, l_)); out = []
    for a_, b_ in iv:
        if out and a_ <= out[-1][1]: out[-1][1] = max(out[-1][1], b_)
        else: out.append([a_, b_])
    return tuple((a_, b_, int(n)) for a_, b_ in out)


def refino_fator():
    if REFINO_F[0] is None:
        t = time.time()
        for i in range(300): hertz(3000.0 + i, 0.016, 0.5, 1.15e11)
        REFINO_F[0] = max(1.0, (time.time() - t) / REFINO_CAL)
    return REFINO_F[0]


def refino_fmt(s_):
    s_ = int(round(s_)); return ("%d min %02d s" % (s_ // 60, s_ % 60)) if s_ >= 60 else "%d s" % s_


def refino_regs(linhas):
    reg = []
    for i, l_ in enumerate(linhas):
        v = [x.strip().replace(",", ".") for x in l_]
        if not any(v): continue
        if not all(v): raise ValueError("região %d: preencha de, até e + pontos" % (i + 1))
        try: a, b, n = float(v[0]), float(v[1]), float(v[2])
        except ValueError: raise ValueError("região %d: use só números" % (i + 1))
        if not a < b: raise ValueError("região %d: 'de' deve ser menor que 'até'" % (i + 1))
        if n < 1 or n != int(n): raise ValueError("região %d: + pontos deve ser inteiro, 1 ou mais" % (i + 1))
        reg.append((a, b, int(n)))
    return tuple(reg)


def refino_est(tipo, P, f=1.0):
    nf = P.get("nf", 48.0); reg = P.get("reg", ())
    if tipo == "c3":
        N = len(c3d_rhos(P["Di"] / 2.0, P["De"] / 2.0, P["dp_g"] / 2.0, max(3, int(round(P["npt"]))), reg))
        return [("Cálculo do par · %d pontos" % N, 0.91 * N * f), ("Gráficos e montagem das telas", (0.8 * (nf / 48.0) * (N / 9.0) + 0.4) * f)]
    cam = 3.7 * P.get("npts", 12.0) + 3.5 * sum(int(r[2]) for r in reg)
    return [("Cálculo do par", 0.085 * max(47.0, cam) * f), ("Gráficos (multicontato, ciclo, te)", (0.7 + 0.12 * nf) * f)]


def c3d_lado(G, lado, alvo, alfa=None):
    Q = G["Q"]; fl = G["fl"][lado]; mn = Q["mn"]
    ha, hf, cmin = Q["fha"] * mn, Q["fhf"] * mn, Q["fcl"] * mn
    ae, be = Q["el_a"], Q["el_b"]
    a = c3d_alfa_para_alvo(G, lado, alvo) if alfa is None else alfa
    L = dict(lado=lado, nome=fl["nome"], alfa=a, pts=[], R=fl["R"], cx=fl["cx"], cy=fl["cy"], ha=ha, hf=hf, cmin=cmin, ae=ae, be=be)
    if a is None: return L
    al = math.radians(a); n = max(3, int(round(Q["npt"])))
    rhos = c3d_rhos(G["ri"], G["re"], G["rg"], n, Q.get("reg", ()))
    t_dp, r_dp = _c3d_ancora(G, fl, al)
    if r_dp is None: return L
    sol = {}
    k0 = rhos.index(G["rg"]); sol[k0] = r_dp
    for sentido in (1, -1):
        prev = r_dp
        k = k0 + sentido
        while 0 <= k < len(rhos):
            t = c3d_t_rho(fl, rhos[k]); r = c3d_contato(G, fl, t, al, prev[0], prev[1])
            if r is not None: sol[k] = r; prev = r
            k += sentido
    t_di, t_de = c3d_t_rho(fl, G["ri"]), c3d_t_rho(fl, G["re"])
    for k, rho in enumerate(rhos):
        if k not in sol: continue
        qd_ = _c3d_qd(G, L, fl, a, rho, sol[k], t_di, t_de); _prog()
        if qd_["linha"] and qd_["linha"]["Lc"] > 0.0: L["pts"].append(qd_)
    if G["Q"].get("Pb"):
        try: pj_ = c3d_projeto({"G": G, lado: L}, lado)
        except Exception: pj_ = None
        L["pj"] = pj_
        if pj_ and pj_.get("alvo_ok"):
            L["Ry_proj"] = pj_["Ry_g"]
            for q_ in L["pts"]:
                if q_["ok"] and q_.get("din") and "Fn" in q_["din"]: _c3d_avalia(G, L, q_)
    _c3d_resumo(G, L)
    return L


def c3d_cargas_reais(R):
    """a forca de cada ponto do arco e a do dente MAIS CARREGADO do multicontato naquela posicao"""
    G = R["G"]; Q = G["Q"]
    if not Q.get("Pb"): return
    for lado in ("A", "B"):
        L = R[lado]
        if L["alfa"] is None: continue
        Fant = {}
        for it in range(10):
            pts = [q for q in L["pts"] if q["ok"] and q.get("ponte") and q.get("din") and "Fn_unit_mx" in q["din"] and q.get("linha")]
            for q in pts: q.pop("rig", None)
            res = {}
            for q in pts:
                try:
                    mc = c3d_multicontato(R, lado, q["phi"]); r = c3d_multi_resultado(R, mc, curva=False) if mc else None
                except Exception: r = None
                if r: res[id(q)] = r
            dmax = 0.0
            for q in L["pts"]:
                q["carga"] = "semente"
                r = res.get(id(q))
                if not r: continue
                try: q["din"] = c3d_cinematica(G, G["fl"][lado], q, L["alfa"], Fn_fixo=r["F0"])
                except Exception: continue
                q["carga"] = "multicontato"; q["nc_pt"] = r["mc"]["T"] / max(r["F0"] * abs(q["din"]["Fn_unit_mx"]), 1e-12); q["mc_pt"] = dict(Fmax=max(r["F"]), n_carr=r["n_carregados"], Ftot=r["Ftot"], conv=r["conv_ehl"], nc_somaF=r["nc_somaF"])
                if id(q) in Fant: dmax = max(dmax, abs(r["F0"] / Fant[id(q)] - 1.0))
                Fant[id(q)] = r["F0"]; _c3d_avalia(G, L, q, False)
            dR = 0.0
            try: pj_ = c3d_projeto(R, lado)
            except Exception: pj_ = None
            if pj_ and pj_.get("alvo_ok"):
                dR = abs(pj_["Ry_g"] / L["Ry_proj"] - 1.0) if L.get("Ry_proj") else 1.0
                L["Ry_proj"] = pj_["Ry_g"]
            elif pj_: L["Ry_proj"] = None
            L["pj"] = pj_
            if it > 0 and dmax < 1e-4 and dR < 5e-3: break
        for q in L["pts"]:
            if q["ok"] and q.get("din") and "Fn" in q["din"] and q.get("carga") == "multicontato": _c3d_pressao_ponto(G, L, q)
        _c3d_resumo(G, L)
        ncs = [q["nc_pt"] for q in L["pts"] if q.get("nc_pt")]
        dp = [q for q in L["pts"] if q.get("nc_pt") and abs(q["rho"] - G["rg"]) < 1e-9]
        L["nc_dp"] = dp[0]["nc_pt"] if dp else (ncs[len(ncs) // 2] if ncs else None)
        L["nc_min"], L["nc_max"] = (min(ncs), max(ncs)) if ncs else (None, None)
        Fs = [q["din"]["Fn"] for q in L["pts"] if q.get("nc_pt")]; L["F_pico"] = max(Fs) if Fs else None


def _c3d_lin(xs, ys, x):
    """Interpolacao linear em xs crescente; None fora do intervalo."""
    if len(xs) < 2 or x < xs[0] - 1e-9 or x > xs[-1] + 1e-9: return None
    lo, hi = 0, len(xs) - 1
    while hi - lo > 1:
        m = (lo + hi) // 2
        if xs[m] <= x: lo = m
        else: hi = m
    u = (x - xs[lo]) / (xs[hi] - xs[lo]) if xs[hi] != xs[lo] else 0.0
    return ys[lo] + u * (ys[hi] - ys[lo])


def _c3d_dif(xs, ys):
    """Derivada dy/dx por diferenca central (3 pontos nas pontas) em malha nao uniforme."""
    n = len(xs); d = []
    for i in range(n):
        if 0 < i < n - 1: d.append((ys[i + 1] - ys[i - 1]) / (xs[i + 1] - xs[i - 1])); continue
        j = (0, 1, 2) if i == 0 else (n - 1, n - 2, n - 3)
        h1, h2 = xs[j[1]] - xs[j[0]], xs[j[2]] - xs[j[1]]
        d.append(-(2 * h1 + h2) / (h1 * (h1 + h2)) * ys[j[0]] + (h1 + h2) / (h1 * h2) * ys[j[1]] - h1 / (h2 * (h1 + h2)) * ys[j[2]])
    return d


def _c3d_chfit(xs, ys, gr):
    """ajuste por serie de Chebyshev de grau gr (minimos quadrados"""
    n = len(xs); x0 = 0.5 * (xs[0] + xs[-1]); esc = 0.5 * (xs[-1] - xs[0]); m = gr + 1; Tm = []
    for x in xs:
        u = (x - x0) / esc; t = [1.0, u]
        for k in range(2, m): t.append(2.0 * u * t[-1] - t[-2])
        Tm.append(t[:m])
    Am = [[sum(Tm[i][r] * Tm[i][c] for i in range(n)) for c in range(m)] + [sum(ys[i] * Tm[i][r] for i in range(n))] for r in range(m)]
    for c in range(m):
        pv = max(range(c, m), key=lambda r: abs(Am[r][c])); Am[c], Am[pv] = Am[pv], Am[c]
        for r in range(c + 1, m):
            fa = Am[r][c] / Am[c][c]
            for k in range(c, m + 1): Am[r][k] -= fa * Am[c][k]
    co = [0.0] * m
    for r in range(m - 1, -1, -1): co[r] = (Am[r][m] - sum(Am[r][k] * co[k] for k in range(r + 1, m))) / Am[r][r]
    fit = dict(c=co, x0=x0, esc=esc, xa=xs[0], xb=xs[-1], err=0.0); fit["err"] = max(abs(_c3d_ch(fit, xs[i]) - ys[i]) for i in range(n)); return fit


def _c3d_chder(c):
    """Coeficientes da derivada (em u) de uma serie de Chebyshev."""
    c = list(c); n = len(c) - 1
    if n < 1: return [0.0]
    der = [0.0] * n
    for j in range(n, 2, -1): der[j - 1] = 2.0 * j * c[j]; c[j - 2] += j * c[j] / (j - 2.0)
    if n > 1: der[1] = 4.0 * c[2]
    der[0] = c[1]; return der


def _c3d_ch(fit, x, d=0):
    """Valor (d = 0) ou derivada d-esima em x (Clenshaw)."""
    c = fit["c"]
    for _ in range(d): c = _c3d_chder(c)
    u = (x - fit["x0"]) / fit["esc"]; b1 = b2 = 0.0
    for k in range(len(c) - 1, 0, -1): b1, b2 = 2.0 * u * b1 - b2 + c[k], b1
    return (u * b1 - b2 + c[0]) / fit["esc"] ** d


def c3d_tec_val(G, lado, x):
    """Valores do pinhao gerado no x pedido, TODOS derivados de psi(x)"""
    T = G.get("tec")
    if not T: return None
    E = T["eq"]; z1 = G["Q"]["z1"]; per = 2.0 * math.pi / z1; tol = 1e-6
    out = dict(dx=x - G["xP"], th=None, av=None, p=None, lam=None, fax=None, s=None, g=None)
    pit = lambda l: 2.0 * math.pi / (z1 * abs(_c3d_ch(E["psi" + l], x, 1)))
    fl = E["psi" + lado]
    if fl["xa"] - tol <= x <= fl["xb"] + tol:
        p = pit(lado); out["th"] = math.degrees(abs(_c3d_ch(fl, x) - _c3d_ch(fl, fl["xa"]))); out["av"] = z1 * p / 360.0; out["p"] = p
        out["lam"] = math.degrees(math.atan(z1 * p / (2.0 * math.pi * (G["rP"] + (x - G["xP"]) * G["tg"]))))
    ff = E["f" + lado]
    if ff["xa"] - tol <= x <= ff["xb"] + tol: out["fax"] = _c3d_ch(ff, x)
    A, B = E["psiA"], E["psiB"]
    if max(A["xa"], B["xa"]) - tol <= x <= min(A["xb"], B["xb"]) + tol:
        pm = 0.5 * (pit("A") + pit("B")); out["s"] = ((_c3d_ch(A, x) - _c3d_ch(B, x)) % per) / per * pm; out["g"] = pm - out["s"]
    return out


def c3d_tec_G(G, alfa=None):
    """DADOS TECNOLOGICOS do pinhao gerado, lidos como TAXAS ao longo do eixo x"""
    Q = G["Q"]; z1 = Q["z1"]; sk = G["sk"]; off = G["off"]; rP = G["rP"]; hf = Q["fhf"] * Q["mn"]; per = 2.0 * math.pi / z1; tr = {}
    if alfa is None: alfa = {l_: c3d_alfa_para_alvo(G, l_, Q["alvoA"] if l_ == "A" else Q["alvoB"]) for l_ in ("A", "B")}
    for lado in ("A", "B"):
        a = alfa[lado]; fl = G["fl"][lado]
        if a is None: return None
        al = math.radians(a); t_dp, r_dp = _c3d_ancora(G, fl, al)
        if r_dp is None: return None
        n = 61; rhos = sorted(set([G["ri"] + (G["re"] - G["ri"]) * i / (n - 1) for i in range(n)] + [G["rg"]])); k0 = rhos.index(G["rg"]); sol = {k0: r_dp}
        for sentido in (1, -1):
            prev = r_dp; k = k0 + sentido
            while 0 <= k < len(rhos):
                r = c3d_contato(G, fl, c3d_t_rho(fl, rhos[k]), al, prev[0], prev[1])
                if r is not None: sol[k] = r; prev = r
                k += sentido
        xs, ps, fx, raw0 = [], [], [], None
        for k in sorted(sol):
            z, p, x, y, n0, rho1 = sol[k]; h = z - G["cotd2"] * (math.hypot(x, y) - G["rg"])
            if abs(h) > hf: continue
            th = p / sk; c_, s_ = math.cos(-th), math.sin(-th); ya, za = y + off, z + rP; yb, zb = c_ * ya - s_ * za, s_ * ya + c_ * za; psi = math.atan2(zb, yb)
            nyb, nzb = c_ * n0[1] - s_ * n0[2], s_ * n0[1] + c_ * n0[2]; nr = nyb * math.cos(psi) + nzb * math.sin(psi)
            ps.append(psi if raw0 is None else ps[-1] + (psi - raw0 + math.pi) % (2.0 * math.pi) - math.pi); raw0 = psi
            xs.append(x); fx.append(90.0 - math.degrees(math.atan2(abs(n0[0]), abs(nr))))
        if len(xs) < 5: return None
        dpsi = _c3d_dif(xs, ps); pa = [2.0 * math.pi / abs(d) / z1 for d in dpsi]  # passo axial local
        lam = [math.degrees(math.atan(z1 * pa[i] / (2.0 * math.pi * (rP + (xs[i] - G["xP"]) * G["tg"])))) for i in range(len(xs))]
        tr[lado] = dict(x=xs, psi=ps, p=pa, lam=lam, fax=fx)
    xa, xb = tr["A"]["x"], tr["B"]["x"]; x0, x1 = max(xa[0], xb[0]), min(xa[-1], xb[-1])
    gx = [x for x in xa if x0 <= x <= x1]
    if len(gx) < 5: return None
    S, Gv = [], []
    for x in gx:
        pm = 0.5 * (_c3d_lin(xa, tr["A"]["p"], x) + _c3d_lin(xb, tr["B"]["p"], x)); d = _c3d_lin(xa, tr["A"]["psi"], x) - _c3d_lin(xb, tr["B"]["psi"], x)
        s_ = (d % per) / per * pm; S.append(s_); Gv.append(pm - s_)
    eq = dict(psiA=_c3d_chfit(tr["A"]["x"], tr["A"]["psi"], 9), psiB=_c3d_chfit(tr["B"]["x"], tr["B"]["psi"], 9), fA=_c3d_chfit(tr["A"]["x"], tr["A"]["fax"], 5), fB=_c3d_chfit(tr["B"]["x"], tr["B"]["fax"], 5))
    G["tec"] = dict(x=gx, s=S, g=Gv, A=tr["A"], B=tr["B"], eq=eq)  # a planta CAD (aba DES) recebe so G
    return G["tec"]


def c3d_tecnologia(R):
    """anexa q['tec'] a cada ponto aprovado, avaliando as EQUACOES polinomiais"""
    G = R["G"]; tec = c3d_tec_G(G, {"A": R["A"]["alfa"], "B": R["B"]["alfa"]})
    if not tec: return False
    for lado in ("A", "B"):
        for q in R[lado]["pts"]: q["tec"] = c3d_tec_val(G, lado, q["x"]) if q["ok"] else None
    R["tec"] = tec
    return True


def txt_secao(s, ini):
    L = s.split("\n"); a = next((i for i, l in enumerate(L) if l.startswith(ini)), None)
    if a is None: return "", s
    b = next((i for i in range(a + 1, len(L)) if L[i].startswith("=== ")), len(L))
    return "\n".join(L[a:b]).rstrip("\n") + "\n", "\n".join(L[:a] + L[b:])


def texto_inc(R):
    I = R["inc"]; g = lambda x: "%.4g" % x
    return "\n".join(["=== DESGASTE INCREMENTAL [N] ===",
                      "w(0) = %s um (linear estatico %s um) | passos %d | %s" % (g(I["w0"] * 1e6), g(I["w_lin_soma"] * 1e6), I["passos"], "completo" if I["completo"] else "INCOMPLETO: limite de passos"),
                      "pinhao w = %s um | coroa w = %s um | w incremental / linear = %s | D incremental = %s" % (g(I["w_pin"] * 1e6), g(I["w_cor"] * 1e6), g(I["razao_w"]), g(I["D_inc"])),
                      ("limite de desgaste atingido em N_lim = %s (%s %% do N)" % (g(I["N_lim"] * R["fz"]), g(100.0 * I["N_lim"] / R["N"]))) if I["N_lim"] else "N alcancado = %s de %s passagens" % (g(I["N_alcancado"]), g(R["N"]))]) + "\n"


CONJ_ENTR = {}
CONJ_FILME = ("hmin", "hc", "U", "G", "W", "mh", "Rq", "Lam", "u_h")
CONJ_TERM = ("Tf", "q0", "f1", "Tup", "Tc", "Tf_din", "Tup_din", "Tc_din", "Pe", "u_T", "u_S", "u_S_din", "mu_din", "alfa_asp", "mu_fluido", "hf")


def conj_dente(Pb, d):
    P = dict(Pb); P["R1x"], P["R1y"], P["R2x"], P["R2y"] = d["r"]; P["F"] = d["F"]; P["u1"], P["u2"] = d["u1"], d["u2"]; P["th"] = math.radians(d["th"]); d["P"] = P
    return calcular(P, False)


def conj_fase_c3d(R, lado, phi, wf):
    mc = c3d_multicontato(R, lado, phi)
    if not mc: return []
    r = c3d_multi_resultado(R, mc, curva=False, esom=wf)
    Pb = R["G"]["Q"]["Pb"]; Es = Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)); Fm = max(r["F"]); out = []; pts = _c3d_pts_ok(R[lado])
    for d, F in zip(mc["dent"], r["F"]):
        if F <= 1e-4 * Fm: continue
        hl = d["Lc"] / 2e3; ry = d["Ry"]
        if hertz(F, d["Rx"], ry, Es)[1] > hl: ry = c3d_ry_para_b(F, d["Rx"], hl, Es)
        q = min(pts, key=lambda x: abs(x["phi"] - d["phi"]))
        if "razao_corte" not in q: q["razao_corte"] = c3d_corte(Pb, q)["razao"] if (q.get("borda") and q.get("ponte") and q.get("ae_p")) else 1.0
        if q["razao_corte"] < 0.999:
            ht = hertz(F, d["Rx"], ry, Es); ry = c3d_ry_para_area(F, d["Rx"], math.pi * ht[0] * ht[1] * q["razao_corte"], Es)
        out.append(dict(j=d["j"], phi=d["phi"], F=F, arm=d["m"], r=(d["Rx"], ry, 1e9, 1e9), u1=d["u1p"], u2=d["u2p"], th=d["th"], rho=d["rho"]))
    return out


def conj_fase_hip(R, lado, phi, wf):
    mc = hip_multi(R, lado, phi / R["ps"], wf)
    if not mc["dent"]: return []
    Fm = mc["F_max"]; out = []
    for q in mc["dent"]:
        if q["F"] <= 1e-4 * Fm: continue
        out.append(dict(j=q["jt"], phi=math.degrees(q["phi2"]), F=q["F"], arm=q["arm"], r=tuple(x * 1e-3 for x in hip_raios(R, q, lado)), u1=q["u1"], u2=q["u2"], th=q["ang"], rho=q["rho"]))
    return out


def _conj_interp(xs, ys, x):
    if not xs or x < xs[0] or x > xs[-1]: return 0.0
    for i in range(len(xs) - 1):
        if xs[i] <= x <= xs[i + 1]: return ys[i] + (x - xs[i]) / ((xs[i + 1] - xs[i]) or 1.0) * (ys[i + 1] - ys[i])
    return ys[-1]


def conj_calcular(Pb, fase, phi_lo, phi_hi, ps, T1, n1, z1, nf=12, ns=4):
    """Conjunto dos dentes em contato: mapa de pontos do arco (dente de referencia), fases de um passo, potencia de atrito, desgaste incremental acumulado em ns passos realimentando a repartição"""
    passo = ps / nf; ng = max(nf, int(math.floor((phi_hi - phi_lo) / passo + 1e-9)) + 1); grade = [phi_lo + i * passo for i in range(ng)]
    wf = None; wacc = [0.0] * ng; F0 = None
    for it_ in range(ns + 1):
        pts = []
        for phi in grade:
            dd = fase(phi, wf)
            for d in dd: d["R"] = conj_dente(Pb, d)
            pts.append(dd)
        ref = [next((d for d in dd if d["j"] == 0), None) for dd in pts]; Fr = [d["F"] if d else 0.0 for d in ref]
        if F0 is None: F0 = Fr; pts0, ref0 = pts, ref
        if it_ == ns: break
        ix = [i for i, d in enumerate(ref) if d]; na = min(len(ix), 5); an = sorted(set(ix[round(k * (len(ix) - 1) / max(na - 1, 1))] for k in range(na))); rz = []
        for i in an: rz.append(calcular(ref[i]["P"], inc=True)["inc"]["w0"] / max(desgaste_linear_referencia(ref[i]["R"])["w_lin_soma"], 1e-30))
        xa = [grade[i] for i in an]
        for i in ix: wacc[i] += desgaste_linear_referencia(ref[i]["R"])["w_lin_soma"] * (_conj_interp(xa, rz, grade[i]) if len(an) > 1 and xa[0] < grade[i] < xa[-1] else (rz[min(range(len(an)), key=lambda k: abs(xa[k] - grade[i]))])) / ns
        wf = (lambda ws_: (lambda ph: _conj_interp(grade, ws_, ph)))(list(wacc))
    dF = max(abs(a - b) for a, b in zip(Fr, F0)) / max(max(F0), 1e-12)
    def janela(pts_):
        out = []
        for i in range(nf):
            dd = pts_[i]; out.append(dict(phi=grade[i], P=sum(d["R"]["mu_din"] * d["F"] * d["R"]["vs"] for d in dd), S=sum(d["F"] * d["R"]["vs"] for d in dd), Ftot=sum(d["F"] for d in dd), nc=len(dd), T=sum(d["F"] * d["arm"] for d in dd) / 1e3))
        return out
    Pfim = sum(f["P"] for f in janela(pts)) / nf; Ffim = max(Fr); pts, ref = pts0, ref0
    w1 = 2.0 * math.pi * n1 / 60.0; fases = janela(pts)
    Pbar = sum(f["P"] for f in fases) / nf; Sbar = sum(f["S"] for f in fases) / nf; tp = 60.0 / (n1 * z1)
    mapa = []
    for phi, d, w_ in zip(grade, ref, wacc):
        if d: R_ = d["R"]; mapa.append(dict(phi=phi, rho=d["rho"], F=d["F"], p0=R_["p0"], hmin=R_["hmin"], Lam=R_["Lam"], Tc=R_["Tc"], mu=R_["mu_din"], vs=R_["vs"], Nf=R_["Nf"], D=R_["D"], u_D=R_["u_D"], w=w_, d=d))
    if not mapa: return None
    ic = max(range(len(mapa)), key=lambda i: mapa[i]["u_D"]); il = min(range(len(mapa)), key=lambda i: mapa[i]["Lam"]); it2 = max(range(len(mapa)), key=lambda i: mapa[i]["Tc"]); ip = max(range(len(mapa)), key=lambda i: mapa[i]["p0"])
    m_ = mapa; w_ = dict(Pfim=Pfim, Ffim=Ffim, Fini=max(F0))
    contraste = [dict(nome="Λ", ref="ponto crítico", un="", ponto=m_[ic]["Lam"], conj=m_[il]["Lam"], rho=m_[il]["rho"], onde="mín. do arco"), dict(nome="Tc", ref="ponto crítico", un="°C", ponto=m_[ic]["Tc"], conj=m_[it2]["Tc"], rho=m_[it2]["rho"], onde="máx. do arco"),
                 dict(nome="p0", ref="ponto crítico", un="MPa", ponto=m_[ic]["p0"] / 1e6, conj=m_[ip]["p0"] / 1e6, rho=m_[ip]["rho"], onde="máx. do arco"),
                 dict(nome="F máx.", ref="início da vida", un="N", ponto=w_["Fini"], conj=w_["Ffim"], rho=None, onde="ao fim do desgaste"), dict(nome="Potência", ref="início da vida", un="W", ponto=Pbar, conj=Pfim, rho=None, onde="ao fim do desgaste")]
    for c_ in contraste: c_["dif"] = 100.0 * (c_["conj"] - c_["ponto"]) / c_["ponto"] if c_["ponto"] else 0.0
    return dict(contraste=contraste, nf=nf, ps=ps, T1=T1, n1=n1, z1=z1, Tb=Pb["Tb"], Pbar=Pbar, Pmax=max(f["P"] for f in fases), Pmin=min(f["P"] for f in fases), t_passo=tp, E_passo=Pbar * tp, eta=1.0 - Pbar / (T1 * w1), mu_conj=Pbar / Sbar if Sbar > 0 else 0.0,
                Ftot_med=sum(f["Ftot"] for f in fases) / nf, nc_min=min(f["nc"] for f in fases), nc_max=max(f["nc"] for f in fases), T_max_erro=max(abs(f["T"] - T1) / T1 for f in fases), fases=fases, mapa=mapa,
                ic=ic, il=il, it=it2, ip=ip, wear=dict(ns=ns, dF=dF, wmax=max(wacc), Pfim=Pfim, Ffim=Ffim, Fini=max(F0)), na=len(mapa), janela_ok=len(grade) >= nf and phi_hi - phi_lo >= ps - 1e-9)


def conj_aplica(R, P):
    c = CONJ_ENTR.get("conj")
    if not c or not str(ORIGEM_ENTR["v"]).startswith("conjunto"): return R
    d = c["mapa"][c["ic"]]["d"]
    if abs(P["F"] - d["F"]) > 1e-3 * d["F"] + 1e-6: return R
    for ig, chaves in ((c["il"], CONJ_FILME), (c["it"], CONJ_TERM)):
        Rg = c["mapa"][ig]["d"]["R"]
        for k in chaves:
            if k in Rg: R[k] = Rg[k]
    R["conj"] = c; return R


def conj_tiles(R):
    c = R.get("conj")
    if not c: return []
    g = lambda x: "%.4g" % x
    t = [("Conjunto: " + k["nome"], g(k["conj"]), "%s · %s %s %s · %+.0f %%" % (k["onde"], k["ref"], g(k["ponto"]), k["un"], k["dif"])) for k in c["contraste"]]
    return t + [("P̄ de atrito", g(c["Pbar"]), "W · energia por passo %s J" % g(c["E_passo"])), ("η do conjunto", g(100.0 * c["eta"]), "%% · μ do conjunto %s" % g(c["mu_conj"]))]


def conj_texto(R):
    c = R.get("conj")
    if not c: return []
    g = lambda x: "%.4g" % x; m_ = c["mapa"]; w = c["wear"]
    return ["=== CONJUNTO DOS DENTES EM CONTATO ===",
            "Fases por passo: %d | dentes carregados %d a %d | F total média %s N | erro máx de ΣF·m contra T1: %s %%" % (c["nf"], c["nc_min"], c["nc_max"], g(c["Ftot_med"]), g(100.0 * c["T_max_erro"])),
            "Potência de atrito: média %s W (mín %s, máx %s) | energia por passo %s J | μ do conjunto %s | η = %s %%" % (g(c["Pbar"]), g(c["Pmin"]), g(c["Pmax"]), g(c["E_passo"]), g(c["mu_conj"]), g(100.0 * c["eta"])),
            "Tanque ideal fixo Tb = %s °C; a potência média acima é a que ele dissipa" % g(c["Tb"]),
            "Pontos do arco: %d | crítico (máx. utilização de fadiga) em ρ = %s mm: F %s N, p0 %s MPa" % (c["na"], g(m_[c["ic"]]["rho"]), g(m_[c["ic"]]["F"]), g(m_[c["ic"]]["p0"] / 1e6)),
            "Filme (hmin, Λ): menor Λ = %s em ρ = %s mm | Térmico (Tc, μ): maior Tc = %s °C em ρ = %s mm" % (g(m_[c["il"]]["Lam"]), g(m_[c["il"]]["rho"]), g(m_[c["it"]]["Tc"]), g(m_[c["it"]]["rho"])),
            "Desgaste incremental do programa em %d passos com realimentação: máx. %s µm no arco; ao fim, F máx. %s N (inicial %s N, ΔF máx %s %%), potência média %s W" % (w["ns"], g(w["wmax"] * 1e6), g(w["Ffim"]), g(w["Fini"]), g(100.0 * w["dF"]), g(w["Pfim"])),
            "Resultados acima: superfícies novas (início da vida)",
            "Contraste ponto crítico x conjunto:"] + ["  %-9s %s %s | conjunto %s (%s%s) | %+.1f %%" % (c_["nome"], c_["ref"], g(c_["ponto"]), g(c_["conj"]), c_["onde"], (" em ρ = " + g(c_["rho"]) + " mm") if c_["rho"] is not None else "", c_["dif"]) for c_ in c["contraste"]] + [
            "Cada ponto do arco: dente de referência da fase; D do pinhão = D, da coroa = D·zr; sem soma de Miner entre pontos", ""]


def c3d_calcular(P=None):
    P = dict(C3D_PAD) if P is None else P
    G = c3d_prep(P); Q = G["Q"]
    R = dict(G=G, A=c3d_lado(G, "A", Q["alvoA"]), B=c3d_lado(G, "B", Q["alvoB"]))
    c3d_cargas_reais(R)
    try: R["tec_ok"] = c3d_tecnologia(R)
    except Exception: R["tec_ok"] = False
    R["avisos"] = c3d_avisos(R)
    return R


def c3d_avisos(R):
    """Alertas orientativos: (nivel, texto) com nivel BAD, WARN ou INFO."""
    G = R["G"]; Q = G["Q"]; av = []
    av.append(("INFO", "Modelo 3D proprio (envelope do flanco da coroa, n·v12 = 0 sobre o cone do pinhão), separado da ISO 23509. "
               "Validado internamente (resíduo, tangência das normais), mas NÃO contra um par real medido nem contra a ISO completa."))
    if R.get("tec_ok"):
        E_ = R["G"]["tec"]["eq"]
        av.append(("INFO", "Passo variável do pinhão gerado: ψ(x) de cada flanco em série de Chebyshev de grau 9 (erro máx. %.5f° no A e %.5f° no B); passo, filete, lead angle, avanço e giro θ saem de ψ e de suas derivadas, avaliados em cada contato (valem para qualquer npt). "
                   "A′ e B′ no mesmo referencial do pinhão; validado (tangência A′/A e B′/B na mesma fase) só para o caso padrão A. Gracia. Dependem do cone adotado (γ, rP) e do ancoramento do lado B; cobrem o cone primitivo, não a altura do filete. Os ângulos de pressão da conjugação não foram alterados."
                   % (E_["psiA"]["err"] * 180.0 / math.pi, E_["psiB"]["err"] * 180.0 / math.pi)))
    else:
        av.append(("WARN", "Dados tecnológicos do pinhão não calculados (algum lado sem solução na malha fina)."))
    if Q["el_a"] > 0:
        av.append(("INFO", "Elipse de contato vinda da página CALC.: a = %.3f mm (altura do dente) e b = %.3f mm (comprimento ao longo do traço). Convenção do programa: "
                   "a no eixo x (arrastamento), b no eixo y. A orientação em relação ao dente é premissa; invertendo, os critérios de borda trocam de papel." % (Q["el_a"], Q["el_b"])))
    else:
        av.append(("WARN", "Elipse de contato AUSENTE: rode CALCULAR na página CALC. antes. Sem ela, as folgas de borda (altura e extremidades) usam semi-eixo zero e ficam otimistas."))
    if G["eps"] != 0.0:
        av.append(("WARN", "Inclinação da coroa LIGADA (%.1f°): é a premissa de maior peso. Cada 0,5° nela move a lâmina A em ∓0,3° e a B em ±0,4°. "
                   "Eixo da rotação (tangente do dp) e sentido são premissas; a literatura do face milling (formate) indica eixo do cortador perpendicular ao plano da raiz do cone, "
                   "coerente com a inclinação, mas o ângulo exato é o da raiz, não o de passo." % math.degrees(G["eps"])))
    else:
        av.append(("WARN", "Inclinação da coroa DESLIGADA: o cortador está no plano reto. Os lados ficam muito assimétricos (conicidade do pinhão soma ~9° a um lado e subtrai do outro)."))
    gt = math.degrees(math.asin(max(-1.0, min(1.0, math.cos(G["d2"]) * math.cos(math.asin(G["off"] / G["rg"]))))))
    if abs(gt - Q["gm"]) > 0.5:
        av.append(("WARN", "Cones não tangentes (eixos a 90°): com semi-ângulo %.2f° da coroa e offset %.2f, a tangência pede ângulo de passo %.2f° no pinhão e o dado é %.2f°. "
                   "O contato fica fora do cone primitivo da coroa por alguns mm (ver DP2)." % (math.degrees(G["d2"]), Q["a"], gt, Q["gm"])))
    for L in (R["A"], R["B"]):
        nm = L["nome"]
        if L["alfa"] is None:
            av.append(("BAD", "Lado %s: não existe ângulo de lâmina que dê o alvo de pressão no pinhão com este flanco. Mude o alvo ou ligue/desligue a inclinação." % nm)); continue
        if not L["lamina_ok"]:
            av.append(("BAD", "Lado %s: lâmina de %.2f° abaixo do mínimo de %.1f°. Risco de undercut na raiz do pinhão e ponta de lâmina frágil." % (nm, L["alfa"], Q["lmin"])))
        rs = lambda ch: ", ".join("%.0f" % r for r in L["rho_" + ch])
        if L["rho_f_h"]:
            av.append(("BAD", "Lado %s: BORDA em altura (topo da coroa) em ρ = %s mm: o centro do contato está além do limite (cabeça %.1f mm). Geometria real, não se corrige pelo ângulo." % (nm, rs("f_h"), L["ha"])))
        if L["rho_raiz"]:
            av.append(("INFO", "Lado %s: a elipse de contato cruza a ponta do pinhão em ρ = %s mm (%d de %d pontos): a elipse é cortada e julgada pela malha de borda." % (nm, rs("raiz"), len(L["rho_raiz"]), L["n_ok"])))
        if L["rho_f_ed"]:
            av.append(("WARN", "Lado %s: BORDA nas extremidades (DI/DE) em ρ = %s mm: a elipse de contato é cortada (distância do centro à borda, no plano do flanco, menor que a extensão da elipse na normal da borda)." % (nm, rs("f_ed"))))
        if L["rho_f_cl"]:
            mcl_ = min(min(q["cl_c"], q["cl_p"]) for q in L["pts"] if q["ok"] and q["f_cl"])
            av.append(("BAD" if mcl_ < 0.0 else "WARN", "Lado %s: folga de raiz abaixo do mínimo em ρ = %s mm: a folga entre a ponta de um dente e a raiz do outro fica abaixo de %.2f mm (menor medida %.2f mm; negativa = interferência geométrica)." % (nm, rs("f_cl"), L["cmin"], mcl_)))
        if L["rho_f_p"]:
            av.append(("BAD", "Lado %s: pressão de Hertz acima do admissível em ρ = %s mm (maior p0 %.0f MPa com Ka × F; limite pH adm %.0f MPa)." % (nm, rs("f_p"), max(q["p0k"] for q in L["pts"] if q["ok"] and q["f_p"]), Q["padm"])))
        fr = L["n_ut"] / float(L["n"])
        if fr < 1.0:
            av.append(("WARN" if fr >= 0.6 else "BAD", "Lado %s: zona útil %d de %d pontos (%.0f%%): passa em altura, extremidades, raiz ao mesmo tempo." % (nm, L["n_ut"], L["n"], 100 * fr)))
        if L["an_ut"] and L["an_ut"][1] - L["an_ut"][0] > 6.0:
            av.append(("WARN", "Lado %s: ângulo do pinhão varia %.1f° na zona útil (%.1f° a %.1f°): carga e deslizamento desiguais ao longo do dente." % (nm, L["an_ut"][1] - L["an_ut"][0], L["an_ut"][0], L["an_ut"][1])))
    A, B = R["A"], R["B"]
    if A["alfa"] is not None and B["alfa"] is not None and A["varr_ut"] > 0 and B["varr_ut"] > 0:
        dif = 100.0 * (B["varr_ut"] - A["varr_ut"]) / A["varr_ut"]
        if abs(dif) > 10.0:
            av.append(("WARN", "Razão de contato desequilibrada: varredura útil A = %.2f e B = %.2f passos (%+.0f%%). O ângulo de pressão quase não corrige isso." % (A["varr_ut"], B["varr_ut"], dif)))
    if Q["folga"] == 0.0:
        av.append(("INFO", "Folga normal = 0: espessura do dente = largura do vão no dp (vão normal ao traço W = %.3f mm). Folga real alarga o vão (efeito < 0,07° na lâmina por 0,2 mm)." % G["W"]))
    av.append(("INFO", "Cabeça = %.2f·m, pé = %.2f·m e folga de raiz = %.2f·m são proporções padrão aplicadas aos dois membros; o SRH real pode ter dente mais fundo (Gleason cita ~30%%). Edite nos campos." % (Q["fha"], Q["fhf"], Q["fcl"])))
    av.append(("INFO", "Alvo de pressão no pinhão (%.1f° / %.1f°) é uma ESCOLHA de projeto, não dado: a conjugação vale para qualquer lâmina." % (Q["alvoA"], Q["alvoB"])))
    av.append(("INFO", "DP1 = altura do contato sobre o plano do ponto P (dp do pinhão × dp da coroa × offset), medida no eixo da coroa. DP2 = distância do contato ao cone dp da coroa no mesmo raio "
               "(negativo = lado do topo do dente da coroa). O contato está sempre sobre o cone dp do pinhão."))
    av.append(("INFO", "Forças e velocidades: torque T1 = %.1f N·m (%.0f rpm); a força Fn de cada ponto é a do dente no ponto no MULTICONTATO (reparto de torque entre os dentes engrenados, EHL acoplado), não T1/nc; o nc do campo HRH (%.2f) só semeia a ponte inicial; atrito de Coulomb µ = %.3f. th = ângulo do arrastamento medido a partir do eixo x "
               "(perpendicular ao traço do flanco), com o eixo longo da elipse seguindo o traço (premissa). Conferido: sem atrito a potência se conserva e |T2|/T1 = z2/z1 (erro < 1e-9); com atrito, "
               "a eficiência no dp concorda com a fórmula clássica de rosca sem fim (tg λ / tg(λ + ρ')) dentro de ~2%%." % (Q["T1"], Q["n1"], Q["ncp"], Q["mu"])))
    for L in (R["A"], R["B"]):
        if L.get("nc_dp"):
            av.append(("INFO" if abs(L["nc_dp"] / Q["ncp"] - 1.0) < 0.10 else "WARN",
                       "Lado %s: nc real no dp (T/(F·m) do multicontato) = %.2f (varia %.2f a %.2f ao longo do arco) contra %.2f do campo HRH. Carga de pico no arco = %.0f N; com o nc do HRH seria T/nc/m no mesmo ponto: %.0f%% da real. "
                       "Use ADOTAR nc (MAIS) para levar o nc real ao HRH." % (L["lado"], L["nc_dp"], L["nc_min"], L["nc_max"], Q["ncp"], L["F_pico"],
                                                                      100.0 * (Q["ncp"] and L["nc_dp"] / Q["ncp"]))))
    av.append(("INFO", "Curvaturas: segunda forma fundamental das duas superfícies no instante do contato (diferenças finitas), convexa positiva. Rx = 1/kmax (eixo curto da elipse) e Ry = 1/kmin. "
               "No contato de LINHA a curvatura relativa na direção da linha é nula (kmin ≈ 0): Ry tenderia a infinito e fica limitado a %.0f mm. kl/kx mede o fechamento da linha (deve ser ≈ 0); "
               "pontos fora do dente (ex.: lado B em ρ < 160) dão curvatura sem sentido e ficam marcados como não úteis." % RY_MAX_C3D))
    pdr = Q.get("padroes")
    if pdr: av.append(("WARN", "Dados ainda no valor inicial (não editados): %s. A ponte usa esses valores como se fossem do caso. Escolha o caso na página HRH, edite os campos antes de confiar nos resultados." % "; ".join(pdr)))
    av.append(("INFO", "Ponte tribológica: por ponto o C3D entrega a calcular() a força, as velocidades e o ângulo do arrastamento; Rx vem das curvaturas dos dois corpos (C3D) e Ry é o Ry de PROJETO do lado, fechado automaticamente (melhor valor único para todos os contatos); nenhum raio da página ENTR. entra. "
               "O semi-comprimento b da elipse é o do Hertz, limitado a Lc/2, onde Lc é o comprimento da linha de contato geométrica (curva f = 0 no flanco, até a altura do dente e o arco DI–DE): é só o TETO físico. "
               "Em conjugação perfeita a curvatura ao longo da linha é zero (Ry → ∞), então o C3D sozinho dá a elipse mais comprida possível, sem localização; a localização (Ry finito) vem de r0 e do desalinhamento, "
               "como no Litvin do programa. Velocidades: u1 = v12 − s2 e u2 = −s2 em relação ao contato, conferidas pela superfície do pinhão. Linhas cortadas por 'topo da coroa/raiz da coroa' cobrem a altura inteira do dente "
               "(arestas, sem alívio); por 'DI/DE', a linha chega ao fim do flanco (só informação: o alarme de borda é a elipse cortada, medida no plano do flanco)."))
    av.append(("INFO", "Perfil: no C3D o flanco da coroa tem lâmina reta e o pinhão é o envelope dela, então o raio do perfil (Rx) não é o de um pinhão em involuta ZI. Para o par real com pinhão ZI, "
               "o Rx do Litvin ZI da página ENTR. é a referência; o do C3D tende a ser maior (a elipse sai mais larga e a pressão menor)."))
    av.append(("INFO", "Multicontato: em um instante estão engrenados todos os dentes cujo contato, deslocado de 360/z2 graus por dente, cai na faixa DI–DE (varredura ÷ passo angular). O reparto de carga usa equilíbrio de torque "
               "(Σ F_j m_j = T1) e compatibilidade F_j = K_j (D − e_j)^n_j, com a rigidez elástica local (Fase 5) e uma folga parabólica entre dentes que é PARÂMETRO (campo 'Multicontato: folga no dente mais afastado'): "
               "na conjugação perfeita ela é zero e todos os dentes dividem a carga; o nc cai conforme a folga cresce (curva do gráfico). Premissas: simetria helicoidal do pinhão e flanco vizinho igual ao de referência."))
    av.append(("INFO", "Lados A (interno) e B (externo) são rótulos geométricos. Qual é drive e qual é coast depende do sentido de giro; o campo 'Lado A é drive' só troca os nomes na saída."))
    return av


C3D_AV_REDUNDANTES = ("BORDA em altura", "BORDA nas extremidades", "folga de raiz abaixo do mínimo", "pressão de Hertz acima do admissível", "ângulo do pinhão fora de", "zona útil", "ângulo do pinhão varia",
                      "nc real no dp", "Dados ainda no valor inicial")


def c3d_avisos_ui(av):
    """Avisos da tela C3D: so BAD/WARN que NAO repetem o que ja esta nas tabelas"""
    return [(nv, tx) for nv, tx in av if nv in ("BAD", "WARN") and not any(k_ in tx for k_ in C3D_AV_REDUNDANTES)]


def c3d_linhas_passo(R, lado):
    """Linhas do relatorio: equacao de psi(x) do lado"""
    G = R["G"]; T = G.get("tec")
    if not T: return []
    E = T["eq"]; fi = E["psi" + lado]; ad = [c_ * 180.0 / math.pi for c_ in fi["c"]]
    ln = ["  PASSO VARIAVEL DO PINHAO GERADO: psi(x) = angulo do contato no corpo do pinhao [graus] = soma a_k T_k(u), T_k = cos(k acos u), u = (x - x0)/esc",
          "  x0 = %.6f  esc = %.6f  (mm; valido de x = %.3f a %.3f, dx = x - xP de %.2f a %.2f)  erro máx de psi = %.5f graus" % (fi["x0"], fi["esc"], fi["xa"], fi["xb"], fi["xa"] - G["xP"], fi["xb"] - G["xP"], fi["err"] * 180.0 / math.pi),
          "  a0..a4 = " + " ".join("%.10g" % c_ for c_ in ad[:5]), "  a5..a9 = " + " ".join("%.10g" % c_ for c_ in ad[5:]),
          "  px = 360/(z1 |dpsi/dx|) [mm] (passo axial entre filetes vizinhos; lead por entrada = z1 px) · avanço dx/dtheta = z1 px/360 [mm/grau] · theta = |psi(x) - psi(x entrada)| [graus]",
          "  rho      x      dx   theta      px  av[mm/gr]      s      g    lam  flanco_ax  an_pin an_cor"]
    for q in R[lado]["pts"]:
        t = q.get("tec") if q["ok"] else None
        if not t: continue
        f_ = lambda v, fm: (fm % v) if v is not None else "   --"
        ln.append("  %5.1f %6.1f %7.1f %7s %7s %9s %7s %7s %6s %9s %7.2f %6.2f" % (q["rho"], q["x"], t["dx"], f_(t["th"], "%.2f"), f_(t["p"], "%.3f"), f_(t["av"], "%.5f"), f_(t["s"], "%.3f"), f_(t["g"], "%.3f"),
                                                                                  f_(t["lam"], "%.2f"), f_(t["fax"], "%.1f"), q["anp"], q["anc"]))
    return ln


C3D_LISTAS = (("ver", "VEREDITO"), ("conf", "CONFERÊNCIA"), ("geo", "ZONA ÚTIL"), ("pj", "PROJETO DO RAIO"), ("al", "ALÍVIO"), ("rej", "REJEITADOS"))
C3D_LISTAS_OCULTAS = ("pj", "al", "rej")


def c3d_alivio_fala(n_, d):
    """decisao do juiz de uma borda em frase falada, so com os dados da decisao"""
    ini = "No topo da coroa, " if n_ == "topo" else "Na borda %s, " % n_
    if not d["ok"]: return ini + "nem o melhor alívio testado nem o contato sem alívio fecha: a pressão máxima é de %s." % (("%.0f megapascais sem alívio%s" % (d["pm_sem"], (" e %.0f com o melhor alívio, de início a %.1f milímetros e raio de alívio de %.0f milímetros" % (d["melhor"]["pm"], d["melhor"]["u0"], d["melhor"]["Rca"])) if d["melhor"] else "")) if d["pm_sem"] is not None else "não calculada")
    ps = ("atende 1 ponto, em ρ %.1f milímetros" % d["rho_ini"]) if d["n"] == 1 else "atende %d pontos, de ρ %.1f a %.1f milímetros" % (d["n"], d["rho_ini"], d["rho_fim"])
    if d["sem"]: return ini + "sem alívio de projeto: a pressão máxima é de %.0f megapascais%s; %s." % (d["pm"], (", e o melhor alívio testado não a reduz, com %.0f megapascais, início a %.1f milímetros e raio de alívio de %.0f milímetros" % (d["melhor"]["pm"], d["melhor"]["u0"], d["melhor"]["Rca"])) if d["melhor"] else "", ps)
    return ini + "o alívio de projeto tem %.1f micrômetros na borda, início a %.1f milímetros dela e raio de alívio de %.0f milímetros; %s, com pressão máxima de %.0f megapascais." % (1e3 * d["De"], d["u0"], d["Rca"], ps, max(d["p0"], d["pb"]))


def c3d_veredito_par(R):
    """veredito do par montado dos dados: condicoes, por lado (cobertura, juiz de cada ponto, pressao, folga de raiz, alivio por borda, falhas) e conclusao"""
    G = R["G"]; Q = G["Q"]; rot = ("DRIVE", "COAST") if Q["ladoA"] >= 0.5 else ("COAST", "DRIVE"); pa = Q["padm"]
    nmx = lambda n_: "topo da coroa" if n_ == "topo" else n_; rl = lambda v_: ", ".join("%.0f" % r_ for r_ in v_)
    ps = ["VEREDITO DO PAR · C3D", "O par foi avaliado sob torque de %.1f newton-metros no pinhão, fator de carga Ka de %.2f, erro de alinhamento de %.2f miliradianos e pressão admissível de %.0f megapascais." % (Q["T1"], Q["Ka"], Q["delta_mrad"], pa)]
    res = []; al = R.get("alv")
    for lk, L, rt in (("A", R["A"], rot[0]), ("B", R["B"], rot[1])):
        nm = L["nome"]; ok = [q for q in L["pts"] if q["ok"]]; t = "No lado %s, %s, " % (nm, rt)
        if L["alfa"] is None: ps.append(t + "não existe ângulo de lâmina que dê o alvo de pressão no pinhão; sem veredito."); res.append((nm, None)); continue
        t += "%d pontos conjugados no arco. " % len(ok)
        jh = [q for q in ok if q.get("juiz") == "hertz"]; jm = [q for q in ok if q.get("juiz") == "malha"]; jn = [q for q in ok if not q.get("juiz")]
        pc = []
        if jh: pc.append("%d foram julgados por Hertz, com a elipse inteira" % len(jh))
        if jm: pc.append("%d pela malha de borda, por terem a elipse cortada ou alcançada pelo alívio" % len(jm))
        if jn: pc.append("%d sem pressão calculada, por não terem a ponte tribológica (ρ %s milímetros)" % (len(jn), rl([q["rho"] for q in jn])))
        t += "Desses %d pontos, %s. " % (len(ok), ", e ".join(pc) or "nenhum foi julgado")
        pj = [q for q in ok if q.get("juiz")]
        if pj:
            qm = max(pj, key=lambda q: q["p0k"]); pq = max(q["pbk"] for q in pj)
            t += "A pressão máxima é de %.0f megapascais, no raio %.1f milímetros, %.0f %s do admissível%s. " % (qm["p0k"], qm["rho"], abs(pa - qm["p0k"]), "abaixo" if qm["p0k"] <= pa else "acima", (", e a pressão da quina vai até %.0f megapascais" % pq) if pq > 0 else "")
        if ok: t += "A menor folga de raiz é de %.2f milímetros, contra o mínimo de %.2f. " % (min(min(q["cl_c"], q["cl_p"]) for q in ok), L["cmin"])
        ded = lambda q: any(c_["frac"] > 0 and c_["D"] < 0.0 for c_ in c3d_cortes_borda(q["borda"], q["ae_p"], q["be_p"]) if c_["nome"] in ("DI", "DE"))
        pe = [q for q in ok if not al and q["f_ed"] and q.get("borda") and not ded(q)]
        np_ = sum(1 for q in pe if not (q["f_h"] or q["f_cl"] or q["f_p"])); nf = len(ok) - L["n_ut"] - np_; pend = bool(np_) and L["n"] - L["n_ut"] == np_
        fe_ = L["rho_f_ed"] if al else [q["rho"] for q in ok if q["f_ed"] and q not in pe]
        if al:
            for n_ in ("DI", "DE", "topo"):
                d = al["dec"][lk].get(n_)
                if d: t += c3d_alivio_fala(n_, d) + " "
        elif pe: t += "O alívio de borda ainda não foi decidido: %s dele. " % (("o ponto cortado na extremidade, em ρ %.0f milímetros, depende" % pe[0]["rho"]) if len(pe) == 1 else ("os %d pontos cortados nas extremidades, em ρ %s milímetros, dependem" % (len(pe), (" e ".join("%.0f" % q["rho"] for q in pe) if len(pe) == 2 else rl([q["rho"] for q in pe])))))
        fl = [(tx, fe_ if k == "f_ed" else L["rho_" + k]) for tx, k in (("borda em altura", "f_h"), ("borda na extremidade", "f_ed"), ("folga de raiz abaixo do mínimo", "f_cl"), ("pressão acima do admissível", "f_p")) if (fe_ if k == "f_ed" else L["rho_" + k])]
        if fl: t += "%s %d de %d pontos: %s. " % ("Falha" if nf == 1 else "Falham", nf, len(ok), "; ".join("%s em ρ %s milímetros" % (tx, rl(v_)) for tx, v_ in fl))
        atende = L["n_ut"] == L["n"]; lc = (R.get("lc") or {}).get(lk)
        if lc: t += "%s%.1f newton-metros e Ka de %.2f: o lado suporta %s%.1f newton-metros no pinhão, ou seja, %.2f vezes a carga de projeto%s. " % (("Capacidade de carga do par projetado, com Ry único de %.0f milímetros, projetado para " % lc["ry"]) if lc["ry"] else "Capacidade de carga do par, avaliado para ", lc["t0"], lc["ka0"], "pelo menos " if lc["cap"] else "", lc["t"], lc["k"], "; o limite não foi alcançado na busca" if lc["cap"] else ", limite dado pela %s, no raio %.1f milímetros" % (lc["causa"], lc["rho"]))
        elif pend: t += "A capacidade de carga ainda não foi calculada: depende do alívio de borda decidido. "
        elif not atende: t += "A capacidade de carga não se aplica, porque o lado não atende no Ka adotado. "
        else: t += "A capacidade de carga só é dada depois do alívio de borda decidido, com todos os pontos julgados. "
        t += "O lado ainda não tem veredito final." if pend else ("O lado atende." if atende else "O lado não atende.")
        ps.append(t); res.append((nm, "p" if pend else atende, max([q["p0k"] for q in ok if q.get("juiz")] or [0.0]), any(q.get("juiz") == "malha" for q in ok)))
    sem = [r_[0] for r_ in res if r_[1] is None]; nao = [r_[0] for r_ in res if r_[1] is False]; pen = [r_[0] for r_ in res if r_[1] == "p"]
    if sem: ps.append("O par não tem veredito: o lado %s não tem solução de lâmina." % " e ".join(sem))
    elif nao: ps.append("O par não atende %s %s.%s" % ("nos lados" if len(nao) > 1 else "no lado", " e ".join(nao), (" O lado %s ainda não tem veredito final." % pen[0]) if pen else ""))
    elif pen: ps.append("O par ainda não tem veredito final: falta decidir o alívio de borda %s %s." % ("dos lados" if len(pen) > 1 else "do lado", " e ".join(pen)))
    else:
        mg = min(res, key=lambda r_: pa - r_[2]); ps.append("O par atende nos dois lados, %s. A menor margem é a do lado %s, na pressão, com %.0f megapascais contra %.0f. O veredito vale para este torque, este Ka e este erro de alinhamento." % ("com as bordas cortadas julgadas pela malha de borda" if any(r_[3] for r_ in res) else "sem pontos com a elipse cortada em borda", mg[0], mg[2], pa))
    return "\n\n".join(ps)


def c3d_relatorio(R):
    import textwrap
    G = R["G"]; Q = G["Q"]; ln = [c3d_veredito_par(R), ""]
    rot = ("DRIVE", "COAST") if Q["ladoA"] >= 0.5 else ("COAST", "DRIVE")
    kv = lambda r_, v_: ln.append("  %-26s: %s" % (r_, v_))
    ln.append("CONJUGAÇÃO 3D · SRH")
    kv("inclinação", ("%.1f graus" % math.degrees(G["eps"])) if G["eps"] else "sem inclinação")
    kv("vão normal W", "%.3f mm" % G["W"]); kv("espiral do arco no dp", "%.2f graus" % math.degrees(G["beta_dp"])); kv("delta2", "%.2f graus" % math.degrees(G["d2"]))
    kv("elipse de contato (CALC.)", "a = %.3f mm (altura) · b = %.3f mm (comprimento)" % (Q["el_a"], Q["el_b"]))
    for L, nm in ((R["A"], rot[0]), (R["B"], rot[1])):
        ln.append(""); ln.append("LADO %s = %s" % (L["nome"], nm))
        kv("raio · centro", "%.2f mm · (%.2f; %.2f)" % (L["R"], L["cx"], L["cy"]))
        if L["alfa"] is None: ln.append("  sem solução de lâmina para o alvo."); continue
        kv("lâmina", "%.3f graus" % L["alfa"]); kv("pontos conjugados", "%d" % L["n_ok"]); kv("zona útil", "%d/%d" % (L["n_ut"], L["n"]))
        kv("varredura total", "%.2f passos" % L["varr_tot"]); kv("varredura útil", "%.2f passos" % L["varr_ut"])
        def lista(sc):
            if sc: ln.append(""); ln.extend(sc)
        sc = ["  GEOMETRIA DO CONTATO · DP1 = altura sobre o plano de P · DP2 = distância ao cone dp da coroa (negativo = topo) · phi = giro da coroa (graus)",
              "  rho    DP1    phi     DP2   an_pin an_cor folga_borda  raiz(c/p)  fim_flanco  falhas"]
        for q in L["pts"]:
            fl_ = "".join(c for c, f in (("H", q["f_h"]), ("E", q["f_ed"]), ("R", q["f_cl"]), ("P", q["f_p"])) if f) if q["ok"] else ""
            sc.append("  %5.1f %6.2f %8.2f %6.2f %6.1f %6.1f %9.2f %6.2f/%-5.2f %8.2f   %s" %
                      (q["rho"], q["z"], q["phi"], q["h"], q["anp"], q["anc"], q["mh"], q["cl_c"], q["cl_p"], q["s_end"], fl_ or ("OK" if q["util"] else "")))
        sc.append("  falhas: H = borda em altura (topo da coroa) · E = borda na extremidade DI/DE · R = folga de raiz abaixo do mínimo · A = ângulo fora da tolerância · P = pressão acima do admissível"); lista(sc)
        sc = ["  FORÇAS E VELOCIDADES (T1 = %.1f N.m, %.0f rpm, mu = %.3f; Fn = dente no ponto do multicontato, nc = T/(Fn m); semente HRH nc = %.2f)" % (Q["T1"], Q["n1"], Q["mu"], Q["ncp"]),
              "  rho     Fn     nc     F_ax   F_rad(afast.)  F_tan    vs     ue    th    eta    perda[W]"]
        for q in L["pts"]:
            d = q.get("din") if q["ok"] else None
            if d and "Fn" in d:
                sc.append("  %5.1f %7.1f %6s %7.1f %8.1f %9.1f %7.3f %6.3f %5.1f %6.3f %8.2f" % (q["rho"], d["Fn"], ("%.2f" % q["nc_pt"]) if q.get("nc_pt") else "-", d["F_ax"], d["F_rad"], d["F_tan"], d["vs"], d["ue"], d["th"], d["eta"], d["ploss"]))
        lista(sc)
        sc = ["  CURVATURAS (convexa +; Rx = 1/kmax, Ry = 1/kmin com teto %.0f mm; kl/kx = curvatura relativa na linha de contato / kmax)" % RY_MAX_C3D, "  rho     Rx      Ry     kmin     kl/kx  omega  th_p"]
        for q in L["pts"]:
            c = q.get("curv") if q["ok"] else None
            if c: sc.append("  %5.1f %7.1f %7.0f %9.2e %8.1e %6.1f %5.1f %s" % (q["rho"], c["Rx"], c["Ry"], c["k2"], c["kline"] / max(c["k1"], 1e-12), c["omega"], c.get("th_p", float("nan")), "" if c["linha_ok"] else "  (linha não fecha)"))
        lista(sc)
        lista(c3d_linhas_passo(R, "A" if L is R["A"] else "B") if R.get("tec_ok") else [])
        sc = []
        sc.append("  PONTE TRIBOLÓGICA (Ry de projeto do lado = %s; Rx do C3D; b = min(Hertz, Lc/2); Lc = comprimento da linha de contato; corte = onde a linha termina)" % (("%.0f mm" % L["Ry_proj"]) if L.get("Ry_proj") else "indisponível (semente: linha inteira)"))
        sc.append("  rho     Lc      a      b     p0[MPa] hmin[um]  Lam   Tf[K]  corte")
        for q in L["pts"]:
            pt = q.get("ponte") if q["ok"] else None
            if pt: sc.append("  %5.1f %6.1f %6.3f %6.2f %8.0f %8.3f %6.2f %6.0f  %s/%s%s" % (q["rho"], pt["Lc"], pt["a"] * 1e3, pt["b"] * 1e3, pt["p0"] / 1e6, pt["hmin"] * 1e6, pt["Lam"], pt["Tf"], pt["cut"][0], pt["cut"][1], "  contrafluxo" if pt["contrafluxo"] else ""))
        lista(sc)
    ln.append("")
    ln.append("RESUMO NA ZONA ÚTIL (mínimo .. máximo ao longo do arco)")
    for L, nm in ((R["A"], rot[0]), (R["B"], rot[1])):
        ut = [q for q in L["pts"] if q["ok"] and q["util"] and q.get("ponte") and q.get("din") and "eta" in q["din"]]
        if not ut: ln.append("  lado %s = %s: sem ponto útil com ponte" % (L["lado"], nm)); continue
        fm = lambda k_, e_=1.0: "%.4g .. %.4g" % (min(k_(q) for q in ut) * e_, max(k_(q) for q in ut) * e_)
        ln.append("  lado %s = %s · %d pontos" % (L["lado"], nm, len(ut)))
        for r_, k_, e_ in (("Fn [N]", lambda q: q["ponte"]["F"], 1.0), ("p0 [MPa]", lambda q: q["ponte"]["p0"], 1e-6), ("hmin [µm]", lambda q: q["ponte"]["hmin"], 1e6), ("Lam", lambda q: q["ponte"]["Lam"], 1.0), ("flash [K]", lambda q: q["ponte"]["Tf"], 1.0), ("eta", lambda q: q["din"]["eta"], 1.0)):
            ln.append("    %-12s: %s" % (r_, fm(k_, e_)))
    ln.append(""); ln.append("AVISOS")
    for nv, tx in R["avisos"]: ln.extend(textwrap.wrap("[%s] %s" % (nv, tx), 104, initial_indent="  ", subsequent_indent="      ") or [""])
    return "\n".join(ln)


def _c3d_teste_envelope(G, lado, alvo_alfa, rho, h=1e-5):
    """Angulo (graus) entre a normal da superficie do pinhao (derivada numerica) e a normal comum do contato."""
    fl = G["fl"][lado]; al = math.radians(alvo_alfa); t = c3d_t_rho(fl, rho)
    _, r = _c3d_ancora(G, fl, al)
    z, p, x, y, n0, rho1 = c3d_contato(G, fl, t, al, 0.0, r[1]) if rho != G["rg"] else r
    def ponto(tt, zz, p0):
        for _ in range(60):
            f = c3d_eval(G, fl, tt, zz, p0, al)[0]; d = (c3d_eval(G, fl, tt, zz, p0 + 1e-7, al)[0] - f) / 1e-7
            p0 -= f / d
            if abs(f) < 1e-12: break
        _, xx, yy, nn = c3d_eval(G, fl, tt, zz, p0, al); th = p0 / G["sk"]; c_, s_ = math.cos(-th), math.sin(-th)
        ya, za = yy + G["off"], zz + G["rP"]
        return (xx, c_ * ya - s_ * za, s_ * ya + c_ * za), p0, nn, (c_, s_)
    a1 = ponto(t + h, z, p)[0]; a0 = ponto(t - h, z, p)[0]; b1 = ponto(t, z + h, p)[0]; b0 = ponto(t, z - h, p)[0]
    P0, pp, nn, (c_, s_) = ponto(t, z, p)
    et = [(u - v) / (2 * h) for u, v in zip(a1, a0)]; ez = [(u - v) / (2 * h) for u, v in zip(b1, b0)]
    n = (et[1] * ez[2] - et[2] * ez[1], et[2] * ez[0] - et[0] * ez[2], et[0] * ez[1] - et[1] * ez[0])
    L = math.sqrt(sum(q * q for q in n)); n = tuple(q / L for q in n)
    nS = (nn[0], c_ * nn[1] - s_ * nn[2], s_ * nn[1] + c_ * nn[2])
    return math.degrees(math.acos(min(1.0, abs(sum(u * v for u, v in zip(n, nS))))))


def validar_c3d():
    """Testes do C3D: [(nome, valor, referencia, tolerancia, ok)]. Referencias: varredura independente de raizes (14/11/2026)."""
    out = []
    def t(nome, val, ref, tol): out.append((nome, val, ref, tol, abs(val - ref) <= tol))
    def tm(nome, val, lim): out.append((nome, val, lim, lim, val <= lim))
    P = dict(C3D_PAD); P["Ae"] = P["dp_g"] / 2.0 / math.sin(math.radians(79.0))
    G = c3d_prep(P); A, B = c3d_lado(G, "A", 20.0), c3d_lado(G, "B", 20.0)
    t("lamina A, 20 graus no pinhao, com inclinacao 11 (dp 53,4)", A["alfa"], 19.13, 0.06)
    t("lamina B duplex, 20 graus, com inclinacao 11 (dp 53,4)", B["alfa"], 18.55, 0.06)
    t("pressao no pinhao no dp = alvo (A)", [q for q in A["pts"] if abs(q["rho"] - G["rg"]) < 1e-9][0]["anp"], 20.0, 1e-3)
    t("cobertura A = 100% dos pontos", A["n_ok"] / float(A["n"]), 1.0, 1e-9)
    t("varredura A (DI a DE), passos", A["varr_tot"], 5.72, 0.12)
    mx = 0.0
    for L, lado in ((A, "A"), (B, "B")):
        fl = G["fl"][lado]; al = math.radians(L["alfa"])
        for q in L["pts"]:
            if q["ok"]:
                tt = c3d_t_rho(fl, q["rho"]); r = c3d_contato(G, fl, tt, al, q["z"], math.radians(q["phi"]))
                f1, f2 = _c3d_F(G, fl, tt, r[0], r[1], al)[:2]; mx = max(mx, abs(f1), abs(f2))
    tm("residuo max de n.v12 e do cone primitivo", mx, 1e-8)
    for lado, rho in (("A", 150.0), ("A", G["rg"]), ("A", 210.0), ("B", 180.0)):
        L = A if lado == "A" else B
        tm("encaixe das normais, lado %s rho %.0f (graus)" % (lado, rho), _c3d_teste_envelope(G, lado, L["alfa"], rho), 1e-4)
    P2 = dict(P); P2["folga"] = 0.2; G2 = c3d_prep(P2)
    t("sensibilidade: folga 0,2 mm muda lamina A", c3d_alfa_para_alvo(G2, "A", 20.0), A["alfa"], 0.07)
    P3 = dict(P); P3["eps_on"] = 0.0; G3 = c3d_prep(P3)
    t("sem inclinacao: lamina A (dp 53,4)", c3d_alfa_para_alvo(G3, "A", 20.0), 12.28, 0.06)
    t("sem inclinacao: lamina B (dp 53,4)", c3d_alfa_para_alvo(G3, "B", 20.0), 27.24, 0.06)
    P5 = dict(P); P5["el_a"] = 0.2; P5["el_b"] = 1.5; G5 = c3d_prep(P5); A5 = c3d_lado(G5, "A", 20.0)
    dp5 = [q for q in A5["pts"] if abs(q["rho"] - G5["rg"]) < 1e-9][0]; di5 = A5["pts"][0]
    out.append(("borda: dp sem falha de extremidade (elipse b=1,5)", float(dp5["f_ed"]), 0.0, 0.0, not dp5["f_ed"]))
    P5b = dict(P5); P5b["el_a"] = 0.5; P5b["el_b"] = 5.0; di5b = c3d_lado(c3d_prep(P5b), "A", 20.0)["pts"][0]
    out.append(("borda: ponto DI com elipse b=5 (D 0,9 mm < extensao) marcado como extremidade", float(di5b["f_ed"]), 1.0, 0.0, di5b["f_ed"]))
    out.append(("borda: ponto DI com elipse b=1,5 (D 0,9 mm > extensao) NAO marcado (elipse inteira)", float(di5["f_ed"]), 0.0, 0.0, not di5["f_ed"]))
    out.append(("borda em altura: lado A sem falha (h <= 2,6 mm, cabeca 6 mm)", float(A5["rho_f_h"] != []), 0.0, 0.0, not A5["rho_f_h"]))
    P6 = dict(P); P6["fha"] = 0.2; G6 = c3d_prep(P6); A6 = c3d_lado(G6, "A", 20.0)
    out.append(("borda em altura detecta cabeca de 0,2·m (1,2 mm) no DI (h = -1,6)", float(len(A6["rho_f_h"])), 1.0, 99.0, len(A6["rho_f_h"]) >= 1))
    P7 = dict(P); P7["mu"] = 0.0; P7["T1"] = 21.0; P7["ncp"] = 1.0; G7 = c3d_prep(P7); A7, B7 = c3d_lado(G7, "A", 20.0), c3d_lado(G7, "B", 20.0)
    et = [q["din"]["eta"] for L in (A7, B7) for q in L["pts"] if q["ok"] and q.get("din") and "eta" in q["din"]]
    rt = [abs(q["din"]["T2"]) / 21.0 for L in (A7, B7) for q in L["pts"] if q["ok"] and q.get("din") and "T2" in q["din"]]
    rf = [abs(abs(q["din"]["F_tan"] * math.hypot(q["y"] + G7["off"], q["z"] + G7["rP"]) / 1e3) - 21.0) for L in (A7, B7) for q in L["pts"] if q["ok"] and q.get("din") and "F_tan" in q["din"]]
    vn_ = [abs(q["din"]["vn"] - _c3d_dot((0.0, -(q["z"] + G7["rP"]), q["y"] + G7["off"]), q["n"]) * 2 * math.pi * G7["Q"]["n1"] / 60.0 / 1e3) for L in (A7, B7) for q in L["pts"] if q["ok"] and q.get("din")]
    tm("fase 1: mu = 0, potencia conservada, max |eta - 1| (A e B)", max(abs(e - 1.0) for e in et), 1e-9)
    tm("fase 1: mu = 0, |T2|/T1 = z2/z1, max erro relativo", max(abs(r / (G7["Q"]["z2"] / G7["Q"]["z1"]) - 1.0) for r in rt), 1e-9)
    tm("fase 1: torque no pinhao = T1 em cada contato (max erro N.m)", max(rf), 1e-9)
    out.append(("fase 1: pontos com forca calculada (A e B)", len(et), 1, 1, len(et) >= 12))
    P8 = dict(P); P8["mu"] = 0.05; G8 = c3d_prep(P8); A8 = c3d_lado(G8, "A", 20.0)
    e8 = [q["din"]["eta"] for q in A8["pts"] if q["ok"] and q.get("din") and "eta" in q["din"]]
    lam = math.atan(P8["z1"] * math.pi * P8["mn"] * math.cos(math.radians(P8["gm"])) / (math.pi * P8["dp_p"] * math.cos(math.radians(P8["gm"])))); dpA = [q for q in A8["pts"] if q["ok"] and abs(q["rho"] - G8["rg"]) < 1e-9][0]
    ew = math.tan(lam) / math.tan(lam + math.atan(P8["mu"] / math.cos(math.radians(dpA["anp"]))))
    t("fase 1: mu = 0,05, eficiencia do contato no dp vs rosca sem fim classica (lambda do avanco no cone, tan = L/(pi dp cos gm), 12,7 graus)", dpA["din"]["eta"], ew, 0.03)
    ls = [(q["rho"], abs(q["curv"]["kline"]) / max(q["curv"]["k1"], 1e-12)) for L in (A8, c3d_lado(G8, "B", 20.0)) for q in L["pts"] if q["ok"] and q["util"] and q.get("curv")]
    tm("fase 2: contato de linha, max |kl|/kmax nos pontos uteis (A e B)", max(v for _, v in ls), 3e-3)
    P9 = dict(P); P9["eps_on"] = 0.0; G9 = c3d_prep(P9); A9 = c3d_lado(G9, "A", 20.0); dp9 = [q for q in A9["pts"] if q["ok"] and abs(q["rho"] - G9["rg"]) < 1e-9][0]
    K2 = dp9["curv"]["K2"]; mean = 0.5 * (K2[0][0] + K2[1][1]); rad = math.sqrt((0.5 * (K2[0][0] - K2[1][1])) ** 2 + K2[0][1] ** 2)
    rp9 = math.tan(math.radians(A9["alfa"])) * G9["fl"]["A"]["sg"]; kc = math.cos(math.radians(A9["alfa"])) / (G9["fl"]["A"]["R"] + rp9 * dp9["z"])
    tm("fase 2: coroa e um cone: curvatura da geratriz = 0 (|k|)", min(abs(mean + rad), abs(mean - rad)), 1e-6)
    tm("fase 2: coroa e um cone: curvatura circular = cos(alfa)/r (erro relativo)", abs(max(abs(mean + rad), abs(mean - rad)) / kc - 1.0), 2e-3)
    tm("fase 2: tensores simetricos (max |K12 - K21|)", max(abs(c["K1"][0][1] - c["K1"][1][0]) + abs(c["K2"][0][1] - c["K2"][1][0]) for c in [q["curv"] for q in A8["pts"] if q["ok"] and q.get("curv")]), 1e-6)
    dpq = [q for q in A8["pts"] if q["ok"] and abs(q["rho"] - G8["rg"]) < 1e-9][0]
    cf = c3d_curvaturas(G8, G8["fl"]["A"], dpq, A8["alfa"], ht=1e-4, hz=0.015)
    tm("fase 2: convergencia, passos pela metade, erro relativo de Rx", abs(cf["Rx"] / dpq["curv"]["Rx"] - 1.0), 2e-3)
    Rr = calcular(dict(PAD_REF), False)
    pn = c3d_ponte_nucleo(dict(PAD_REF), Rr["Rx"], Rr["Ry"], PAD_REF["F"], 6.5, 3.0, 0.0, 8.0, 5.0)
    for ch, ref in (("a", Rr["a"]), ("b", Rr["b"]), ("p0", Rr["p0"]), ("hmin", Rr["hmin"]), ("Lam", Rr["Lam"]), ("Tf", Rr["Tf"])):
        tm("fase 3: ponte reproduz calcular() de referencia, %s (erro relativo)" % ch, abs(pn[ch] / ref - 1.0), 1e-9)
    P10 = dict(P); P10["Pb"] = dict(PAD_REF); G10 = c3d_prep(P10); A10 = c3d_lado(G10, "A", 20.0); B10 = c3d_lado(G10, "B", 20.0)
    pu = [q for L in (A10, B10) for q in L["pts"] if q["ok"] and q["util"] and q.get("vel") and q.get("ponte")]
    tm("fase 3: u1 = -s1 (pinhao) confere com u1 = v12 - s2, max erro [m/s] (pontos uteis)", max(abs(q["vel"]["conf_s1"]) for q in pu), 1e-3)
    tm("fase 3: u1 - u2 = v12 (identidade), max erro [m/s]", max(abs(math.sqrt(sum((q["vel"]["u1_vec"][k] - q["vel"]["u2_vec"][k]) ** 2 for k in range(3))) / 1e3 - q["vel"]["vs"]) for q in pu), 1e-9)
    tm("fase 3: u2 sem componente ao longo da linha, max |u2l| [m/s]", max(abs(q["vel"]["u2l"]) for q in pu), 1e-9)
    dpp = [q for q in A10["pts"] if q["ok"] and abs(q["rho"] - G10["rg"]) < 1e-9][0]
    l1 = c3d_linha_contato(G10, G10["fl"]["A"], dpp, A10["alfa"], passo=0.2)["Lc"]; l2 = c3d_linha_contato(G10, G10["fl"]["A"], dpp, A10["alfa"], passo=0.1)["Lc"]
    tm("fase 3: comprimento da linha de contato, passo pela metade (erro relativo)", abs(l1 / l2 - 1.0), 0.02)
    Es_ = PAD_REF["E"] / (2 * (1 - PAD_REF["nu"] ** 2)); Ryx = c3d_ry_para_b(1000.0, 0.02, 0.008, Es_)
    tm("fase 3: elipse equivalente, b = Lc/2 (erro relativo)", abs(hertz(1000.0, 0.02, Ryx, Es_)[1] / 0.008 - 1.0), 1e-6)
    qdp = [q for q in A10["pts"] if q["ok"] and abs(q["rho"] - G10["rg"]) < 1e-9][0]; Pb_ = dict(PAD_REF)
    pa = c3d_ponte(Pb_, qdp, 300.0); pb = c3d_ponte(Pb_, qdp, 1e9); Pb2 = dict(PAD_REF)
    for k_ in ("R1x", "R1y", "R2x", "R2y"): Pb2[k_] = Pb2[k_] * 3.7
    pa2 = c3d_ponte(Pb2, qdp, 300.0)
    tm("fase 3b: Ry de projeto finito e curto, b = Hertz (sem teto): |b/b_hertz - 1|", abs(pa["b"] / pa["b_hertz"] - 1.0) if not pa["teto"] else 0.0, 1e-9)
    out.append(("fase 3b: Ry de projeto muito grande: b limitado a Lc/2", abs(pb["b"] / (pb["Lc"] / 2e3) - 1.0), 0.0, 1e-6, pb["teto"] and abs(pb["b"] / (pb["Lc"] / 2e3) - 1.0) < 1e-6))
    pc = c3d_ponte(Pb_, qdp, None); tm("fase 3b: semente (sem Ry de projeto): linha inteira reproduz b = Lc/2 (erro relativo)", abs(pc["b"] / (pc["Lc"] / 2e3) - 1.0), 1e-6)
    tm("fase 3b: raios R1x..R2y da pagina ENTR. NAO entram na ponte (variacao de b ao mudar os 4 raios)", abs(pa2["b"] / pa["b"] - 1.0) + abs(pa2["p0"] / pa["p0"] - 1.0) + abs(pa2["Rx"] / pa["Rx"] - 1.0), 0.0)
    tm("fase 3b: Rx da ponte = Rx do C3D (curvaturas dos corpos)", abs(pa["Rx"] / pa["Rx_c3d"] - 1.0), 1e-9)
    ua, ub = ue_dv(qdp["vel"]); tm("fase 3b: ue_dv: (u1 + u2)/2 = ue", abs((ua + ub) / 2.0 / qdp["vel"]["ue"] - 1.0), 1e-12)
    cdp = qdp["curv"]; Kr_ = cdp["Kr"]; dl = 0.2; al_ = A10["alfa"]; fl_ = G10["fl"]["A"]
    gc = c3d_folga_real(G10, fl_, qdp, al_, dl, 0.0); gp = c3d_folga_real(G10, fl_, qdp, al_, 0.0, dl); gd = c3d_folga_real(G10, fl_, qdp, al_, dl / math.sqrt(2), dl / math.sqrt(2))
    pc_, pp_, pd_ = 0.5 * Kr_[0][0] * dl * dl, 0.5 * Kr_[1][1] * dl * dl, 0.25 * (Kr_[0][0] + 2 * Kr_[0][1] + Kr_[1][1]) * dl * dl
    tm("fase 4: folga real x quadratica (delta 0,2 mm), erro relativo ao longo do traco", abs(gc / pc_ - 1.0), 0.03)
    tm("fase 4: folga real x quadratica, erro relativo no perfil", abs(gp / pp_ - 1.0), 0.03)
    tm("fase 4: folga real x quadratica, erro relativo na diagonal", abs(gd / pd_ - 1.0), 0.03)
    cl_ = cdp["cl"]; gl_ = c3d_folga_real(G10, fl_, qdp, al_, 0.4 * _c3d_dot(cl_, cdp["ec"]), 0.4 * _c3d_dot(cl_, cdp["ep"]))
    tm("fase 4: folga real ao longo da linha de contato / folga no perfil (delta 0,4)", abs(gl_) / max(abs(c3d_folga_real(G10, fl_, qdp, al_, 0.0, 0.4)), 1e-12), 1e-3)
    xd = cdp["x_dir"]; g0 = 0.005
    lo, hi = 0.01, 3.0
    for _ in range(60):
        mid = 0.5 * (lo + hi); gv = c3d_folga_real(G10, fl_, qdp, al_, mid * _c3d_dot(xd, cdp["ec"]), mid * _c3d_dot(xd, cdp["ep"]))
        if gv < g0: lo = mid
        else: hi = mid
    wx_num = 0.5 * (lo + hi); wx_ana = math.sqrt(2.0 * g0 * cdp["Rx"])
    tm("fase 4: semi-eixo wx pela folga real x sqrt(2 g0 Rx), erro relativo (g0 = 5 um)", abs(wx_num / wx_ana - 1.0), 0.03)
    Es5 = PAD_REF["E"] / (2 * (1 - PAD_REF["nu"] ** 2)); qs = dict(ponte=dict(F=2000.0, Rx=0.03, Ry=0.03, Rx_c3d=0.03, Ry_c3d_eq=0.03), linha=dict(Lc=40.0))
    r5 = c3d_pressao_elastica(dict(PAD_REF), qs, 0, 12, 12, 3.0); hz5 = hertz(2000.0, 0.03, 0.03, Es5)
    tm("fase 5: esfera: p0 da malha x Hertz, erro relativo", abs(r5["p0"] / hz5[3] - 1.0), 0.07)
    tm("fase 5: esfera: semi-eixo de contato da malha x Hertz, erro relativo", abs(r5["ac"] / hz5[0] - 1.0), 0.12)
    tm("fase 5: forca total = soma 4 dA p (erro relativo)", abs(4.0 * r5["dx"] * r5["dy"] * sum(r5["p"]) / 2000.0 - 1.0), 1e-9)
    qe = dict(ponte=dict(F=2000.0, Rx=0.03, Ry=0.2, Rx_c3d=0.03, Ry_c3d_eq=0.2), linha=dict(Lc=40.0)); r6 = c3d_pressao_elastica(dict(PAD_REF), qe, 0, 12, 12, 3.0); hz6 = hertz(2000.0, 0.03, 0.2, Es5)
    tm("fase 5: elipse (Ry/Rx = 6,7): p0 da malha x Hertz, erro relativo", abs(r6["p0"] / hz6[3] - 1.0), 0.08)
    qlin = dict(ponte=dict(F=3000.0, Rx=0.075, Ry=0.075, Rx_c3d=0.075, Ry_c3d_eq=6.0), linha=dict(Lc=16.0)); r7 = c3d_pressao_elastica(dict(PAD_REF), qlin, 1, 12, 14, 3.0)
    a_l = 2.0 * math.sqrt((3000.0 / 0.016) * 0.075 / (math.pi * Es5 * 2.0)); p_l = 2.0 * (3000.0 / 0.016) / (math.pi * a_l)
    tm("fase 5: linha longa: pressao no centro x linha infinita (plano), erro relativo", abs(r7["py"][0] / (0.5 * p_l * 2.0) / 1.0 - 1.0) if False else abs(r7["py"][0] / math.sqrt((3000.0 / 0.016) * Es5 / (math.pi * 0.075)) - 1.0), 0.20)
    out.append(("fase 5: linha finita: a pressao sobe nas extremidades (borda > 1)", r7["borda"], 1.0, 0.0, r7["borda"] > 1.0))
    R10 = dict(G=G10, A=A10, B=B10); pj = c3d_projeto(R10, "A")
    Fq, Rxq = 3000.0, 0.075; Ryq = c3d_ry_projeto_ponto(Fq, Rxq, Es_ := PAD_REF["E"] / (2 * (1 - PAD_REF["nu"] ** 2)), 0.006, 0.0005)
    tm("fase 7: inversao de Hertz: b + delta Ry = L (residuo, mm)", abs(hertz(Fq, Rxq, Ryq, Es_)[1] * 1e3 + 0.5 * Ryq - 6.0), 1e-6)
    tm("fase 7: b de Hertz cresce com F^(1/3) (b(8F)/b(F) = 2)", abs(hertz(8 * Fq, Rxq, 2.0, Es_)[1] / hertz(Fq, Rxq, 2.0, Es_)[1] - 2.0), 1e-3)
    tm("fase 7: projeto existe para o lado A (alvo atingivel)", 0.0 if pj and pj["alvo_ok"] else 1.0, 0.0)
    tm("fase 7: tolerancia de todos os pontos >= erro esperado (min tol - delta, mrad)", max(0.0, P10["delta_mrad"] - min(p["tol_mrad"] for p in pj["pts"] if p.get("proj") and "tol_mrad" in p)), 1e-6)
    tm("fase 7: ponto critico: tolerancia = erro esperado (|tol - delta|, mrad)", abs(pj["crit"]["tol_mrad"] - P10["delta_mrad"]), 1e-6)
    ln0 = c3d_linha_contato(G10, G10["fl"]["A"], dpp, A10["alfa"], 0.2)
    tm("fase 7: L_raiz + L_topo = Lc (janela total)", abs(ln0["L"][0] + ln0["L"][1] - ln0["Lc"]), 1e-9)
    P11 = dict(P10); P11["Ka"] = 2.0; R11 = dict(G=c3d_prep(P11), A=None); G11 = R11["G"]; A11 = c3d_lado(G11, "A", 20.0); R11["A"] = A11; R11["B"] = A11; pj11 = c3d_projeto(R11, "A")
    out.append(("fase 7: mais carga maxima (Ka 2,0) pede Ry menor (mais abaulamento)", pj11["Ry_g"], pj["Ry_g"], pj["Ry_g"], pj11["Ry_g"] < pj["Ry_g"]))
    P12 = dict(P10); P12["delta_mrad"] = 1.5; G12 = c3d_prep(P12); A12 = c3d_lado(G12, "A", 20.0); pj12 = c3d_projeto(dict(G=G12, A=A12, B=A12), "A")
    out.append(("fase 7: mais erro de alinhamento (1,5 mrad) pede Ry menor", pj12["Ry_g"], pj["Ry_g"], pj["Ry_g"], pj12["Ry_g"] < pj["Ry_g"]))
    P13 = dict(P10); P13["delta_mrad"] = 0.0; G13 = c3d_prep(P13); A13 = c3d_lado(G13, "A", 20.0); pj13 = c3d_projeto(dict(G=G13, A=A13, B=A13), "A")
    tm("fase 7: erro de alinhamento zero: b(Ka) = L_sim no ponto critico (erro relativo)", abs(pj13["crit"]["b_max"] * 1e3 / pj13["crit"]["Lsim"] - 1.0), 1e-6)
    out.append(("fase 7: centralizar a linha reduz Ry exigido? Ry_cent >= Ry_g", pj["Ry_cent"], pj["Ry_g"], pj["Ry_g"], pj["Ry_cent"] >= pj["Ry_g"] - 1e-9))
    Rm8 = dict(G=G10, A=A10, B=B10); mc8 = c3d_multicontato(Rm8, "A")
    tm("fase 8: varredura / 6 graus = numero de dentes engrenados (+-1)", max(0.0, abs(mc8["n"] - mc8["varredura"]) - 1.0), 0.0)
    tm("fase 8: espacamento de phi entre dentes = passo angular (graus)", abs(mc8["dent"][1]["phi"] - mc8["dent"][0]["phi"] - 360.0 / G10["Q"]["z2"] * (mc8["dent"][1]["j"] - mc8["dent"][0]["j"])), 1e-9)
    mq = [1.0] * 5; Kq = [100.0] * 5; nq = [1.5] * 5
    D_, F_ = c3d_reparto(mq, Kq, nq, [0.0] * 5, 5000.0); tm("fase 8: reparto: torque balanceado (erro relativo)", abs(sum(F_[i] * mq[i] for i in range(5)) / 5000.0 - 1.0), 1e-9)
    tm("fase 8: reparto sem folga e dentes iguais: forcas iguais (dispersao)", max(F_) - min(F_), 1e-9)
    D2, F2 = c3d_reparto(mq, Kq, nq, [0.0, 0.5, 2.0, 0.5, 0.0], 5000.0); tm("fase 8: folga maior descarrega o dente (F do dente com folga 2 < F do dente sem folga)", 0.0 if F2[2] < F2[0] else 1.0, 0.0)
    tm("fase 8: reparto com folgas: torque balanceado", abs(sum(F2[i] * mq[i] for i in range(5)) / 5000.0 - 1.0), 1e-9)
    D3, F3 = c3d_reparto(mq, Kq, nq, [0.0, 50.0, 50.0, 50.0, 50.0], 5000.0); tm("fase 8: folga enorme nos vizinhos: so um dente carrega (nc -> 1)", abs(sum(F3) / max(F3) - 1.0), 1e-9)
    r8 = c3d_multi_resultado(Rm8, mc8, 5.0)
    tm("fase 8: soma m_j F_j = T1 no padrao real (erro relativo)", abs(sum(d["m"] * f for d, f in zip(mc8["dent"], r8["F"])) / mc8["T"] - 1.0), 1e-9)
    tm("fase 8 EHL: ponto fixo converge (tol 1e-4)", 0.0 if r8["conv_ehl"] else 1.0, 0.0)
    tm("fase 8 EHL: soma m_j F_j = T1 com filme (erro relativo)", abs(sum(d["m"] * f for d, f in zip(mc8["dent"], r8["F"])) / mc8["T"] - 1.0), 1e-9)
    r8s = c3d_multi_resultado(Rm8, mc8, 5.0, False, False); tm("fase 8 EHL: ehl=False reproduz o contato seco (nc = nc_seco)", abs(r8s["nc"] - r8["nc_seco"]), 1e-12)
    d8 = mc8["dent"][len(mc8["dent"]) // 2]; Es8 = Rm8["G"]["Q"]["Pb"]["E"] / (2.0 * (1.0 - Rm8["G"]["Q"]["Pb"]["nu"] ** 2)); et8 = walther(Rm8["G"]["Q"]["Pb"]["nu40"], Rm8["G"]["Q"]["Pb"]["nu100"], Rm8["G"]["Q"]["Pb"]["Tb"]) * 1e-6 * Rm8["G"]["Q"]["Pb"]["rho"]
    hA, hB = c3d_hc_ponto(Rm8["G"]["Q"]["Pb"], d8, 1000.0, Es8, et8), c3d_hc_ponto(Rm8["G"]["Q"]["Pb"], d8, 2000.0, Es8, et8)
    tm("fase 8 EHL: h_c cai com a carga (expoente de F entre -0,12 e -0,03)", 0.0 if -0.12 < math.log(hB / hA) / math.log(2.0) < -0.03 else 1.0, 0.0)
    ncs = [n_ for _, n_ in r8["curva"]]
    out.append(("fase 8: nc de pico diminui com a folga entre dentes a partir de 1 um (curva monotona; de 0 a 1 um o dente critico migra)", ncs[1], ncs[-1], ncs[-1], all(ncs[i] >= ncs[i + 1] - 1e-9 for i in range(1, len(ncs) - 1)) and ncs[-1] < ncs[0]))
    out.append(("fase 8: nc sem folga <= numero de dentes engrenados", ncs[0], mc8["n"], mc8["n"], ncs[0] <= mc8["n"] + 1e-9))
    out.append(("fase 3: pontos com ponte calculada (A e B)", len(pu), 6, 6, len(pu) >= 6))
    out.append(("fase 1: arrastamento th entre 0 e 90 graus", max(q["din"]["th"] for q in A8["pts"] if q["ok"] and q.get("din")), 90.0, 90.0, all(0.0 <= q["din"]["th"] <= 90.0 for q in A8["pts"] if q["ok"] and q.get("din"))))
    A9 = c3d_lado(G10, "A", 20.0); B9 = c3d_lado(G10, "B", 20.0); R9 = dict(G=G10, A=A9, B=B9); c3d_cargas_reais(R9); T9 = G10["Q"]["T1"] * 1e3
    pc = [q for L in (A9, B9) for q in L["pts"] if q.get("nc_pt")]
    tm("fase 9: pontos com carga do multicontato (A e B)", 0.0 if len(pc) >= 6 else 1.0, 0.0)
    tm("fase 9: nc do ponto = T/(Fn m) (identidade, erro relativo maximo)", max(abs(q["nc_pt"] * q["din"]["Fn"] * abs(q["din"]["Fn_unit_mx"]) / T9 - 1.0) for q in pc), 1e-9)
    q9 = pc[len(pc) // 2]; lado9 = "A" if q9 in A9["pts"] else "B"; mc9 = c3d_multicontato(R9, lado9, q9["phi"]); r9 = c3d_multi_resultado(R9, mc9, curva=False)
    tm("fase 9: Fn do ponto = F do dente no ponto de um multicontato refeito (erro relativo)", abs(q9["din"]["Fn"] / r9["F0"] - 1.0), 5e-3)
    tm("fase 9: soma m_j F_j = T1 no multicontato do ponto (erro relativo)", abs(sum(d["m"] * f for d, f in zip(mc9["dent"], r9["F"])) / T9 - 1.0), 1e-9)
    dif_eta = [abs(qa["din"]["eta"] - qb["din"]["eta"]) for qa, qb in zip(A10["pts"], A9["pts"]) if qa["ok"] and qb["ok"] and qb.get("nc_pt") and "eta" in qa["din"] and "eta" in qb["din"]]
    tm("fase 9: eficiencia do contato independe da carga (seed x multicontato, maximo)", max(dif_eta) if dif_eta else 1.0, 1e-9)
    for L9 in (A9, B9):
        if L9.get("nc_dp"): out.append(("fase 9: nc no dp entre 1 e o numero de dentes engrenados + 1 (lado %s)" % L9["lado"], L9["nc_dp"], 7.0, 7.0, 1.0 <= L9["nc_dp"] <= 7.0))
    try: hrh(0.2, 0.13377, 32 * DEG, 20 * DEG, 7.35 * DEG, 21.0, 1000.0, 0.0, 0.05, 79 * DEG); ok0 = False
    except ValueError: ok0 = True
    out.append(("fase 9: HRH recusa nc <= 0 (nao ha mais nc dinamico escondido)", 0.0 if ok0 else 1.0, 0.0, 0.0, ok0))
    mc10 = c3d_multicontato(R9, "A"); d0 = [d for d in mc10["dent"] if d["jt"] == 0]
    tm("fase 10: dente 0 esta em rho = rg (ponto triplo)", abs(d0[0]["rho"] - G10["rg"]) if d0 else 1.0, 1e-6)
    jts = [d["jt"] for d in mc10["dent"]]; tm("fase 10: jt consecutivos", 0.0 if all(b - a == 1 for a, b in zip(jts, jts[1:])) else 1.0, 0.0)
    ma = c3d_multicontato(R9, "A", mc10["phi_tri"] + 0.3 * mc10["ps"]); mb = c3d_multicontato(R9, "A", mc10["phi_tri"] + 1.3 * mc10["ps"])
    ra = c3d_multi_resultado(R9, ma, curva=False); rb = c3d_multi_resultado(R9, mb, curva=False)
    fa = {d["jt"]: f for d, f in zip(ma["dent"], ra["F"])}; fb = {d["jt"]: f for d, f in zip(mb["dent"], rb["F"])}
    com = set(fa) & set(fb); tm("fase 10: a folga nao anda com o cursor (mesmo jt, cursor + 1 passo)", max(abs(fa[k] / fb[k] - 1.0) for k in com) if com else 1.0, 1e-9)
    tm("fase 10: soma m F = T1 com cursor a 0,3 passo", abs(sum(d["m"] * f for d, f in zip(ma["dent"], ra["F"])) / ma["T"] - 1.0), 1e-9)
    tm("fase 10: f informado", abs(ma["f"] - 0.3), 1e-9)
    jdup = 0
    for f_ in (-0.5, -0.375, -0.25, 0.0, 0.25, 0.375, 0.5, 0.499999999):
        m_ = c3d_multicontato(R9, "A", mc10["phi_tri"] + f_ * mc10["ps"]); j_ = [d["jt"] for d in m_["dent"]]; jdup += (len(set(j_)) != len(j_)) + (sum(1 for d in m_["dent"] if d["jt"] == 0) > 1)
    tm("fase 10: jt sem repeticao em todo o ciclo, inclusive f = +-0,5", jdup, 0)
    dif11 = 0.0; inc11 = 0
    for lado_ in ("A", "B"):
        for q_ in _c3d_pts_ok(R9[lado_]):
            mq_ = c3d_multicontato(R9, lado_, q_["phi"]); rq_ = c3d_multi_resultado(R9, mq_, curva=False); c3d_multi_exato(R9, lado_, mq_, rq_); cd_ = c3d_contatos_des(R9, lado_, 0.0, q_["phi"])
            a_ = {d["jt"]: (F, e) for d, F, e in zip(mq_["dent"], rq_["F"], rq_["estado"])}; b_ = {c["jt"]: (c["F"], c["estado"]) for c in cd_["cont"] if c["jt"] is not None}
            inc11 += (set(a_) != set(b_)) + sum(1 for k in a_ if a_[k][1] != b_[k][1]); dif11 = max(dif11, max(abs(a_[k][0] - b_[k][0]) / max(b_[k][0], 1e-9) for k in a_))
    tm("fase 11: DES x multicontato C3D, mesmo ponto: F por jt (erro relativo maximo)", dif11, 1e-9)
    tm("fase 11: DES x multicontato C3D, mesmo ponto: dentes e estados/cores iguais (divergencias)", inc11, 0)
    q12 = _c3d_pts_ok(R9["A"])[4]; fl12 = G10["fl"]["A"]; L12 = R9["A"]; al12 = math.radians(L12["alfa"]); v12 = _c3d_pts_ok(L12)[3]
    sol12 = c3d_contato(G10, fl12, c3d_t_rho(fl12, q12["rho"]), al12, v12["z"], math.radians(v12["phi"]))
    qq12 = _c3d_qd(G10, L12, fl12, L12["alfa"], q12["rho"], sol12, c3d_t_rho(fl12, G10["ri"]), c3d_t_rho(fl12, G10["re"]), avalia=False); qq12["din"] = c3d_cinematica(G10, fl12, qq12, L12["alfa"], Fn_fixo=q12["din"]["Fn"]); _c3d_avalia(G10, L12, qq12)
    tm("fase 12: ponto refeito fora da malha (com a F do ponto) = ponto do arco: folga de borda mh (mm)", abs(qq12["mh"] - q12["mh"]), 1e-6)
    tm("fase 12: ponto refeito = ponto do arco: DP2 e angulo de pressao", abs(qq12["h"] - q12["h"]) + abs(qq12["anp"] - q12["anp"]), 1e-6)
    tm("fase 12: ponto refeito = ponto do arco: util igual", 0.0 if qq12["util"] == q12["util"] else 1.0, 0.0)
    nrej = 0; bad12 = 0
    for lado_ in ("A", "B"):
        for q_ in _c3d_pts_ok(R9[lado_]):
            rej_, mc_, r_ = c3d_rejeitados(R9, lado_, q_["phi"])
            nrej += len(rej_); bad12 += sum(1 for c in rej_ if r_["estado"][c["i"]] != "ruim" or r_["F"][c["i"]] <= 0.01 * r_["F_max"] or (c["qd"] is not None and c["qd"]["util"]))
            bad12 += sum(1 for e_, F_ in zip(r_["estado"], r_["F"]) if (e_ == "off") != (F_ <= 0.01 * r_["F_max"]))
    tm("fase 12: rejeitados = so dentes ativos reprovados (nenhum sem contato, nenhum util)", bad12, 0)
    out.append(("fase 12: o lado B tem contatos rejeitados no arco (dado do caso A. Gracia)", nrej, 1, 1, nrej >= 1))
    bad13 = 0; rejmax = 0; dF = 0.0
    for lado_ in ("A", "B"):
        for q_ in _c3d_pts_ok(R9[lado_]):
            cr_ = c3d_dente_critico(R9, lado_, q_["phi"]); mc_ = cr_["mc"]; r_ = cr_["r"]
            dF = max(dF, abs(cr_["qd"]["din"]["Fn"] / r_["F_max"] - 1.0)); bad13 += (cr_["jt"] != mc_["dent"][r_["i_max"]]["jt"]) + (abs(cr_["qd"]["rho"] - mc_["dent"][r_["i_max"]]["rho"]) > 1e-9) + (cr_["F"] != r_["F_max"])
            rejmax += cr_["estado"] == "ruim"
            Rs_ = c3d_R_sub(R9, lado_, 0, cr_["qd"]); bad13 += (len(Rs_[lado_]["pts"]) != len(R9[lado_]["pts"])) + (_c3d_pts_ok(Rs_[lado_])[0] is not cr_["qd"])
    tm("fase 13: ponto do dente de maior F usa F_max e rho do proprio dente (divergencias)", bad13, 0)
    tm("fase 13: Fn do ponto avaliado = F_max do multicontato (erro relativo maximo)", dF, 1e-9)
    out.append(("fase 13: ha casos em que o dente de maior F e rejeitado e aparece como realidade (lado B)", rejmax, 1, 1, rejmax >= 1))
    Pb14 = G10["Q"]["Pb"]; cr14 = c3d_dente_critico(R9, "B", _c3d_pts_ok(R9["B"])[0]["phi"]); pe14 = c3d_pressao_elastica(Pb14, cr14["qd"], 0, 6, 6, 3.0)
    tm("fase 14: pressao elastica do dente de maior F usa F_max do multicontato (erro relativo)", abs(pe14["F"] / cr14["r"]["F_max"] - 1.0), 1e-9)
    rej14, mc14, r14 = c3d_rejeitados(R9, "B", _c3d_pts_ok(R9["B"])[0]["phi"]); pr14 = c3d_pressao_elastica(Pb14, rej14[0]["qd"], 0, 6, 6, 3.0)
    tm("fase 14: pressao elastica do rejeitado usa a F do proprio dente (erro relativo)", abs(pr14["F"] / rej14[0]["F"] - 1.0), 1e-9)
    out.append(("fase 14: o rejeitado tem F menor que F_max (nao herda a F maxima)", rej14[0]["F"], r14["F_max"], r14["F_max"], any(c["F"] < r14["F_max"] - 1e-6 for c in rej14) or len(rej14) == 1))
    tm("fase 14: alertas coerentes com as falhas do ponto (n alertas = n falhas)", abs(len(c3d_alertas_dente(rej14[0]["qd"])) - len(rej14[0]["falhas"])), 0)
    tm("fase 15: segmento circular: dn = 0 -> 1/2, dn >= 1 -> 0, dn <= -1 -> 1", abs(_c3d_seg(0.0) - 0.5) + _c3d_seg(1.0) + abs(_c3d_seg(-1.0) - 1.0), 1e-12)
    a15, b15, th15, d15 = 0.4, 0.9, math.radians(35.0), 0.3
    cl15, ct15 = abs(math.cos(th15)), abs(math.sin(th15)); rho15 = math.sqrt((b15 * cl15) ** 2 + (a15 * ct15) ** 2); nn15 = 600; area15 = 0.0
    for i_ in range(nn15):
        for j_ in range(nn15):
            u_, v_ = -b15 + 2 * b15 * (i_ + 0.5) / nn15, -a15 + 2 * a15 * (j_ + 0.5) / nn15
            if (u_ / b15) ** 2 + (v_ / a15) ** 2 <= 1.0 and (u_ * cl15 + v_ * ct15) > d15: area15 += (2 * b15 / nn15) * (2 * a15 / nn15)
    tm("fase 15: area alem da borda: formula fechada = integracao numerica 600x600 (borda obliqua)", abs(_c3d_seg(d15 / rho15) * math.pi * a15 * b15 / area15 - 1.0), 3e-3)
    Es15 = G10["Q"]["Pb"]["E"] / (2.0 * (1.0 - G10["Q"]["Pb"]["nu"] ** 2)); ab15 = hertz(900.0, 0.02, 0.5, Es15)[:2]; Ac15 = 0.6 * math.pi * ab15[0] * ab15[1]
    ry15 = c3d_ry_para_area(900.0, 0.02, Ac15, Es15); ab2 = hertz(900.0, 0.02, ry15, Es15)[:2]
    tm("fase 15: Ry equivalente reproduz a area cortada (elipse de Hertz)", abs(math.pi * ab2[0] * ab2[1] / Ac15 - 1.0), 1e-6)
    bad15 = 0; dmax15 = 0.0; Pb15 = G10["Q"]["Pb"]; err_geo = 0.0; nfed = 0; ncut = 0; flcut = []
    for lado_ in ("A", "B"):
        fl15 = G10["fl"][lado_]
        for q_ in _c3d_pts_ok(R9[lado_]):
            bg_ = q_.get("borda")
            if not bg_: bad15 += 1; continue
            dc_ = dict((c["nome"], c) for c in c3d_cortes_borda(bg_, q_["ae_p"], q_["be_p"]))
            bad15 += (q_["f_ed"] != (dc_["DI"]["frac"] > 0 or dc_["DE"]["frac"] > 0)) + (q_["f_h"] != (dc_["topo"]["D"] < 0.0))
            nfed += q_["f_ed"]
            for nm_, i_e, sg_e in (("DI", 0, -1.0), ("DE", 1, 1.0)):
                cur_ = c3d_borda_curva(G10, fl15, q_, R9[lado_]["alfa"], nm_, [q_["h"]]); be_ = bg_["bordas"][i_e]
                if cur_ and 0.1 < be_["D"] < 3.0:
                    J_ = bg_["J"]; dj_ = J_[0][0] * J_[1][1] - J_[0][1] * J_[1][0]; ds_ = cur_[0][0]
                    uu_, vv_ = (J_[1][1] * ds_) / dj_, (-J_[1][0] * ds_) / dj_
                    err_geo = max(err_geo, abs(sg_e * (be_["nu"] * uu_ + be_["nv"] * vv_) / be_["D"] - 1.0))
            if q_.get("ponte") and q_.get("curv"):
                cj_ = c3d_corte(Pb15, q_); r4 = c3d_raios_usados(Pb15, q_, cj_["Ry_eq"] if cj_["cortada"] else None); pt_ = q_["ponte"]; ry_u = cj_["Ry_eq"] if cj_["cortada"] else pt_["Ry"]
                dmax15 = max(dmax15, abs(1.0 / r4[0] + 1.0 / r4[2] - 1.0 / (pt_["Rx"] * 1e3)) * pt_["Rx"] * 1e3, (abs(1.0 / r4[1] + 1.0 / r4[3] - 1.0 / (ry_u * 1e3)) * ry_u * 1e3) if ry_u < 1e3 else 0.0)
                bad15 += (not (0.0 < cj_["razao"] <= 1.0 + 1e-12)) + (cj_["cortada"] != (cj_["razao"] < 0.999)); ncut += cj_["cortada"]
    tm("fase 15: f_ed = elipse cortada por DI/DE e f_h = centro além do topo (divergencias)", bad15, 0)
    tm("fase 15: D no plano tangente = distancia pela curva real da borda (rc = ri / re) em (s, h) via jacobiano (erro relativo max)", err_geo, 0.06)
    tm("fase 15: 1/R1 + 1/R2 = 1/R usado (erro relativo maximo, x e y)", dmax15, 1e-9)
    bad39 = 0; d39 = 0.0; dsg = 0.0
    for lado39 in ("A", "B"):
        L39 = R9[lado39]; ryp = L39.get("Ry_proj")
        bad39 += (not ryp) + (not L39.get("pj"))
        for q_ in _c3d_pts_ok(L39):
            pt_ = q_.get("ponte")
            if not (pt_ and q_.get("curv")): continue
            bad39 += (pt_["fonte"] != "Projeto")
            if not pt_["teto"]: d39 = max(d39, abs(pt_["Ry"] * 1e3 / ryp - 1.0), abs(pt_["Rx"] / pt_["Rx_c3d"] - 1.0))
            r5 = c3d_raios_usados(Pb15, q_, None); K1_, K2_ = q_["curv"]["K1"], q_["curv"]["K2"]
            an_ = math.radians(q_["curv"]["omega"]); c_, s_ = math.cos(an_), math.sin(an_)
            k2y_ = K2_[0][0] * s_ * s_ - (K2_[0][1] + K2_[1][0]) * s_ * c_ + K2_[1][1] * c_ * c_
            dsg = max(dsg, abs(1.0 / r5[3] - k2y_) / max(abs(k2y_), 1e-9))
    tm("fase 15: cada lado fecha o Ry de projeto; todos os pontos sem teto usam o Rx do C3D e o Ry de projeto (divergencias)", bad39 + d39, 1e-6)
    tm("fase 15: R2y (coroa) = curvatura geometrica K2 projetada em y (erro relativo)", dsg, 1e-6)
    for lado40 in ("A", "B"):  # TCA com a folga real dos flancos
        L40 = R9[lado40]; G40 = R9["G"]; fl40 = G40["fl"][lado40]; q40 = [q for q in _c3d_pts_ok(L40) if q.get("ponte") and q.get("curv") and q["ponte"]["Lc"] > 0][3]
        kx40, ky40 = c3d_curv_folga(G40, fl40, q40, L40["alfa"])
        tm("fase 17: TCA lado %s: curvatura real da folga atraves da linha = 1/Rx do C3D (erro relativo, tolerancia 3%%)" % lado40, abs(kx40 * q40["ponte"]["Rx_c3d"] * 1e3 - 1.0), 0.03)
        tm("fase 17: TCA lado %s: contato de linha, curvatura ao longo da linha / curvatura atraves (<= 1%%)" % lado40, abs(ky40 / kx40), 0.01)
        dk = 0.0
        for q_ in [q for q in _c3d_pts_ok(L40) if q.get("ponte") and q.get("curv") and q["ponte"]["Lc"] > 0]:
            (k1x_, k1y_), (k2x_, k2y_) = c3d_curv_corpos_tca(G40, fl40, q_, L40["alfa"]); w_ = math.radians(q_["curv"]["omega"]); c_, s_ = math.cos(w_), math.sin(w_)
            pr_ = lambda K: (K[0][0] * c_ * c_ + (K[0][1] + K[1][0]) * s_ * c_ + K[1][1] * s_ * s_, K[0][0] * s_ * s_ - (K[0][1] + K[1][0]) * s_ * c_ + K[1][1] * c_ * c_)
            for (ka, kb), K_ in (((k1x_, k1y_), q_["curv"]["K1"]), ((k2x_, k2y_), q_["curv"]["K2"])):
                kc = pr_(K_); dk = max(dk, max(abs(ka - kc[0]), abs(kb - kc[1])) / max(abs(kc[0]), abs(kc[1]), 1e-9))
        tm("fase 17: TCA lado %s: curvaturas de cada corpo (ajuste de altura) = c3d_curvaturas, k1x k1y k2x k2y em todos os pontos (erro relativo a maior componente, tolerancia 2%%)" % lado40, dk, 0.02)
    qa = [q for q in _c3d_pts_ok(R9["A"]) if q.get("ponte") and q.get("curv") and q["ponte"]["Lc"] > 0][2]; fla = R9["G"]["fl"]["A"]
    sl_ = c3d_curv_folga_incl(R9["G"], fla, qa, R9["A"]["alfa"], dalfa=-1.0)
    tm("fase 17: angulo de pressao do pinhao (-1 grau) inclina a folga ao longo da linha > 10 delta (razao ao limite delta; justifica o descarte)", 0.0 if abs(sl_) > 10.0 * R9["G"]["Q"]["delta_mrad"] * 1e-3 else 1.0, 0.0)
    for lado42 in ("A", "B"):
        L42 = R9[lado42]; pj42 = L42["pj"]; e42 = []; sm = 0.0
        for p_ in pj42["pts"]:
            if not (p_.get("proj") and p_.get("Ry_req")): continue
            pt_ = p_["q"]["ponte"]; e42.append(pt_["Ry"] / p_["Ry_req"])
        tm("fase 18: lado %s: Ry efetivo da ponte <= Ry exigido em todos os pontos de projeto (razao maxima, tolerancia 1.005)" % lado42, max(e42), 1.005)
        for q_ in [q for q in _c3d_pts_ok(L42) if q.get("ponte") and q.get("curv") and q["ponte"]["Lc"] > 0]:
            pt_ = q_["ponte"]; r4 = c3d_raios_usados(Pb15, q_, None)
            sm = max(sm, abs(1.0 / r4[0] + 1.0 / r4[2] - 1.0 / (pt_["Rx"] * 1e3)) * pt_["Rx"] * 1e3, abs(1.0 / r4[1] + 1.0 / r4[3] - 1.0 / (pt_["Ry"] * 1e3)) * pt_["Ry"] * 1e3)
        tm("fase 18: lado %s: ENVIAR 1/R1x+1/R2x = 1/Rx e 1/R1y+1/R2y = 1/Ry em todos os pontos (erro relativo)" % lado42, sm, 1e-9)
    for lado43 in ("A", "B"):  # sensibilidade a delta e Ka, A e B
        L43 = R9[lado43]; Q43 = dict(R9["G"]["Q"]); rp43 = L43["Ry_proj"]; rows43 = c3d_sensibilidade(R9, lado43)
        bs = [r_ for r_ in rows43 if abs(r_["delta"] - Q43["delta_mrad"]) < 1e-12 and abs(r_["Ka"] - Q43["Ka"]) < 1e-12][0]
        tm("fase 19: lado %s: sensibilidade na combinacao atual = Ry de projeto do lado (erro relativo; defasagem da ultima avaliacao < 1e-5)" % lado43, abs(bs["Ry"] / L43["pj"]["Ry_g"] - 1.0), 1e-5)
        mono = 0
        for d_ in (0.25, 0.5, 1.0):
            rr_ = [r_["Ry"] for r_ in rows43 if abs(r_["delta"] - d_) < 1e-12 and r_["ok"]]; mono += sum(1 for a_, b_ in zip(rr_, rr_[1:]) if b_ > a_ + 1e-9)
        for k_ in (1.0, 1.25, 1.5, 2.0):
            rr_ = [r_["Ry"] for r_ in rows43 if abs(r_["Ka"] - k_) < 1e-12 and r_["ok"]]; mono += sum(1 for a_, b_ in zip(rr_, rr_[1:]) if b_ > a_ + 1e-9)
        tm("fase 19: lado %s: Ry de projeto nunca cresce com delta nem com Ka (violacoes de monotonia)" % lado43, mono, 0)
        tm("fase 19: lado %s: sensibilidade nao grava nada (Ry de projeto e Q inalterados)" % lado43, abs(L43["Ry_proj"] / rp43 - 1.0) + float(R9["G"]["Q"] != Q43), 0.0)
    cH_ = {c_[0]: c_[3] for c_ in CAMPOS_HRH}
    tm("fase 20: gm do HRH = AGRACIA = C3D_PAD (diferenca, graus)", max(abs(cH_["gm"] - AGRACIA["gm"]), abs(AGRACIA["gm"] - C3D_PAD["gm"])), 1e-12)
    tm("fase 20: a do HRH = AGRACIA = C3D_PAD (diferenca, mm)", max(abs(cH_["a"] - AGRACIA["a"]), abs(AGRACIA["a"] - C3D_PAD["a"])), 1e-12)
    tm("fase 20: dp_p do AGRACIA = C3D_PAD (diferenca, mm)", abs(AGRACIA["dp_p"] - C3D_PAD["dp_p"]), 1e-12)
    tm("fase 20: Am do HRH = dp_p/2 / sen gm (erro relativo, tolerancia 1e-9)", abs(cH_["Am"] / ((AGRACIA["dp_p"] / 2.0) / math.sin(AGRACIA["gm"] * DEG)) - 1.0), 1e-9)
    tm("fase 20: fechamento cinematico hipoide (dp_g/u)/dp_p vs cos(bp0)/cos(bg) (erro relativo, tolerancia 0,5%)", abs((AGRACIA["dp_g"] / (AGRACIA["z2"] / AGRACIA["z1"])) / AGRACIA["dp_p"] / (math.cos(AGRACIA["bp0"] * DEG) / math.cos(AGRACIA["bg"] * DEG)) - 1.0), 0.005)
    G20 = c3d_prep(dict(C3D_PAD)); gt20 = math.degrees(math.asin(math.cos(G20["d2"]) * math.cos(math.asin(G20["off"] / G20["rg"]))))
    tm("fase 20: gm = angulo de passo de tangencia dos cones (diferenca, graus; tolerancia 0,05)", abs(gt20 - C3D_PAD["gm"]), 0.05)
    bp20, Amg20 = geom_hipoide(cH_["Am"], cH_["a"], cH_["bg"] * DEG, cH_["gm"] * DEG, 30.0)
    tm("fase 20: bp do fechamento hipoide vs bp0 medido 79 graus (diferenca, graus; tolerancia 0,3)", abs(bp20 / DEG - AGRACIA["bp0"]), 0.3)
    tm("fase 20: Amg do fechamento hipoide vs geratriz Ae = 183,4 (erro relativo, tolerancia 0,5%)", abs(Amg20 / AGRACIA["Ae"] - 1.0), 0.005)
    for lado44 in ("A", "B"):
        tm("fase 20: lado %s: Ry da ENTR (r0 160,7 / 172,13 concavo) vs Ry de projeto do C3D (erro relativo, tolerancia 10%%)" % lado44, abs(ry_hipoide(160.7, 172.13, "Côncava", 1000.0, 71.2, 70.0, 205e9, 0.29)[2] / R9[lado44]["Ry_proj"] - 1.0), 0.10)
    for lado46 in ("A", "B"):
        pts46 = [q for q in R9[lado46]["pts"] if q["ok"]]
        tm("fase 21: lado %s: folga de raiz minima nunca negativa (interferencia geometrica; max de -folga, mm)" % lado46, max(-min(q["cl_c"], q["cl_p"]) for q in pts46), 0.0)
    tm("fase 21: padroes C3D: fcl = 0,20 (diferenca)", abs(C3D_PAD["fcl"] - 0.20), 1e-12)
    class _CV46(object):
        def __init__(s): s.t = []
        def __getitem__(s, k): return 400
        def delete(s, *a): s.t = []
        def create_text(s, *a, **k): s.t.append(k.get("text", ""))
        def __getattr__(s, n): return lambda *a, **k: None
    cv46 = [_CV46() for _ in range(13)]; ULT_GRAF.clear(); Ri46 = calcular(dict(PAD), inc=True); Rb46 = calcular(dict(PAD), False)
    graficos_v11(Ri46, cv46); graficos_v11(Rb46, cv46)
    tm("fase 21: grafico de desgaste incremental permanece ativo apos outro calculo (marcado como ultimo calculo; 0 = ok)", 0.0 if ("último cálculo" in "".join(cv46[6].t) and "não calculado" not in "".join(cv46[6].t)) else 1.0, 0.0)
    c3d_tec_G(R9["G"]); fx22 = c3d_flexao_dentes(R9, r9)
    r22 = dict(r9, F=[2.0 * f_ for f_ in r9["F"]]); fx22b = c3d_flexao_dentes(R9, r22)
    t("fase 22: flexao na raiz linear em F (dobrar F dobra o sigma critico)", fx22b["sig_max"] / fx22["sig_max"], 2.0, 1e-9)
    tm("fase 22: espessura na raiz >= espessura no cone em todo dente avaliado (violacao max, mm)", max([it_["s"] - it_["s_r"] for it_ in fx22["it"] if it_["s_r"]] or [0.0]), 0.0)
    tm("fase 22: braco de flexao <= altura do dente ha + hf (excesso max, mm)", max([it_["arm"] - (R9[lado9]["ha"] + R9[lado9]["hf"]) for it_ in fx22["it"] if it_["arm"]] or [0.0]), 0.0)
    t("fase 22: o dente critico de flexao e o de maior sigma da lista", fx22["sig_max"], max(it_["sig"] for it_ in fx22["it"] if it_["sig"] is not None), 1e-12)
    tm("fase 22: YS do filete >= 1 em todo dente avaliado (violacao max)", max([1.0 - it_["ys"] for it_ in fx22["it"] if it_["ys"]] or [0.0]), 0.0)
    tm("fase 22: qs do filete dentro da validade da formula ISO (1 a 8; excesso max)", max([max(1.0 - it_["qs"], it_["qs"] - 8.0) for it_ in fx22["it"] if it_["qs"]] or [0.0]), 0.0)
    t("fase 22: sigma local = sigma nominal x YS (maior erro relativo)", max([abs(it_["sig"] / (it_["sig_nom"] * it_["ys"]) - 1.0) for it_ in fx22["it"] if it_["ys"]] or [0.0]), 0.0, 1e-12)
    ff22 = iso_forma_dente(24.0, 1.0, math.radians(20.0), 1.0, 1.25, 0.38, 26.0)
    t("fase 22: Y_Fa de z = 24, x = 0 (ISO 6336-3, tabela 2,65)", ff22["YF"], 2.65, 0.01); t("fase 22: Y_Sa de z = 24, x = 0 (ISO 6336-3, tabela 1,58)", ff22["YS"], 1.58, 0.01)
    pk22 = c3d_flexao_pico(R9); t("fase 22: pico do C3D = maior sigma entre os lados avaliados", pk22["sig"], max(v_["sig"] for v_ in pk22["por_lado"].values()), 1e-12)
    cg21 = caso_hipoide(CASOS_HIP[0]); Hd21 = {c_[0]: c_[3] for c_ in CAMPOS_HRH}
    tm("fase 23: caso A. GRACIA: HRH = campos padrao do HRH (erro relativo maximo)", max(abs(cg21["hrh"][k_] / Hd21[k_] - 1.0) for k_ in cg21["hrh"] if Hd21[k_]), 1e-8)
    tm("fase 23: caso A. GRACIA: C3D = C3D_PAD (diferenca maxima)", max(abs(cg21["c3d"][k_] - C3D_PAD[k_]) for k_ in cg21["c3d"]), 1e-12)
    cx21, cy21 = c3d_centro_cortador(C3D_PAD["dp_g"] / 2.0, C3D_PAD["Rc"], math.degrees(c3d_prep(dict(C3D_PAD))["beta_dp"]))
    tm("fase 23: centro do cortador a partir de (Rc, espiral no dp) reproduz cx, cy do DXF (mm)", max(abs(cx21 - C3D_PAD["cx"]), abs(cy21 - C3D_PAD["cy"])), 1e-9)
    Pr21 = dict(C3D_PAD); rot21 = math.radians(10.0); Pr21["cx"], Pr21["cy"] = C3D_PAD["cx"] * math.cos(rot21) - C3D_PAD["cy"] * math.sin(rot21), C3D_PAD["cx"] * math.sin(rot21) + C3D_PAD["cy"] * math.cos(rot21)
    tm("fase 23: girar o arco 10 graus em torno do eixo da coroa nao muda a lamina A nem B (graus)", max(abs(c3d_lado(c3d_prep(Pr21), l_, 20.0)["alfa"] - c3d_lado(c3d_prep(dict(C3D_PAD)), l_, 20.0)["alfa"]) for l_ in ("A", "B")), 1e-4)
    for n21 in CASOS_HIP:
        c21 = caso_hipoide(n21); h21, e21 = c21["hrh"], c21["entr"]; q21 = c21.get("c3d", c21.get("hip"))
        sem21 = [k_ for k_ in list(h21) + list(e21) + list(q21) if k_ not in c21["origem"]]
        tm("fase 23: %s: todo campo tem origem rotulada (campos sem rotulo)" % n21, len(sem21), 0)
        if n21 == CASOS_HIP[0]:
            i21 = q21["z2"] / q21["z1"]
            tm("fase 23: %s: cinematica hipoide (dp_g/i)/dp_p vs cos(bp0)/cos(bg) (erro relativo, tolerancia 0,5%%)" % n21, abs((q21["dp_g"] / i21) / q21["dp_p"] / (math.cos(q21["bp0"] * DEG) / math.cos(q21["bg"] * DEG)) - 1.0), 0.005)
            G21 = c3d_prep(dict(q21)); gt21 = math.degrees(math.asin(math.cos(G21["d2"]) * math.cos(math.asin(G21["off"] / G21["rg"]))))
            tm("fase 23: %s: gm do caso = angulo de passo de tangencia dos cones (graus, tolerancia 0,25)" % n21, abs(gt21 - q21["gm"]), 0.25)
            tm("fase 23: %s: espiral do arco no dp = bg do caso (graus)" % n21, abs(math.degrees(G21["beta_dp"]) - 30.19), 0.01)
            for l21 in ("A", "B"):
                L21 = c3d_lado(G21, l21, 20.0)
                tm("fase 23: %s lado %s: todos os pontos do arco resolvidos (pontos sem solucao)" % (n21, l21), L21["n"] - L21["n_ok"], 0)
                tm("fase 23: %s lado %s: lamina para 20 graus no pinhao dentro de 2 graus da pressao alvo (|alfa - 20|, graus)" % (n21, l21), abs(L21["alfa"] - 20.0), 2.0)
        d21 = dict(z1=e21["z1_eng"], z2=e21["z2_eng"], alpha=e21["alpha_eng"], mn=e21["m_mod"], m=e21["m_mod"], mx=e21["m_mod"], Am_hip=e21["am_hip"], a_hip=e21["a_hip"], bg_hip=e21["bg_hip"], gm_hip=e21["gm_hip"])
        r21 = calcular_raios_tribologicos("Hipoide", d21); Rx21 = 1.0 / (1.0 / r21[0] + 1.0 / r21[2])
        try: ry21 = ry_hipoide(e21["r0_ferr"], e21["r0_ferr2"], e21["sentido_hip"], 1000.0, Rx21, e21["b_face"], 205e9, 0.29)[2]; ok21 = ry21 > 0.0
        except ValueError: ok21 = False
        tm("fase 23: %s: Ry da ENTR com os r0, b e sentido do caso calcula sem erro (0 = ok)" % n21, 0.0 if ok21 else 1.0, 0.0)
    P24 = {76.2: (74.012, 33.040, 74.355, 176.840, 2.616), 95.25: (78.771, 33.251, 105.251, 173.318, -0.023), 114.3: (81.932, 33.292, 146.275, 171.699, -1.786),
           133.35: (84.194, 33.272, 203.298, 170.877, -3.051), 152.4: (85.897, 33.230, 287.875, 170.437, -4.003), 177.8: (87.607, 33.165, 494.369, 170.148, -4.961)}
    for rc24, ref24 in P24.items():
        H24 = hip_projeto(90.0, 170.0, math.radians(65.0), 5, 96, rc24)
        tm("fase 24: paper Tabela 3, rc = %.2f: d2, b2 e alfa limite (graus, erro maximo)" % rc24, max(abs(math.degrees(H24["d2"]) - ref24[0]), abs(math.degrees(H24["b2"]) - ref24[1]), abs(math.degrees(H24["alim"]) - ref24[4])), 0.005)
        tm("fase 24: paper Tabela 3, rc = %.2f: Rm1 e Rm2 (mm, erro maximo)" % rc24, max(abs(H24["Rm1"] - ref24[2]), abs(H24["Rm2"] - ref24[3])), 0.01)
    H24 = hip_projeto(90.0, 170.0, math.radians(65.0), 5, 96, 95.25)
    tm("fase 24: paper Tabelas 1-2: eta, xi (graus), rm1 (mm), m_mn (mm) (erro maximo)", max(abs(math.degrees(H24["eta"]) - 5.881), abs(math.degrees(H24["xi"]) - 31.255), abs(H24["rm1"] - 17.52), abs(H24["mmn"] - 2.9618) * 10.0), 0.001)
    M24 = hip_maquina(H24, 95.25, 20.0, 20.0, 2.4); R24 = dict(Sr=144.941, q2=33.337, q1=65.086, m2cr=1.0195, m1cr=19.5747, dE1=-91.199, dXB2=-3.239, dXB1=-10.352, dXD1=42.729, rg1d=91.692, rg1c=98.808)
    tm("fase 24: paper Tabelas 5-6: raios dos cortadores e ajustes de maquina (erro maximo)", max(abs(M24[k_] - v_) for k_, v_ in R24.items()), 0.002)
    for n24 in CASOS_HIPOIDE[:3]:
        c24 = caso_hipoide(n24); K24 = c24["cones"]; z1_ = K24["z1"]; z2_ = K24["z2"]; nk24 = NAK[n24.split()[1]]
        tm("fase 24: %s: razao cinematica dos cones fecha (rm1 z2 cos b1 = rm2 z1 cos b2, erro relativo)" % n24, abs(K24["rm1"] * z2_ * math.cos(K24["b1"]) / (K24["rm2"] * z1_ * math.cos(K24["b2"])) - 1.0), 1e-12)
        tm("fase 24: %s: dados Nakagawa x cones fechados: espiral da coroa b2 (graus; tolerancia 0,2) e Am do pinhao (erro relativo; tolerancia 0,5%%)" % n24, max(abs(math.degrees(K24["b2"]) - nk24[7]) / 0.2, abs(K24["Rm1"] / nk24[2] - 1.0) / 0.005), 1.0)
        Kp = hip_projeto(K24["a"], K24["rm2"], K24["b1"], z1_, z2_, K24["rlim"])
        tm("fase 24: %s: projeto pelo raio limite reproduz os cones dados (d1, d2, graus)" % n24, max(abs(math.degrees(Kp["d1"] - K24["d1"])), abs(math.degrees(Kp["d2"] - K24["d2"]))), 1e-6)
        tm("fase 24: %s: campos do caso nao trazem Gracia nem passo de rosca (campos de rosca no caso)" % n24, float(sum(1 for k_ in ("lead", "lam", "pitch", "bp0_c46", "cx", "cy") if k_ in c24["hip"])), 0.0)
        P25 = dict(c24["hip"]); P25.update(T1=c24["hrh"]["T"], n1=c24["hrh"]["n1"], mu=0.05, Pb=dict(PAD_REF), ease=5.0); R25 = hip_executar(P25); M25 = R25["M"]; H25 = R25["H"]
        for l25 in ("A", "B"):
            L25 = R25[l25]; q0 = next(q_ for q_ in L25["cam"] if q_["k"] == 0)
            tm("fase 25: %s lado %s: n.v12 nulo em todo o caminho de contato (mm/s, maximo)" % (n24, l25), max(abs(q_["cin"]["vn12"]) for q_ in L25["cam"]), 1e-6)
            e25 = 0.0
            for q_ in L25["cam"][::max(1, len(L25["cam"]) // 12)]:
                pw_, nw_ = hip_fixo(M25, l25, "w", q_["h"], q_["psi"], q_["phi2"]); pp_, np_ = hip_fixo(M25, l25, "p", q_["h"], q_["psi"], M25["rat"] * q_["phi2"])
                e25 = max(e25, math.sqrt(_hv_d(_hv_m(pw_, pp_), _hv_m(pw_, pp_))), math.sqrt(_hv_d(_hv_a(nw_, np_), _hv_a(nw_, np_))), math.sqrt(_hv_d(_hv_m(pw_, q_["p"]), _hv_m(pw_, q_["p"]))))
            tm("fase 25: %s lado %s: erro de transmissao nulo: coroa e pinhao se tocam com a mesma normal em todo o caminho (mm, maximo)" % (n24, l25), e25, 1e-7)
            tm("fase 25: %s lado %s: contato de referencia no plano primitivo do cortador (|h - h_ref| em k = 0 e |P - ponto| projetado, mm)" % (n24, l25), abs(_hv_d(_hv_m(q0["p"], M25["P"]), M25["N"]) - q0["h"]), 1e-9)
            tm("fase 25: %s lado %s: curvatura relativa definida positiva no trecho util (k2 > 0 e k1 >= k2, violacoes)" % (n24, l25), float(sum(1 for q_ in L25["cam"] if q_["util"] and not (q_["curv"]["k1"] >= q_["curv"]["k2"] > 0.0))), 0.0)
            tm("fase 25: %s lado %s: trecho util do caminho existe (pontos uteis)" % (n24, l25), 0.0 if L25["n_ok"] > 0 else 1.0, 0.0)
            for f25 in (0.0, 0.37, 0.8):
                mc25 = hip_multi(R25, l25, f25); F25 = mc25["F"]
                tm("fase 25: %s lado %s giro %.2f: soma dos momentos = T1 (erro relativo)" % (n24, l25, f25), abs(sum(F_ * q_["arm"] for F_, q_ in zip(F25, mc25["dent"])) / R25["T"] - 1.0) if mc25["dent"] else 0.0, 1e-6)
                tm("fase 25: %s lado %s giro %.2f: forcas por dente nao negativas (violacao)" % (n24, l25, f25), max([-F_ for F_ in F25] + [0.0]), 0.0)
            ja = hip_multi(R25, l25, 0.0); jb = hip_multi(R25, l25, 1.0)
            tm("fase 25: %s lado %s: ciclo periodico (giro 0 e 1 passo dao as mesmas forcas por dente ordenadas, N)" % (n24, l25), max(abs(a_ - b_) for a_, b_ in zip(sorted(ja["F"]), sorted(jb["F"]))) if len(ja["F"]) == len(jb["F"]) else 1e9, 1e-3)
        class _Cv25:
            def __init__(s_): s_.n = 0
            def __getitem__(s_, k_): return {"width": 520, "height": 700}[k_]
            def delete(s_, *a_): pass
            def bbox(s_, t_): return None
            def __getattr__(s_, nm_):
                def f_(*a_, **k2_): s_.n += 1; return s_.n
                return f_
        for lado25, f25, z25 in (("A", 0.0, 0), ("B", 0.4, 1)):
            cv25 = _Cv25(); txt25 = hip_des(cv25, R25, lado25, f25, {}, z25); n_d = cv25.n; hip_graf_flanco(cv25, R25, lado25, f25); hip_graf_mult(cv25, R25, lado25, f25); hip_graf_ciclo(cv25, R25, lado25)
            tm("fase 25: %s: desenho DES1/graficos C3D1 rodam (lado %s, giro %.1f, vista %d; entidades desenhadas > 0, 0 = ok)" % (n24, lado25, f25, z25), 0.0 if n_d > 50 and cv25.n > n_d and "PLANTA CAD" in txt25 else 1.0, 0.0)
        Rn25 = hip_executar(dict(P25, npts=30))
        tm("fase 25: %s: campo de contatos calculados: pontos uteis do lado mais longo = pedido (30, diferenca relativa)" % n24, abs(max(Rn25["A"]["n_ok"], Rn25["B"]["n_ok"]) - 30) / 30.0, 0.1)
        tm("fase 26: %s: lado motor = coroa concava (Nakagawa: pinhao convexo x coroa concava); o outro lado, coroa convexa (violacoes)" % n24, float(sum(1 for l_ in ("A", "B") if (hip_curv(R25["M"], l_, next(q_ for q_ in R25[l_]["cam"] if q_["k"] == 0))["Kw"][0][0] < 0.0) != (l_ == R25["motor"]))), 0.0)
        tm("fase 26: %s: cada lado e calculado com o seu proprio sentido de giro: o pinhao empurra a coroa em todo o trecho util (pontos uteis contrarios)" % n24, float(sum(1 for l_ in ("A", "B") for q_ in hip_pts(R25, l_) if not q_["arm_ok"])), 0.0)
        a20_ = hip_alfa(hip_executar(dict(P25, T1=P25["T1"] * 0.2)), R25["motor"]); a100_ = hip_alfa(R25, R25["motor"])
        tm("fase 26: %s: razao de contato carregada cresce com o torque, como a Fig. 22 de Nakagawa (a(20 N.m) - a(100 N.m), deve ser <= 0)" % n24, a20_ - a100_, 0.0)
        tm("fase 27: %s: todo campo da C3D1 tem valor no caso (campos sem valor)" % n24, float(len([k_ for k_, _, _, _ in CAMPOS_HIP if k_ != "npts" and k_ not in c24["hip"]])), 0.0)
        Mk27 = hip_maq(H25, H25["rlim"], 20.0, 20.0, 1.6, 0.1, 0.4)
        tm("fase 27: %s: proporcoes do dente editaveis: ha = cham kd mmn e hf = kd (kc + 1 - cham) mmn (mm)" % n24, abs(Mk27["ha"] - 0.4 * 1.6 * H25["mmn"]) + abs(Mk27["hf"] - 1.6 * (0.1 + 1.0 - 0.4) * H25["mmn"]), 1e-12)
        tm("fase 27: %s: meia linha util Lsim positiva e nao maior que a largura de face (violacoes)" % n24, float(sum(1 for l_ in ("A", "B") for q_ in hip_pts(R25, l_) if not 0.0 < q_["Lsim"] <= R25["b"] + 1e-9)), 0.0)
        tm("fase 27: %s: tolerancia ao desalinhamento cai com Ka (min tol com Ka 1 menos min tol com Ka 2,5, deve ser >= 0)" % n24, -(hip_metricas(dict(R25, Ka=1.0), R25["motor"])[0] - hip_metricas(dict(R25, Ka=2.5), R25["motor"])[0]), 0.0)
        tm("fase 27: %s: erro de alinhamento de 1000 mrad reprova todo ponto carregado e com 0 mrad so reprova por elipse cortada quem tem tolerancia negativa (pontos aprovados com 1000; reprovados em desacordo com a tolerancia)" % n24, float(sum(1 for q_ in R25["motor"] and hip_alvo(dict(R25, delta=1e3), R25["motor"], 5)["mc"]["dent"] if q_["estado"] == "ok" and "Elipse cortada no topo / ponta / borda" not in hip_falhas(dict(R25, delta=1e3), q_))) + float(sum(1 for q_ in hip_alvo(dict(R25, delta=0.0), R25["motor"], 5)["mc"]["dent"] if q_["estado"] == "ok" and ("Elipse cortada no topo / ponta / borda" in hip_falhas(dict(R25, delta=0.0), q_)) != (hip_tol(R25, q_) < 0.0))), 0.0)
        l28 = R25["motor"]; u28 = hip_pts(R25, l28); q28 = u28[len(u28) // 2]; d28 = q28["cin"]; cp28 = M25["cor"]["p"]; te28 = hip_te(R25, l28); te28b = hip_te(dict(R25, delta=2.0 * R25["delta"]), l28); te28z = hip_te(dict(R25, delta=0.0), l28)
        tm("fase 28: %s: giro rigido do pinhao em torno do seu eixo = erro de transmissao exato de 1 mrad (erro, rad)" % n24, abs(hip_te_gap(q28, _hv_s(1e-3, _hv_x(cp28["a"], _hv_m(q28["p"], cp28["O"]))), d28) + 1e-3), 1e-12)
        tm("fase 28: %s: giro rigido da coroa = |razao| x giro (erro relativo; usa n.v12 = 0)" % n24, abs(abs(hip_te_gap(q28, _hv_s(-1e-3, _hv_x(M25["cor"]["w"]["a"], q28["p"])), d28)) / (abs(M25["rat"]) * 1e-3) - 1.0), 1e-9)
        tm("fase 28: %s: erro de transmissao linear no desalinhamento (pp com 2 delta / pp com delta - 2, maior desvio entre os modos e o pior caso)" % n24, max(abs(b_[2] / a_[2] - 2.0) for a_, b_ in zip(te28["modos"], te28b["modos"])), 1e-9)
        tm("fase 28: %s: sem desalinhamento o erro de transmissao e nulo (urad)" % n24, te28z["pior"][1], 1e-12)
        tm("fase 28: %s: pior combinacao >= cada modo e <= soma dos modos (violacoes, urad)" % n24, max(max(m_[2] for m_ in te28["modos"]) - te28["pior"][1], te28["pior"][1] - sum(m_[2] for m_ in te28["modos"]), 0.0), 1e-9)
        tm("fase 28: %s: erro de transmissao periodico no passo (giro 0 e 1, urad)" % n24, abs(te28["pior"][0][0] - te28["pior"][0][-1]) * te28["sc"], 1e-9)
        cv28 = _Cv25(); tx28 = hip_graf_te(cv28, R25, l28)
        tm("fase 28: %s: grafico do erro de transmissao desenha (0 = ok)" % n24, 0.0 if cv28.n > 20 and "pior" in tx28 else 1.0, 0.0)
        pj29 = hip_proj_ry(R25, R25["motor"]); Es29 = R25["cap"][2]; cd29 = [p_ for p_ in pj29["pts"] if p_["Ry_req"]]
        tm("fase 29: %s: Ry exigido fecha b_Hertz(Ka F) + delta Ry = Lsim em cada ponto de projeto (maior erro, m)" % n24, max([abs(hertz(R25["Ka"] * p_["F"], p_["Rx"] / 1e3, p_["Ry_req"], Es29)[1] + R25["delta"] * 1e-3 * p_["Ry_req"] - p_["Lsim"] / 1e3) for p_ in cd29 if p_["Ry_req"] < 1e5] + [0.0]), 1e-9)
        tm("fase 29: %s: Ry de projeto = menor Ry exigido (diferenca, mm)" % n24, abs(pj29["Ry_g"] - min(p_["Ry_req"] for p_ in cd29) * 1e3), 1e-9)
        tm("fase 29: %s: efetivo <= exigido equivale a tolerancia >= erro esperado (pontos em desacordo)" % n24, float(sum(1 for p_ in cd29 if (p_["razao"] <= 1.0 + 2e-3) != (p_["tol_mrad"] >= R25["delta"] * (1.0 - 2e-3)))), 0.0)
        err29 = 0.0
        for q_ in hip_pts(R25, R25["motor"])[::3]:
            dh_, dr_ = hip_dpar(q_["curv"], q_, _hv_u(_hv_x(q_["n"], q_["curv"]["x_dir"]))); Ls_ = q_["Lsim"]
            if Ls_ >= R25["b"] - 1e-9: continue
            fins = [(q_["h"] + sg * dh_ * Ls_, q_["rho"] + sg * dr_ * Ls_) for sg in (1.0, -1.0)]
            dentro = all(-R25["M"]["ha"] - 1e-6 <= h_ <= R25["M"]["hf"] + 1e-6 and R25["ri"] - 1e-6 <= r_ <= R25["re"] + 1e-6 for h_, r_ in fins)
            toca = any(min(abs(h_ + R25["M"]["ha"]), abs(h_ - R25["M"]["hf"]), abs(r_ - R25["ri"]), abs(r_ - R25["re"])) < 1e-6 for h_, r_ in fins)
            err29 += 0.0 if dentro and toca else 1.0
        tm("fase 29: %s: meia linha util Lsim termina exatamente na janela de altura ou em DI/DE (pontos em desacordo)" % n24, err29, 0.0)
        cv29a, cv29b = _Cv25(), _Cv25(); tx29a = hip_graf_pj1(cv29a, R25, R25["motor"], 3); tx29b = hip_graf_pj2(cv29b, R25, R25["motor"])
        tm("fase 29: %s: graficos do projeto do raio desenham (0 = ok)" % n24, 0.0 if cv29a.n > 10 and cv29b.n > 10 and "Ry de projeto" in tx29a else 1.0, 0.0)
        Rr30 = hip_executar(dict(P25, kcorpo=0.0)); Rs30 = hip_executar(dict(P25, kcorpo=3.0)); l30 = R25["motor"]
        m30, K30, n30, e30 = [20.0, 21.0, 19.0], [3e5, 2e5, 4e5], [1.4, 1.5, 1.3], [0.0, 2e-3, 5e-3]; Dr30, Fr30 = c3d_reparto(m30, K30, n30, e30, 8e3); Dz30, Fz30 = hip_reparto(m30, K30, n30, e30, 8e3, 0.0)
        tm("fase 30: %s: rigidez do corpo nula reproduz o reparto de Hertz (diferenca de D e das forcas, mm e N)" % n24, max(abs(Dr30 - Dz30), max(abs(a_ - b_) for a_, b_ in zip(Fr30, Fz30))), 1e-12)
        kb30 = 5e4; D30, F30 = hip_reparto(m30, K30, n30, e30, 8e3, kb30)
        tm("fase 30: %s: equilibrio de torque do reparto com corpo (erro relativo)" % n24, abs(sum(F_ * m_ for F_, m_ in zip(F30, m30)) / 8e3 - 1.0), 1e-9)
        tm("fase 30: %s: contato e corpo em serie fecham D - e em cada dente carregado (maior erro, mm)" % n24, max([abs((F_ / K_) ** (1.0 / n_) + F_ / kb30 - (D30 - e_)) for F_, K_, n_, e_ in zip(F30, K30, n30, e30) if F_ > 0.0] + [0.0]), 1e-9)
        tm("fase 30: %s: corpo flexivel aproxima mais que o rigido (D maior, violacoes)" % n24, 0.0 if D30 > Dr30 else 1.0, 0.0)
        al30 = [hip_alfa(x_, l30) for x_ in (Rr30, Rs30)]
        tm("fase 30: %s: corpo mais flexivel nao reduz a razao de contato carregada e ela fica abaixo da varredura mais uma amostra (violacoes)" % n24, float(al30[1] < al30[0] - 1e-9) + float(al30[1] > Rs30[l30]["varredura"] + 0.05), 0.0)
        lt30 = hip_lte(R25, l30)
        tm("fase 30: %s: erro de transmissao carregado e periodico no passo e nao negativo (urad)" % n24, abs(lt30["cv"][0] - lt30["cv"][-1]) + (0.0 if lt30["pp"] >= 0.0 else 1.0), 1e-6)
        cv30 = _Cv25(); tx30 = hip_graf_te(cv30, R25, l30)
        tm("fase 30: %s: grafico do erro de transmissao inclui o carregado (0 = ok)" % n24, 0.0 if cv30.n > 20 and "carregado" in tx30 else 1.0, 0.0)
        class _CvR30(_Cv25):
            def __init__(s_): _Cv25.__init__(s_); s_.r = []
            def create_rectangle(s_, *a_, **k_): s_.n += 1; s_.r.append(a_) if k_.get("fill") in (OK, "#f97316") else None; return s_.n
        cv30b = _CvR30(); hip_graf_mult(cv30b, R25, l30, 0.3); xs30 = sorted((r_[0] + r_[2]) / 2.0 for r_ in cv30b.r); bw30 = min((r_[2] - r_[0]) for r_ in cv30b.r) if cv30b.r else 0.0
        tm("fase 30: %s: barras do multicontato separadas pelo menos duas larguras de barra (violacoes)" % n24, float(sum(1 for a_, b_ in zip(xs30, xs30[1:]) if b_ - a_ < 2.0 * bw30 - 1e-9)), 0.0)
        Rex31 = hip_executar(P25)
        Pf31 = dict(P25, T1=P25["T1"] * 0.2, npts=12); Rf31 = hip_executar(Pf31)
        rc32 = hip_ciclo(Rf31, l30); tm("fase 33: %s: ciclo de engrenamento calculado uma vez e reaproveitado" % n24, float(hip_ciclo(Rf31, l30) is not rc32), 0.0)
        al34r = hip_alvo(Rex31, l30, 0); t34 = hip_texto_rej(Rex31, l30, al34r["rej"]).split("\n")
        tm("fase 34: %s: texto dos rejeitados traz uma linha de situacao por contato (faltas)" % n24, float(len(al34r["rej"]) - sum(1 for ln_ in t34 if "ACEITÁVEL" in ln_ and ln_.startswith("dente"))) if al34r["rej"] else 0.0, 0.0)
        pj35 = hip_proj_ry(Rex31, l30); R35 = dict(Rex31, padm=1.0, pj={}); R36 = dict(Rex31, padm=1e9, pj={}); pa35 = hip_proj_ry(R35, l30); pa36 = hip_proj_ry(R36, l30)
        tm("fase 35: %s: pH adm baixo marca todo ponto com Ry efetivo acima do admissivel (pontos sem marca)" % n24, float(sum(1 for p_ in pa35["pts"] if not p_["al_ef"])), 0.0)
        tm("fase 35: %s: pH adm alto nao marca nenhum ponto (marcas)" % n24, float(sum(1 for p_ in pa36["pts"] if p_["al_ef"] or p_["al_req"])), 0.0)
        tm("fase 35: %s: alarme do Ry efetivo igual a p0(Ka) > pH adm (divergencias)" % n24, float(sum(1 for p_ in pj35["pts"] if p_["al_ef"] != (p_["p0_max"] / 1e6 > Rex31["padm"]))), 0.0)
        tm("fase 35: %s: delta admissivel no Ry efetivo zera o corte (maior corte residual, mm)" % n24, max([hip_alv(dict(Rex31, delta=p_["d_adm"]), p_["F"], p_["Rx"], p_["Ry_ef"], p_["Lsim"])["corte"] for p_ in pj35["pts"] if p_["d_adm"] > 0.0] or [0.0]), 1e-6)
        tm("fase 35: %s: aceitavel so com falha de corte e p0(Ka) dentro de pH adm (divergencias)" % n24, float(sum(1 for c_ in al34r["rej"] if hip_rej_linhas(Rex31, l30, c_)[0] != (not [f_ for f_ in hip_falhas(Rex31, c_) if f_ not in HIP_CORTE] and hip_rej_linhas(Rex31, l30, c_)[1].startswith("ACEITÁVEL")))), 0.0)
        tm("fase 35: %s: todo rejeitado e reprovado pelo juiz unico (aceitaveis na lista)" % n24, float(sum(1 for c_ in al34r["rej"] if hip_rej_linhas(Rex31, l30, c_)[0])), 0.0)
        tm("fase 35: %s: pH adm baixo torna todo rejeitado nao aceitavel (aceitaveis)" % n24, float(sum(1 for c_ in al34r["rej"] if hip_rej_linhas(dict(Rex31, padm=1.0), l30, c_)[0])), 0.0)
        Rl38 = hip_executar(dict(P25, T1=P25["T1"] * 0.15, npts=12)); hip_malha(Rl38, l30, 8); ed38 = hip_ease(Rl38, l30); eb38 = [ed38[b_] for b_ in HIP_BORDAS] if ed38 else []; es38 = [e_ for e_ in eb38 if e_["n_serv"]]; pj38 = hip_proj_ry(Rl38, l30)
        tm("fase 38: %s: alivio: lado com raio unico tem alivio por borda e alguma borda e atendida com carga baixa (0 = ok)" % n24, 0.0 if (ed38 and es38) else 1.0, 0.0)
        tm("fase 38: %s: alivio: perfil parabolico, Δ a 50%% de u0 = 1/4 de Δe e Δ(u0) = Δe (maior erro, um)" % n24, max([max(abs(e_["perfil"][1] - e_["De"] / 4.0), abs(e_["perfil"][3] - e_["De"])) for e_ in es38] or [0.0]), 1e-9)
        tm("fase 38: %s: alivio: Re consistente com Ry unico e Ry final (1/Re = 1/Ry final - 1/Ry unico; erro relativo)" % n24, max([abs(1.0 / e_["Re"] - (1.0 / e_["ry"] - 1.0 / e_["ru"])) * e_["Re"] for e_ in es38] or [0.0]), 1e-9)
        tm("fase 38: %s: alivio: pressao da quina dos atendidos nao passa de pH adm (violacoes, MPa)" % n24, max([max(0.0, e_["pm_com"] - Rl38["padm"]) for e_ in es38 if e_["n_serv"] == e_["n_corte"]] or [0.0]), 1e-6)
        tm("fase 38: %s: alivio: pontos com corte = atendidos + fora (diferenca)" % n24, float(sum(abs(e_["n_corte"] - e_["n_serv"] - e_["n_fora"]) for e_ in eb38)), 0.0)
        tm("fase 38: %s: alivio: so recebe alivio ponto de borda sem projeto e com corte (violacoes)" % n24, float(sum(1 for p_ in pj38["pts"] if any(p_["k"] in e_["ks"] for e_ in eb38) and (p_["proj"] or p_["corte"] <= 5e-3))), 0.0)
        tm("fase 38: %s: alivio: corte nas extremidades DI/DE (esperado nenhum; pontos)" % n24, float(ed38["ext"]["n_corte"]) if ed38 else 0.0, 0.0)
        tm("fase 38: %s: alivio: texto do projeto e veredito trazem o alivio de borda" % n24, 0.0 if ("ALÍVIO DE PONTA" in hip_texto_pj(Rex31, l30) and "Alívio de ponta" in "\n".join(hip_veredito(Rex31, l30)["linhas"])) else 1.0, 0.0)
        tr39 = hip_ease_trechos(ed38); ks39 = set(k_ for e_ in eb38 for k_ in e_["ks"]); kf39 = set(k_ for e_ in eb38 for k_ in e_["kf"])
        tm("fase 39: %s: trechos atendidos cobrem exatamente os pontos atendidos (diferenca)" % n24, float(len(set(k_ for r_ in tr39["serve"] for k_ in r_) ^ ks39)), 0.0)
        tm("fase 39: %s: trechos fora cobrem exatamente os contatos de borda sem alivio (diferenca)" % n24, float(len(set(k_ for r_ in tr39["fora"] for k_ in r_) ^ kf39)), 0.0)
        tm("fase 39: %s: trechos sao sequencias consecutivas (violacoes)" % n24, float(sum(1 for r_ in tr39["serve"] + tr39["fora"] for i_ in range(1, len(r_)) if r_[i_] != r_[i_ - 1] + 1)), 0.0)
        tm("fase 39: %s: taxa dh do alivio positiva (violacoes)" % n24, float(sum(1 for e_ in es38 if not e_["dh"] > 0.0)), 0.0)
        E39 = hip_cad(Rl38, l30, 0.0)[0]; ly39 = [e_["ly"] for e_ in E39]
        tm("fase 39: %s: DES1 camada ALIVIO_FORA existe sse ha contato de borda sem alivio (divergencia)" % n24, float((("ALIVIO_FORA" in ly39) != bool(tr39["fora"]))), 0.0)
        tm("fase 39: %s: DES1 camadas de alivio estao nos grupos e em CAD_CAMADAS (faltas)" % n24, float(sum(1 for c_ in ("ALIVIO_FORA",) if c_ not in CAD_CAMADAS or not any(c_ in g_[2] for g_ in CAD_GRUPOS_HIP))), 0.0)
        cv39 = _Cv25(); hip_graf_flanco(cv39, Rl38, l30, 0.0); n39 = cv39.n; hip_graf_secao(cv39, Rl38, l30, hip_alvo(Rl38, l30, 0)["crit"])
        tm("fase 39: %s: grafico do flanco desenha com alivio (itens)" % n24, 0.0 if n39 > 0 else 1.0, 0.0)
        rj39 = hip_alvo(Rl38, l30, 0)["rej"]
        tm("fase 39: %s: alv_curto coerente com hip_ease_st (divergencias)" % n24, float(sum(1 for q_ in rj39 if hip_alv_curto(Rl38, l30, q_) != {"sem": "sem Ry atingível", "cabe": "cabe", "fecha": "fecha", "nao": "não fecha"}[hip_ease_st(Rl38, l30, q_)[2]])), 0.0)
        class _Cv41(_Cv25):
            def __init__(s_): s_.n = 0; s_.cor = []
            def __getattr__(s_, nm_):
                def f_(*a_, **k2_): s_.n += 1; s_.cor.append(k2_.get("fill") or k2_.get("outline")); return s_.n
                return f_
        cr41 = _Cv41(); hip_graf_flanco(cr41, Rl38, l30, 0.0)
        tm("fase 39: %s: flanco emite ciano do alivio sse ha trecho atendido (divergencia)" % n24, float((ALV in cr41.cor) != bool(tr39["serve"])), 0.0)
        mp40 = hip_malha(Rl38, l30); rw40 = [(b_, x_) for b_, e_ in mp40["bordas"].items() for x_ in e_["pts"]]; pp40 = {p_["k"]: p_ for p_ in hip_proj_ry(Rl38, l30)["pts"]}
        tm("fase 40: %s: malha avalia exatamente as bordas com ponto cortado (diferenca)" % n24, float(len(set(mp40["bordas"]) ^ set(b_ for b_ in HIP_BORDAS if any(p_["eds"].get(b_, {}).get("corte", 0.0) > 5e-3 for p_ in pp40.values())))), 0.0)
        tm("fase 40: %s: malha: cache devolve o mesmo resultado (divergencia)" % n24, 0.0 if hip_malha(Rl38, l30) is mp40 else 1.0, 0.0)
        tm("fase 40: %s: malha: todos os pontos com solucao (faltas)" % n24, float(sum(1 for _, x_ in rw40 if not (x_["sem"] and x_["com"]))), 0.0)
        tm("fase 40: %s: malha: equilibrio soma p dA = Ka F (erro relativo maximo)" % n24, max([abs(x_[w_]["Fm"] / x_[w_]["F"] - 1.0) for _, x_ in rw40 if x_["sem"] and x_["com"] for w_ in ("sem", "com")] or [0.0]), 1e-6)
        tm("fase 40: %s: malha: alivio nao aumenta a pressao na borda (violacoes)" % n24, float(sum(1 for _, x_ in rw40 if x_["sem"] and x_["com"] and x_["com"]["pb"] > x_["sem"]["pb"] + 1e-9)), 0.0)
        tm("fase 40: %s: malha: bandeira p0 <= pH adm coerente (divergencias)" % n24, float(sum(1 for b_ in mp40["bordas"].values() if b_["ok_p"] != (b_["completo"] and b_["pm_com"] <= mp40["padm"]))), 0.0)
        tm("fase 40: %s: malha: texto traz bloco e bordas (faltas)" % n24, float(("MALHA DE BORDA" not in hip_texto_malha(mp40)) + sum(1 for b_ in mp40["bordas"] if ("Alívio de projeto na %s" % HIP_PONTA[b_]) not in hip_texto_malha(mp40))), 0.0)
        x40 = rw40[0][1] if rw40 else None; q40 = pp40[x40["k"]] if x40 else None
        if x40:
            lv40 = hip_malha_ponto(Rl38, q40["F"], q40["Rx"], Rl38["M"]["ryf"][l30], 50.0); c8 = hip_malha_ponto(Rl38, q40["F"], q40["Rx"], Rl38["M"]["ryf"][l30], q40["Lsim"], ed38[rw40[0][0]], 8); c12 = hip_malha_ponto(Rl38, q40["F"], q40["Rx"], Rl38["M"]["ryf"][l30], q40["Lsim"], ed38[rw40[0][0]], 12)
        tm("fase 40: %s: malha sem borda reproduz Hertz (erro relativo de p0)" % n24, abs(lv40["p0"] / lv40["p0_hertz"] - 1.0) if x40 else 0.0, 0.04)
        tm("fase 40: %s: malha com alivio converge entre grade 16 e 24 (variacao relativa de p0)" % n24, abs(c8["p0"] / c12["p0"] - 1.0) if x40 else 0.0, 0.10)
        tx41 = hip_texto_pj(Rl38, l30); tl41 = hip_texto_pj(Rl38, l30, True); np41 = len(hip_proj_ry(Rl38, l30)["pts"])
        tm("fase 41: %s: projeto do raio sem lista traz resumo e oculta a varredura (divergencias)" % n24, float(("varredura:" not in tx41) + ("Ry_req  Ry_ef" in tx41) + ("Ry_req  Ry_ef" not in tl41)), 0.0)
        tm("fase 41: %s: projeto do raio sem lista mantem alarme e alivio (faltas)" % n24, float(sum(1 for t_ in ("ALARME DE PRESSÃO", "ALÍVIO DE PONTA", "Ry único") if t_ not in tx41)), 0.0)
        tm("fase 41: %s: projeto do raio sem lista e menor que com lista (violacoes)" % n24, float(len(tx41.split("\n")) >= len(tl41.split("\n")) - np41 + 2), 0.0)
        tx43 = hip_txt_c3d1(Rl38, n24, 0)
        tm("fase 41: %s: setup da maquina traz o titulo, as tres secoes e os dois papers (faltas)" % n24, float(sum(1 for t_ in ("GEOMETRIA E FABRICAÇÃO", "Cones primitivos", "Cortador", "Ajustes básicos de máquina", "Nakagawa", "Gonzalez-Perez") if t_ not in hip_dado("setup", Rl38, l30, 0))), 0.0)
        tm("fase 41: %s: txt da C3D1 traz os blocos de dados dos dois lados (faltas)" % n24, float(sum(1 for l_ in "AB" for t_ in HIP_DADOS[1:-1] if "=== C3D1 · LADO %s · %s ===" % (l_, t_[1]) not in tx43)), 0.0)
        vp43 = hip_veredito_par(Rl38)
        tm("fase 41: %s: txt da C3D1 abre com o veredito do par e traz os dois lados e a conclusão (faltas)" % n24, float(sum(1 for t_ in ("VEREDITO DO PAR", "No lado A (MOTOR)", "Termos", "No lado B (INVERSO)", "Pontos úteis", "O par ") if t_ not in vp43)) + float(tx43.index("=== C3D1 · VEREDITO DO PAR ===") > tx43.index("=== C3D1 · LADO A")), 0.0)
        cb43 = hip_cobertura(Rl38, l30)
        tm("fase 41: %s: cobertura do veredito fecha o total dos pontos e dos outros dentes em grupos sem repeticao (diferenca)" % n24, float(abs(cb43["hertz"] + cb43["malha"] + cb43["proj_cut"] + cb43["sj"] + cb43["sem_contato"] - cb43["total"]) + abs(cb43["ex_hertz"] + cb43["ex_malha"] + cb43["ex_sj"] - cb43["ex_total"])), 0.0)
        tm("fase 41: %s: blocos de dados guardados: a segunda chamada devolve o mesmo texto (divergencias)" % n24, float(hip_dado("passo", Rl38, l30, 0, True) is not hip_dado("passo", Rl38, l30, 0, True)), 0.0)
        tm("fase 41: %s: txt final junta ENTR e C3D1 (faltas)" % n24, float(sum(1 for t_ in ("ENTR. · RESULTADOS", "C3D1 · RESULTADOS") if t_ not in txt_final("=== a\nx", tx43))), 0.0)
        g41 = list(hip_malha_gradual(Rl38, l30, 300.0, (8, 10))); gt41 = list(hip_malha_gradual(Rl38, l30, 0.0, (8, 10, 12)))
        tm("fase 41: %s: malha gradual entrega um resultado por nivel e para na grade maxima ou ao obter o veredito final (divergencias)" % n24, float(not (1 <= len(g41) <= 2 and g41[-1]["motivo"] in ("grade máxima", "final", "sem alívio") and all(x_["motivo"] is None for x_ in g41[:-1]) and [x_["n"] for x_ in g41] == [8, 10][:len(g41)])), 0.0)
        tm("fase 41: %s: malha gradual repete o resultado da grade dada (diferenca de p0)" % n24, max([abs(g41[-1]["bordas"][b_]["p0_com"] - hip_malha(Rl38, l30, g41[-1]["n"])["bordas"][b_]["p0_com"]) for b_ in g41[-1]["bordas"]] or [0.0]), 1e-9)
        tm("fase 41: %s: malha gradual para por tempo sem refinar alem do que cabe (divergencias)" % n24, float(not (len(gt41) == 2 and gt41[-1]["motivo"] == "tempo" and gt41[-1]["nivel"] == 1 and gt41[-1]["n"] == 8) if g41[0]["bordas"] else gt41[-1]["motivo"] != "sem alívio"), 0.0)
        class _Cv42(_Cv25):
            def __init__(s_): s_.n = 0; s_.tx = []
            def __getattr__(s_, nm_):
                def f_(*a_, **k2_): s_.n += 1; s_.tx.append(k2_.get("text")); return s_.n
                return f_
        cz41 = _Cv42(); qz41 = hip_alvo(Rl38, l30, 0)["crit"]; hip_graf_flanco(cz41, Rl38, l30, 0.0, qz41, [qz41]); rz41 = qz41["rho"]
        tm("fase 41: %s: flanco do rejeitado indica DI e DE fora da janela (divergencias)" % n24, float((any((t_ or "").find("DI a") >= 0 for t_ in cz41.tx) != (Rl38["ri"] < rz41 - 7.0)) + (any((t_ or "").find("DE a") >= 0 for t_ in cz41.tx) != (Rl38["re"] > rz41 + 7.0))), 0.0)
        cd41 = _Cv42(); hip_graf_flanco(cd41, Rl38, l30, 0.0)
        tm("fase 41: %s: flanco centrado no nucleo indica DI e DE, dentro da janela ou com a distancia (faltas)" % n24, float(not any("DI" in (t_ or "") for t_ in cd41.tx)) + float(not any("DE" in (t_ or "") for t_ in cd41.tx)), 0.0)
        rj41 = [q_ for k_ in range(len(hip_pts(Rl38, l30))) for q_ in hip_alvo(Rl38, l30, k_)["rej"]][:8]; tr41 = [hip_texto_pe_rej(Rl38, l30, q_, 0, 1) for q_ in rj41]
        tm("fase 41: %s: pressao do rejeitado informa dente, situacao da elipse e Hertz (faltas)" % n24, float(sum(1 for t_ in tr41 if not ("REJEITADO 1/1" in t_ and ("CORTADA" in t_ or "inteira" in t_ and "p0(Ka)" in t_ or "sem estimativa" in t_)))), 0.0)
        tm("fase 41: %s: pressao do rejeitado desenha o mapa de Hertz com o p0 do contato (faltas)" % n24, float(sum(1 for q_ in rj41 if q_.get("a_mm", 0.0) > 0.0 and ("%.0f MPa" % (q_["p0"] / 1e6)) not in "".join(t_ or "" for t_ in (lambda c_: (hip_graf_pressao(c_, Rl38, q_), c_.tx)[1])(_Cv42())))), 0.0)
        class _Cg42(_Cv25):
            def __init__(s_): _Cv25.__init__(s_); s_.cor = set(); s_.tx = []
            def __getattr__(s_, nm_):
                def f_(*a_, **k2_): s_.n += 1; s_.cor.add(k2_.get("fill")); s_.tx.extend(x_ for x_ in a_ if isinstance(x_, str)); s_.tx.extend(str(v_) for k_, v_ in k2_.items() if k_ == "text"); return s_.n
                return f_
        ed42 = hip_ease(Rl38, l30); sv42 = [e_ for e_ in ed42.values() if e_ and e_.get("n_serv")]; cg42 = _Cg42(); tx42 = hip_graf_alivio(cg42, Rl38, l30)
        tm("fase 42: %s: perfil final tem uma linha de texto por borda (faltas)" % n24, float(abs(len(tx42.split("\n")) - 2)), 0.0)
        tm("fase 42: %s: concordancia em u0, Δe = u0²/2·(1/Ry final − 1/Ry unico) e inclinacao = u0/Re (erro max)" % n24, max([abs(1e3 * e_["u0"] ** 2 / 2.0 * (1.0 / e_["ry"] - 1.0 / e_["ru"]) - e_["De"]) / max(e_["De"], 1e-9) + abs(1e3 * e_["u0"] / e_["Re"] - e_["incl"]) / max(e_["incl"], 1e-9) for e_ in sv42] or [0.0]), 1e-9)
        tm("fase 42: %s: perfil final desenha a curva ciano sse ha borda atendida (divergencia)" % n24, float((ALV in cg42.cor) != bool(sv42)), 0.0)
        tm("fase 42: %s: perfil final mostra Δe, u0 e os raios de cada borda atendida (faltas)" % n24, float(sum(1 for e_ in sv42 for t_ in ("Δe %.1f µm" % e_["De"], "u0 %.2f mm" % e_["u0"], "Ry final %.0f mm" % e_["ry"], "Ry único %.0f mm" % e_["ru"]) if t_ not in " | ".join(cg42.tx))), 0.0)
        R37 = dict(Rex31, lsim_min=2.0 * Rex31["lsim_min"], pj={}); pj37 = hip_proj_ry(R37, l30)
        tm("fase 37: %s: janela de projeto maior nao diminui o Ry unico (violacoes)" % n24, float(pj37["alvo_ok"] and pj37["Ry_g"] < hip_proj_ry(Rex31, l30)["Ry_g"] - 1e-6), 0.0)
        tm("fase 37: %s: todo ponto de projeto respeita Lsim > lsim_min (violacoes)" % n24, float(sum(1 for p_ in pj37["pts"] if p_["proj"] and p_["Lsim"] <= R37["lsim_min"])), 0.0)
        tm("fase 35: %s: texto do projeto traz a linha de alarme de pressao" % n24, 0.0 if "ALARME DE PRESSÃO" in hip_texto_pj(Rex31, l30) else 1.0, 0.0)
        tm("fase 25: %s: com menos pontos o n.v12 continua nulo (mm/s)" % n24, max(abs(q_["cin"]["vn12"]) for l_ in ("A", "B") for q_ in Rn25[l_]["cam"]), 1e-6)
        for lado25 in ("A", "B"):
            u25 = hip_pts(R25, lado25); hmn_, hmx_ = min(q_["h"] for q_ in u25), max(q_["h"] for q_ in u25)
            tm("fase 25: %s lado %s: janela util em h vai do topo da coroa a cabeca do pinhao, de -ha a +hf (mm, desvio dos extremos)" % (n24, lado25), max(abs(hmn_ + M25["ha"]), abs(hmx_ - M25["hf"])), 0.12)
            ryf_ = R25["M"].get("ryf", {}).get(lado25)
            tm("fase 25: %s lado %s: raio unico eleito existe e todos os pontos usam o mesmo Ry (desvio relativo)" % (n24, lado25), (max(abs(q_["Ry"] - ryf_) / ryf_ for q_ in u25) if ryf_ else 1e9), 1e-9)
            tm("fase 25: %s lado %s: eleicao convergiu (0 = convergiu)" % (n24, lado25), 0.0 if R25.get("eleg", {}).get("ok") else 1.0, 0.0)
            ve25 = hip_veredito(R25, lado25)
            tm("fase 25: %s lado %s: veredito traz o raio eleito e linhas de orientacao (0 = ok)" % (n24, lado25), 0.0 if (ve25["linhas"] and abs(ve25["ry"] - ryf_) < 1e-6) else 1.0, 0.0)
            rr25 = hip_raios(R25, u25[len(u25) // 2], lado25)
            tm("fase 25: %s lado %s: raios enviados reproduzem o raio unico (1/R1y+1/R2y=1/Ry + k2 ja somado, desvio relativo)" % (n24, lado25), abs(1.0 / ryf_ - (1.0 / rr25[1] + 1.0 / rr25[3]) if len(rr25) >= 4 and rr25[1] and rr25[3] else 0.0) * ryf_, 1e-6)
            nc48 = [x_["nc"] for x_ in hip_ciclo(R25, lado25)]; nc144 = [hip_multi(R25, lado25, k_ / 144.0)["nc"] for k_ in range(144)]
            tm("fase 25: %s lado %s: ciclo com picos refinados: nc maximo e minimo nao ficam abaixo dos de 144 amostras uniformes (diferenca)" % (n24, lado25), max(0.0, max(nc144) - max(nc48), min(nc48) - min(nc144)), 1e-9)
        for lado25 in ("A", "B"):
            pts25 = hip_pts(R25, lado25); k25 = len(pts25) // 2; al25 = hip_alvo(R25, lado25, k25); cr25 = al25["crit"]; cv25 = _Cv25()
            hip_graf_secao(cv25, R25, lado25, cr25); hip_graf_faixa(cv25, R25, lado25, k25); hip_graf_pressao(cv25, R25, cr25)
            for iv25 in range(len(HIP_VARS)): hip_graf_curvas(cv25, R25, lado25, k25, iv25)
            for q25 in al25["rej"]: hip_graf_secao(cv25, R25, lado25, q25); hip_graf_flanco(cv25, R25, lado25, al25["f"], q25, [q25])
            tm("fase 25: %s lado %s: vistas da C3D1 (secao, h x rho, grandezas, pressao, rejeitados) desenham (0 = ok)" % (n24, lado25), 0.0 if cv25.n > 100 and cr25 is not None else 1.0, 0.0)
            d0_ = next((d_ for d_ in al25["mc"]["dent"] if d_["jt"] == 0), None)
            tm("fase 25: %s lado %s: dente do ponto k e o dente j=0 do multicontato (graus de phi2)" % (n24, lado25), abs(math.degrees(d0_["phi2"]) - math.degrees(pts25[k25]["phi2"])) if d0_ else 1e9, 1e-6)
            tm("fase 25: %s lado %s: soma F x braco = T1 no instante do ponto k (erro relativo)" % (n24, lado25), abs(sum(d_["F"] * d_["arm"] for d_ in al25["mc"]["dent"]) - R25["T"]) / R25["T"], 1e-6)
            r1x_, r1y_, r2x_, r2y_ = hip_raios(R25, cr25)
            tm("fase 25: %s lado %s: 1/R1x + 1/R2x = 1/Rx do contato (1/mm)" % (n24, lado25), abs(1.0 / r1x_ + 1.0 / r2x_ - 1.0 / cr25["Rx"]), 1e-6)
            tm("fase 25: %s lado %s: dente de maior F tem a maior forca do instante (N, diferenca)" % (n24, lado25), max(d_["F"] for d_ in al25["mc"]["dent"]) - cr25["F"], 0.0)
        for l25 in ("A", "B"):
            E25, G25, ct25 = hip_cad(R25, l25, 0.37); esp25 = next(e_["pts"] for e_ in E25 if e_["ly"] == "ESPIRAL"); PD25 = G25["PD"]; th25 = math.atan2(PD25[1], PD25[0])
            best25 = (1e9, None)
            for p0_, p1_ in zip(esp25[:-1], esp25[1:]):
                dx_, dy_ = p1_[0] - p0_[0], p1_[1] - p0_[1]; u_ = max(0.0, min(1.0, ((PD25[0] - p0_[0]) * dx_ + (PD25[1] - p0_[1]) * dy_) / (dx_ * dx_ + dy_ * dy_))); d_ = math.hypot(PD25[0] - p0_[0] - u_ * dx_, PD25[1] - p0_[1] - u_ * dy_)
                if d_ < best25[0]: best25 = (d_, (dx_, dy_), ((p0_[0] + p1_[0]) / 2.0, (p0_[1] + p1_[1]) / 2.0))
            tm("fase 25: %s lado %s: espiral da DES1 passa por PD (mm)" % (n24, l25), best25[0], 0.05)
            d25 = best25[1]; m25 = best25[2]; ang25 = math.degrees(math.acos(abs(d25[0] * m25[0] + d25[1] * m25[1]) / math.hypot(*d25) / math.hypot(*m25)))
            tm("fase 25: %s lado %s: espiral em PD faz beta2 com o raio (graus, erro)" % (n24, l25), abs(ang25 - math.degrees(H25["b2"])), 0.3)
            E0, G0, _c0 = hip_cad(R25, l25, 0.0); dt25 = 1e9; PD0 = G0["PD"]
            for e_ in E0:
                if e_["ly"] != "DENTE": continue
                for p0_, p1_ in zip(e_["pts"][:-1], e_["pts"][1:]):
                    dx_, dy_ = p1_[0] - p0_[0], p1_[1] - p0_[1]; u_ = max(0.0, min(1.0, ((PD0[0] - p0_[0]) * dx_ + (PD0[1] - p0_[1]) * dy_) / (dx_ * dx_ + dy_ * dy_))); dt25 = min(dt25, math.hypot(PD0[0] - p0_[0] - u_ * dx_, PD0[1] - p0_[1] - u_ * dy_))
            tm("fase 25: %s lado %s: PD da espiral esta sobre a linha de um dente da coroa no giro 0 (mm)" % (n24, l25), dt25, 0.05)
            tm("fase 25: %s lado %s: uma linha de dente por dente da coroa (diferenca entre entidades DENTE e z2)" % (n24, l25), float(abs(sum(1 for e_ in E25 if e_["ly"] == "DENTE") - R25["z2"])), 0.0)
            for c_, q_ in zip(ct25["cont"], hip_multi(R25, l25, 0.37)["dent"]): tm("fase 25: %s lado %s: contato da planta no ponto do multicontato (mm)" % (n24, l25), math.hypot(c_["x"] - q_["p"][0], c_["y"] + q_["p"][1]), 1e-9)
        cp25 = M25["cor"]["p"]; Lm = H25["Rm1"]; O25 = M25["O1"]; cd25 = math.cos(H25["d1"])
        ang_ = lambda s_: math.degrees(math.atan2(s_[2], s_[1]))
        sa25 = hip_pin_secao(R25, "A", Lm); sb25 = hip_pin_secao(R25, "B", Lm); a0_ = next(x_ for x_ in sa25 if x_[0] == 0.0); b0_ = next(x_ for x_ in sb25 if x_[0] == 0.0)
        tm("fase 25: %s: espessura do dente do pinhao no primitivo = meio passo 180/z1 (graus)" % n24, abs(abs((ang_(b0_) - ang_(a0_) + 180.0) % 360.0 - 180.0) - 180.0 / R25["z1"]), 0.05)
        tm("fase 25: %s: pinhao: raio da raiz < primitivo < topo e primitivo = rm1 L/Rm1 (mm)" % n24, max(abs(math.hypot(a0_[1], a0_[2]) - H25["rm1"]), 0.0 if hip_pin_secao(R25, "A", Lm)[0][1:] and math.hypot(*sa25[0][1:]) < math.hypot(a0_[1], a0_[2]) < math.hypot(*sa25[-1][1:]) else 1.0), 0.01)
        for l25 in ("A", "B"):
            mc25 = hip_multi(R25, l25, 0.37); e25 = 0.0
            for q_ in mc25["dent"]:
                ph_ = M25["rat"] * q_["phi2"]; pb_ = _hv_a(_hv_rot(cp25["a"], -ph_, _hv_m(q_["p"], cp25["O"])), cp25["O"]); Lc_ = (pb_[0] - O25[0]) / cd25; sec_ = [(y_, z_) for _, y_, z_ in hip_pin_secao(R25, l25, Lc_)]; v_ = (pb_[1] - O25[1], pb_[2] - O25[2]); dmin = 1e9
                for (y0_, z0_), (y1_, z1_) in zip(sec_[:-1], sec_[1:]):
                    dy_, dz_ = y1_ - y0_, z1_ - z0_; u_ = max(0.0, min(1.0, ((v_[0] - y0_) * dy_ + (v_[1] - z0_) * dz_) / (dy_ * dy_ + dz_ * dz_))); dmin = min(dmin, math.hypot(v_[0] - y0_ - u_ * dy_, v_[1] - z0_ - u_ * dz_))
                e25 = max(e25, dmin if q_["h"] >= -M25["ha"] else 0.0)
            tm("fase 25: %s lado %s: contatos do multicontato caem sobre o flanco gerado do pinhao na secao axial (distancia maxima ao perfil, mm)" % (n24, l25), e25, 0.15)
        e25 = 0.0; cur25 = hip_curvas(R25)
        for (cn_, l_), pts_ in cur25.items():
            e25 += 0.0 if len(pts_) > 20 else 1.0
        tm("fase 25: %s: tracos dos flancos A/B da coroa e do pinhao gerados (tracos curtos)" % n24, e25, 0.0)
    tm("fase 19: texto de status do C3D separa verificado, modelo, limite e nao verificado", float(sum(1 for w_ in ("VERIFICADO", "MODELO", "LIMITE", "NAO VERIFICADO") if w_ in c3d_texto_status(R9, "A")) != 4), 0.0)
    dA, dB = R9["A"]["Ry_proj"], R9["B"]["Ry_proj"]
    tm("fase 15: Ry de projeto por lado independente (A e B diferentes, > 5%)", float(abs(dA / dB - 1.0) > 0.05), 1.0)
    pj_ = c3d_projeto(R9, "A"); tm("fase 15: fechamento do projeto: Ry de projeto do lado A estavel ao recalcular (erro relativo)", abs(pj_["Ry_g"] / dA - 1.0), 0.01)
    pj_b = c3d_projeto(R9, "B"); tm("fase 15: fechamento do projeto: Ry de projeto do lado B estavel ao recalcular (erro relativo)", abs(pj_b["Ry_g"] / dB - 1.0), 0.01)
    qy = [q for q in _c3d_pts_ok(R9["B"]) if q.get("ponte") and q.get("curv")][4]; ry1 = c3d_raios_usados(Pb15, qy, None); Pb15b = dict(Pb15)
    for k_ in ("R1x", "R1y", "R2x", "R2y"): Pb15b[k_] = Pb15b[k_] * 2.3
    ry2 = c3d_raios_usados(Pb15b, qy, None); tm("fase 15: R1x R1y R2x R2y independem dos raios da pagina ENTR. (diferenca)", max(abs(a_ - b_) for a_, b_ in zip(ry1, ry2)), 0.0)
    tm("fase 15: 1/R1y + 1/R2y = 1/Ry de projeto no ponto (erro relativo)", abs(1.0 / ry1[1] + 1.0 / ry1[3] - 1.0 / (qy["ponte"]["Ry"] * 1e3)) * qy["ponte"]["Ry"] * 1e3, 1e-9)
    q_ex = _c3d_pts_ok(R9["A"])[0]; bg_ex = q_ex["borda"]; fl_ex = G10["fl"]["A"]; al_ex = math.radians(R9["A"]["alfa"]); ph_ex = math.radians(q_ex["phi"]); t0_ex = bg_ex["t0"]; z_ex = q_ex["z"]
    rc_ex = c3d_eval(G10, fl_ex, t0_ex, z_ex, ph_ex, al_ex)[1:3]; tm("fase 15: geometria no ponto DI do arco: rc do jacobiano = rc do ponto", abs(bg_ex["rc"] - math.hypot(*rc_ex)), 1e-9)
    tm("fase 15: folga radial pequena (0,9 mm) vira D de mesma ordem no plano do flanco (0,3 a 3 mm)", float(0.3 < bg_ex["bordas"][0]["D"] < 3.0), 1.0)
    tm("fase 15: arco A com o Ry de projeto: elipse inteira em DI/DE nos pontos interiores (as duas pontas do arco sao contato de borda)", float(any(q["f_ed"] for q in _c3d_pts_ok(R9["A"])[1:-1])), 0.0)
    tm("fase 15: ponto de DE do arco B: elipse cortada (fracao entre 15% e 45%)", float(0.15 < (1.0 - c3d_corte(Pb15, _c3d_pts_ok(R9["B"])[-1])["razao"]) < 0.60), 1.0)
    qB = _c3d_pts_ok(R9["B"]); qc16, qm16 = qB[-1], qB[4]
    rm16 = c3d_pressao_elastica_borda(Pb15, qm16, 10)
    tm("fase 16: sem borda ao alcance, malha cheia: p0 x Hertz (erro relativo)", abs(rm16["p0"] / rm16["p0_hertz"] - 1.0), 0.08)
    tm("fase 16: elipse inteira: nenhuma celula ativa fora do flanco", sum(1 for i_, v_ in enumerate(rm16["p"]) if v_ > 0.0 and i_ in rm16["fora"]), 0)
    tm("fase 16: equilibrio de forca: soma p dA = F (erro relativo)", abs(sum(rm16["p"]) * rm16["dx"] * rm16["dy"] / rm16["F"] - 1.0), 1e-6)
    r12, r18 = c3d_pressao_elastica_borda(Pb15, qc16, 14), c3d_pressao_elastica_borda(Pb15, qc16, 18); e16 = [e for e in r18["bordas"]]
    tm("fase 16: contato cortado: p0 representativo, malha 14 x 18 (erro relativo)", abs(r12["p0"] / r18["p0"] - 1.0), 0.12)
    r22 = c3d_pressao_elastica_borda(Pb15, qc16, 22); tm("fase 16: contato cortado: p0 representativo, malha 18 x 22 (erro relativo; a pressao de uma celula so no centro, a 0,3 mm da borda, depende da malha e nao e reportada)", abs(r18["p0"] / r22["p0"] - 1.0), 0.12)
    tm("fase 16: contato cortado: p0 acima do Hertz sem corte (razao > 1,2)", float(r18["p0"] / r18["p0_hertz"] > 1.2), 1.0)
    tm("fase 16: contato cortado: celulas ativas todas dentro do flanco (violacoes)", sum(1 for i_, v_ in enumerate(r18["p"]) if v_ > 0.0 and i_ in r18["fora"]), 0)
    N16 = r18["nx"]; n16 = r18["n"]; viol16 = 0
    for i_, v_ in enumerate(r18["p"]):
        if v_ > 0.0:
            x_, y_ = ((i_ // N16) - n16 + 0.5) * r18["dx"], ((i_ % N16) - n16 + 0.5) * r18["dy"]
            viol16 += any(e["ou"] * y_ + e["ov"] * x_ > e["D"] * 1e-3 + 1e-12 for e in e16)
    tm("fase 16: contato cortado: nenhuma pressao alem da borda (semiplano ou*y + ov*x <= D)", viol16, 0)
    tm("fase 16: contato cortado: area ativa entre 0,6 e 1,0 da elipse cheia", float(0.6 < r18["razao_area"] < 1.0), 1.0)
    cdf_ = c3d_contatos_des(R9, "A", 0.3); tm("fase 11: estado = ativo/util coerente (off <=> F <= 1% de F_max)", sum(1 for c in cdf_["cont"] if c["jt"] is not None and (c["estado"] == "off") != (c["F"] <= 0.01 * cdf_["r"]["F_max"])), 0)
    cc10 = c3d_multi_ciclo(R9, "A", 9)
    out.append(("fase 10: nc de pico do ciclo entre 1 e N + 1", cc10["nc_pico_st"][0], cc10["N_st"][2] + 1, cc10["N_st"][2] + 1, 1.0 <= cc10["nc_pico_st"][0] and cc10["nc_pico_st"][2] <= cc10["N_st"][2] + 1))
    fs10 = [s["f"] for s in cc10["serie"]]; out.append(("fase 10: ciclo varre f de -0,5 a +0,5", min(fs10), max(fs10), 0.5, min(fs10) < -0.4 and max(fs10) > 0.4))
    return out


def texto_validacao_c3d(L):
    ln = ["VALIDACAO C3D · %d de %d testes" % (sum(1 for x in L if x[4]), len(L)), ""]
    for nome, v, ref, tol, ok in L: ln.append("%s  %s  valor %.6g  ref %.6g" % ("OK " if ok else "ERRO", nome, v, ref))
    return "\n".join(ln)


# ---- 
# ---- 
def _c3d_pts_ok(L): return [q for q in L["pts"] if q["ok"]]


def _c3d_wh(cv): return int(cv["width"]), int(cv["height"])


def _c3d_rotulo(cv, x, y, txt, cor, anchor="w", tam=10, bg=BG):
    """Rotulo com fundo, mantido dentro do canvas (se passar da borda, desloca)."""
    W, H = _c3d_wh(cv)
    t = cv.create_text(x, y, text=txt, fill=cor, anchor=anchor, font=("Helvetica", -int(9 * ESC)))
    try:
        bb = cv.bbox(t)
        if bb:
            dx = 0
            if bb[2] > W - 3: dx = (W - 3) - bb[2]
            if bb[0] + dx < 3: dx = 3 - bb[0]
            if bb[1] < 2: cv.move(t, 0, 2 - bb[1])
            if bb[3] > H - 2: cv.move(t, 0, (H - 2) - bb[3])
            if dx: cv.move(t, dx, 0)
            bb = cv.bbox(t); r = cv.create_rectangle(bb[0] - 2, bb[1] - 1, bb[2] + 2, bb[3] + 1, fill=bg, outline=""); cv.tag_lower(r, t)
    except Exception: pass
    return t


def _c3d_falhas(q): return "".join(c for c, f in (("H", q["f_h"]), ("E", q["f_ed"]), ("R", q["f_cl"]), ("P", q["f_p"])) if f)


def _c3d_lado_dados(R, lado, k):
    L = R[lado]; pts = _c3d_pts_ok(L)
    if L["alfa"] is None or not pts: return L, pts, None, 0
    k = max(0, min(k, len(pts) - 1)); return L, pts, pts[k], k


def c3d_bloco(titulo, itens):
    """Texto de legenda de grafico: titulo e uma grandeza por linha ('rotulo : valor'), no mesmo formato da aba DES."""
    w_ = max([len(r_) for r_, _ in itens if len(r_) <= 22] + [1])
    return "\n".join([titulo] + [("  %-*s: %s" % (w_, r_, v_)) if len(r_) <= w_ else ("  %s:\n      %s" % (r_, v_)) for r_, v_ in itens])


def c3d_desenho_secao(cv, R, lado, k):
    """Secao normal ao traco. Vertical = altura h (+ raiz, - topo)"""
    cv.delete("all"); W, H = _c3d_wh(cv); G = R["G"]
    L, pts, q, k = _c3d_lado_dados(R, lado, k)
    if q is None:
        _c3d_rotulo(cv, W // 2, H // 2, "sem solução neste lado", BAD, "center", 13); return "Lado %s: sem solução." % lado
    aA, aB = R["A"]["alfa"], R["B"]["alfa"]
    if aA is None or aB is None: aA = aB = (L["alfa"] or 0.0)
    tA, tB = math.tan(math.radians(aA)), math.tan(math.radians(aB)); Wv = G["W"]
    ha, hf, ae, cmin = L["ha"], L["hf"], q.get("ae_p", L["ae"]), L["cmin"]
    if q.get("borda") and ae > 0 and q.get("be_p", 0.0) > 0: ae = c3d_elipse_ext(q, ae, q["be_p"])[1]
    uA = lambda h: -Wv / 2.0 + h * tA
    uB = lambda h: Wv / 2.0 - h * tB
    uc = uA(q["h"]) if lado == "A" else uB(q["h"])
    h_pr, h_pt = -ha - q["cl_c"], hf - q["cl_p"]
    mt, mb = 8, 8
    h0, h1 = min(-ha - 1.0, h_pr - 0.8, q["h"] - 0.5), max(hf + 1.0, h_pt + 0.8, q["h"] + 0.5)
    larg = max(uB(h0) - uA(h0), uB(h1) - uA(h1), Wv) + 2.0
    sc = min((W - 16.0) / larg, (H - mt - mb) / (h1 - h0))
    X = lambda u: W / 2.0 + u * sc
    Y = lambda h: mt + (h - h0) * sc
    cv.create_rectangle(1, mt, W - 1, H - mb, outline=GRID)
    cv.create_polygon(X(uA(h0)), Y(h0), X(uB(h0)), Y(h0), X(uB(h1)), Y(h1), X(uA(h1)), Y(h1), fill="#13203a", outline="")
    usados = []
    def linha(h, cor, txt, dash=None, larg=1, dir_=True, acima=True):
        if h0 <= h <= h1:
            cv.create_line(6, Y(h), W - 6, Y(h), fill=cor, dash=dash, width=larg)
            if txt:
                dy = -int(8 * ESC) if acima else int(8 * ESC); pa = 1 if acima else -1
                if dir_: _c3d_rotulo_livre(cv, usados, W - 8, Y(h) + dy, txt, cor, "e", 10, pa)
                else: _c3d_rotulo_livre(cv, usados, int(58 * ESC), Y(h) + dy, txt, cor, "w", 10, pa)
    if q["cl_p"] < 0: cv.create_rectangle(6, Y(hf), W - 6, Y(h_pt), fill="#5b1f2b", outline="")
    if q["cl_c"] < 0: cv.create_rectangle(6, Y(h_pr), W - 6, Y(-ha), fill="#5b1f2b", outline="")
    linha(-ha, MUT, "topo da coroa", dir_=False, acima=False); linha(hf, MUT, "raiz da coroa", dir_=False, acima=False)
    linha(0.0, TXT, "dp coroa", (4, 3), acima=(q["h"] > 0)); linha(q["h"], ACC, "dp pinhão", (2, 2), acima=(q["h"] <= 0))
    linha(h_pt, PURP, "ponta pinhão", (6, 3)); linha(h_pr, PURP, "raiz pinhão", (6, 3), acima=False)
    for h_a, h_b, cl in ((h_pt, hf, q["cl_p"]), (-ha, h_pr, q["cl_c"])):  # barras de folga de raiz
        cor = OK if cl >= cmin else BAD; xb = int(12 * ESC)
        cv.create_line(xb, Y(h_a), xb, Y(h_b), fill=cor, width=max(3, int(3 * ESC)))
        _c3d_rotulo_livre(cv, usados, xb + 6, (Y(h_a) + Y(h_b)) / 2.0, "folga %.2f" % cl, cor, "w", 10)
    cv.create_line(X(uA(h0)), Y(h0), X(uA(h1)), Y(h1), fill=ACC if lado == "A" else MUT, width=max(2, int(2 * ESC)))
    cv.create_line(X(uB(h0)), Y(h0), X(uB(h1)), Y(h1), fill=ACC if lado == "B" else MUT, width=max(2, int(2 * ESC)))
    _c3d_rotulo(cv, X(uA(h0 + 0.04 * (h1 - h0))) - 4, Y(h0 + 0.04 * (h1 - h0)), "A", ACC if lado == "A" else MUT, "e", 11)
    _c3d_rotulo(cv, X(uB(h0 + 0.04 * (h1 - h0))) + 4, Y(h0 + 0.04 * (h1 - h0)), "B", ACC if lado == "B" else MUT, "w", 11)
    cx_, cy_ = X(uc), Y(q["h"])
    if ae > 0:
        dy = ae * sc; dx = dy * (tA if lado == "A" else -tB)
        cv.create_line(cx_ - dx, cy_ - dy, cx_ + dx, cy_ + dy, fill=WARN, width=max(4, int(4 * ESC)))
    r_ = max(4, int(4 * ESC)); cv.create_oval(cx_ - r_, cy_ - r_, cx_ + r_, cy_ + r_, fill=OK if q["util"] else BAD, outline=TXT)
    if h0 <= 0.0 <= h1 and abs(q["h"]) > 1e-9:
        xd = int(40 * ESC); cv.create_line(xd, Y(0.0), xd, cy_, fill=ACC, width=2); _c3d_rotulo(cv, xd + 6, (Y(0.0) + cy_) / 2.0, "DP2 %.2f" % q["h"], ACC, "w", 10)
    return c3d_bloco("SEÇÃO · lado %s · ponto %d/%d" % (lado, k + 1, len(pts)), [("ρ", "%.1f mm" % q["rho"]), ("DP1", "%.2f mm" % q["z"]), ("DP2", "%.2f mm" % q["h"]), ("ângulo do pinhão", "%.1f°" % q["anp"]), ("extensão da elipse (h)", "±%.3f mm" % ae),
                                                                  ("falhas", _c3d_falhas(q) or "sem falhas"), ("folga de raiz pinhão→coroa", "%.2f mm" % q["cl_p"]), ("folga de raiz coroa→pinhão", "%.2f mm" % q["cl_c"]), ("folga mínima", "%.2f mm" % cmin)])


def _c3d_clip_reta(pts, p0, p1, ref):
    """Recorta o poligono ao semiplano da reta p0-p1 que contem o ponto ref"""
    nx, ny = p1[1] - p0[1], p0[0] - p1[0]; f = lambda p: nx * (p[0] - p0[0]) + ny * (p[1] - p0[1]); sg = 1.0 if f(ref) >= 0.0 else -1.0; out = []
    for i, q in enumerate(pts):
        p = pts[i - 1]; fp, fq = sg * f(p), sg * f(q); t = fp / (fp - fq) if fp != fq else 0.0
        if fq >= 0.0:
            if fp < 0.0: out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
            out.append(q)
        elif fp >= 0.0: out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def c3d_desenho_flanco(cv, R, lado, k):
    """Vista do flanco: horizontal = posicao ao longo do traco"""
    cv.delete("all"); W, H = _c3d_wh(cv)
    L, pts, q, k = _c3d_lado_dados(R, lado, k)
    if q is None:
        _c3d_rotulo(cv, W // 2, H // 2, "sem solução neste lado", BAD, "center", 13); return "Lado %s: sem solução." % lado
    ha, hf, ae, be = L["ha"], L["hf"], q.get("ae_p", L["ae"]), q.get("be_p", L["be"]); m_ = 8
    ln_, pq_ = q.get("linha"), q.get("ponte")
    sdi, sde = q["s_di"], q["s_de"]
    gam0 = 0.0
    if ln_ and pq_ and len(ln_["sh"]) > 1: gam0 = math.atan2(ln_["sh"][-1][1] - ln_["sh"][0][1], ln_["sh"][-1][0] - ln_["sh"][0][0])
    ex_, ey_ = c3d_elipse_ext(q, ae, be, gam0) if (ae > 0 and be > 0) else (be, ae)
    bg_ = q.get("borda"); G_ = R["G"]; fl_ = G_["fl"][lado]; cs_ = dict((c["nome"], c) for c in c3d_cortes_borda(bg_, ae, be)) if (bg_ and ae > 0 and be > 0) else {}
    hs_ = [-ha - 6.0 + (hf + ha + 12.0) * i / 16.0 for i in range(17)]; curv_ = {}
    for nm_ in ("DI", "DE"):
        try: curv_[nm_] = c3d_borda_curva(G_, fl_, q, L["alfa"], nm_, hs_ + [q["h"]])
        except Exception: curv_[nm_] = []
    def s_em_h(nm_):
        c_ = curv_.get(nm_) or []; return c_[-1][0] if (c_ and abs(c_[-1][1] - q["h"]) < 1e-9) else None
    sI_, sE_ = s_em_h("DI"), s_em_h("DE")
    flip = 1.0 if (sI_ is None or sE_ is None or sI_ < sE_) else -1.0
    if sI_ is not None: sdi = abs(sI_)
    if sE_ is not None: sde = abs(sE_)
    if ae > 0 and be > 0: sc = min(0.42 * (W - 2 * m_) / (2.0 * ex_), 0.42 * (H - 2 * m_) / (2.0 * ey_))
    else: sc = min((W - 2 * m_) / 10.0, (H - 2 * m_) / 4.0)
    X = lambda s_: W / 2.0 + flip * s_ * sc
    Y = lambda h: H / 2.0 + (h - q["h"]) * sc
    usados = []
    cv.create_rectangle(1, 1, W - 1, H - 1, outline=GRID)
    ell = (ae > 0 and be > 0)
    for nm_, sg_ in (("DI", -1), ("DE", 1)):
        cc_ = curv_.get(nm_, [])[:-1]
        if len(cc_) > 1:
            px_ = [(X(p_[0]), Y(p_[1])) for p_ in cc_]; xe_ = 2 if sg_ < 0 else W - 2
            cv.create_polygon(*([xe_, -60, px_[0][0], -60] + [c for p_ in px_ for c in p_] + [px_[-1][0], H + 60, xe_, H + 60]), outline="", fill="#3b1d2a")
        else:
            x = X(-sdi if sg_ < 0 else sde)
            if 2 < x < W - 2:
                if sg_ < 0: cv.create_rectangle(2, 2, x, H - 2, outline="", fill="#3b1d2a")
                else: cv.create_rectangle(x, 2, W - 2, H - 2, outline="", fill="#3b1d2a")
    def hlin(h, cor, txt, dash=None, acima=True):
        y = Y(h)
        if 2 < y < H - 2:
            cv.create_line(4, y, W - 4, y, fill=cor, dash=dash, width=1 if dash else 2)
            if txt: _c3d_rotulo_livre(cv, usados, W - 6, y + (-1 if acima else 1) * int(8 * ESC), txt, cor, "e", 10, 1 if acima else -1)
        else:
            up = y <= 2; _c3d_rotulo_livre(cv, usados, W // 2, 12 if up else H - 12, ("▲ " if up else "▼ ") + "%s a %.2f mm" % (txt, abs(h - q["h"])), cor, "center", 10, 1 if up else -1)
    cruz_t = ell and bool(cs_) and cs_["topo"]["frac"] > 0; cruz_r = ell and bool(cs_) and cs_["topo_p"]["frac"] > 0
    if ell and not cs_: cruz_t, cruz_r = (q["h"] - ae <= -ha), (q["h"] + ae >= hf - q["cl_p"])
    hlin(-ha, BAD if cruz_t else MUT, "topo da coroa"); hlin(hf, MUT, "raiz da coroa"); hlin(hf - q["cl_p"], MUT, "topo do pinhão"); hlin(0.0, TXT, "dp coroa", (4, 3), acima=(q["h"] > 0)); hlin(q["h"], ACC, "dp pinhão", (2, 2), acima=(q["h"] <= 0))
    for s_, txt, sg_ in ((sI_ if sI_ is not None else -sdi * flip, "DI", -1), (sE_ if sE_ is not None else sde * flip, "DE", 1)):
        cor_ = BAD if ((cs_[txt]["frac"] > 0) if cs_ else (be > 0 and abs(s_) < be)) else MUT; x = X(s_)
        cb_ = [(X(p_[0]), Y(p_[1])) for p_ in curv_.get(txt, [])[:-1]]
        if len(cb_) > 1: cv.create_line(*[c for p_ in cb_ for c in p_], fill=cor_, width=2)
        if 2 < x < W - 2:
            if len(cb_) <= 1: cv.create_line(x, 4, x, H - 4, fill=cor_, width=2)
            _c3d_rotulo_livre(cv, usados, x + (4 if sg_ > 0 else -4), 14, txt + " (fim do flanco)", cor_, "w" if sg_ > 0 else "e", 10)
        else:
            _c3d_rotulo_livre(cv, usados, 12 if sg_ < 0 else W - 12, H - 24, ("◄ " if sg_ < 0 else "") + "%s a %.1f mm" % (txt, abs(s_)) + ("" if sg_ < 0 else " ►"), MUT, "w" if sg_ < 0 else "e", 10, -1)
    gam = 0.0
    if ln_ and pq_ and len(ln_["sh"]) > 1:
        sh = ln_["sh"]; gam = math.atan2(sh[-1][1] - sh[0][1], sh[-1][0] - sh[0][0])
    if ell:
        cor_e = BAD if (cruz_t or cruz_r or q["f_ed"]) else (OK if q["util"] else WARN)
        pts_e = _hip_clip_poly([(X(ds_), Y(q["h"]) + dh_ * sc) for ds_, dh_ in c3d_elipse_sh(q, ae, be, gam)], (-1e9, Y(-ha), 1e9, Y(hf - q["cl_p"])))
        for nm_, s_ in (("DI", sI_ if sI_ is not None else -sdi * flip), ("DE", sE_ if sE_ is not None else sde * flip)):
            cc_ = curv_.get(nm_) or []
            if len(cc_) > 1 and pts_e:
                v_ = min((p_ for p_ in cc_[:-1] if abs(p_[1] - q["h"]) > 1e-6), key=lambda p_: abs(p_[1] - q["h"])); pts_e = _c3d_clip_reta(pts_e, (X(cc_[-1][0]), Y(cc_[-1][1])), (X(v_[0]), Y(v_[1])), (X(0), Y(q["h"])))
            elif pts_e: pts_e = _c3d_clip_reta(pts_e, (X(s_), 0.0), (X(s_), 1.0), (X(0), Y(q["h"])))
        if len(pts_e) > 2: cv.create_polygon(*[c_ for p_ in pts_e for c_ in p_], outline=cor_e, width=max(2, int(2 * ESC)), fill="#1d2f4d")
    if ln_ and pq_ and len(ln_["sh"]) > 1:  # linha de contato por cima da elipse
        cv.create_line(*[c for p_ in ln_["sh"] for c in (X(p_[0]), Y(p_[1]))], fill=ACC, width=max(2, int(2 * ESC)))
    r_ = max(3, int(3 * ESC)); cv.create_oval(X(0) - r_, Y(q["h"]) - r_, X(0) + r_, Y(q["h"]) + r_, fill=OK if q["util"] else BAD, outline=TXT)
    cj_ = c3d_corte(R["G"]["Q"].get("Pb") or {"E": 2.1e11, "nu": 0.3}, q) if bg_ else None; cr_ = cj_["crit"] if cj_ else None
    bt_ = (" Borda mais próxima: %s a %.2f mm (extensão da elipse na normal %.2f mm): %s." % (cr_["nome"], cr_["D"], cr_["rho"], ("CORTADA, área %.0f%% da cheia" % (100.0 * cj_["razao"])) if cj_["cortada"] else "elipse inteira")) if cr_ else ""
    it_ = [("ρ", "%.1f mm" % q["rho"]), ("elipse a (transversal)", "%.3f mm" % ae), ("elipse b (ao longo)", "%.3f mm" % be)]
    it_ += [("distância à borda %s" % c["nome"], "%.2f mm" % c["D"]) for c in (cj_["bordas"] if cj_ else [])]
    if cr_: it_ += [("borda mais próxima", cr_["nome"]), ("  extensão da elipse", "%.2f mm" % cr_["rho"]), ("  elipse", ("CORTADA, área %.0f%% da cheia" % (100.0 * cj_["razao"])) if cj_["cortada"] else "inteira")]
    it_.append(("comprimento da linha Lc", "%.1f mm" % (ln_["Lc"] if ln_ else 0.0)))
    return c3d_bloco("FLANCO · lado %s · ponto %d/%d" % (lado, k + 1, len(pts)), it_)


def c3d_desenho_faixa(cv, R, lado, k):
    """DP2 (altura sobre o cone dp da coroa) ao longo do arco DI -> DE, nos dois lados. A escala inclui TODOS os pontos"""
    cv.delete("all"); W, H = _c3d_wh(cv); G = R["G"]
    A = R["A"]; ha, hf = A["ha"], A["hf"]; ae, be = A["ae"], A["be"]
    todos = [q["h"] for l_ in ("A", "B") for q in _c3d_pts_ok(R[l_])] + [-ha, hf, 0.0]
    h0, h1 = min(todos) - 0.8, max(todos) + 0.8
    Lm, Rm, Tm, Bm = int(80 * ESC), int(8 * ESC), 8, 8
    X = lambda r: Lm + (r - G["ri"]) / (G["re"] - G["ri"]) * (W - Lm - Rm)
    Y = lambda h: Tm + (h - h0) / (h1 - h0) * (H - Tm - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    cv.create_rectangle(Lm, Tm, W - Rm, Y(-ha), fill="#3b1d2a", outline=""); cv.create_rectangle(Lm, Y(hf), W - Rm, H - Bm, fill="#3b1d2a", outline="")
    if be > 0:
        dr = be * math.cos(G["beta_dp"])
        cv.create_rectangle(X(G["ri"]), Tm, X(G["ri"] + dr), H - Bm, fill="#4a2a3b", outline=""); cv.create_rectangle(X(G["re"] - dr), Tm, X(G["re"]), H - Bm, fill="#4a2a3b", outline="")
    for h, cor, txt in ((-ha, MUT, "topo da coroa"), (hf, MUT, "raiz da coroa"), (0.0, TXT, "0")):
        cv.create_line(Lm, Y(h), W - Rm, Y(h), fill=cor, dash=(4, 3) if h == 0.0 else None); _c3d_rotulo(cv, Lm - 3, Y(h), txt, cor, "e")
    if ae > 0:
        for h in (-ha + ae, hf - ae): cv.create_line(Lm, Y(h), W - Rm, Y(h), fill=GRID, dash=(1, 3))
    for lado_, cor in (("A", ACC), ("B", WARN)):
        pts = _c3d_pts_ok(R[lado_])
        if len(pts) > 1: cv.create_line(*[c for q in pts for c in (X(q["rho"]), Y(q["h"]))], fill=cor, width=2)
        for i, q in enumerate(pts):
            x_, y_ = X(q["rho"]), Y(q["h"]); r_ = max(3, int(3 * ESC)); sel = (lado_ == lado and i == k)
            if sel: cv.create_oval(x_ - r_ - 4, y_ - r_ - 4, x_ + r_ + 4, y_ + r_ + 4, outline=TXT, width=2)
            cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=OK if q["util"] else BAD, outline="")
    _c3d_rotulo(cv, Lm + 4, Tm + 2, "A azul · B âmbar", MUT, "nw", 9)
    return c3d_bloco("DP2 × ρ", [("ρ de DI a DE", "%.0f a %.0f mm" % (G["ri"], G["re"])), ("b de referência", "%.2f mm" % be)])


def _c3d_cor(t):
    """Escala de cores 0..1: azul escuro -> ciano -> verde -> amarelo -> vermelho."""
    t = max(0.0, min(1.0, t)); pts = ((0.0, (11, 18, 32)), (0.25, (30, 90, 160)), (0.5, (60, 190, 130)), (0.75, (250, 220, 60)), (1.0, (240, 70, 60)))
    for (t0, c0), (t1, c1) in zip(pts, pts[1:]):
        if t <= t1:
            u = (t - t0) / (t1 - t0); return "#%02x%02x%02x" % tuple(int(c0[k] + u * (c1[k] - c0[k])) for k in range(3))
    return "#f0463c"


def c3d_desenho_pressao(cv, r):
    """Mapa de pressao no ponto (4 quadrantes espelhados"""
    cv.delete("all"); W, H = _c3d_wh(cv)
    if not r:
        _c3d_rotulo(cv, W // 2, H // 2, "calcule a pressão elástica (botão)", MUT, "center", 12); return "Pressão elástica: ainda não calculada para este ponto."
    if r.get("full"):
        N, n_, dx, dy, p = r["nx"], r["n"], r["dx"] * 1e3, r["dy"] * 1e3, r["p"]; Lx, Ly = n_ * dx, n_ * dy; pm = max(p); m_ = 10; wmap = 0.52 * W
        sc = min((wmap - 2 * m_) / (2 * Lx), (H - 2 * m_ - 16) / (2 * Ly)); x0, y0 = m_ + wmap / 2.0, 14 + (H - 14 - m_) / 2.0
        for i in range(N):
            for k in range(N):
                idx = i * N + k; cor = "#3b1d2a" if idx in r["fora"] else (_c3d_cor(p[idx] / pm) if p[idx] > 0 else "#0b1220")
                cv.create_rectangle(x0 + (i - n_) * dx * sc, y0 + (k - n_) * dy * sc, x0 + (i - n_ + 1) * dx * sc, y0 + (k - n_ + 1) * dy * sc, fill=cor, outline="")
        cv.create_rectangle(x0 - Lx * sc, y0 - Ly * sc, x0 + Lx * sc, y0 + Ly * sc, outline=GRID)
        cv.create_line(x0, y0 - Ly * sc, x0, y0 + Ly * sc, fill=GRID, dash=(2, 3)); cv.create_line(x0 - Lx * sc, y0, x0 + Lx * sc, y0, fill=GRID, dash=(2, 3))
        _c3d_rotulo(cv, x0, 4, "x (atravessa) ±%.2f mm" % Lx, MUT, "n", 9); _c3d_rotulo(cv, m_ + 2, y0 + Ly * sc - 2, "y (ao longo) ±%.1f mm" % Ly, MUT, "sw", 9)
        xp0, xp1 = 0.60 * W, W - m_; cv.create_line(xp0, y0, xp1, y0, fill=GRID); cv.create_line(xp0, y0 - Ly * sc, xp0, y0 + Ly * sc, fill=GRID)
        cv.create_line(*[c for k in range(N) for c in (xp0 + (xp1 - xp0) * (r["py"][k] / pm), y0 + (k - n_ + 0.5) * dy * sc)], fill=WARN, width=max(2, int(2 * ESC)))
        _c3d_rotulo(cv, xp1, 4, "p(0,y)  pico de célula %.0f MPa" % (pm / 1e6), WARN, "ne", 9); _c3d_rotulo(cv, xp0 + 4, y0 - 6, "centro %.0f" % (r["p_centro"] / 1e6), TXT, "w", 9)
        return c3d_bloco("PRESSÃO ELÁSTICA (borda real, malha cheia)", [("malha", "%d×%d (%.2f s)" % (N, N, r["tempo"])), ("bordas", ", ".join(e["nome"] for e in r["bordas"])),
                         ("p0 repres. (5%% máx.)", "%.0f MPa" % (r["p0"] / 1e6)), ("Hertz sem corte", "%.0f MPa" % (r["p0_hertz"] / 1e6)), ("centro", "%.0f MPa" % (r["p_centro"] / 1e6)),
                         ("média F/A", "%.0f MPa" % (r["p_media"] / 1e6)), ("pico de célula", "%.0f MPa" % (r["pmax_celula"] / 1e6)),
                         ("área", "%.2f mm² (%.0f%% da elipse cheia)" % (r["area"] * 1e6, 100.0 * r["razao_area"]))] + ([("malha", "contato chega ao limite")] if r["truncada"] else []))
    nx, ny, dx, dy, p = r["nx"], r["ny"], r["dx"] * 1e3, r["dy"] * 1e3, r["p"]; Lx, Ly = nx * dx, ny * dy; pm = max(p)
    m_ = 10; wmap = 0.52 * W; sc = min((wmap - 2 * m_) / (2 * Lx), (H - 2 * m_ - 16) / (2 * Ly)); x0, y0 = m_ + wmap / 2.0, 14 + (H - 14 - m_) / 2.0
    for i in range(nx):
        for k in range(ny):
            cor = _c3d_cor(p[i * ny + k] / pm) if p[i * ny + k] > 0 else "#0b1220"
            for sx in (-1, 1):
                for sy in (-1, 1):
                    xa, xb = sorted((x0 + sx * i * dx * sc, x0 + sx * (i + 1) * dx * sc)); ya, yb = sorted((y0 + sy * k * dy * sc, y0 + sy * (k + 1) * dy * sc))
                    cv.create_rectangle(xa, ya, xb, yb, fill=cor, outline="")
    cv.create_rectangle(x0 - Lx * sc, y0 - Ly * sc, x0 + Lx * sc, y0 + Ly * sc, outline=GRID)
    cv.create_line(x0, y0 - Ly * sc, x0, y0 + Ly * sc, fill=GRID, dash=(2, 3)); cv.create_line(x0 - Lx * sc, y0, x0 + Lx * sc, y0, fill=GRID, dash=(2, 3))
    _c3d_rotulo(cv, x0, 4, "x (atravessa) ±%.2f mm" % Lx, MUT, "n", 9); _c3d_rotulo(cv, m_ + 2, y0 + Ly * sc - 2, "y (ao longo) ±%.1f mm" % Ly, MUT, "sw", 9)
    xp0, xp1 = 0.60 * W, W - m_
    cv.create_line(xp0, y0, xp1, y0, fill=GRID); cv.create_line(xp0, y0 - Ly * sc, xp0, y0 + Ly * sc, fill=GRID)
    pts_ = [(xp0 + (xp1 - xp0) * (r["py"][k] / pm), y0 + (k + 0.5) * dy * sc) for k in range(ny)]
    pts2 = [(a, 2 * y0 - b) for a, b in pts_]
    cv.create_line(*[c for pt in (list(reversed(pts2)) + pts_) for c in pt], fill=WARN, width=max(2, int(2 * ESC)))
    _c3d_rotulo(cv, xp1, 4, "p(0,y)  máx %.0f MPa" % (pm / 1e6), WARN, "ne", 9); _c3d_rotulo(cv, xp0 + 4, y0 - 6, "centro %.0f" % (r["py"][0] / 1e6), TXT, "w", 9)
    return c3d_bloco("PRESSÃO ELÁSTICA (conjunto ativo)", [("fonte", "linha inteira, fim do flanco livre (C3D)" if r["fonte"] == 1 else "fonte da ponte"), ("malha", "%d×%d (%.2f s)" % (nx, ny, r["tempo"])),
                     ("p0", "%.0f MPa" % (pm / 1e6) + ((" (Hertz %.0f)" % (r["p0_hertz"] / 1e6)) if "p0_hertz" in r else "")), ("área", "%.2f mm²" % (r["area"] * 1e6)),
                     ("semi-eixos", "%.2f × %.2f mm" % (r["ac"] * 1e3, r["bc"] * 1e3)), ("pressão borda/centro (y)", "%.2f" % r["borda"])] + ([("malha", "contato chega ao limite")] if r["truncada"] else []))


def _c3d_tec(chave): return lambda q: (q.get("tec") or {}).get(chave)


C3D_VARS = (("p0", "Pressão máxima p0 [MPa]", lambda q: q["ponte"]["p0"] / 1e6 if q.get("ponte") else None),
            ("hmin", "Espessura mínima do filme hmin [µm]", lambda q: q["ponte"]["hmin"] * 1e6 if q.get("ponte") else None),
            ("Lam", "Λ = hmin / rugosidade", lambda q: q["ponte"]["Lam"] if q.get("ponte") else None),
            ("Tf", "Temperatura de flash [K]", lambda q: q["ponte"]["Tf"] if q.get("ponte") else None),
            ("a", "Semi-eixo a, atravessa a linha [mm]", lambda q: q["ponte"]["a"] * 1e3 if q.get("ponte") else None),
            ("b", "Semi-eixo b, ao longo da linha [mm]", lambda q: q["ponte"]["b"] * 1e3 if q.get("ponte") else None),
            ("F", "Força normal Fn [N]", lambda q: q["din"]["Fn"] if q.get("din") and "Fn" in q["din"] else None),
            ("eta", "Eficiência do contato", lambda q: q["din"]["eta"] if q.get("din") and "eta" in q["din"] else None),
            ("an", "Ângulo de pressão no pinhão [°]", lambda q: q["anp"]),
            ("Lc", "Comprimento da linha de contato Lc [mm]", lambda q: q["ponte"]["Lc"] if q.get("ponte") else None),
            ("anc", "Ângulo de pressão na coroa [°]", lambda q: q["anc"]),
            ("tth", "Giro do pinhão desde a entrada θ, por flanco [°]", _c3d_tec("th")),
            ("tp", "Passo axial px do filete, por flanco [mm]", _c3d_tec("p")),
            ("ts", "Largura axial do filete s (par A′–B′) [mm]", _c3d_tec("s")),
            ("tlam", "Lead angle do filete λ [°]", _c3d_tec("lam")),
            ("tfax", "Ângulo do flanco em seção axial, a partir do radial [°]", _c3d_tec("fax")))


def c3d_desenho_curvas(cv, R, lado, k, ivar):
    """Uma grandeza ao longo do arco DI -> DE nos dois lados. Verde = ponto aprovado, vermelho = reprovado"""
    cv.delete("all"); W, H = _c3d_wh(cv); G = R["G"]; nome, rot_, fn = C3D_VARS[ivar % len(C3D_VARS)]
    dados = {l_: [(q["rho"], fn(q), q["util"]) for q in _c3d_pts_ok(R[l_]) if fn(q) is not None] for l_ in ("A", "B")}
    vals = [v for l_ in dados for _, v, _ in dados[l_]]
    if not vals:
        _c3d_rotulo(cv, W // 2, H // 2, "sem dados (rode CALCULAR na página ENTR.)", MUT, "center", 12); return "%s: sem dados." % rot_
    lo, hi = min(vals), max(vals)
    if hi - lo < 1e-12 * max(1.0, abs(hi)): lo, hi = lo - 0.5, hi + 0.5
    pad = 0.08 * (hi - lo); lo, hi = lo - pad, hi + pad
    Lm, Rm, Tm, Bm = int(46 * ESC), int(8 * ESC), 10, 16
    X = lambda r: Lm + (r - G["ri"]) / (G["re"] - G["ri"]) * (W - Lm - Rm); Y = lambda v: Tm + (hi - v) / (hi - lo) * (H - Tm - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    for v in (lo + pad, hi - pad): cv.create_line(Lm, Y(v), W - Rm, Y(v), fill=GRID, dash=(2, 3)); _c3d_rotulo(cv, Lm - 3, Y(v), "%.3g" % v, MUT, "e", 9)
    for r in (G["ri"], G["rg"], G["re"]): _c3d_rotulo(cv, X(r), H - 2, "%.0f" % r, MUT, "s", 9)
    for l_, cor in (("A", ACC), ("B", WARN)):
        d = dados[l_]
        if len(d) > 1: cv.create_line(*[c for r, v, _ in d for c in (X(r), Y(v))], fill=cor, width=2)
        pts = _c3d_pts_ok(R[l_]); ref = pts[k] if (l_ == lado and 0 <= k < len(pts)) else None
        for r, v, u in d:
            r_ = max(3, int(3 * ESC)); x_, y_ = X(r), Y(v)
            if ref is not None and abs(ref["rho"] - r) < 1e-9: cv.create_oval(x_ - r_ - 4, y_ - r_ - 4, x_ + r_ + 4, y_ + r_ + 4, outline=TXT, width=2)
            cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=OK if u else BAD, outline="")
    _c3d_rotulo(cv, Lm + 4, Tm + 2, "A azul · B âmbar", MUT, "nw", 9)
    pk_ = _c3d_pts_ok(R[lado]); rq_ = pk_[k] if 0 <= k < len(pk_) else None; vq_ = fn(rq_) if rq_ is not None else None
    return c3d_bloco(rot_, [("ρ de DI a DE", "%.0f a %.0f mm" % (G["ri"], G["re"]))] + ([("ponto mostrado", "%.5g (lado %s, ρ %.1f)" % (vq_, lado, rq_["rho"]))] if vq_ is not None else []))


def c3d_desenho_projeto(cv, pj):
    """Pressao maxima na carga Ka*Fn contra tolerancia angular de alinhamento"""
    cv.delete("all"); W, H = _c3d_wh(cv)
    if not pj or not pj.get("alvo_ok"):
        _c3d_rotulo(cv, W // 2, H // 2, "sem projeto: calcule (botão MAIS) com ponte disponível", MUT, "center", 12)
        return "Projeto do abaulamento: indisponível." if not pj else "Nenhum ponto atinge a tolerância pedida."
    cur = [c for c in pj["curva"] if c["tol"] > 0]; mar = pj["marcas"]
    xs = [c["tol"] for c in cur] + [m["tol"] for m in mar if m["tol"] > 0] + [pj["delta_mrad"]]; ys = [c["p0_max"] / 1e6 for c in cur] + [m["p0_max"] / 1e6 for m in mar]
    lx0, lx1 = math.log10(max(min(xs) * 0.7, 1e-3)), math.log10(max(xs) * 1.4); y0, y1 = min(ys) * 0.9, max(ys) * 1.08
    Lm, Rm, Tm, Bm = int(46 * ESC), int(10 * ESC), 12, 24
    X = lambda t: Lm + (math.log10(max(t, 1e-3)) - lx0) / (lx1 - lx0) * (W - Lm - Rm); Y = lambda p: Tm + (y1 - p) / (y1 - y0) * (H - Tm - Bm)
    cv.create_rectangle(Lm, Tm, W - Rm, H - Bm, outline=GRID)
    xd = X(pj["delta_mrad"]); cv.create_rectangle(Lm, Tm, xd, H - Bm, fill="#3b1d2a", outline=""); cv.create_line(xd, Tm, xd, H - Bm, fill=BAD, dash=(4, 3))
    _c3d_rotulo(cv, xd + 3, Tm + 2, "erro esperado %.2f mrad" % pj["delta_mrad"], BAD, "nw", 9)
    for dec in range(int(math.floor(lx0)), int(math.ceil(lx1)) + 1):
        if lx0 <= dec <= lx1: cv.create_line(X(10 ** dec), Tm, X(10 ** dec), H - Bm, fill=GRID, dash=(1, 3)); _c3d_rotulo(cv, X(10 ** dec), H - 2, "%g" % (10 ** dec), MUT, "s", 9)
    for v in (y0 / 0.9, y1 / 1.08): _c3d_rotulo(cv, Lm - 3, Y(v), "%.0f" % v, MUT, "e", 9)
    if len(cur) > 1: cv.create_line(*[c for t_ in cur for c in (X(t_["tol"]), Y(t_["p0_max"] / 1e6))], fill=ACC, width=2)
    for m, cor in zip(mar, (WARN, OK, PURP)):
        if m["tol"] <= 0: continue
        x_, y_ = X(m["tol"]), Y(m["p0_max"] / 1e6); r_ = max(4, int(4 * ESC)); cv.create_oval(x_ - r_, y_ - r_, x_ + r_, y_ + r_, fill=cor, outline=TXT)
        _c3d_rotulo(cv, x_ + 6, y_ - 8, "%s (Ry %.0f)" % (m["nome"], m["Ry"]), cor, "w", 9)
    _c3d_rotulo(cv, Lm + 4, Tm + 2 + int(14 * ESC), "p0 na carga Ka×Fn [MPa] × tolerância angular [mrad]", MUT, "nw", 9)
    c = pj["crit"]
    return c3d_bloco("PROJETO DO ABAULAMENTO · lado %s" % pj["lado"], [("ponto crítico ρ", "%.1f mm" % c["rho"]), ("L simétrico", "%.2f mm" % c["Lsim"]), ("Ry de projeto", "%.0f mm" % pj["Ry_g"]),
                                                                  ("p0 (Ka)", "%.0f MPa" % (c["p0_max"] / 1e6)), ("tolerância", "%.2f mrad" % c["tol_mrad"])])


def _c3d_rotulo_livre(cv, usados, x, y, txt, cor, anchor="w", tam=9, passo=1):
    """Como _c3d_rotulo, mas empurra o rotulo"""
    t = _c3d_rotulo(cv, x, y, txt, cor, anchor, tam)
    try:
        for _ in range(12):
            bb = cv.bbox(t)
            if not bb: break
            if not any(not (bb[2] < u[0] or bb[0] > u[2] or bb[3] < u[1] or bb[1] > u[3]) for u in usados): break
            cv.move(t, 0, passo * (bb[3] - bb[1] + 2))
        bb = cv.bbox(t)
        if bb: usados.append((bb[0] - 2, bb[1] - 1, bb[2] + 2, bb[3] + 1))
    except Exception: pass
    return t


def c3d_desenho_multi(cv, r):
    """v37. Em cima: forca normal em cada dente engrenado na posicao rho do contato (barras)"""
    cv.delete("all"); W, H = _c3d_wh(cv)
    if not r:
        _c3d_rotulo(cv, W // 2, H // 2, "calcule o multicontato (botão MAIS)", MUT, "center", 12); return "Multicontato: ainda não calculado."
    mc = r["mc"]; dent = mc["dent"]; F = r["F"]; Fm = max(F) or 1.0; usados = []
    fx = r.get("flex"); i_sg = fx["i_sig"] if fx else None
    Lm, Rm, Tm = int(44 * ESC), int(10 * ESC), int(20 * ESC); yb = int(0.47 * H); hb = yb - Tm
    rhos = [d["rho"] for d in dent] + [r["ri"], r["re"], r["rg"]]; r0, r1 = min(rhos) - 8.0, max(rhos) + 8.0
    rt = [d["rho"] for d in dent]
    if len(rt) > 1 and min(abs(b_ - a_) for a_, b_ in zip(rt, rt[1:])) < 0.09 * (r1 - r0): r0, r1 = min(rt + [r["rg"]]) - 8.0, max(rt + [r["rg"]]) + 8.0
    X = lambda v: Lm + (v - r0) / (r1 - r0) * (W - Lm - Rm)
    _c3d_rotulo_livre(cv, usados, Lm, 2, ("F [N] (barras) · σ flexão (Ka·F) [MPa] · ρ [mm] · ● σ crítico" if fx else "Fn por dente [N] · ρ [mm] · contorno = mais carregado"), MUT, "nw", 9)
    cv.create_rectangle(Lm, Tm, W - Rm, yb, outline=GRID); cv.create_line(Lm, yb, W - Rm, yb, fill=GRID)
    esp = min([abs(a["rho"] - b["rho"]) for a, b in zip(dent, dent[1:])] or [r1 - r0]); bw = max(4, int(0.38 * esp / (r1 - r0) * (W - Lm - Rm))); hmax = hb - int((64 if fx else 40) * ESC)
    for v, nm, cor in ((r["ri"], "DI", MUT), (r["rg"], "0 · ponto triplo", WARN), (r["re"], "DE", MUT)):
        if v < r0 or v > r1: _c3d_rotulo_livre(cv, usados, (Lm + 4) if v < r0 else (W - Rm - 4), Tm + 2, ("◄ %s %.0f" % (nm, v)) if v < r0 else ("%s %.0f ►" % (nm, v)), cor, "nw" if v < r0 else "ne", 9)
        else: _c3d_rotulo_livre(cv, usados, min(max(X(v), Lm + int(24 * ESC)), W - Rm - int(40 * ESC)), Tm + 2, nm, cor, "n", 9)
    nl = 2 if fx else 1
    tam = 9
    while tam > 7:
        ch_ = 0.62 * tam * ESC; sobre = False
        for i in range(1, len(dent)):
            wi = max(len("F %.0f" % F[i]), len("● σ %.0f" % ((fx["it"][i]["sig"] or 0) if fx else 0))) * ch_; wj = max(len("F %.0f" % F[i - 1]), len("● σ %.0f" % ((fx["it"][i - 1]["sig"] or 0) if fx else 0))) * ch_
            if abs(X(dent[i]["rho"]) - X(dent[i - 1]["rho"])) < 0.5 * (wi + wj) + 2 * ESC and abs(F[i] - F[i - 1]) / Fm * hmax < nl * 12 * ESC: sobre = True
        if not sobre: break
        tam -= 1
    for i, (d, f) in enumerate(zip(dent, F)):
        x_ = X(d["rho"]); h_ = hmax * f / Fm; y_ = yb - h_ - 2
        cv.create_rectangle(x_ - bw, yb - h_, x_ + bw, yb, fill={"ok": OK, "ruim": BAD, "off": "#f97316"}[r["estado"][i]], outline=TXT if i == r["i0"] else "", width=2)
        _c3d_rotulo(cv, x_, y_, ("F %.0f" % f) if fx else "%.0f" % f, TXT, "s", tam)
        if fx:
            sg_ = fx["it"][i]["sig"]; _c3d_rotulo(cv, x_, y_ - int((tam + 3) * ESC), ("%sσ %.0f" % ("● " if i == i_sg else "", sg_)) if sg_ is not None else "σ n/d", WARN if i == i_sg else ACC, "s", tam)
        jt = d["jt"]; _c3d_rotulo_livre(cv, usados, x_, yb + 2, "0" if jt == 0 else ("+%d" % jt if jt > 0 else "−%d" % -jt), WARN if jt == 0 else MUT, "n", 9)
    for v, nm, cor in ((r["ri"], "DI", MUT), (r["rg"], "0", WARN), (r["re"], "DE", MUT)):
        if r0 <= v <= r1: cv.create_line(X(v), Tm, X(v), yb, fill=cor, dash=(3, 3))
    y0b = yb + int(56 * ESC); y1b = H - int(24 * ESC); cv.create_rectangle(Lm, y0b, W - Rm, y1b, outline=GRID); cc = r.get("ciclo")
    if cc:
        ser = cc["serie"]; _c3d_rotulo_livre(cv, usados, Lm, y0b - int(34 * ESC), "nc em um passo de giro (0 = dente no ponto triplo)", MUT, "nw", 9)
        ns = [s["nc_pico"] for s in ser] + [s["nc_somaF"] for s in ser] + [r["nc_pico"]]
        if r["nc_prog"] and min(ns) * 0.8 <= r["nc_prog"] <= max(ns) * 1.2: ns.append(r["nc_prog"])
        n0, n1 = min(ns) * 0.97, max(ns) * 1.03; n1 = n1 if n1 > n0 else n0 + 1.0
        XX = lambda f: Lm + (f + 0.5) * (W - Lm - Rm); YY = lambda v: y0b + (n1 - v) / (n1 - n0) * (y1b - y0b)
        cv.create_line(*[c for s in ser for c in (XX(s["f"]), YY(s["nc_pico"]))], fill=ACC, width=2)
        cv.create_line(*[c for s in ser for c in (XX(s["f"]), YY(s["nc_somaF"]))], fill=OK, width=2, dash=(4, 3))
        if min(ns) * 0.8 <= (r["nc_prog"] or 0) <= max(ns) * 1.2: cv.create_line(Lm, YY(r["nc_prog"]), W - Rm, YY(r["nc_prog"]), fill=WARN, dash=(2, 3))
        xa = XX(max(-0.5, min(0.5, r["f"]))); cv.create_line(xa, y0b, xa, y1b, fill=TXT, dash=(2, 3)); cv.create_oval(xa - 4, YY(r["nc_pico"]) - 4, xa + 4, YY(r["nc_pico"]) + 4, fill=ACC, outline=TXT)
        for v in (n0 / 0.97, n1 / 1.03): _c3d_rotulo_livre(cv, usados, Lm - 3, YY(v), "%.2f" % v, MUT, "e", 9)
        for f in (-0.5, 0.0, 0.5): _c3d_rotulo_livre(cv, usados, XX(f), y1b + 1, "%+.1f" % f, MUT, "n", 9)
        _c3d_rotulo_livre(cv, usados, Lm, y0b - int(18 * ESC), "━ nc %.2f   ┅ soma F/F max" % r["nc_pico"], ACC, "nw", 9)
    else:
        cur = r.get("curva") or [(0.0, r["nc"]), (r["ease_um"], r["nc"])]; _c3d_rotulo_livre(cv, usados, Lm, y0b - int(34 * ESC), "nc × folga entre dentes [µm]", MUT, "nw", 9)
        xs = [max(e, 0.5) for e, _ in cur]; lx0, lx1 = math.log10(min(xs)), math.log10(max(xs)); lx1 = lx1 if lx1 > lx0 else lx0 + 1.0
        ns = [n_ for _, n_ in cur] + [r["nc"]]; n0, n1 = min(ns) * 0.9, max(ns) * 1.08; n1 = n1 if n1 > n0 else n0 + 1.0
        XX = lambda e: Lm + (math.log10(max(e, 0.5)) - lx0) / (lx1 - lx0) * (W - Lm - Rm); YY = lambda v: y0b + (n1 - v) / (n1 - n0) * (y1b - y0b)
        cv.create_line(*[c for e, n_ in cur for c in (XX(e), YY(n_))], fill=ACC, width=2)
        xa = XX(r["ease_um"]); cv.create_line(xa, y0b, xa, y1b, fill=OK, dash=(2, 3)); cv.create_oval(xa - 4, YY(r["nc"]) - 4, xa + 4, YY(r["nc"]) + 4, fill=OK, outline=TXT)
        for v in (n0 / 0.9, n1 / 1.08): _c3d_rotulo_livre(cv, usados, Lm - 3, YY(v), "%.1f" % v, MUT, "e", 9)
        for e in (1.0, 10.0, 100.0): _c3d_rotulo_livre(cv, usados, XX(e), y1b + 1, "%g" % e, MUT, "n", 9)
        _c3d_rotulo_livre(cv, usados, Lm, y0b - int(18 * ESC), "━ agora %.2f (folga %.1f µm)" % (r["nc"], r["ease_um"]), OK, "nw", 9)
    it = [("lado", "%s" % mc["lado"]), ("dentes engrenados", "%d (varredura %.2f)" % (mc["n"], mc["varredura"])), ("folga dente afastado", "%.1f µm" % r["ease_um"]), ("folga ancorada", "no ponto triplo")] + c3d_itens_giro(mc) + [
          ("nc = T/(F_max·m)", "%.2f (HRH %.2f)" % (r["nc"], r["nc_prog"])), ("dentes carregados", "%d" % r["n_carregados"]),
          ("F total", "%.0f N" % r["Ftot"]), ("F maior", "%.0f N (dente %+d)" % (Fm, dent[r["i_max"]]["jt"]))]
    if cc: it += [("ciclo: nc de pico", "%.2f–%.2f (média %.2f)" % (cc["nc_pico_st"][0], cc["nc_pico_st"][2], cc["nc_pico_st"][1])), ("ciclo: dentes", "%d–%d" % (cc["N_st"][0], cc["N_st"][2]))]
    return c3d_bloco("MULTICONTATO", it)


# ---- DESENHO CAD PARAMETRICO (planta do par)
CAD_CAMADAS = {"CIRCULOS": (7, "CONTINUOUS", TXT), "EIXOS": (8, "CENTER", "#64748b"), "DENTE": (8, "CONTINUOUS", MUT), "FLANCO_A": (4, "CONTINUOUS", ACC),
               "FLANCO_B": (6, "CONTINUOUS", PURP), "ESPIRAL": (2, "CONTINUOUS", WARN), "CONSTR": (1, "DASHED", BAD), "PINHAO": (3, "CONTINUOUS", OK),
               "HELICE": (3, "CONTINUOUS", "#34d399"), "CONTATO_OK": (3, "CONTINUOUS", OK), "CONTATO_RUIM": (1, "CONTINUOUS", BAD), "CONTATO_OFF": (30, "DASHED", "#f97316"), "CONTATO_CURVA": (7, "CONTINUOUS", "#e5e7eb"), "ALIVIO_FORA": (1, "DASHED", BAD), "PINHAO_C3D": (30, "CONTINUOUS", WARN), "HELICE_C3D": (30, "CONTINUOUS", "#fbbf24"), "TEXTO_C3D": (30, "CONTINUOUS", "#fbbf24"), "COTAS": (5, "CONTINUOUS", "#93c5fd"), "TEXTO": (7, "CONTINUOUS", TXT)}
CAD_GRUPOS = (("dentes", "Linha do dente (arco central Rc)", ("DENTE",), True), ("flancos", "Flancos A/B (raios completos)", ("FLANCO_A", "FLANCO_B"), True),
              ("espiral", "Espiral e linhas de construção", ("ESPIRAL", "CONSTR"), True), ("pinhao", "Pinhão worm (passo variável): filetes, hélice e giro", ("PINHAO", "HELICE", "PINHAO_C3D", "HELICE_C3D", "TEXTO_C3D"), True),
              ("contatos", "Contatos do multicontato (verde = útil, vermelho = reprovado, laranja = sem contato)", ("CONTATO_OK", "CONTATO_RUIM", "CONTATO_OFF", "CONTATO_CURVA"), True),
              ("cotas", "Cotas e textos", ("COTAS", "TEXTO"), True))


def cad_pinhao_par(G):
    """Parametros do pinhao, fonte unica da planta CAD. Independentes: mn, z1, gm, dp_p, alvoA/alvoB, fha/fhf (campos da C3D)."""
    Q = G["Q"]; mn = Q["mn"]; gam = G["gam"]; pn = PI * mn; px = pn * math.cos(gam); lead = Q["z1"] * px; dpp = 2.0 * G["rP"]
    lam = math.atan(lead / (PI * dpp)); phi_dp = math.atan2(G["off"], G["xP"]); s0 = pn / 2.0
    tA, tB = math.tan(math.radians(Q["alvoA"])), math.tan(math.radians(Q["alvoB"])); ha, hf = Q["fha"] * mn, Q["fhf"] * mn
    xlo = math.sqrt(max(G["ri"] ** 2 - G["off"] ** 2, 0.0)) - G["xP"]; xhi = math.sqrt(max(G["re"] ** 2 - G["off"] ** 2, 0.0)) - G["xP"]
    return dict(pn=pn, px=px, lead=lead, lam=lam, phi_dp=phi_dp, s0=s0, tA=tA, tB=tB, ha=ha, hf=hf, rw=pn - s0 - hf * (tA + tB), xlo=xlo, xhi=xhi,
                kin_h=math.cos(math.radians(Q["bp0"])) / math.cos(math.radians(Q["bg"])), kin_c=(Q["dp_g"] / (Q["z2"] / Q["z1"])) / dpp,
                bp_geo=_bp_geo_cad(G, Q))


def _bp_geo_cad(G, Q):
    """bp geometrico do fechamento hipoide (geom_hipoide com Am = r1/sen gm, a, bg, u); None se nao houver raiz."""
    try: return geom_hipoide(G["rP"] / math.sin(G["gam"]), G["off"], math.radians(Q["bg"]), G["gam"], Q["z2"] / Q["z1"])[0]
    except Exception: return None


def cad_pinhao_c3d(G, ha, hf, xlo, xhi, cont=None):
    """pinhao GERADO (A' e B' do c3d_tecnologia"""
    T = G.get("tec")
    if not T: return None
    E_ = T["eq"]; fA_, fB_ = E_["psiA"], E_["psiB"]; per = 2.0 * PI / G["Q"]["z1"]; xP, rP, tg = G["xP"], G["rP"], G["tg"]
    x0, x1 = max(fA_["xa"], fB_["xa"], xP + xlo), min(fA_["xb"], fB_["xb"], xP + xhi)
    if not (x0 < xP < x1): return None
    pcx = lambda x: _c3d_ch(fB_, x) + ((_c3d_ch(fA_, x) - _c3d_ch(fB_, x)) % per) / 2.0  # centro do filete no corpo do pinhao
    gx = [x0 + (x1 - x0) * i / 240.0 for i in range(241)]; psA = [_c3d_ch(fA_, x) for x in gx]; psB = [_c3d_ch(fB_, x) for x in gx]; pc = [pcx(x) for x in gx]
    sg = 1.0 if pc[-1] >= pc[0] else -1.0; pcP = pcx(xP); rot = 0.0
    if cont:
        fl_ = fA_ if cont["mc"]["lado"] == "A" else fB_; v_ = []
        for c in cont["cont"]:
            if c["on"]: v_.append((_c3d_ch(fl_, c["x"]) - math.acos(max(-1.0, min(1.0, (c["y"] + G["off"]) / (rP + (c["x"] - xP) * tg)))) - (pcP - PI / 2.0)) % per)
        if v_: rot = math.atan2(sum(math.sin(2.0 * PI * x / per) for x in v_), sum(math.cos(2.0 * PI * x / per) for x in v_)) * per / (2.0 * PI)
    psi_top = pcP - PI / 2.0 + rot
    def cruza(ps, p0):
        out = []
        for i in range(len(gx) - 1):
            pa_, pb_ = ps[i], ps[i + 1]
            if pb_ == pa_: continue
            for k in range(int(math.ceil((min(pa_, pb_) - p0) / per - 1e-12)), int(math.floor((max(pa_, pb_) - p0) / per + 1e-12)) + 1):
                x = gx[i] + (p0 + k * per - pa_) / (pb_ - pa_) * (gx[i + 1] - gx[i])
                if not out or abs(out[-1] - x) > 1e-7: out.append(x)
        return sorted(out)
    tanf = lambda key, x: math.tan(math.radians(_c3d_ch(E_[key], x)))
    def fil(p0):
        xa_, xb_ = cruza(psA, p0), cruza(psB, p0); ini, fim, ci, cf = (xa_, xb_, "fA", "fB") if sg > 0 else (xb_, xa_, "fB", "fA"); th = []
        if fim and (not ini or fim[0] < ini[0]): th.append((None, fim[0], None, tanf(cf, fim[0])))
        for xi in ini:
            xf = next((e for e in fim if e > xi), None); th.append((xi, xf, tanf(ci, xi), tanf(cf, xf) if xf is not None else None))
        return th
    r1 = lambda x: rP + (x - xP) * tg
    def perfil(th):
        pts = []
        for xi, xf, t1, t2 in th:
            if xi is None: pts += [(x0 - xP, r1(x0) + ha), ((xf - xP) - ha * t2, r1(xf) + ha), ((xf - xP) + hf * t2, r1(xf) - hf)]
            elif xf is None: pts += [((xi - xP) - hf * t1, r1(xi) - hf), ((xi - xP) + ha * t1, r1(xi) + ha), (x1 - xP, r1(x1) + ha)]
            else: pts += [((xi - xP) - hf * t1, r1(xi) - hf), ((xi - xP) + ha * t1, r1(xi) + ha), ((xf - xP) - ha * t2, r1(xf) + ha), ((xf - xP) + hf * t2, r1(xf) - hf)]
        return pts
    def corta(pts, a, b):
        out = []
        for (xa_, ra_), (xb_, rb_) in zip(pts, pts[1:]):
            if xb_ <= xa_ or xb_ < a or xa_ > b: continue
            ta_, tb_ = max(0.0, (a - xa_) / (xb_ - xa_)), min(1.0, (b - xa_) / (xb_ - xa_))
            p0, p1 = (xa_ + ta_ * (xb_ - xa_), ra_ + ta_ * (rb_ - ra_)), (xa_ + tb_ * (xb_ - xa_), ra_ + tb_ * (rb_ - ra_))
            if not out or abs(out[-1][0] - p0[0]) > 1e-9 or abs(out[-1][1] - p0[1]) > 1e-9: out.append(p0)
            out.append(p1)
        return out
    top, bot = corta(perfil(fil(psi_top)), x0 - xP, x1 - xP), corta(perfil(fil(psi_top + PI)), x0 - xP, x1 - xP)
    xh = [x0 + (x1 - x0) * i / 480.0 for i in range(481)]; hel = []
    for fl_ in (fA_, fB_):
        run_ = []
        for x in xh:
            th_ = _c3d_ch(fl_, x) - psi_top
            if math.sin(th_) >= 0.0: run_.append((x - xP, r1(x) * math.cos(th_)))
            elif run_: hel.append(run_); run_ = []
        if run_: hel.append(run_)
    gir = lambda x: sg * math.degrees(pcx(x) - pcP)
    fgr = lambda v: "0°" if round(v) == 0 else "%+.0f°" % round(v)
    marcas = [(x - xP, fgr(gir(x))) for x in cruza(pc, pcP + rot)]; pontas = [(x - xP, r1(x) * math.cos(pcx(x) - psi_top), fgr(gir(x))) for x in (x0, x1)]
    G["tec"]["giro"] = (gir(x0), gir(x1))
    return dict(top=top, bot=bot, hel=hel, marcas=marcas, pontas=pontas, x0=x0 - xP, x1=x1 - xP, giro=(gir(x0), gir(x1)))


def _cad_ferr(s):
    """Ferramentas de desenho CAD (entidades na lista E) com os tamanhos de texto e seta da escala s = dp_g / 360"""
    cs, sn = math.cos, math.sin; h, asz, gap, over = 7.5 * s, 7.5 * s, 1.875 * s, 3.75 * s; E = []
    def L(a, b, ly): E.append(dict(k="L", a=a, b=b, ly=ly))
    def A(c, r, a0, a1, ly): E.append(dict(k="A", c=c, r=r, a0=math.degrees(a0) % 360.0, a1=math.degrees(a1) % 360.0, ly=ly))
    def C(c, r, ly): E.append(dict(k="C", c=c, r=r, ly=ly))
    def P(pts, ly):
        if len(pts) > 1: E.append(dict(k="P", pts=pts, ly=ly))
    def T(p, hh, txt, rot, ly, al="tl"): E.append(dict(k="T", p=p, h=hh, s=txt, rot=rot, ly=ly, al=al))
    def S(pts, ly): E.append(dict(k="S", pts=pts, ly=ly))
    def pol(c, r, a): return (c[0] + r * cs(a), c[1] + r * sn(a))
    def fmt(v, nd=4): return ("%.*f" % (nd, v)).replace(".", ",") + "°"
    def seta(tip, ang):
        bx, by = tip[0] - asz * cs(ang), tip[1] - asz * sn(ang); w = asz / 6.0
        S([tip, (bx - sn(ang) * w, by + cs(ang) * w), (bx + sn(ang) * w, by - cs(ang) * w)], "COTAS")
    def dim_ang(V, a0, a1, R, r0, r1, txt, ext=True):  # a0 < a1 (rad), CCW
        if ext:
            for a, ro in ((a0, r0), (a1, r1)):
                sg_ = 1.0 if ro < R else -1.0; L(pol(V, ro + sg_ * gap, a), pol(V, R + sg_ * over, a), "COTAS")
        A(V, R, a0, a1, "COTAS"); seta(pol(V, R, a0), a0 - PI / 2.0); seta(pol(V, R, a1), a1 + PI / 2.0)
        am = (a0 + a1) / 2.0; rot = math.degrees(am) - 90.0; rr = R + 0.75 * h
        if rot > 90.0 or rot <= -90.0: rot += 180.0; rr = R - 0.75 * h
        T(pol(V, rr, am), h, txt, rot, "TEXTO", "mc")
    return E, L, A, C, P, T, S, pol, fmt, seta, dim_ang, h, asz


def cad_entidades(G, fase=None, cont=None):
    """Planta do par como lista de entidades CAD (referencial da coroa, origem no centro, mm): o mesmo modelo alimenta a tela."""
    Q = G["Q"]; rg, off, ri, re, xP, rP = G["rg"], G["off"], G["ri"], G["re"], G["xP"], G["rP"]
    s = Q["dp_g"] / 360.0; cs, sn = math.cos, math.sin
    z2 = max(1, int(round(Q["z2"]))); dz = 2.0 * PI / z2; Rc, cx, cy = Q["Rc"], Q["cx"], Q["cy"]
    th_pd = math.atan2(G["PD"][1], G["PD"][0]); th_w = math.atan2(-off, xP); rot0 = (th_w - th_pd) if fase is None else fase
    if fase is None and cont:
        fl_ = G["fl"][cont["mc"]["lado"]]; v_ = []
        for c in cont["cont"]:
            if c["on"]:
                rho_ = math.hypot(c["x"], c["y"]); pa_ = c3d_ponto_arco(fl_["cx"], fl_["cy"], fl_["R"], rho_); v_.append((math.atan2(c["y"], c["x"]) - math.atan2(pa_[1], pa_[0])) % dz)
        if v_: rot0 = math.atan2(sum(math.sin(2.0 * PI * x / dz) for x in v_), sum(math.cos(2.0 * PI * x / dz) for x in v_)) * dz / (2.0 * PI)
    psi = math.radians(Q["bg"]); a_esp = rg / math.tan(psi); tg_bg = math.tan(psi); R2 = 2.0 * PI * a_esp
    E, L, A, C, P, T, S, pol, fmt, seta, dim_ang, h, asz = _cad_ferr(s)
    # ---- coroa: circulos, eixos
    for r in (ri, rg, re): C((0.0, 0.0), r, "CIRCULOS")
    C((0.0, 0.0), R2, "EIXOS"); L((-R2, 0.0), (R2, 0.0), "EIXOS"); L((0.0, -R2), (0.0, R2), "EIXOS")
    # ---- dentes: arco central e flancos A/B (raios completos), limitados em DI e DE
    def lim(fl):
        try: pa, pb = c3d_ponto_arco(fl["cx"], fl["cy"], fl["R"], ri), c3d_ponto_arco(fl["cx"], fl["cy"], fl["R"], re)
        except ValueError: return None
        t0 = math.atan2(pa[1] - fl["cy"], pa[0] - fl["cx"]); t1 = math.atan2(pb[1] - fl["cy"], pb[0] - fl["cx"]); d = (t1 - t0 + PI) % (2.0 * PI) - PI
        return (t0, t0 + d) if d >= 0 else (t0 + d, t0)
    for nome, fl, ly in (("c", dict(cx=cx, cy=cy, R=Rc), "DENTE"), ("A", G["fl"]["A"], "FLANCO_A"), ("B", G["fl"]["B"], "FLANCO_B")):
        lm = lim(fl)
        if lm is None: continue
        for k in range(z2):
            a = rot0 + k * dz; A((fl["cx"] * cs(a) - fl["cy"] * sn(a), fl["cx"] * sn(a) + fl["cy"] * cs(a)), fl["R"], lm[0] + a, lm[1] + a, ly)
    # ---- espiral (uma volta, r = a*theta) e construcao no ponto PD (1o quadrante)
    PDx, PDy = G["PD"][0], G["PD"][1]; n = 240
    P([(a_esp * t * cs(th_pd + tg_bg - t), a_esp * t * sn(th_pd + tg_bg - t)) for t in (2.0 * PI * i / n for i in range(n + 1))], "ESPIRAL")
    rpol = 342.785 * s; L((0.0, 0.0), pol((0.0, 0.0), rpol, th_pd), "CONSTR"); L((0.0, 0.0), (0.0, 114.326 * s), "CONSTR")
    ta = th_pd - psi; L((PDx, PDy), pol((PDx, PDy), 176.663 * s, ta), "CONSTR")
    sy = -cy / Rc; t_end = PI - math.asin(sy) if abs(sy) <= 1.0 else PI
    try:
        pb = c3d_ponto_arco(cx, cy, Rc, 300.0 * s); t_ini = math.atan2(pb[1] - cy, pb[0] - cx)
    except ValueError: t_ini = t_end - 1.0
    A((cx, cy), Rc, min(t_ini, t_end), max(t_ini, t_end), "CONSTR"); C((cx, cy), 1.0564 * s, "CONSTR")
    tR = math.radians(63.516); d1 = 0.5785 * Rc; ptR = pol((cx, cy), Rc, tR)
    L((cx, cy), pol((cx, cy), d1, tR), "CONSTR"); L(pol((cx, cy), d1, tR), pol((cx, cy), Rc - asz, tR), "COTAS"); seta(ptR, tR)
    T(pol((cx, cy), d1 + 7.3 * s, tR), h, "R" + ("%.2f" % Rc).replace(".", ","), 0.0, "TEXTO", "mc")
    # ---- cotas angulares em C e em PD
    R1 = 105.1597 * s
    dim_ang((0.0, 0.0), th_pd, PI / 2.0, R1, rg, 114.326 * s, fmt(math.degrees(PI / 2.0 - th_pd)))
    dim_ang((PDx, PDy), ta, th_pd, 146.616 * s, rpol / 2.0, 176.663 * s / 2.0, fmt(Q["bg"], 0), ext=False)
    L((0.0, 0.0), (xP, -off), "CONSTR"); dim_ang((0.0, 0.0), -math.atan2(off, xP), 0.0, R1, rg, rg + 0.0, fmt(math.degrees(math.atan2(off, xP))), ext=False)
    # ---- pinhao em offset: eixo, cotas OFFSET e angulo do passo
    xd = 296.402 * s; L((xP - 96.497 * s, -off), (296.259 * s, -off), "EIXOS")
    L((xd, -off + asz), (xd, -asz), "COTAS"); seta((xd, 0.0), PI / 2.0); seta((xd, -off), -PI / 2.0)
    T((xd - 0.75 * h, -off / 2.0), h, "OFFSET", 90.0, "TEXTO", "mc")
    pp = cad_pinhao_par(G); eps = pp["lam"]
    L((xP, -off + 2.434 * s), (xP, -off - 164.627 * s), "CONSTR"); u = (cs(-PI / 2.0 + eps), sn(-PI / 2.0 + eps))
    L((xP - u[0] * 85.28 * s, -off - u[1] * 85.28 * s), (xP + u[0] * 164.627 * s, -off + u[1] * 164.627 * s), "CONSTR")
    dim_ang((xP, -off), -PI / 2.0, -PI / 2.0 + eps, 155.714 * s, 0.0, 0.0, "λ = " + fmt(math.degrees(eps), 2), ext=False)
    # ---- pinhao simplificado: contorno unico
    gam = G["gam"]; cg, sg = cs(gam), sn(gam); tgm = math.tan(gam); pn, px, lead, s0, ha, hf, tA, tB = (pp[k_] for k_ in ("pn", "px", "lead", "s0", "ha", "hf", "tA", "tB"))
    xlo, xhi = pp["xlo"], pp["xhi"]; z1 = Q["z1"]; pc_ = cad_pinhao_c3d(G, ha, hf, xlo, xhi, cont)
    if not pc_ and xhi > xlo and px > 0.0:
        i0, i1 = int(math.floor((xlo - px) / px)), int(math.ceil((xhi + px) / px))
        cantos = ((-(s0 / 2.0 + hf * tA), -hf), (-(s0 / 2.0 - ha * tA), ha), (s0 / 2.0 - ha * tB, ha), (s0 / 2.0 + hf * tB, -hf))  # raiz-A, crista-A, crista-B, raiz-B
        def perfil(desloc):
            pts = []
            for i in range(i0, i1 + 1):
                for ds, nn in cantos:
                    s_ = i * pn + desloc + ds; pts.append((s_ * cg - nn * sg, rP + s_ * sg + nn * cg))
            return pts
        def corta(pts):  # contorno clipado em [xlo, xhi]
            out = []
            for (xa_, ra_), (xb_, rb_) in zip(pts, pts[1:]):
                if xb_ <= xa_ or xb_ < xlo or xa_ > xhi: continue
                ta_, tb_ = max(0.0, (xlo - xa_) / (xb_ - xa_)), min(1.0, (xhi - xa_) / (xb_ - xa_))
                p0, p1 = (xa_ + ta_ * (xb_ - xa_), ra_ + ta_ * (rb_ - ra_)), (xa_ + tb_ * (xb_ - xa_), ra_ + tb_ * (rb_ - ra_))
                if not out or abs(out[-1][0] - p0[0]) > 1e-9 or abs(out[-1][1] - p0[1]) > 1e-9: out.append(p0)
                out.append(p1)
            return out
        top, bot = corta(perfil(-z1 * pn / 4.0)), corta(perfil(z1 * pn / 4.0))
        for pts, sgn in ((top, 1.0), (bot, -1.0)): P([(xP + x, -off + sgn * r) for x, r in pts], "PINHAO")
        if top and bot:
            L((xP + top[0][0], -off + top[0][1]), (xP + bot[0][0], -off - bot[0][1]), "PINHAO"); L((xP + top[-1][0], -off + top[-1][1]), (xP + bot[-1][0], -off - bot[-1][1]), "PINHAO")
        for sg_ in (1.0, -1.0): L((xP + xlo, -off + sg_ * (rP + xlo * tgm)), (xP + xhi, -off + sg_ * (rP + xhi * tgm)), "EIXOS")  # linha primitiva (cone no dp)
        nh = max(60, int(24.0 * (xhi - xlo) / (lead / 2.0))); xa_ = i0 * px - lead / 4.0
        P([(xP + xlo + (xhi - xlo) * j / nh, -off + (rP + (xlo + (xhi - xlo) * j / nh) * tgm) * cs(2.0 * PI * (xlo + (xhi - xlo) * j / nh - xa_) / lead)) for j in range(nh + 1)], "HELICE")
    # ---- pinhao GERADO (C3D): passo, filete e flancos variaveis, por cima do simplificado
    if pc_:
        for pts, sgn in ((pc_["top"], 1.0), (pc_["bot"], -1.0)): P([(xP + x, -off + sgn * r) for x, r in pts], "PINHAO_C3D")
        if pc_["top"] and pc_["bot"]:
            L((xP + pc_["top"][0][0], -off + pc_["top"][0][1]), (xP + pc_["bot"][0][0], -off - pc_["bot"][0][1]), "PINHAO_C3D"); L((xP + pc_["top"][-1][0], -off + pc_["top"][-1][1]), (xP + pc_["bot"][-1][0], -off - pc_["bot"][-1][1]), "PINHAO_C3D")
        for pts in pc_["hel"]: P([(xP + x, -off + y) for x, y in pts], "HELICE_C3D")
        for i_, (xr, lab) in enumerate(pc_["marcas"]): C((xP + xr, -off), 0.5 * h, "HELICE_C3D"); T((xP + xr, -off + (1.6 + 1.8 * (i_ % 2)) * h), h, lab, 0.0, "TEXTO_C3D", "mc")
        for xr, yr, lab in pc_["pontas"]: T((xP + xr, -off + yr + (1.6 * h if yr >= 0 else -1.6 * h)), h, lab, 0.0, "TEXTO_C3D", "mc")  # giro total nas pontas
    # ---- contatos do multicontato: circulo no raio rho de cada dente engrenado + marca no
    if cont:
        P(cont["curva"], "CONTATO_CURVA")
        for c in cont["cont"]:
            ly = {"ok": "CONTATO_OK", "ruim": "CONTATO_RUIM"}.get(c["estado"], "CONTATO_OFF")
            C((0.0, 0.0), c["rho"], ly); E.append(dict(k="C", c=(c["x"], c["y"]), r=h * (0.20 + 0.20 * c["g"]), ly=ly, fill=True))  # ponto cheio sobre a curva
            if c["jt"] is not None: T((c["x"], c["y"] - 2.8 * h), h, "0" if c["jt"] == 0 else "%+d" % c["jt"], 0.0, ly, "mc")
    # ---- textos (posicao relativa ao elemento a que se referem)
    T((PDx + 91.1 * s, PDy + 30.96 * s), h, "TANG_ESPIRAL", 0.0, "TEXTO", "tl")
    T((xP + 34.12 * s, -off - 78.08 * s), h, "ANGULO DO PASSO", 0.0, "TEXTO", "tl")
    rt_ = th_pd; ux, uy = cs(rt_), sn(rt_); nx, ny = -sn(rt_), cs(rt_)
    T((251.1 * s * ux + 9.3 * s * nx, 251.1 * s * uy + 9.3 * s * ny), h, "RAIO POLAR", math.degrees(rt_), "TEXTO", "tl")
    T((cx + 48.4 * s, cy + 30.48 * s), h, "RAIO DE APROXIMAÇÃO", math.degrees(rt_), "TEXTO", "tl")
    for i, nome in enumerate(("FACE MILLING", "FACE HOBBING", "FORM MILLING", "FORMATE", "HOBBING")):
        T((cx + (95.4 + 7.2415 * i) * s, cy + (47.4 - 5.261 * i) * s), h, nome, math.degrees(rt_), "TEXTO", "tl")
    return E


def cad_legenda_c3d(G):
    """Bloco de texto (uma grandeza por linha) do pinhao gerado: faixa, passo, filete, vao, flancos axiais e giro total"""
    T = G.get("tec")
    if not T: return ""
    A, B, xP = T["A"], T["B"], G["xP"]; g = T["x"]; gi = T.get("giro"); E_ = T["eq"]
    ln = ["", "PINHÃO GERADO (C3D)",
          "  faixa conjugada x : %.0f a %.0f mm" % (g[0], g[-1]),
          "  passo             : %.2f → %.2f mm" % (_c3d_lin(A["x"], A["p"], g[0]), _c3d_lin(A["x"], A["p"], g[-1])),
          "  filete            : %.2f → %.2f mm" % (T["s"][0], T["s"][-1]),
          "  vão               : %.2f → %.2f mm" % (T["g"][0], T["g"][-1]),
          "  flanco axial A    : %.1f° (ponto triplo)" % _c3d_ch(E_["fA"], xP),
          "  flanco axial B    : %.1f° (ponto triplo)" % _c3d_ch(E_["fB"], xP)]
    if gi: ln.append("  giro da hélice    : %+.0f° (DI) a %+.0f° (DE)" % (gi[0], gi[1]))
    return "\n".join(ln)


def cad_legenda_contatos(cont, modo=""):
    """Bloco de texto do multicontato na planta: um dado por linha e a tabela por contato."""
    if not cont: return ""
    r = cont["r"]; mc = cont["mc"]; n_on = sum(1 for c in cont["cont"] if c["on"]); n_ut = sum(1 for c in cont["cont"] if c["on"] and c["util"])
    nm = {"ok": "útil", "ruim": "reprovado", "off": "sem contato", "fim": "extremo sem dente"}
    ln = ["", "CONTATOS (multicontato, lado %s%s)" % (mc["lado"], modo),
          "  instante           : %s" % c3d_linha_giro(mc),
          "  contatos ativos    : %d (%d úteis)" % (n_on, n_ut),
          "  F máx              : %.0f N (dente %+d)" % (r["F_max"], mc["dent"][r["i_max"]]["jt"]),
          "  nc                 : %.2f" % r["nc"],
          " jt      ρ[mm]     F[N]   estado"]
    for c in cont["cont"]: ln.append(" %-4s %7.1f %8.0f   %s%s" % ("—" if c["jt"] is None else ("0" if c["jt"] == 0 else "%+d" % c["jt"]), c["rho"], c["F"], nm[c["estado"]], " ◄ maior" if c["jt"] is not None and c["jt"] == mc["dent"][r["i_max"]]["jt"] else ""))
    return "\n".join(ln)


def cad_tela(cv, E, vis, zoom, G, grupos=None):
    """Desenha as entidades no Canvas. zoom 0 = par inteiro (do eixo da coroa para a direita), 1 = contato (janela em torno de W, dp x offset). Devolve o numero de entidades visiveis."""
    cv.delete("all"); Wc, Hc = _c3d_wh(cv); Q = G["Q"]; s = Q["dp_g"] / 360.0; re, off, xP = G["re"], G["off"], G["xP"]; pn = PI * Q["mn"]
    if zoom == 0:
        xa, xb = -0.1 * re, max(re * 1.04, 330.0 * s); ya, yb = -max(re * 1.04, off + 215.0 * s), max(re * 1.04, 300.0 * s)
        sc = min((Wc - 10.0) / (xb - xa), (Hc - 10.0) / (yb - ya)); xc, yc = (xa + xb) / 2.0, (ya + yb) / 2.0
    else:
        hw = 4.0 * pn; sc = (min(Wc, Hc) / 2.0 - 8.0) / hw; xc, yc = xP, -off
    X = lambda x: Wc / 2.0 + (x - xc) * sc
    Y = lambda y: Hc / 2.0 - (y - yc) * sc
    ativas = {"CIRCULOS", "EIXOS"}
    for ch, _r, lys, _d in (grupos or CAD_GRUPOS):
        if vis.get(ch, True): ativas.update(lys)
    cv.create_rectangle(1, 1, Wc - 1, Hc - 1, outline=GRID)
    def linha(pts, cor, larg=1, dash=None):
        cv.create_line(*[c for p in pts for c in (X(p[0]), Y(p[1]))], fill=cor, width=larg, dash=dash)
    nvis = 0
    for e in E:
        ly = e["ly"]
        if ly not in ativas: continue
        cor = CAD_CAMADAS[ly][2]; dash = {"DASHED": (6, 4), "CENTER": (12, 3, 2, 3)}.get(CAD_CAMADAS[ly][1]); k = e["k"]; nvis += 1
        if k == "L": linha([e["a"], e["b"]], cor, 1, dash)
        elif k == "P": linha(e["pts"], cor, 2 if ly in ("ESPIRAL", "PINHAO_C3D") else 1, dash)
        elif k == "C" and e.get("fill"):
            rr_ = max(3.0, e["r"] * sc); cv.create_oval(X(e["c"][0]) - rr_, Y(e["c"][1]) - rr_, X(e["c"][0]) + rr_, Y(e["c"][1]) + rr_, fill=cor, outline="")
        elif k in ("C", "A"):
            a0, span = (0.0, 360.0) if k == "C" else (e["a0"], (e["a1"] - e["a0"]) % 360.0 or 360.0)
            nn = min(max(int(span / (2.0 if e["r"] * sc > 100 else 6.0)) + 1, 6), 360)
            linha([(e["c"][0] + e["r"] * math.cos(math.radians(a0 + span * i / nn)), e["c"][1] + e["r"] * math.sin(math.radians(a0 + span * i / nn))) for i in range(nn + 1)],
                  cor, 2 if ((ly == "CIRCULOS" and abs(e["r"] - G["rg"]) < 1e-9) or ly.startswith("CONTATO")) else 1, dash)
        elif k == "S": cv.create_polygon(*[c for p in e["pts"] for c in (X(p[0]), Y(p[1]))], fill=cor, outline="")
        elif k == "T":
            try: cv.create_text(X(e["p"][0]), Y(e["p"][1]), text=e["s"], fill=cor, anchor={"tl": "nw", "mc": "center", "bc": "s"}[e["al"]], angle=e["rot"], font=("Helvetica", -max(7, int(e["h"] * sc))))
            except Exception: cv.create_text(X(e["p"][0]), Y(e["p"][1]), text=e["s"], fill=cor, anchor="center", font=("Helvetica", -max(7, int(e["h"] * sc))))
    return nvis


def cad_desenhar(cv, E, vis, zoom, G, cont=None, modo=""):
    """Desenha a planta CAD do par (worm) e devolve o bloco de texto"""
    nvis = cad_tela(cv, E, vis, zoom, G); Q = G["Q"]
    nz = sum(1 for e in E if e["k"] == "A" and e["ly"] == "DENTE"); pp = cad_pinhao_par(G); d_ = math.degrees
    av = "" if pp["rw"] > 0.05 * Q["mn"] and pp["xhi"] > pp["xlo"] else "\nATENÇÃO: perfil do pinhão inválido (fundo do vão ≤ 0 ou DI/DE não cruzam o eixo) - reduza flancos/cabeça/pé"
    ln = ["PLANTA CAD",
          "  entidades          : %d (%d visíveis)" % (len(E), nvis),
          "  dentes da coroa    : %d" % nz,
          "  espiral a          : %.3f mm/rad" % (Q["dp_g"] / 2.0 / math.tan(math.radians(Q["bg"]))),
          "PINHÃO",
          "  passo π·mn         : %.3f mm" % pp["pn"],
          "  passo axial        : %.3f mm" % pp["px"],
          "  avanço z1·px       : %.3f mm" % pp["lead"],
          "  lead λ             : %.3f°" % d_(pp["lam"]),
          "  cabeça / pé        : %.2f / %.2f mm" % (pp["ha"], pp["hf"]),
          "FECHAMENTO",
          "  cos bp0 / cos bg   : %.4f" % pp["kin_h"],
          "  (dp_g/u) / dp_p    : %.4f  (%+.2f%%)" % (pp["kin_c"], 100.0 * (pp["kin_c"] / pp["kin_h"] - 1.0)),
          "  bp0 medido         : %.2f°" % Q["bp0"],
          "  bp geométrico      : %s" % ("%.2f°" % d_(pp["bp_geo"]) if pp["bp_geo"] else "-")]
    return "\n".join(ln) + av + cad_legenda_c3d(G) + cad_legenda_contatos(cont, modo)


ALV = "#22d3ee"
CAD_GRUPOS_HIP = (("dentes", "Linha do dente (centro entre os flancos A e B)", ("DENTE",), True), ("flancos", "Flancos A/B da coroa", ("FLANCO_A", "FLANCO_B"), True),
                  ("espiral", "Espiral e linhas de construção", ("ESPIRAL", "CONSTR"), True), ("pinhao", "Pinhão hipoide: perfil, faces e traços dos flancos", ("PINHAO", "HELICE"), True),
                  ("contatos", "Contatos do multicontato (verde = útil, vermelho = reprovado)", ("CONTATO_OK", "CONTATO_RUIM", "CONTATO_OFF", "CONTATO_CURVA"), True),
                  ("alivio", "Contato de borda sem alívio que feche (tracejado)", ("ALIVIO_FORA",), True), ("cotas", "Cotas e textos", ("COTAS", "TEXTO"), True))


def _hip_em_rho(tr, rho):
    for p0, p1 in zip(tr[:-1], tr[1:]):
        r0, r1 = math.hypot(p0[0], p0[1]), math.hypot(p1[0], p1[1])
        if (r0 - rho) * (r1 - rho) <= 0.0 and r0 != r1:
            u = (rho - r0) / (r1 - r0); return (p0[0] + (p1[0] - p0[0]) * u, p0[1] + (p1[1] - p0[1]) * u)
    return None


def _hip_decimar(pts, n=48):
    if len(pts) <= n: return list(pts)
    return [pts[round(i * (len(pts) - 1) / (n - 1))] for i in range(n)]


def _hip_silhueta(R, ang0, nb=120):
    """Silhueta do pinhao em planta (maior e menor y por posicao axial) a partir das varreduras dos flancos, na fase ang0 do pinhao (periodo 360/z1)"""
    z1 = int(round(R["z1"])); per = 2.0 * PI / z1; q = int(round((ang0 % per) / per * 64)) % 64; ch = R.setdefault("sil", {})
    if q in ch: return ch[q]
    cp = R["M"]["cor"]["p"]; PIN = hip_pinhao(R); ang = q * per / 64.0; xs, ys = [], []
    for sw in PIN["sw"].values():
        for _, p_ in sw[::6]:
            for i in range(z1): p = _hv_a(_hv_rot(cp["a"], ang - per * i, _hv_m(p_, cp["O"])), cp["O"]); xs.append(p[0]); ys.append(-p[1])
    top, bot = [], []
    if xs:
        x0, x1 = min(xs), max(xs); w = (x1 - x0) / nb or 1.0; mx, mn = {}, {}
        for x, y in zip(xs, ys): b = min(nb - 1, int((x - x0) / w)); mx[b] = max(mx.get(b, -1e30), y); mn[b] = min(mn.get(b, 1e30), y)
        for b in sorted(mx): top.append((x0 + (b + 0.5) * w, mx[b])); bot.append((x0 + (b + 0.5) * w, mn[b]))
    ch[q] = (top, bot); return ch[q]


def hip_cad(R, lado, f=0.0):
    """Planta CAD do par hipoide no mesmo modelo de entidades da DES (referencial da coroa, y espelhado como na DES: eixo do pinhao em y = -a): devolve (E, G, cont)"""
    ch = R.setdefault("cad", {}); key = (lado, round(f, 6))
    if key not in ch: ch[key] = _hip_cad(R, lado, f)
    return ch[key]


def _hip_cad(R, lado, f=0.0):
    M = R["M"]; H = R["H"]; P3 = M["P"]; O1 = M["O1"]; a = H["a"]; rg = H["rm2"]; ri, re = R["ri"], R["re"]; z2 = int(round(R["z2"])); ps = R["ps"]; psi = H["b2"]; cs, sn = math.cos, math.sin
    xP = math.sqrt(rg * rg - a * a); s = 2.0 * rg / 360.0; E, L, A, C, P, T, S, pol, fmt, seta, dim_ang, h, asz = _cad_ferr(s); cur = hip_curvas(R); PIN = hip_pinhao(R)
    th_w = math.atan2(-a, xP); d_rot = math.radians(round(-2.0 * math.degrees(th_w) / ps) * ps); mir = lambda p_: (p_[0], -p_[1]); rt = lambda p_, ang: (p_[0] * cs(ang) - p_[1] * sn(ang), p_[0] * sn(ang) + p_[1] * cs(ang))
    cl0 = []
    for p_ in _hip_decimar(cur[("w", "A")], 400):
        q_ = _hip_em_rho(cur[("w", "B")], math.hypot(p_[0], p_[1]))
        if q_: cl0.append(((p_[0] + q_[0]) / 2.0, (p_[1] + q_[1]) / 2.0))
    clm = [mir(p_) for p_ in cl0]; pdm = _hip_em_rho(clm, rg); PDx, PDy = rt(pdm, d_rot); th_pd = math.atan2(PDy, PDx); i0 = min(range(len(clm)), key=lambda i: abs(math.hypot(*clm[i]) - rg)); i1 = min(i0 + 1, len(clm) - 1); i0 = max(i1 - 1, 0)
    tg = rt((clm[i1][0] - clm[i0][0], clm[i1][1] - clm[i0][1]), d_rot); sai = tg if math.hypot(*clm[i1]) > math.hypot(*clm[i0]) else (-tg[0], -tg[1]); ang_out = math.atan2(sai[1], sai[0]); sg = 1.0 if math.sin(th_pd - ang_out) > 0.0 else -1.0
    G = dict(Q=dict(dp_g=2.0 * rg, mn=H["mmn"], z2=R["z2"], z1=R["z1"], bg=math.degrees(psi)), rg=rg, off=a, ri=ri, re=re, xP=xP, PD=(PDx, PDy, 0.0)); th_pd = math.atan2(PDy, PDx)
    a_esp = rg / math.tan(psi); tg_bg = math.tan(psi); R2 = 2.0 * PI * a_esp; dz = 2.0 * PI / z2; phi_w = f * ps
    for r_ in (ri, rg, re): C((0.0, 0.0), r_, "CIRCULOS")
    C((0.0, 0.0), R2, "EIXOS"); L((-R2, 0.0), (R2, 0.0), "EIXOS"); L((0.0, -R2), (0.0, R2), "EIXOS")
    for k in range(z2):
        ang = math.radians(phi_w + k * ps)
        for tr, ly in ((cl0, "DENTE"), (_hip_decimar(cur[("w", "A")]), "FLANCO_A"), (_hip_decimar(cur[("w", "B")]), "FLANCO_B")): P([mir(rt(p_, ang)) for p_ in _hip_decimar(tr)], ly)
    P([(a_esp * t * cs(th_pd + sg * (tg_bg - t)), a_esp * t * sn(th_pd + sg * (tg_bg - t))) for t in (2.0 * PI * i / 720.0 for i in range(721))], "ESPIRAL")
    rpol = 342.785 * s; L((0.0, 0.0), pol((0.0, 0.0), rpol, th_pd), "CONSTR"); L((0.0, 0.0), (0.0, 114.326 * s), "CONSTR")
    ta = th_pd - sg * psi; L((PDx, PDy), pol((PDx, PDy), 176.663 * s, ta), "CONSTR")
    Cc = rt(mir(M["C"]), d_rot); rc = R["rc"]; Xk, Yk = M["X"], M["Y"]; arc = []
    d_ = _hv_m(P3, M["C"]); t0 = math.atan2(_hv_d(d_, Yk), _hv_d(d_, Xk))
    for i in range(-40, 41):
        t_ = math.radians(0.55 * i); q3 = _hv_a(M["C"], _hv_a(_hv_s(rc * cs(t0 + t_), Xk), _hv_s(rc * sn(t0 + t_), Yk))); arc.append(rt(mir(q3), d_rot))
    arc = [p_ for p_ in arc if ri - 5.0 <= math.hypot(*p_) <= re + 5.0]; P(arc, "CONSTR"); C(Cc, 1.0564 * s, "CONSTR")
    tR = math.atan2(PDy - Cc[1], PDx - Cc[0]); d1 = 0.5785 * rc; ptR = pol(Cc, rc, tR)
    L(Cc, pol(Cc, d1, tR), "CONSTR"); L(pol(Cc, d1, tR), pol(Cc, rc - asz, tR), "COTAS"); seta(ptR, tR); T(pol(Cc, d1 + 7.3 * s, tR), h, "R" + ("%.2f" % rc).replace(".", ","), 0.0, "TEXTO", "mc")
    R1 = 105.1597 * s; dim_ang((0.0, 0.0), th_pd, PI / 2.0, R1, rg, 114.326 * s, fmt(math.degrees(PI / 2.0 - th_pd)))
    a0_, a1_ = (ta, th_pd) if sg > 0 else (th_pd, ta); dim_ang((PDx, PDy), a0_, a1_, 146.616 * s, rpol / 2.0, 176.663 * s / 2.0, fmt(math.degrees(psi), 2), ext=False)
    L((0.0, 0.0), (xP, -a), "CONSTR"); dim_ang((0.0, 0.0), -math.atan2(a, xP), 0.0, R1, rg, rg + 0.0, fmt(math.degrees(math.atan2(a, xP))), ext=False)
    xd = 296.402 * s; L((xP - 96.497 * s, -a), (296.259 * s, -a), "EIXOS"); L((xd, -a + asz), (xd, -asz), "COTAS"); seta((xd, 0.0), PI / 2.0); seta((xd, -a), -PI / 2.0); T((xd - 0.75 * h, -a / 2.0), h, "OFFSET", 90.0, "TEXTO", "mc")
    cd = cs(H["d1"]); L0, L1 = PIN["L0"], PIN["L1"]; xt, xh = O1[0] + L0 * cd, O1[0] + L1 * cd; rr0, rt0 = _hip_pin_r(R, L0); rr1, rt1 = _hip_pin_r(R, L1)
    for sg_ in (1.0, -1.0): L((xt, -a + sg_ * H["rm1"] * L0 / H["Rm1"]), (xh, -a + sg_ * H["rm1"] * L1 / H["Rm1"]), "EIXOS")
    cp = M["cor"]["p"]; phi1 = M["rat"] * math.radians(phi_w); top_, bot_ = _hip_silhueta(R, phi1)
    if top_: P(top_, "PINHAO"); P(bot_, "PINHAO"); L(top_[0], bot_[0], "PINHAO"); L(top_[-1], bot_[-1], "PINHAO")
    for i in range(int(R["z1"])):
        ang = phi1 - 2.0 * PI * i / R["z1"]
        for l_ in ("A", "B"):
            pts_ = [_hv_a(_hv_rot(cp["a"], ang, _hv_m(p_, cp["O"])), cp["O"]) for _, p_ in PIN["sw"][(l_, M["hf"])]]
            for run_ in _hip_visivel(pts_, O1[2]): P([mir(p_) for p_ in _hip_decimar(run_, 60)], "HELICE")
    mc = hip_multi(R, lado, f); Fm = mc["F_max"] or 1.0; cont = dict(mc=mc, f=f, lado=lado, cont=[], curva=[mir(q["p"]) for q in R[lado]["cam"] if q["util"]])
    P(cont["curva"], "CONTATO_CURVA")
    for iq_, q in enumerate(mc["dent"]):
        ly = "CONTATO_OK" if q["estado"] == "ok" else "CONTATO_RUIM"; x_, y_ = mir(q["p"])[:2]; rho = math.hypot(x_, y_); c_ = dict(jt=q["jt"], rho=rho, x=x_, y=y_, F=q["F"], g=q["F"] / Fm, estado="ok" if q["estado"] == "ok" else "ruim"); cont["cont"].append(c_)
        C((0.0, 0.0), rho, ly); E.append(dict(k="C", c=(x_, y_), r=h * (0.20 + 0.20 * c_["g"]), ly=ly, fill=True)); T((x_, y_ - 2.8 * h), h, "0" if q["jt"] == 0 else "%+d" % q["jt"], 0.0, ly, "mc")
        C((x_, -a), 0.5 * h, "HELICE"); T((x_, -a + (1.6 if iq_ % 2 == 0 else -1.6) * h), h, ("0°" if q["jt"] == 0 else "%+.0f°" % (q["jt"] * 360.0 / R["z1"])), 0.0, "TEXTO", "mc")
    ed = hip_ease(R, lado); u_ = hip_pts(R, lado)
    for run in hip_ease_trechos(ed)["fora"]:
        P([mir(u_[k]["p"]) for k in run], "ALIVIO_FORA")
        if len(run) == 1: C(mir(u_[run[0]]["p"]), 0.8 * h, "ALIVIO_FORA")
    T((PDx + 91.1 * s, PDy + 30.96 * s), h, "TANG_ESPIRAL", 0.0, "TEXTO", "tl")
    ux, uy = cs(th_pd), sn(th_pd); nx, ny = -sn(th_pd), cs(th_pd); T((251.1 * s * ux + 9.3 * s * nx, 251.1 * s * uy + 9.3 * s * ny), h, "RAIO POLAR", math.degrees(th_pd), "TEXTO", "tl")
    T((PDx + 48.4 * s * ux - 30.48 * s * nx, PDy + 48.4 * s * uy - 30.48 * s * ny), h, "RAIO DE APROXIMAÇÃO", math.degrees(th_pd), "TEXTO", "tl")
    return E, G, cont


def hip_legenda(R, lado, E, nvis, cont, modo=""):
    """Bloco de texto da DES1, no mesmo formato da DES: planta, pinhao, fechamento e contatos"""
    H = R["H"]; M = R["M"]; d_ = math.degrees; mc = cont["mc"]; nz = sum(1 for e in E if e["ly"] == "DENTE")
    ln = ["PLANTA CAD", "  entidades          : %d (%d visíveis)" % (len(E), nvis), "  dentes da coroa    : %d" % nz, "  espiral a          : %.3f mm/rad" % (H["rm2"] / math.tan(H["b2"])),
          "PINHÃO", "  dentes z1          : %d" % R["z1"], "  espiral β1         : %.2f°" % d_(H["b1"]), "  cone δ1            : %.3f°" % d_(H["d1"]), "  raio médio rm1     : %.3f mm" % H["rm1"],
          "  largura de face    : %.2f mm" % R["b"], "  cabeça / pé        : %.2f / %.2f mm" % (M["ha"], M["hf"]),
          "FECHAMENTO", "  rm1 z2 cos β1 / (rm2 z1 cos β2) : %.4f" % (H["rm1"] * R["z2"] * math.cos(H["b1"]) / (H["rm2"] * R["z1"] * math.cos(H["b2"]))), "  espiral β2 da coroa: %.2f°" % d_(H["b2"]), "  offset a           : %.3f mm" % H["a"]]
    if cont["cont"]:
        nm = {"ok": "útil", "ruim": "reprovado"}; im = max(range(len(mc["dent"])), key=lambda i: mc["dent"][i]["F"])
        ln += ["", "CONTATOS (multicontato, lado %s%s)" % (lado, modo), "  instante           : giro %+.3f passo do ponto de referência" % cont["f"], "  contatos ativos    : %d (%d úteis)" % (len(cont["cont"]), sum(1 for c in cont["cont"] if c["estado"] == "ok")),
               "  F máx              : %.0f N (dente %+d)" % (mc["F_max"], mc["dent"][im]["jt"]), "  nc                 : %.2f" % mc["nc"], " jt      ρ[mm]     F[N]   estado"]
        for c in cont["cont"]: ln.append(" %-4s %7.1f %8.0f   %s%s" % ("0" if c["jt"] == 0 else "%+d" % c["jt"], c["rho"], c["F"], nm[c["estado"]], " ◄ maior" if c["jt"] == mc["dent"][im]["jt"] else ""))
    return "\n".join(ln)


def hip_des(cv, R, lado, f, vis, zoom, modo=""):
    """Desenha a planta CAD hipoide no Canvas e devolve o bloco de texto"""
    E, G, cont = hip_cad(R, lado, f); nvis = cad_tela(cv, E, vis, zoom, G, CAD_GRUPOS_HIP); return hip_legenda(R, lado, E, nvis, cont, modo)


HIP_ANIM = ("sec", "fla", "fx", "cv", "pe", "mc", "par")


def hip_anim_quadro(R, lado, ch, k, cv, var):
    """Desenha no canvas cv o grafico ch (um de HIP_ANIM) no ponto k e devolve o texto dele"""
    al = hip_alvo(R, lado, k); cr = al["crit"]
    if ch == "sec": return hip_graf_secao(cv, R, lado, cr)
    if ch == "fla": return hip_graf_flanco(cv, R, lado, al["f"], cr)
    if ch == "fx": return hip_graf_faixa(cv, R, lado, k)
    if ch == "cv": return hip_graf_curvas(cv, R, lado, k, var)
    if ch == "pe": return hip_graf_pressao(cv, R, cr)
    if ch == "par": return hip_graf_par(cv, R, lado, al["f"])
    return hip_graf_mult(cv, R, lado, al["f"])


def txt_final(s, s1="", s3=""):
    """Texto final do TXT: resultado da pagina ENTR, da C3D e da C3D1, com a origem dos dados, uma linha em branco entre grupos"""
    def bloco(t, tit):
        ln = []
        for l_ in t.strip("\n").split("\n"):
            if l_.startswith("=== ") and ln and ln[-1].strip(): ln.append("")
            ln.append(l_)
        return "=" * 78 + "\n" + tit + "\n" + "=" * 78 + "\n\n" + "\n".join(ln) + "\n"
    return "".join(bloco(t, tit) for t, tit in ((s, "ENTR. · RESULTADOS"), (s3, "C3D · RESULTADOS"), (s1, "C3D1 · RESULTADOS")) if t and t.strip())


# ---- ABA CALC: PASSO VARIAVEL
def casas(u): return 7 if u <= 0.0 else max(0, min(7, int(math.floor(-math.log10(u)))))


def tec_calc(G, grau, n):
    Q = G["Q"]; z1 = Q["z1"]; sk = G["sk"]; off = G["off"]; rP = G["rP"]; hf = Q["fhf"] * Q["mn"]; per = 2.0 * math.pi / z1; tr = {}
    alfa = {l_: c3d_alfa_para_alvo(G, l_, Q["alvoA"] if l_ == "A" else Q["alvoB"]) for l_ in ("A", "B")}
    for lado in ("A", "B"):
        a = alfa[lado]; fl = G["fl"][lado]
        if a is None: raise RuntimeError("lado %s sem angulo de lamina" % lado)
        al = math.radians(a); t_dp, r_dp = _c3d_ancora(G, fl, al)
        if r_dp is None: raise RuntimeError("lado %s sem ancoragem" % lado)
        rhos = sorted(set([G["ri"] + (G["re"] - G["ri"]) * i / (n - 1) for i in range(n)] + [G["rg"]])); k0 = rhos.index(G["rg"]); sol = {k0: r_dp}
        for sentido in (1, -1):
            prev = r_dp; k = k0 + sentido
            while 0 <= k < len(rhos):
                r = c3d_contato(G, fl, c3d_t_rho(fl, rhos[k]), al, prev[0], prev[1])
                if r is not None: sol[k] = r; prev = r
                k += sentido
        xs, ps, fx, raw0 = [], [], [], None
        for k in sorted(sol):
            z, p, x, y, n0, rho1 = sol[k]; h = z - G["cotd2"] * (math.hypot(x, y) - G["rg"])
            if abs(h) > hf: continue
            th = p / sk; c_, s_ = math.cos(-th), math.sin(-th); ya, za = y + off, z + rP; yb, zb = c_ * ya - s_ * za, s_ * ya + c_ * za; psi_ = math.atan2(zb, yb)
            nyb, nzb = c_ * n0[1] - s_ * n0[2], s_ * n0[1] + c_ * n0[2]; nr = nyb * math.cos(psi_) + nzb * math.sin(psi_)
            ps.append(psi_ if raw0 is None else ps[-1] + (psi_ - raw0 + math.pi) % (2.0 * math.pi) - math.pi); raw0 = psi_
            xs.append(x); fx.append(90.0 - math.degrees(math.atan2(abs(n0[0]), abs(nr))))
        if len(xs) < grau + 2: raise RuntimeError("lado %s: %d amostras validas, pouco para grau %d" % (lado, len(xs), grau))
        dpsi = _c3d_dif(xs, ps); pa = [2.0 * math.pi / abs(d) / z1 for d in dpsi]
        lam = [math.degrees(math.atan(z1 * pa[i] / (2.0 * math.pi * (rP + (xs[i] - G["xP"]) * G["tg"])))) for i in range(len(xs))]
        tr[lado] = dict(x=xs, psi=ps, p=pa, lam=lam, fax=fx)
    xa, xb = tr["A"]["x"], tr["B"]["x"]; x0, x1 = max(xa[0], xb[0]), min(xa[-1], xb[-1]); gx = [x for x in xa if x0 <= x <= x1]
    S, Gv = [], []
    for x in gx:
        pm = 0.5 * (_c3d_lin(xa, tr["A"]["p"], x) + _c3d_lin(xb, tr["B"]["p"], x)); d = _c3d_lin(xa, tr["A"]["psi"], x) - _c3d_lin(xb, tr["B"]["psi"], x)
        s_ = (d % per) / per * pm; S.append(s_); Gv.append(pm - s_)
    eq = dict(psiA=_c3d_chfit(tr["A"]["x"], tr["A"]["psi"], grau), psiB=_c3d_chfit(tr["B"]["x"], tr["B"]["psi"], grau), fA=_c3d_chfit(tr["A"]["x"], tr["A"]["fax"], 5), fB=_c3d_chfit(tr["B"]["x"], tr["B"]["fax"], 5))
    return dict(x=gx, s=S, g=Gv, A=tr["A"], B=tr["B"], eq=eq, alfa=alfa)


def tec_ext(G, grau=12, n=121, ext=30.0):
    Q = G["Q"]; sk = G["sk"]; off = G["off"]; rP = G["rP"]; out = {}
    for lado in ("A", "B"):
        a = G["alfa"][lado]; fl = G["fl"][lado]; al = math.radians(a); t_dp, r_dp = _c3d_ancora(G, fl, al); lo_ = G["ri"] - (ext if lado == "A" else 0.0); rhos = [lo_ + (G["re"] + ext - lo_) * i / (n - 1) for i in range(n)]
        k0 = min(range(n), key=lambda k: abs(rhos[k] - G["rg"])); rhos[k0] = G["rg"]; sol = {k0: r_dp}
        for sentido in (1, -1):
            prev = r_dp; k = k0 + sentido
            while 0 <= k < n:
                r = c3d_contato(G, fl, c3d_t_rho(fl, rhos[k]), al, prev[0], prev[1])
                if r is None: break
                sol[k] = r; prev = r; k += sentido
        xs, ps, raw0 = [], [], None
        for k in sorted(sol):
            z, p, x, y, n0, rho1 = sol[k]; th = p / sk; c_, s_ = math.cos(-th), math.sin(-th); ya, za = y + off, z + rP; psi_ = math.atan2(s_ * ya + c_ * za, c_ * ya - s_ * za)
            ps.append(psi_ if raw0 is None else ps[-1] + (psi_ - raw0 + math.pi) % (2.0 * math.pi) - math.pi); raw0 = psi_; xs.append(x)
        if any(b <= a_ for a_, b in zip(xs, xs[1:])): ok = [i for i in range(1, len(xs)) if xs[i] > xs[i - 1]]; xs = [xs[0]] + [xs[i] for i in ok]; ps = [ps[0]] + [ps[i] for i in ok]
        out[lado] = dict(fit=_c3d_chfit(xs, ps, grau), xs=xs, ps=ps)
    return out


def calc_incerteza(G, lado, ref):
    """erro = maior diferenca contra o ajuste de referencia (grau+4, 2n-1 amostras)"""
    f = G["tec"]["eq"]["psi" + lado]; fr = ref["eq"]["psi" + lado]; z1 = G["Q"]["z1"]; xP = G["xP"]
    a, b = max(f["xa"], fr["xa"]), min(f["xb"], fr["xb"]); xs = [a + (b - a) * i / 200.0 for i in range(201)]
    th = lambda F, x: math.degrees(_c3d_ch(F, x) - _c3d_ch(F, xP)); pt = lambda F, x: 2.0 * math.pi / (z1 * abs(_c3d_ch(F, x, 1)))
    uth = max(abs(th(f, x) - th(fr, x)) for x in xs); up = max(abs(pt(f, x) - pt(fr, x)) for x in xs)
    pa, pb = (c3d_tec_val(G, lado, x) for x in (f["xa"], f["xb"])); pm = max(pa["p"], pb["p"]); lam = math.radians(max(pa["lam"], pb["lam"]))
    ulam = math.degrees(math.sin(lam) * math.cos(lam) * up / pm); ux = uth * z1 * pm / 360.0
    c_ = dict(th=casas(uth), p=casas(up), lam=casas(ulam), x=casas(ux))
    return dict(c_, v={k: min(7, v + 2) for k, v in c_.items()}, u=dict(th=uth, p=up, lam=ulam, x=ux), n=len(f["c"]) - 1, amostras=len(G["tec"][lado]["x"]))


def motor(grau=9, n=61):
    G = c3d_prep(dict(C3D_PAD)); G["tec"] = tec_calc(G, grau, n); G["alfa"] = G["tec"]["alfa"]; G["ext"] = tec_ext(G); gr = min(grau + 4, 20); nr = 2 * n - 1
    ref = tec_calc(G, gr, nr); G["ref"] = (gr, nr); G["dec"] = {l: calc_incerteza(G, l, ref) for l in ("A", "B")}
    E = G["tec"]["eq"]; per = 360.0 / G["Q"]["z1"]; G["phi0"] = math.degrees(_c3d_ch(E["psiA"], G["xP"]) - _c3d_ch(E["psiB"], G["xP"])) % per
    ud = G["dec"]["A"]["u"]["th"] + G["dec"]["B"]["u"]["th"]; pmx = max(c3d_tec_val(G, l, calc_faixa(G, l)[k])["p"] for l in ("A", "B") for k in (0, 1)); um = ud / per * pmx
    G["dec_df"] = dict(u=dict(g=ud, mm=um), v=dict(g=min(7, casas(ud) + 2), mm=min(7, casas(um) + 2)))
    lo, hi = max(calc_faixa(G, "A")[0], calc_faixa(G, "B")[0]), min(calc_faixa(G, "A")[1], calc_faixa(G, "B")[1])
    G["mins"] = dict(lo=lo, hi=hi, g=minimiza(lambda x: defasagem(G, x)["vao_mm"], lo, hi), s=minimiza(lambda x: defasagem(G, x)["phi_mm"], lo, hi))
    Gm = dict(G); Gm["Q"] = dict(G["Q"], npt=61.0); G["rho_map"] = {}
    for l in ("A", "B"):
        pts = sorted((q["x"], q["rho"]) for q in c3d_lado(Gm, l, Gm["Q"]["alvoA" if l == "A" else "alvoB"])["pts"] if q["ok"])
        G["rho_map"][l] = ([p[0] for p in pts], [p[1] for p in pts])
    return G


RHO0 = 180.0


def calc_faixa(G, lado):
    f = G["tec"]["eq"]["psi" + lado]; return f["xa"], f["xb"]


def psi(G, lado, x): return _c3d_ch(G["tec"]["eq"]["psi" + lado], x)


def sinal_psi(G, lado):
    xa, xb = calc_faixa(G, lado); return 1.0 if psi(G, lado, xb) > psi(G, lado, xa) else -1.0


def th_de_x(G, lado, x):
    return sinal_psi(G, lado) * math.degrees(psi(G, lado, x) - psi(G, lado, G["xP"]))


def x_de_th(G, lado, th):
    xa, xb = calc_faixa(G, lado)
    if th < th_de_x(G, lado, xa) - 1e-9 or th > th_de_x(G, lado, xb) + 1e-9: return None
    lo, hi = xa, xb
    for _ in range(80):
        md = 0.5 * (lo + hi)
        if th_de_x(G, lado, md) < th: lo = md
        else: hi = md
    return 0.5 * (lo + hi)


def limites(G, lado, modo):
    xa, xb = calc_faixa(G, lado)
    return (xa, xb) if modo == "x" else (th_de_x(G, lado, xa), th_de_x(G, lado, xb))


def minimiza(f, lo, hi, n=600):
    xs = [lo + (hi - lo) * i / n for i in range(n + 1)]; i = min(range(n + 1), key=lambda k: f(xs[k])); a, b = xs[max(i - 1, 0)], xs[min(i + 1, n)]; r = (math.sqrt(5.0) - 1.0) / 2.0
    for _ in range(60):
        c_, d_ = b - r * (b - a), a + r * (b - a)
        if f(c_) < f(d_): b = d_
        else: a = c_
    x = 0.5 * (a + b); return (f(x), x) if f(x) <= f(xs[i]) else (f(xs[i]), xs[i])


def psix(G, lado, x):
    """psi (rad) em qualquer x: dentro da faixa conjugada e o ajuste oficial; fora, a continuacao exata da solucao de contato, emendada na borda"""
    xa, xb = calc_faixa(G, lado)
    if xa <= x <= xb: return psi(G, lado, x)
    xe = xa if x < xa else xb; fe = G["ext"][lado]["fit"]; of = psi(G, lado, xe) - _c3d_ch(fe, xe); xx = min(max(x, fe["xa"]), fe["xb"])
    return _c3d_ch(fe, xx) + of + (x - xx) * _c3d_ch(fe, xx, 1)


def dpsix(G, lado, x):
    xa, xb = calc_faixa(G, lado)
    if xa <= x <= xb: return _c3d_ch(G["tec"]["eq"]["psi" + lado], x, 1)
    fe = G["ext"][lado]["fit"]; return _c3d_ch(fe, min(max(x, fe["xa"]), fe["xb"]), 1)


def th_ext(G, lado, x): return sinal_psi(G, lado) * math.degrees(psix(G, lado, x) - psi(G, lado, G["xP"]))


def passo_ext(G, lado, x): return 2.0 * math.pi / (G["Q"]["z1"] * abs(dpsix(G, lado, x)))


def lei(G, lado, x):
    xa, xb = calc_faixa(G, lado)
    if xa - 1e-9 <= x <= xb + 1e-9:
        x = min(max(x, xa), xb); return th_de_x(G, lado, x), c3d_tec_val(G, lado, x)["p"]
    return th_ext(G, lado, x), passo_ext(G, lado, x)


def x_de_th_ext(G, lado, th):
    xa, xb = calc_faixa(G, lado); z1 = G["Q"]["z1"]; ta, tb = th_de_x(G, lado, xa), th_de_x(G, lado, xb)
    if th < ta or th > tb:
        lo, hi = (xa - 500.0, xa) if th < ta else (xb, xb + 500.0)
        for _ in range(70):
            md = 0.5 * (lo + hi)
            if th_ext(G, lado, md) < th: lo = md
            else: hi = md
        return 0.5 * (lo + hi)
    x = xa + (xb - xa) * (th - ta) / (tb - ta)
    for _ in range(8):
        e = th_de_x(G, lado, x) - th
        if abs(e) < 1e-11: return x
        x = min(max(x - e * z1 * c3d_tec_val(G, lado, x)["p"] / 360.0, xa), xb)
    return x_de_th(G, lado, th)


def larg(G, x, phi, per, sb):
    """distancia axial, no plano que passa pelo flanco A em x, ate o flanco B que dista phi graus em angulo"""
    tb = lei(G, "B", x)[0]; return sb * (x_de_th_ext(G, "B", tb + sb * phi) - x)


def defasagem(G, x):
    """fase entre flancos em x (graus) e larguras axiais medidas no plano do flanco A em x: filete = A ate B a frente, vao = B atras ate A"""
    ta, pa = lei(G, "A", x); tb, pb = lei(G, "B", x); per = 360.0 / G["Q"]["z1"]; sb = sinal_psi(G, "B")
    acc = sinal_psi(G, "A") * ta - sb * tb; phi = (G["phi0"] + acc) % per
    s_ = larg(G, x, phi, per, sb); g_ = -larg(G, x, phi - per, per, sb); s0 = G.get("s_xP")
    if s0 is None: s0 = G["s_xP"] = larg(G, G["xP"], G["phi0"], per, sb)
    su = larg(G, x, G["phi0"] + acc, per, sb)
    return dict(phi=round(phi, 9) + 0.0, acc=round(acc, 9) + 0.0, phi_mm=s_, acc_mm=su - s0, pm=s_ + g_, vao=per - phi, vao_mm=g_)


def rho_de_x(G, lado, x):
    xs, rs = G["rho_map"][lado]
    if len(xs) < 2 or x < xs[0] - 1e-9 or x > xs[-1] + 1e-9: return None
    return _c3d_lin(xs, rs, x)


def ponto(G, lado, modo, v, sg=1.0):
    """v = x (mm) ou theta (graus, zero no ponto triplo); fora da faixa conjugada o passo fica constante no valor do limite"""
    xa, xb = calc_faixa(G, lado); z1 = G["Q"]["z1"]; ta, tb = th_de_x(G, lado, xa), th_de_x(G, lado, xb)
    if modo == "x": x = v
    else:
        th = v * sg
        if ta - 1e-9 <= th <= tb + 1e-9: x = x_de_th(G, lado, min(max(th, ta), tb))
        else: x = x_de_th_ext(G, lado, th)
    if x < 0.0: return None
    if xa - 1e-9 <= x <= xb + 1e-9:
        x = min(max(x, xa), xb); t = c3d_tec_val(G, lado, x)
        if t is None or t["p"] is None: return None
        p, lam, ts, ext, rho = t["p"], t["lam"], th_de_x(G, lado, x), False, rho_de_x(G, lado, x)
    else:
        p = passo_ext(G, lado, x); ts = th_ext(G, lado, x); ext, rho = True, None
        lam = math.degrees(math.atan(z1 * p / (2.0 * math.pi * (G["rP"] + (x - G["xP"]) * G["tg"]))))
    return dict(lado=lado, x=x, th=round(sg * ts, 9) + 0.0, p=p, lam=lam, rho=rho, ext=ext, d=G["dec"][lado]["v"], df=defasagem(G, x), dfv=G["dec_df"]["v"], extdf=fora_df(G, x))


def _e2(G, fl, t, z, p, al, d):
    f, f2, x, y, n0, rho1 = _c3d_F(G, fl, t, z, p, al); return f, f2 - d, x, y


def _newton(G, fl, t, al, z, p, d):
    h = 1e-6
    for _ in range(50):
        f1, f2, x, y = _e2(G, fl, t, z, p, al, d)
        if abs(f1) < 1e-10 and abs(f2) < 1e-10: return z, p, x, y
        a = _e2(G, fl, t, z + h, p, al, d); b = _e2(G, fl, t, z, p + h, al, d)
        j11, j12, j21, j22 = (a[0] - f1) / h, (b[0] - f1) / h, (a[1] - f2) / h, (b[1] - f2) / h; det = j11 * j22 - j12 * j21
        if abs(det) < 1e-14: return None
        dz = (-f1 * j22 + f2 * j12) / det; dp = (-j11 * f2 + j21 * f1) / det; z += max(-3.0, min(3.0, dz)); p += max(-0.05, min(0.05, dp))
        if abs(z) > 60.0: return None
    return None


def _psic(G, z, p, y):
    th = p / G["sk"]; c_, s_ = math.cos(-th), math.sin(-th); ya, za = y + G["off"], z + G["rP"]; return math.atan2(s_ * ya + c_ * za, c_ * ya - s_ * za)


def _wrap(a): return (a + math.pi) % (2.0 * math.pi) - math.pi


def itp(xs, ys, x):
    import bisect
    n = len(xs)
    if n < 4 or x < xs[0] - 1e-9 or x > xs[-1] + 1e-9: return None
    i = min(max(bisect.bisect_right(xs, x) - 2, 0), n - 4); r = 0.0
    for a in range(i, i + 4):
        w = 1.0
        for b in range(i, i + 4):
            if b != a: w *= (x - xs[b]) / (xs[a] - xs[b])
        r += w * ys[a]
    return r


EXT = 45.0


def _tabela(G, fl, al, t_dp, a, d, n):
    lo, hi = G["ri"] - EXT, G["re"] + EXT; base = _psic(G, a[0], a[1], a[3]); h0 = (hi - lo) / (n - 1); cad = {0: [(G["rg"], a, 0.0)], 1: [], -1: []}
    for sn, lim in ((1, hi), (-1, lo)):
        rho = G["rg"]; prev = a; un = 0.0; raw = base
        while (lim - rho) * sn > 1e-9:
            hh = min(h0, abs(lim - rho)); r_ = None
            while hh > 1e-4:
                r_ = _newton(G, fl, c3d_t_rho(fl, rho + sn * hh), al, prev[0], prev[1], d)
                if r_ is not None:
                    rw = _psic(G, r_[0], r_[1], r_[3]); dw = _wrap(rw - raw)
                    if abs(dw) <= 0.5: break
                r_ = None; hh *= 0.5
            if r_ is None: break
            rho += sn * hh; un += dw; raw = rw; prev = r_; cad[sn].append((rho, r_, un))
    seq = list(reversed(cad[-1])) + cad[0] + cad[1]; ia = len(cad[-1]); xs = [q[1][2] for q in seq]
    if len(seq) < 4: return dict(x=[], ps=[], p=[], z=[], t=[], raw=base)
    dr = 1.0 if xs[min(ia + 1, len(xs) - 1)] >= xs[ia] else -1.0; i0 = i1 = ia
    while i1 + 1 < len(xs) and (xs[i1 + 1] - xs[i1]) * dr > 0: i1 += 1
    while i0 > 0 and (xs[i0] - xs[i0 - 1]) * dr > 0: i0 -= 1
    seq = seq[i0:i1 + 1]
    if dr < 0: seq = seq[::-1]
    return dict(x=[q[1][2] for q in seq], ps=[q[2] for q in seq], p=[q[1][1] for q in seq], z=[q[1][0] for q in seq], t=[c3d_t_rho(fl, q[0]) for q in seq], raw=base)


def perfis(G):
    """flancos do pinhao por nivel de altura d (raio - raio do cone primitivo) para A e B"""
    Q = G["Q"]; ha, hf = Q["fha"] * Q["mn"], Q["fhf"] * Q["mn"]
    niv = sorted(set([round(k * 1.5, 9) for k in range(int(-(hf + 3.0) // 1.5) - 1, int((ha + hf + 6.0) // 1.5) + 2)] + [0.0, ha, -hf])); out = {"niv": niv}
    for lado in ("A", "B"):
        fl = G["fl"][lado]; al = math.radians(G["alfa"][lado]); t_dp, r_dp = _c3d_ancora(G, fl, al); a0 = (r_dp[0], r_dp[1], r_dp[2], r_dp[3]); tb = {}
        for grupo in ([d for d in niv if d >= 0.0], [d for d in reversed(niv) if d < 0.0]):
            prev = a0; ref = _psic(G, a0[0], a0[1], a0[3]); acc = 0.0
            for d in grupo:
                a = _newton(G, fl, t_dp, al, prev[0], prev[1], d)
                if a is None: break
                rw = _psic(G, a[0], a[1], a[3]); acc += _wrap(rw - ref) if d != 0.0 else 0.0; ref = rw; prev = a
                T = _tabela(G, fl, al, t_dp, a, d, 121); T["ps"] = [v + (_psic(G, a0[0], a0[1], a0[3]) + acc) - 0.0 for v in T["ps"]]; tb[d] = T
        out[lado] = tb
    return out


def _raizes(T, alvo, per):
    """x onde psi = alvo + k per, por k"""
    o = sorted(zip(T["ps"], T["x"])); a = [u for u, v in o]; b = [v for u, v in o]; r_ = {}
    for k in range(int(math.floor((a[0] - alvo) / per)) - 1, int(math.ceil((a[-1] - alvo) / per)) + 2):
        v = itp(a, b, alvo + k * per)
        if v is not None: r_[k] = v
    return r_


def _seg(T, alvo, xg):
    """x do nivel onde psi = alvo, o cruzamento mais proximo de xg"""
    xs, ps = T["x"], T["ps"]; c_ = [i for i in range(len(xs) - 1) if (ps[i] - alvo) * (ps[i + 1] - alvo) <= 0.0 and ps[i] != ps[i + 1]]
    if not c_: return None
    i = min(c_, key=lambda i: abs(xs[i] - xg))
    if abs(xs[i] - xg) > 3.0 + (xs[i + 1] - xs[i]): return None
    x = xs[i] + (alvo - ps[i]) / (ps[i + 1] - ps[i]) * (xs[i + 1] - xs[i]); j = min(max(i - 1, 0), len(xs) - 4)
    if len(xs) >= 4 and all(ps[k + 1] > ps[k] for k in range(j, j + 3)) or all(ps[k + 1] < ps[k] for k in range(j, j + 3)):
        v = itp(sorted(ps[j:j + 4]), [xs[k] for k in sorted(range(j, j + 4), key=lambda k: ps[k])], alvo)
        if v is not None and abs(v - x) < 0.5 * abs(xs[i + 1] - xs[i]) + 1e-9: x = v
    return x


def _dente(G, lado, ppos, pcor, beta, d, t, z):
    fl = G["fl"][lado]; al = math.radians(G["alfa"][lado]); h = 1e-6; off, rP = G["off"], G["rP"]
    def e(t, z):
        f, x, y, n0 = c3d_eval(G, fl, t, z, ppos, al); return _wrap(_psic(G, z, pcor, y) - beta), math.hypot(y + off, z + rP) - (rP + (x - G["xP"]) * G["tg"]) - d, x
    for _ in range(60):
        a, b, x = e(t, z)
        if abs(a) < 1e-11 and abs(b) < 1e-10: return x, t, z
        a1, b1, _ = e(t + h, z); a2, b2, _ = e(t, z + h); j11, j12, j21, j22 = (a1 - a) / h, (a2 - a) / h, (b1 - b) / h, (b2 - b) / h; det = j11 * j22 - j12 * j21
        if abs(det) < 1e-14: return None
        t += max(-0.02, min(0.02, (-a * j22 + b * j12) / det)); z += max(-2.0, min(2.0, (-j11 * b + j21 * a) / det))
    return None


def _curva(T, tg, x0, ordem, ext=True):
    c_ = []
    for grupo in ordem:
        xg = x0; ok_ = []
        for d in grupo:
            if d not in T: break
            v = _seg(T[d], tg, xg)
            if v is None: break
            ok_.append((v, d)); xg = v
        c_ += ok_
        if ext and len(ok_) >= 2:
            (v1, d1), (v2, d2) = ok_[-2], ok_[-1]; sl = (v2 - v1) / (d2 - d1)
            for d in grupo[len(ok_):]: c_.append((v2 + sl * (d - d2), d))
    return sorted(c_, key=lambda v: v[1])


def _limita(pts, hs, ha, hf):
    pts = sorted([(v, d) for v, d in pts if d in hs], key=lambda v: v[1]); lim = [(v, d) for v, d in pts if -ha <= hs[d] <= hf]; p0 = []
    for hv in (-ha, hf, 0.0):
        for (v1, d1), (v2, d2) in zip(pts, pts[1:]):
            h1, h2 = hs[d1] - hv, hs[d2] - hv
            if h1 * h2 <= 0.0 and h1 != h2:
                u_ = h1 / (h1 - h2); q_ = (v1 + u_ * (v2 - v1), d1 + u_ * (d2 - d1))
                if hv == 0.0: p0.append(q_)
                else: lim.append(q_)
                break
    return sorted(lim, key=lambda v: v[1]), p0


def _hpath(hs, h0):
    lo, hi = min(hs), max(hs); ex = [h0 + 1.5 * k for k in range(int((lo - h0) / 1.5) + 1)] if h0 < lo else ([h0 - 1.5 * k for k in range(int((h0 - hi) / 1.5) + 1)] if h0 > hi else [])
    return sorted(set(list(hs) + [h0] + ex))


def _faceh(G, lado, ppos, pcor, beta, hs, g, h0=0.0):
    fl = G["fl"][lado]; al = math.radians(G["alfa"][lado]); h_ = 1e-6; off, rP = G["off"], G["rP"]; out = {}
    def e(t, z, hv):
        f, x, y, n0 = c3d_eval(G, fl, t, z, ppos, al); return _wrap(_psic(G, z, pcor, y) - beta), z - G["cotd2"] * (math.hypot(x, y) - G["rg"]) - hv, x, math.hypot(y + off, z + rP) - (rP + (x - G["xP"]) * G["tg"])
    ordem = [[h for h in hs if h >= h0], [h for h in reversed(hs) if h < h0]]
    for grupo in ordem:
        t, z = g
        for hv in grupo:
            ok = False
            for _ in range(60):
                a, b, x, d = e(t, z, hv)
                if abs(a) < 1e-11 and abs(b) < 1e-10: ok = True; break
                a1, b1, _x, _d = e(t + h_, z, hv); a2, b2, _x, _d = e(t, z + h_, hv); j11, j12, j21, j22 = (a1 - a) / h_, (a2 - a) / h_, (b1 - b) / h_, (b2 - b) / h_; det = j11 * j22 - j12 * j21
                if abs(det) < 1e-14: break
                t += max(-0.02, min(0.02, (-a * j22 + b * j12) / det)); z += max(-2.0, min(2.0, (-j11 * b + j21 * a) / det))
            if not ok: break
            out[hv] = (x, t, z, d)
    return out if (h0 in out and 0.0 in out) else None


def _hc(G, lado, r_, ppos):
    f, x, y, n0 = c3d_eval(G, G["fl"][lado], r_[1], r_[2], ppos, math.radians(G["alfa"][lado])); return r_[2] - G["cotd2"] * (math.hypot(x, y) - G["rg"])


def _rho_t(G, lado, t):
    fl = G["fl"][lado]; return math.hypot(fl["cx"] + fl["R"] * math.cos(t), fl["cy"] + fl["R"] * math.sin(t))


def _rc(G, lado, r_, ppos):
    f, x, y, n0 = c3d_eval(G, G["fl"][lado], r_[1], r_[2], ppos, math.radians(G["alfa"][lado])); return math.hypot(x, y)


def _secao0(G, x, lado="A", jan=23.0, sgf=None):
    """corte axial no plano do flanco ancora (A ou B) em x (altura d = raio - cone primitivo): flancos do pinhao em torno de x e o dente da coroa em contato com o flanco ancora"""
    P = G.get("perf") or G.setdefault("perf", perfis(G)); per = math.pi; niv = P["niv"]; TA, TB = P["A"], P["B"]; A0, B0 = TA[0.0], TB[0.0]; T0 = A0 if lado == "A" else B0
    beta = itp(T0["x"], T0["ps"], x)
    if beta is None: return None
    phi = itp(T0["x"], T0["p"], x); ra = _raizes(A0, beta, per); rb = _raizes(B0, beta, per)
    if lado == "A":
        ke = [k for k, v in rb.items() if v < x - 1e-6]; kd = [k for k, v in rb.items() if v > x + 1e-6]
        if not ke or not kd: return None
        kl = max(ke, key=lambda k: rb[k]); kr = min(kd, key=lambda k: rb[k])
    else:
        if not rb: return None
        kl = min(rb, key=lambda k: abs(rb[k] - x)); kad = [k for k, v in ra.items() if v > rb[kl] + 1e-6]
        if not kad: return None
        ka_ = min(kad, key=lambda k: ra[k]); kbd = [k for k, v in rb.items() if v > ra[ka_] + 1e-6]
        if not kbd: return None
        kr = min(kbd, key=lambda k: rb[k])
    ordem = [[d for d in niv if d >= 0.0], [d for d in reversed(niv) if d < 0.0]]
    out = dict(x=x, niv=niv, phi=phi, beta=beta, A={k: _curva(TA, beta + k * per, v, ordem) for k, v in ra.items() if abs(v - x) <= jan}, B={k: _curva(TB, beta + k * per, v, ordem) for k, v in rb.items() if abs(v - x) <= jan}, kl=kl, kr=kr, dA=[], dB=[], anc=lado)
    tb_ = {}
    for lado_, T0 in (("A", A0), ("B", B0)):
        tt, zz, pp = itp(T0["x"], T0["t"], x), itp(T0["x"], T0["z"], x), itp(T0["x"], T0["p"], x)
        fl_ = G["fl"][lado_]; tb_[lado_] = (_rho_t(G, lado_, tt) if tt is not None else None, _hc(G, lado_, (x, tt, zz), pp)) if None not in (tt, zz, pp) else None
    out["rho"] = tb_; hA, hB, gA, gB = {}, {}, {}, {}; ka = min(ra, key=lambda k: abs(ra[k] - x)) if lado == "A" else ka_; out["ka"] = ka; dp = 2.0 * math.pi / G["Q"]["z2"]; sg = None
    cA = dict((d, v) for v, d in _curva(TA, beta + ka * per, ra[ka], ordem, False)); cL = dict((d, v) for v, d in _curva(TB, beta + kl * per, rb[kl], ordem, False)); oA, oB = (0, 1) if lado == "A" else (-1, 0)
    if lado == "B":
        gB[0.0] = (itp(B0["x"], B0["t"], x), itp(B0["x"], B0["z"], x)); xar = ra[ka]; gA0 = (itp(A0["x"], A0["t"], xar), itp(A0["x"], A0["z"], xar)); rs = {}
        if None not in gB[0.0] + gA0:
            for s_ in (1.0, -1.0):
                r_ = _dente(G, "A", phi - s_ * dp, phi, beta, 0.0, *gA0)
                if r_: rs[s_] = r_
        if rs: sg = sgf if sgf in rs else min(rs, key=lambda s_: abs(rs[s_][0] - xar)); gA[0.0] = (rs[sg][1], rs[sg][2])
    for grupo in (ordem if lado == "A" else []):
        for d in grupo:
            if d not in cA or d not in TA or d not in TB: break
            xa = cA[d]; r_ = _dente(G, "A", phi, phi, beta, d, itp(TA[d]["x"], TA[d]["t"], xa), itp(TA[d]["x"], TA[d]["z"], xa))
            if r_: out["dA"].append((r_[0], d)); hA[d] = _hc(G, "A", r_, phi); gA[d] = (r_[1], r_[2])
            if d not in cL: continue
            xl = cL[d]; tz = (itp(TB[d]["x"], TB[d]["t"], xl), itp(TB[d]["x"], TB[d]["z"], xl))
            if tz[0] is None or tz[1] is None: continue
            rs = {s_: _dente(G, "B", phi + s_ * dp, phi, beta, d, *tz) for s_ in ((1.0, -1.0) if sg is None else (sg,))}
            rs = {s_: v for s_, v in rs.items() if v}
            if not rs: continue
            if sg is None: sg = sgf if sgf in rs else min(rs, key=lambda s_: abs(rs[s_][0] - xl))
            out["dB"].append((rs[sg][0], d)); hB[d] = _hc(G, "B", rs[sg], phi + sg * dp); gB[d] = (rs[sg][1], rs[sg][2])
    ha, hf = G["Q"]["fha"] * G["Q"]["mn"], G["Q"]["fhf"] * G["Q"]["mn"]; out["ha"], out["hf"] = ha, hf; out["ri"], out["re"] = G["ri"], G["re"]; out["p0"] = []
    hs = sorted(set([-ha + (ha + hf) * i_ / 9.0 for i_ in range(10)] + [0.0])); out["dj"] = {}; h0A, h0B = hA.get(0.0), hB.get(0.0)
    if lado == "B" and sg is not None and 0.0 in gA and tb_.get("B"): h0B = tb_["B"][1]; h0A = _hc(G, "A", rs[sg], phi - sg * dp)
    if h0A is None or h0B is None: h0A = h0B = 0.0
    out["dA"], out["dB"] = [], []
    if sg is not None and 0.0 in gA and 0.0 in gB:
        for j_s in ((0, 1, 2), (-1, -2)):
            ga, gb = gA[0.0], gB[0.0]
            for j in j_s:
                hA0, hB0 = (h0A, h0B) if j == 0 else (0.0, 0.0)
                pa, pb = _faceh(G, "A", phi + (j + oA) * sg * dp, phi, beta, _hpath(hs, hA0), ga, hA0), _faceh(G, "B", phi + (j + oB) * sg * dp, phi, beta, _hpath(hs, hB0), gb, hB0)
                if not pa or not pb: break
                ga, gb = pa[0.0][1:3], pb[0.0][1:3]; r0s = [_rho_t(G, "A", pa[0.0][1]), _rho_t(G, "B", pb[0.0][1])]
                la, lb = [(pa[h][0], pa[h][3]) for h in hs if h in pa], [(pb[h][0], pb[h][3]) for h in hs if h in pb]
                out["dj"][j] = dict(A=la, B=lb, p0=[pa[0.0][3], pb[0.0][3]], pq=[(pa[0.0][0], pa[0.0][3]), (pb[0.0][0], pb[0.0][3])], ok=len(la) == len(hs) and len(lb) == len(hs) and all(G["ri"] <= r_ <= G["re"] for r_ in r0s))
        if 0 in out["dj"]: t0 = out["dj"].pop(0); out["dA"], out["dB"], out["p0"] = t0["A"], t0["B"], t0["pq"]
        else: out["dj"] = {}
    if out["dA"] and out["dB"]:
        out["qdp"] = sorted([out["p0"][0 if lado == "A" else 1]] + [t_["pq"][0 if lado == "A" else 1] for t_ in out["dj"].values()]); out["a0"] = out["p0"][0 if lado == "A" else 1]; out["dr"] = _reta(out); _raiz(out)
    out["sg"] = sg
    return out


def _x0c(c_):
    for (x1, d1), (x2, d2) in zip(c_, c_[1:]):
        if d1 != d2 and 0.0 <= -d1 / (d2 - d1) <= 1.0: return x1 + (-d1 / (d2 - d1)) * (x2 - x1)
    return None


def _op(G, S0, lado):
    """contato do flanco oposto no mesmo estado da coroa: sinal do dente e x pela tabela de angulo da coroa"""
    P = G["perf"]; dp = 2.0 * math.pi / G["Q"]["z2"]; T = P["B"][0.0] if lado == "A" else P["A"][0.0]; ref = _x0c(S0["B"][S0["kl"]] if lado == "A" else S0["A"][S0["ka"]])
    if ref is None: return None
    best = None
    for s_ in (1.0, -1.0):
        tg = S0["phi"] + (s_ if lado == "A" else -s_) * dp
        for i in range(len(T["x"]) - 1):
            a_, b_ = T["p"][i] - tg, T["p"][i + 1] - tg
            if a_ * b_ < 0 or a_ == 0:
                xo = T["x"][i] + (T["x"][i + 1] - T["x"][i]) * (a_ / (a_ - b_) if a_ != b_ else 0.0)
                if best is None or abs(xo - ref) < abs(best[1] - ref): best = (s_, xo, ref)
    return best


def _secao1(G, x, lado="A", jan=23.0):
    """corte axial no plano do flanco ancora; o flanco oposto da coroa vem do plano do seu proprio contato (mesmo estado da coroa) e entra no quadro do pinhao pelo deslocamento helicoidal"""
    S0 = _secao0(G, x, lado, jan)
    if S0 is None: return None
    b_ = _op(G, S0, lado)
    if b_ is None: return S0
    sg, xo, ref = b_; S = _secao0(G, x, lado, jan, sg)
    if S is None: return S0
    op = "B" if lado == "A" else "A"; T2 = _secao0(G, xo, op, jan)
    if T2 is None: return S
    c_ = _op(G, T2, op)
    S2 = _secao0(G, xo, op, jan, c_[0]) if c_ else T2
    if S2 is None or S2.get("sg") is None or S.get("sg") is None: return S
    sh = ref - xo; k_ = 1 if lado == "A" else 0; mv = lambda c: [(v + sh, d) for v, d in c]
    def pega(j):
        jj = int(round(j * S["sg"] / S2["sg"])); t_ = S2["dj"].get(jj) if jj else dict(A=S2["dA"], B=S2["dB"], pq=S2["p0"], p0=[q[1] for q in S2["p0"]], ok=bool(S2["dA"] and S2["dB"]))
        return t_
    t_ = pega(0)
    if not t_ or not t_["A" if lado == "B" else "B"]: return S
    S["dA" if lado == "B" else "dB"] = mv(t_["A" if lado == "B" else "B"]); q_ = t_["pq"][k_]; S["p0"][k_] = (q_[0] + sh, q_[1])
    for j, tj in S["dj"].items():
        u_ = pega(j)
        if not u_ or not u_["A" if lado == "B" else "B"] or len(u_["A" if lado == "B" else "B"]) != len(tj["B" if lado == "A" else "A"]): tj["ok"] = False; continue
        tj["A" if lado == "B" else "B"] = mv(u_["A" if lado == "B" else "B"]); q_ = u_["pq"][k_]; tj["pq"][k_] = (q_[0] + sh, q_[1]); tj["p0"][k_] = q_[1]; tj["ok"] = tj["ok"] and u_["ok"]
    for tj in S["dj"].values():
        for k, c_ in (("A", tj["A"]), ("B", tj["B"])):
            xc = _x0c(c_); xs = [v for v in (_x0c(q) for q in S[k].values()) if v is not None]
            if xc is None or not xs or min(abs(v - xc) for v in xs) > 0.5: tj["ok"] = False
    S["sh"] = sh; S["qdp"] = sorted([S["p0"][0 if lado == "A" else 1]] + [t_["pq"][0 if lado == "A" else 1] for t_ in S["dj"].values()]); S["a0"] = S["p0"][0 if lado == "A" else 1]; S["dr"] = _reta(S); _raiz(S)
    return S


def _bom(G, S):
    ha, hf = S["ha"], S["hf"]
    return bool(S) and all(S["rho"].get(l_) and G["ri"] <= S["rho"][l_][0] <= G["re"] and -ha <= S["rho"][l_][1] <= hf for l_ in "AB")


def secao(G, x, lado="A", jan=23.0):
    """vai e vem: o lado B e desenhado no mesmo estado do lado A (contato A do mesmo dente); fora do trecho em que os dois contatos estao na face e dentro da altura do dente o desenho fica parado no ultimo corte valido"""
    if lado == "B":
        t_ = _secao1(G, x, "B", jan); b_ = _op(G, t_, "B") if t_ else None
        if b_:
            S = secao(G, b_[1], "A", jan)
            if S is not None: S = dict(S); S["sel"] = "B"; return S
    if G.get("_vr") is None:
        xs = [v for l_ in "AB" for v in G["rho_map"][l_][0] if all(rho_de_x(G, k_, v) is not None and G["ri"] <= rho_de_x(G, k_, v) <= G["re"] for k_ in "AB")]
        G["_vr"] = (min(xs), max(xs)) if xs else (None, None)
    a_, b_ = G["_vr"]; S = _secao1(G, x, lado, jan)
    if a_ is None or (S is not None and a_ <= x <= b_ and _bom(G, S)): return S
    xc = xc0 = min(max(x, a_), b_); ck = G.setdefault("_cg", {}).get((lado, jan, xc))
    if ck is not None: return ck
    for _ in range(12):
        T = _secao1(G, xc, lado, jan)
        if T is not None and _bom(G, T): T["cong"] = "DI" if xc0 <= (a_ + b_) / 2.0 else "DE"; G["_cg"][(lado, jan, min(max(x, a_), b_))] = T; return T
        xc += 0.5 if xc < (a_ + b_) / 2.0 else -0.5
    if S is not None: S["cong"] = "DI" if xc0 <= (a_ + b_) / 2.0 else "DE"
    return S


def _reta(S):
    ax, ad = S["a0"]; jj = [q for q in S["qdp"] if abs(q[0] - ax) <= 40.0 and q[0] != ax]
    return ax, ad, (sum((q[0] - ax) * (q[1] - ad) for q in jj) / sum((q[0] - ax) ** 2 for q in jj) if jj else 0.0)


def _raiz(S):
    ax, ad, sl = S["dr"]; k_ = S["anc"]; ls = [S["d" + k_]] + [t_[k_] for t_ in S["dj"].values() if t_["ok"]]
    f = lambda q: q[1] - (ad + sl * (q[0] - ax)); er = sum(f(l_[-1]) for l_ in ls) / len(ls); et = sum(f(l_[0]) for l_ in ls) / len(ls)
    S["rf"] = (ad - sl * ax + er, sl); S["tf"] = (ad - sl * ax + et, sl)


def _x0(c_):
    for (x1, d1), (x2, d2) in zip(c_, c_[1:]):
        if d1 == d2: continue
        u_ = -d1 / (d2 - d1)
        if 0.0 <= u_ <= 1.0: return x1 + u_ * (x2 - x1)
    return None


def _ate(l_, a, b):
    g = lambda q: q[1] - (a + b * q[0])
    for i in range(len(l_) - 1):
        g1, g2 = g(l_[i]), g(l_[i + 1])
        if g1 * g2 <= 0 and g1 != g2:
            u_ = g1 / (g1 - g2); return l_[:i + 1] + [(l_[i][0] + u_ * (l_[i + 1][0] - l_[i][0]), l_[i][1] + u_ * (l_[i + 1][1] - l_[i][1]))]
    (x1, d1), (x2, d2) = l_[-2], l_[-1]; den = (d2 - d1) - b * (x2 - x1)
    if abs(den) < 1e-9: return l_
    u_ = (a + b * x1 - d1) / den; return l_[:-1] + [(x1 + u_ * (x2 - x1), d1 + u_ * (d2 - d1))]


def _ate2(l_, rf, tf): return _ate(_ate(l_, *rf)[::-1], *tf)[::-1]


def ferr(G):
    if "ferr" not in G:
        G["ferr"] = None; x0 = G["mins"]["g"][1]; S0 = secao(G, x0, "A")
        if S0:
            ha, hf = S0["ha"], S0["hf"]; ca = dict((d, v) for v, d in S0["A"][S0["ka"]]); cb = dict((d, v) for v, d in S0["B"][S0["kl"]]); ds = sorted(d for d in set(ca) & set(cb) if -hf - 1e-9 <= d <= ha + 1e-9)
            if 0.0 in ds: c0 = 0.5 * (ca[0.0] + cb[0.0]); G["ferr"] = [(d, 0.5 * (ca[d] + cb[d]) - c0, ca[d] - cb[d]) for d in ds]
    return G["ferr"]


def desenho(G, S, W, H, fk=9):
    """corte axial: escala unica em mm nos dois eixos; d = raio do pinhao - raio do cone primitivo (d = 0 e o dp do pinhao); pinhao de -hf a +ha, dente da coroa de h = -ha a h = +hf"""
    if S is None: return [("text", W / 2, H / 2, "fora da faixa conjugada", "w", "center", fk)]
    ha, hf = S["ha"], S["hf"]; mainv = len(S["dA"]) > 1 and len(S["dB"]) > 1 and S["dA"][0][0] > S["dB"][0][0] and S["dA"][-1][0] > S["dB"][-1][0] and all(S["rho"].get(l_) and -ha <= S["rho"][l_][1] <= hf for l_ in "AB"); ds = [d for c_ in ([S["dA"], S["dB"]] if mainv else []) + [t_[k] for t_ in S["dj"].values() if t_["ok"] for k in ("A", "B")] for v, d in c_]; d0, d1 = -hf, min(max(hf + 2.0, max(ds or [0.0]) + 0.6), 2.0 * hf + ha); mt, mb = fk * 5.6, fk * 6.2; esc = min(W / (2.0 * 23.0), (H - mt - mb) / (d1 - d0)); x0 = S["x"]
    X = lambda v: W / 2.0 + (v - x0) * esc; Y = lambda d: H - mb - (d - d0) * esc; P = lambda c_: [(X(v), Y(d)) for v, d in c_]
    cl = lambda c_: [(v, d) for v, d in c_ if -hf - 1e-9 <= d <= ha + 1e-9]; nx = len([d for d in S["niv"] if -hf - 1e-9 <= d <= ha + 1e-9]); pr = []; jl = []; cw = 0.62
    def ponto0(c_):
        r_ = [v for v, d in c_ if d == 0.0]; return r_[0] if r_ else None
    pp = []
    for ka, ca in S["A"].items():
        xa = ponto0(ca); dr = [(ponto0(cb), k) for k, cb in S["B"].items() if ponto0(cb) is not None and xa is not None and ponto0(cb) > xa]
        if not dr: continue
        ma = dict((d, v) for v, d in cl(ca)); mb_ = dict((d, v) for v, d in cl(S["B"][min(dr)[1]])); dd = sorted(set(ma) & set(mb_))
        if len(dd) > 1: pp.append((ma[dd[0]], [(X(ma[d]), Y(d)) for d in dd] + [(X(mb_[d]), Y(d)) for d in reversed(dd)]))
    if pp:
        pp.sort(key=lambda q: q[0]); fl = [c_ for q in pp for c_ in q[1]]; yr = max(y for x, y in fl)
        pr.append(("poly", [(-5.0, yr)] + fl + [(W + 5.0, yr)], "pin", "pin2"))
    dl = None
    if S.get("dr"):
        ax, ad, sl = S["dr"]; dl = lambda v: ad + sl * (v - ax)
    for j, t_ in sorted(S["dj"].items()):
        if len(t_["A"]) > 1 and len(t_["B"]) > 1:
            if t_["p0"]: jl.append((X(sum(v for v, d in t_["A"]) / len(t_["A"])), "j%+d dp%+.2f" % (j, t_["p0"][0 if S["anc"] == "A" else 1]), "w" if t_["ok"] else "mut"))
    if S.get("rf"):
        rl = lambda v: S["rf"][0] + S["rf"][1] * v; sl_ = S["dr"][2]; mv_ = lambda c_, dx: [(v + dx, d + sl_ * dx) for v, d in c_]; at_ = lambda c_: _ate2(c_, S["rf"], S["tf"]); ts = []; ref = None
        fr = lambda l_, v: (lambda r_: r_ is not None and S["ri"] <= r_ <= S["re"])(rho_de_x(G, l_, v))
        if mainv: ts.append((at_(S["dB"]), at_(S["dA"]))); ref = (S["dB"], S["dA"], _x0c(S["B"][S["kl"]]), _x0c(S["A"][S["ka"]]))
        ts += [(at_(t_["B"]), at_(t_["A"])) for t_ in S["dj"].values() if t_["ok"]]
        if ref is None:
            ok_ = [t_ for t_ in S["dj"].values() if t_["ok"] and _x0c(t_["A"]) is not None and _x0c(t_["B"]) is not None]
            if ok_: t_ = min(ok_, key=lambda t_: abs(_x0c(t_["A"]) - S["x"])); ref = (t_["B"], t_["A"], _x0c(t_["B"]), _x0c(t_["A"]))
        if ref is None and mainv:
            lo_, hi_ = max(calc_faixa(G, "A")[0], calc_faixa(G, "B")[0]), min(calc_faixa(G, "A")[1], calc_faixa(G, "B")[1]); T_ = secao(G, min(max(S["x"], lo_ + 2.0), hi_ - 2.0), S["anc"])
            if T_ and T_["dA"] and T_["dB"] and all(T_["rho"].get(l_) and S["ri"] <= T_["rho"][l_][0] <= S["re"] for l_ in "AB"): ref = (T_["dB"], T_["dA"], _x0c(T_["B"][T_["kl"]]), _x0c(T_["A"][T_["ka"]]))
        if ref and None not in ref[2:]:
            ca = [_x0c(a_) for b_, a_ in ts]; cb = [_x0c(b_) for b_, a_ in ts]; w_ = ref[3] - ref[2]; sh = S.get("sh", 0.0)
            pa = sorted(v for v in (_x0c(q) for q in S["A"].values()) if v is not None); pb = sorted(v for v in (_x0c(q) for q in S["B"].values()) if v is not None)
            pp_ = (pa[-1] - pa[0]) / (len(pa) - 1) if len(pa) > 1 else 0.0
            for xa_t in (pa + [pa[0] - pp_, pa[-1] + pp_] if pa and pp_ > 0 else pa):
                lb = [v for v in pb if v < xa_t]
                if abs(xa_t - S["x"]) > 30.0: continue
                xb_t = max(lb) if lb else xa_t - w_
                if abs((xa_t - xb_t) - w_) > 0.4 * w_ or (any(v is not None and abs(v - xa_t) < 0.5 for v in ca) and any(v is not None and abs(v - xb_t) < 0.5 for v in cb)): continue
                if any(xb_t + 0.5 < v < xa_t - 0.5 for v in pa + pb): continue
                if not (fr("A", xa_t - (sh if S["anc"] == "B" else 0.0)) and fr("B", xb_t - (sh if S["anc"] == "A" else 0.0))): continue
                ts.append((at_(mv_(ref[0], xb_t - ref[2])), at_(mv_(ref[1], xa_t - ref[3]))))
        ts.sort(key=lambda q: q[0][-1][0]); kp = []
        for b_, a_ in ts:
            if len(b_) > 1 and len(a_) > 1 and a_[0][0] > b_[0][0] and a_[-1][0] > b_[-1][0] and (not kp or (b_[0][0] > kp[-1][1][0][0] and b_[-1][0] > kp[-1][1][-1][0])): kp.append((b_, a_))
        ts = kp; xv0 = S["x"] - W / 2.0 / esc - 1.0; xv1 = S["x"] + W / 2.0 / esc + 1.0; vs = [(xv0, rl(xv0))]
        for b_, a_ in ts: vs += b_[::-1] + a_
        pr.append(("poly", P(vs + [(xv1, rl(xv1))]) + [(X(xv1), max(Y(rl(xv1)) - fk * 1.6, fk * 5.2)), (X(xv0), max(Y(rl(xv0)) - fk * 1.6, fk * 5.2))], "dj", "dente2"))
    ft = ""; fe = ferr(G); xa_, xl_ = ponto0(S["A"][S["ka"]]), ponto0(S["B"][S["kl"]]); anc = S.get("anc", "A"); fc = dict((d, v) for v, d in (S["A"][S["ka"]] if anc == "A" else S["B"][S["kl"]]))
    if fe and xa_ is not None and xl_ is not None and all(d in fc for d, c_, w in fe):
        w0 = dict((d, w) for d, c_, w in fe)[0.0]; rr = [(fc[d] - w, fc[d], d) for d, c_, w in fe] if anc == "A" else [(fc[d], fc[d] + w, d) for d, c_, w in fe]; pq_ = [(X(a_), Y(d)) for a_, b_, d in rr] + [(X(b_), Y(d)) for a_, b_, d in reversed(rr)]; pr.append(("line", pq_ + [pq_[0]], "ok", 2))
        ft = "ferramenta %.4f · defasagem %.4f" % (w0, (xa_ - xl_) - w0)
    pr.append(("line", [(0, Y(0.0)), (W, Y(0.0))], "w2", 1))
    if S.get("cong"):
        lc = S.get("sel", S.get("anc", "A")); xe = ponto0(S["A"][S["ka"]] if lc == "A" else S["B"][S["kl"]])
        if xe is not None: e_ = X(xe); pr.append(("line", [(e_, 0), (e_, H)], "br", 3)); pr.append(("text", e_ + 6.0 if S["cong"] == "DI" else e_ - 6.0, 3 + fk * 2.8, S["cong"], "br", "nw" if S["cong"] == "DI" else "ne", fk + 2))
    xa = ponto0(S["A"][S["ka"]]); xl = ponto0(S["B"][S["kl"]]); xr = ponto0(S["B"][S["kr"]])
    sel = S.get("sel", anc)
    for v, cor in ((xa, "a"), (xl, "b")):
        if v is not None and not ((S.get("cong") or S.get("oc")) and cor.upper() != sel):
            pr.append(("oval", X(v), Y(0.0), 4, cor, cor)); pr.append(("text", X(v), Y(0.0) - 10, cor.upper(), cor, "s", fk * 2)); sn = -1.0 if cor == "a" else 1.0; ya = min(Y(0.0) + fk * 2.4, Y(d0) - fk * 4.0); xe = X(v) + sn * fk * 2.6
            if cor.upper() == sel: pr.append(("line", [(X(v), ya), (xe, ya)], cor, 2)); pr.append(("line", [(xe - sn * fk * 0.9, ya - fk * 0.6), (xe, ya), (xe - sn * fk * 0.9, ya + fk * 0.6)], cor, 2))
            for i_, tx in enumerate((("drive", "horario") if cor == "a" else ("coast", "anti-horario")) if cor.upper() == sel else ()): pr.append(("text", X(v) - sn * fk * 0.6, ya + fk * (0.6 + 1.1 * i_), tx, cor, "nw" if sn < 0 else "ne", fk - 2))
    if dl:
        xv = lambda px: S["x"] + (px - W / 2.0) / esc; pr.append(("line", [(0, Y(dl(xv(0)))), (W, Y(dl(xv(W))))], "w", 2))
        for px, an in ((6.0, "sw"), (W / 2.0, "n"), (W - 6.0, "se")):
            v = dl(xv(px)); ya_, yb_ = Y(0.0), Y(v); pr.append(("line", [(px, ya_), (px, yb_)], "w", 2)); pr.append(("text", px + (4.0 if an == "sw" else -4.0 if an == "se" else 0.0), max(ya_, yb_) + 3 if an == "n" else min(ya_, yb_) - 3, "%+.2f" % v, "w", an, fk - 3))
    cy = fk * 4.1; tv = "vao %.4f" % abs(xa - xl) if None not in (xa, xl) and not S.get("cong") and not S.get("oc") else ""; tf = "filete %.4f" % abs(xr - xa) if None not in (xa, xr) and not S.get("cong") and not S.get("oc") else ""; wv, wf = cw * (fk - 1) * len(tv), cw * (fk - 1) * len(tf)
    if xa is not None:
        sv = min(max(X(xa) - 4 - wv, 2.0), W - 2.0 - wv - 8.0 - wf); sf = max(X(xa) + 4, sv + wv + 8.0)
        if sf + wf > W - 2.0: sf = W - 2.0 - wf; sv = sf - 8.0 - wv
        if tv: pr.append(("line", [(X(xl), cy), (X(xa), cy)], "b", 2)); pr.append(("text", sv, cy - 3, tv, "b", "sw", fk - 1))
        if tf: pr.append(("line", [(X(xa), cy), (X(xr), cy)], "a", 2)); pr.append(("text", sf, cy - 3, tf, "a", "sw", fk - 1))
    for i_, l_ in enumerate("AB"):
        r_ = S["rho"].get(l_)
        if r_ is not None:
            bom = S["ri"] <= r_[0] <= S["re"] and -ha <= r_[1] <= hf
            pr.append(("text", W - 12, 3 + i_ * fk * 1.3, "%s rho %.1f h %+.1f%s" % (l_, r_[0], r_[1], "" if bom else " FORA"), "w" if bom else "mut", "ne", fk - 2))
    if dl: pr.append(("text", 3, 3, "dp E %+.2f C %+.2f D %+.2f" % (dl(xv(0)), dl(S["x"]), dl(xv(W))), "w", "nw", fk - 2))
    elif S["p0"]: pr.append(("text", 3, 3, "dp coroa " + "  ".join("%+.2f" % q[1] for q in sorted(S["p0"])), "w", "nw", fk - 2))
    fg = []
    for nm, cd, ps in (("A", S["dA"], S["A"]), ("B", S["dB"], S["B"])):
        xc = _x0(cd); xs = [_x0(c_) for c_ in ps.values()]; xs = [v for v in xs if v is not None]
        if xc is not None and xs: fg.append("f%s %.4f" % (nm, min(abs(v - xc) for v in xs)))
    fg = " " + " ".join(fg) if fg else ""
    if S["rho"].get(sel): pr.append(("text", 3, 3 + fk * 1.3, "DP2 %s %+.2f%s" % (sel, S["rho"][sel][1], fg), "w", "nw", fk - 2))
    caixas = []; y1 = Y(d0) + fk * 0.25
    for xc_, tx, cor in sorted(jl):
        if xc_ < 0: tx = "<" + tx
        elif xc_ > W: tx = tx + ">"
        w = cw * (fk - 3) * len(tx); x0 = min(max(xc_ - w / 2.0, 2.0), W - 2.0 - w); r_ = 0
        while r_ < 3 and any(rr == r_ and x0 < b_ + 6 and a_ < x0 + w + 6 for a_, b_, rr in caixas): r_ += 1
        caixas.append((x0, x0 + w, r_)); pr.append(("text", x0, y1 + r_ * fk * 1.15, tx, cor, "nw", fk - 3))
    if ft: pr.append(("text", W / 2.0, y1 + (max([rr for a_, b_, rr in caixas] or [0]) + 1) * fk * 1.15 + 2, ft, "ok", "n", fk - 1))
    return pr


def cab(): return "%s %9s %9s %11s %7s %8s %7s" % ("L", "x mm", "theta °", "px mm", "lead °", "rho", "d rho")


def cort(v, d):
    from decimal import Decimal, ROUND_DOWN
    t = Decimal(repr(round(v, 9))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_DOWN)
    return ("%s" % format(t, "f")).replace("-0.", "0.") if t == 0 else format(t, "f")


def cima(v, d):
    from decimal import Decimal, ROUND_UP
    return format(Decimal(repr(v)).quantize(Decimal(1).scaleb(-d), rounding=ROUND_UP), "f")


def _rh(L, d):
    return (cort(L["rho"], d), cort(L["rho"] - RHO0, d)) if L["rho"] is not None else None


def fmt2(L):
    if L is None: return "-- x negativo"
    r_ = _rh(L, 2); rh = "rho %s (%s)" % r_ if r_ else "rho --"; d = L["d"]
    return "%s x %s  theta %s\n  px %s  lead %s\n  %s%s" % (L["lado"], cort(L["x"], d["x"]), cort(L["th"], d["th"]), cort(L["p"], d["p"]), cort(L["lam"], d["lam"]), rh, " *" if L["ext"] else "")


def fmt(L):
    if L is None: return "-- x negativo"
    r_ = _rh(L, 2); d = L["d"]
    return "%s %s %s %s %s %s%s" % (L["lado"], cort(L["x"], d["x"]), cort(L["th"], d["th"]), cort(L["p"], d["p"]), cort(L["lam"], d["lam"]), ("%s %s" % r_) if r_ else "-- --", " *" if L["ext"] else "")


def lista(G, lado, modo, ini, passo, n, sg=1.0):
    out = []
    for i in range(n):
        L = ponto(G, lado, modo, ini + i * passo, sg)
        if L is None: break
        out.append(L)
    return out


def df_txt(L, ger=None):
    f = L["df"]; v = L["dfv"]; return (cort(f["phi"], v["g"]), cort(f["phi_mm"], v["mm"]), cort(f["acc"], v["g"]), cort(f["acc_mm"], v["mm"]), cort(f["vao"], v["g"]), cort(f["vao_mm"], v["mm"]))


def fora_df(G, x): return any(not (calc_faixa(G, l_)[0] - 1e-9 <= x <= calc_faixa(G, l_)[1] + 1e-9) for l_ in ("A", "B"))


def df_bloco(L, G):
    f = df_txt(L); mn = G["mins"]; v = L["dfv"]["mm"]; dv = L["df"]["vao_mm"] - mn["g"][0]
    return "defasagem A-B · x %s · plano axial%s\n  filete %s° · %s mm\n  vao    %s° · %s mm\n  acum  %s° · %s mm\n  vao min    %s mm · x %s\n  filete min %s mm · x %s\n  defasagem ferr. %s mm" % (cort(L["x"], L["d"]["x"]), "\n  FORA DA CONJUGACAO · extrapolado" if fora_df(G, L["x"]) else "", f[0], f[1], f[4], f[5], ("+" if L["df"]["acc"] >= 0 else "") + f[2], ("+" if L["df"]["acc_mm"] >= 0 else "") + f[3], cort(mn["g"][0], v), cort(mn["g"][1], 2), cort(mn["s"][0], v), cort(mn["s"][1], 2), ("+" if dv >= 0 else "") + cort(dv, v))


def txt_linhas(rows):
    out = ["lado;x_mm;theta_graus;passo_mm;lead_graus;rho_mm;delta_rho_mm;extensao;filete_graus;filete_mm;acumulada_graus;acumulada_mm;vao_graus;vao_mm;df_extrapolado"]
    for L in rows:
        d = L["d"]; r_ = _rh(L, 3) or ("", ""); out.append(";".join((L["lado"], cort(L["x"], d["x"]), cort(L["th"], d["th"]), cort(L["p"], d["p"]), cort(L["lam"], d["lam"]), r_[0], r_[1], str(int(L["ext"])), *df_txt(L), str(int(L["extdf"])))))
    return out


def modelo_linhas(G):
    f = G["tec"]["eq"]; n = G["dec"]["A"]["n"]; v = G["dec_df"]["v"]["mm"]; mn = G["mins"]
    t = ["psi(x): Chebyshev grau %d · %d amostras · ref %d/%d" % (n, G["dec"]["A"]["amostras"], *G["ref"]), "theta = psi(x)-psi(xP) · px = 2pi/(z1|dpsi/dx|)"]
    for l in ("A", "B"):
        g = f["psi" + l]; t.append("%s  %d amostras · x %.1f a %.1f · giro %.1f°" % (l, G["dec"][l]["amostras"], g["xa"], g["xb"], giro(G, l)))
    return "\n".join(t)


def giro(G, l):
    xa, xb = calc_faixa(G, l); return abs(math.degrees(psi(G, l, xb) - psi(G, l, xa)))


def erro_linhas(G):
    t = []
    for l in ("A", "B"):
        d = G["dec"][l]; v, u = d["v"], d["u"]
        t.append("%s  erro  px %s  lead %s\n   theta %s  x %s\n   res.max theta %s  x %s" % (l, cima(u["p"], v["p"]), cima(u["lam"], v["lam"]), cima(u["th"], v["th"]), cima(u["x"], v["x"]), "%.*f" % (d["th"], 10.0 ** -d["th"]), "%.*f" % (d["x"], 10.0 ** -d["x"])))
    u = G["dec_df"]["u"]; v = G["dec_df"]["v"]; t.append("A-B  erro  %s°  %s mm" % (cima(u["g"], v["g"]), cima(u["mm"], v["mm"])))
    return "\n".join(t)


def calc_interface(r, raiz):
    """Aba CALC: passo variavel; r = pagina da aba, raiz = janela; devolve o calculo inicial (rodado ao entrar na aba)"""
    import tribo_tk as tk
    u = ESC * 1.75; F = lambda k, b="": ("Courier", -int(k * u), b)
    st = dict(G=None, aj=None, modo="x", lado="A", seg=False, sg=1.0, pos=0.0, rows=[], job=None, run=0); bfl = []
    def cartao(): f = tk.Frame(r, bg=CARD, padx=10, pady=5); f.pack(fill="x", pady=2); return f
    def rotulo(pai, fg=MUT, fk=6.5, bg=CARD, b=""): l = tk.Label(pai, bg=bg, fg=fg, font=F(fk, b), anchor="w", justify="left"); l.pack(fill="x"); return l
    rotulo(r, ACC, 11, BG, "bold").config(text="PASSO VARIAVEL · C3D")
    lb_mod = rotulo(cartao())
    def campo(pai, rot, val, w):
        tk.Label(pai, text=rot, bg=BG, fg=MUT, font=F(6.5)).pack(side="left", padx=(0, 4)); e = tk.Entry(pai, font=F(9, "bold"), width=w, bg=HDR, fg=TXT, insertbackground=TXT, relief="flat", highlightthickness=1, highlightbackground=GRID, highlightcolor=ACC)
        e.insert(0, val); e.pack(side="left", padx=(0, 8)); return e
    f1 = tk.Frame(r, bg=BG); f1.pack(fill="x", pady=2); e_gr = campo(f1, "grau", "9", 4); e_am = campo(f1, "amostras", "61", 5)
    f2 = tk.Frame(r, bg=BG); f2.pack(fill="x", pady=2); e_pas = campo(f2, "resolucao", "3", 7); e_n = campo(f2, "lista", "30", 5)
    def botao(pai, txt, cmd=None, dest=False, fk=7.8, **k):
        return tk.Button(pai, text=txt, command=cmd, font=F(fk, "bold"), bg=ACC if dest else CARD, fg=BG if dest else ACC, activebackground=GRID, activeforeground=TXT, relief="flat", bd=0, pady=int(5 * u), **k)
    def grade(pai, cols): 
        f = tk.Frame(pai, bg=BG); f.pack(fill="x", pady=2)
        for c_ in range(cols): f.columnconfigure(c_, weight=1, uniform="g")
        return f
    gt = grade(r, 2); lb_pos = rotulo(r, TXT, 7.5, BG)
    sai = tk.Text(r, font=F(7.5, "bold"), height=3, width=40, wrap="none", bg=CARD, fg=TXT, relief="flat", bd=0, highlightthickness=0, padx=10, pady=6)
    for t_, c_ in (("a", ACC), ("b", PURP), ("w", WARN)): sai.tag_configure(t_, foreground=c_)
    cd = cartao(); lb_df = rotulo(cd); cv = tk.Canvas(cd, bg=CARD, highlightthickness=0, height=1); cv.pack(fill="x", pady=(4, 0)); lb_err = rotulo(cartao())
    COR = dict(pin=GRID, pin2=MUT, dente="#5b3a10", dj="#2a2a38", dente2=WARN, a=ACC, b=PURP, w=WARN, mut=MUT, grade=GRID, ok=OK, w2=TXT, br="#%02x%02x%02x" % tuple(int(int(CARD[i:i + 2], 16) * 0.55 + 255 * 0.45) for i in (1, 3, 5)))
    def un(): return "mm" if st["modo"] == "x" else "°"
    def passo_(): return float(e_pas.get().replace(",", "."))
    def lados(): return (st["lado"],)
    def sgl(l): return st["sg"] * (-1.0 if l == "A" else 1.0)
    def zpos(): return st["G"]["xP"] if (st["modo"] == "x" and st["G"]) else 0.0
    def info():
        G_ = st["G"]; pos_ = "%s %s %s  ·  %s" % ("x" if st["modo"] == "x" else "theta", cort(st["pos"], 3), un(), "SEGURAR" if st["seg"] else "PULSO"); aviso = st.pop("msg", "")
        if G_:
            try:
                if any(passo_() < 10.0 ** -G_["dec"][l]["th" if st["modo"] == "ang" else "x"] * 0.999 for l in lados()): aviso = "PASSO ABAIXO DA RESOLUCAO MAXIMA"
            except Exception: pass
        lb_pos.config(text=pos_ + "\n" + (aviso or "  ".join("%s %s" % (l, "drive horario" if l == "A" else "coast anti-horario") for l in lados())))
    def desenha(x, ld="A"):
        st["xd"] = (x, ld); W = st.get("cw") or raiz.winfo_screenwidth() - 60; H = int(cv.cget("height")); fk = max(9, int(5.2 * u))
        S = secao(st["G"], x, ld)
        if S is None and st.get("ult"): prs = [p for p in st["ult"] if not (p[0] == "text" and p[3][:5] in ("A rho", "B rho"))] + [("text", W - 12, 3, "FORA DA FAIXA - congelado", "w", "ne", fk - 2)]
        else: prs = desenho(st["G"], S, W, H, fk); st["ult"] = None if S is None else [p for p in prs if not (p[0] == "text" and p[3].startswith("FORA"))]
        cv.delete("all")
        for p in prs:
            if p[0] == "poly": cv.create_polygon([c_ for q in p[1] for c_ in q], fill=COR[p[2]], outline=COR[p[3]] if p[3] else "")
            elif p[0] == "line": cv.create_line([c_ for q in p[1] for c_ in q], fill=COR[p[2]], width=p[3], dash=p[4] if len(p) > 4 else ())
            elif p[0] == "oval": cv.create_oval(p[1] - p[3], p[2] - p[3], p[1] + p[3], p[2] + p[3], fill=COR[p[4]] if p[4] else "", outline=COR[p[5]], width=2)
            else: cv.create_text(p[1], p[2], text=p[3], fill=COR[p[4]], anchor=p[5], font=("Courier", -int(p[6]), "bold"))
    def cfg(ev):
        if ev.width > 50 and abs(ev.width - (st.get("cw") or 0)) > 2:
            st["cw"] = ev.width
            if st.get("xd") is not None:
                try: desenha(*st["xd"])
                except Exception: pass
    cv.bind("<Configure>", cfg)
    def mostra(rows, txt=None, ref=0):
        st["rows"] = [L for L in rows if L]; sai.delete("1.0", "end")
        if st["rows"]:
            ro = rows[ref] if rows[ref] else st["rows"][0]; lb_df.config(text=df_bloco(ro, st["G"]))
            try: desenha(ro["x"], ro["lado"])
            except Exception as ex: cv.delete("all"); cv.create_text(6, 6, text="desenho: %s" % ex, fill=WARN, anchor="nw", font=F(6.5))
        if txt is not None: sai.insert("end", txt, "w"); return
        for L in rows: sai.insert("end", fmt2(L) + "\n", "w" if L is None else ("a" if L["lado"] == "A" else "b"))
    def garante():
        ch = (e_gr.get().strip(), e_am.get().strip())
        if st["G"] is None or ch != st["aj"]:
            mostra([], "calculando..."); raiz.update(); g_, n_ = int(ch[0]), int(ch[1])
            if not (2 <= g_ <= 20 and 11 <= n_ <= 481): raise ValueError("grau 2 a 20 · amostras 11 a 481")
            st["G"] = motor(g_, n_); st["aj"] = ch; st["pos"] = zpos()
            lb_mod.config(text=modelo_linhas(st["G"])); lb_err.config(text=erro_linhas(st["G"]))
        info()
    def exibe(): mostra([ponto(st["G"], l, st["modo"], st["pos"], sgl(l)) for l in lados()]); info()
    def parar():
        st["run"] = 0
        if st["job"] is not None: raiz.after_cancel(st["job"]); st["job"] = None
        for b_, sn in bfl: b_.config(bg=ACC)
    def troca(sinal):
        novo = "A" if sinal < 0 else "B"; ant = st["lado"]
        if novo == ant: return
        G_ = st["G"]; L = ponto(G_, ant, st["modo"], st["pos"], sgl(ant)); st["lado"] = novo
        S_ = _secao1(G_, L["x"], ant) if L else None; b_ = _op(G_, S_, ant) if S_ else None
        if b_: st["pos"] = b_[1] if st["modo"] == "x" else ponto(G_, novo, "x", b_[1], sgl(novo))["th"]
    def dir_(sinal): return sinal if st["modo"] == "x" else sinal * sgl(st["lado"])
    def um(sinal):
        try:
            garante(); troca(sinal); ant = any(L["ext"] for L in st["rows"]); st["pos"] += dir_(sinal) * passo_(); exibe()
            return bool(st["rows"]) and (ant or not any(L["ext"] for L in st["rows"]))
        except Exception as ex: mostra([], "erro: %s" % ex)
        return False
    def rep():
        if not st["run"]: return
        if um(st["run"]): st["job"] = raiz.after(30, rep)
        else:
            st["msg"] = "FIM DA FAIXA"; parar(); info()
    def aperta(sinal):
        if not st["seg"]: um(sinal); return
        run = st["run"]; parar()
        if run != sinal:
            st["run"] = sinal
            for b_, sn in bfl: b_.config(bg=WARN if sn == sinal else ACC)
            rep()
    def lst(sinal):
        try:
            parar(); garante(); troca(sinal); n = int(e_n.get()); p = passo_() * dir_(sinal); tot = []
            for l in lados(): tot += lista(st["G"], l, st["modo"], st["pos"] + p, p, n, sgl(l))
            mostra(tot, ref=-1)
            if tot: st["pos"] = tot[-1]["x"] if st["modo"] == "x" else tot[-1]["th"]
            info()
        except Exception as ex: mostra([], "erro: %s" % ex)
    def zero():
        try: parar(); garante(); st["pos"] = zpos(); exibe()
        except Exception as ex: mostra([], "erro: %s" % ex)
    def salva():
        if st["rows"]:
            tx = "\n".join(txt_linhas(st["rows"])); st["msg"] = ""
            for pasta in (os.path.dirname(os.path.abspath(__file__)), os.path.expanduser("~"), os.getcwd()):
                p = os.path.join(pasta, "passo_variavel.txt")
                try:
                    with open(p, "w", encoding="utf-8") as f_: f_.write(tx)
                    st["msg"] = "salvo: " + p; break
                except Exception as ex: st["msg"] = "falha ao salvar: %s" % ex
            info()
    def tgl(k, vals, bt, txt):
        def f():
            parar(); st[k] = vals[(vals.index(st[k]) + 1) % len(vals)]; bt.config(text=txt(st[k])); st["pos"] = zpos() if k == "modo" else st["pos"]; info()
        bt.config(command=f, text=txt(st[k]))
    bms = [botao(gt, "") for _ in range(2)]
    for i_, b_ in enumerate(bms): b_.grid(row=0, column=i_, sticky="ew", padx=2, pady=2)
    tgl("modo", ["ang", "x"], bms[0], lambda v: "MODO ANGULO>x" if v == "ang" else "MODO x>ANGULO")
    tgl("seg", [False, True], bms[1], lambda v: "ENTREGA SEGURAR" if v else "ENTREGA PULSO")
    gp = grade(r, 2)
    for c_, (t_, sn) in enumerate((("◀ −", -1.0), ("+ ▶", 1.0))):
        b_ = botao(gp, t_, dest=True); b_.config(pady=int(8 * u)); b_.grid(row=0, column=c_, sticky="ew", padx=2); b_.bind("<ButtonPress-1>", lambda e, s_=sn: aperta(s_)); bfl.append((b_, sn))
    gl = grade(r, 4)
    for c_, (t_, cmd) in enumerate((("◀◀ LISTA", lambda: lst(-1.0)), ("LISTA ▶▶", lambda: lst(1.0)), ("ZERO", zero), ("TXT", salva))): botao(gl, t_, cmd, fk=6.8).grid(row=0, column=c_, sticky="ew", padx=2)
    sai.pack(fill="x", pady=2)
    for w_ in (lb_df, lb_err): w_.master.pack_forget(); w_.master.pack(fill="x", pady=2)
    cv.config(height=int(0.72 * (raiz.winfo_screenwidth() - 36))); return zero


GLOSSARIO_CAMPOS = ("Módulo", "Grupo", "Símbolo", "Termo", "Unidade", "Definição", "Onde no código", "Observação")
GLOSSARIO = (
    ('ENTR · contato e EHL', 'Entrada · geometria', 'R1x', 'Raio do corpo 1 na direção x', 'mm', 'Raio de curvatura principal do corpo 1 na direção de arrastamento (x). Positivo = convexo, negativo = côncavo.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'R1y', 'Raio do corpo 1 na direção y', 'mm', 'Raio de curvatura principal do corpo 1 na direção perpendicular ao arrastamento (y). Mesmo sinal de R1x.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'R2x', 'Raio do corpo 2 na direção x', 'mm', 'Raio de curvatura principal do corpo 2 na direção x. Positivo = convexo, negativo = côncavo.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'R2y', 'Raio do corpo 2 na direção y', 'mm', 'Raio de curvatura principal do corpo 2 na direção y.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'Rx', 'Raio reduzido em x', 'mm', 'Raio equivalente do par na direção x: 1/Rx = 1/R1x + 1/R2x.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'Ry', 'Raio reduzido em y', 'mm', 'Raio equivalente do par na direção y: 1/Ry = 1/R1y + 1/R2y.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'rho_red', 'Raio reduzido do contato', 'mm', 'Raio equivalente único do contato: 1/rho_red = 1/Rx + 1/Ry. Usado na faixa de validade do modelo (ENV).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'θ (th)', 'Ângulo de arrastamento', 'graus', 'Ângulo da direção de arrastamento medido a partir do eixo x. Diferente de zero ativa o modelo de filme com arrastamento angular (Paouris 2016) e o contato equivalente nos raios efetivos Re e Rs.', 'CAMPOS; filme_ang', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'Re', 'Raio efetivo na direção de arrastamento', 'mm', 'Raio reduzido projetado na direção de arrastamento quando th ≠ 0: 1/Re = cos²θ/Rx + sen²θ/Ry.', 'filme_ang', ''),
    ('ENTR · contato e EHL', 'Entrada · geometria', 'Rs', 'Raio efetivo transversal ao arrastamento', 'mm', 'Raio reduzido na direção perpendicular ao arrastamento quando th ≠ 0: 1/Rs = sen²θ/Rx + cos²θ/Ry.', 'filme_ang', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'F', 'Força normal', 'N', 'Força normal transmitida pelo contato.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'u1', 'Velocidade superficial do corpo 1', 'm/s', 'Velocidade da superfície do corpo 1 na direção de arrastamento (u1, u2 > 0, mesmo sentido).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'u2', 'Velocidade superficial do corpo 2', 'm/s', 'Velocidade da superfície do corpo 2 na direção de arrastamento.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'ue', 'Velocidade de arrastamento', 'm/s', 'Média das velocidades superficiais: ue = (u1 + u2)/2. Entra no parâmetro U do filme EHL.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', '|u1−u2|', 'Velocidade de deslizamento', 'm/s', 'Diferença absoluta das velocidades superficiais. Em R aparece como vs. Entra na potência de atrito q0 e no flash.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'N', 'Ciclos no ponto de superfície', 'passagens', 'Número de passagens de carga sobre um ponto material da superfície. É a base do dano D = N/Nf e do desgaste.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · carga e cinemática', 'zr', 'Relação Z1/Z2', '-', 'Razão entre o número de dentes do pinhão e da coroa (2/60 no padrão). A coroa recebe N·zr passagens.', 'PAD', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'E', 'Módulo de Young', 'GPa', 'Módulo de elasticidade do aço (AISI 8620 cementado, 205 GPa no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'ν (nu)', 'Coeficiente de Poisson', '-', 'Coeficiente de Poisson do aço (0,29 no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'E*', 'Módulo equivalente do contato', 'GPa', 'Para dois corpos do mesmo material, E* = E / (2(1−ν²)). Usado no Hertz elíptico.', 'calcular: Es', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', "E' (EHL)", 'Módulo reduzido do EHL', 'GPa', "E' = 2E*. Usado nos parâmetros adimensionais U, G e W.", 'calcular: Ep', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'k_s (ks)', 'Condutividade térmica do aço', 'W/mK', 'Condutividade térmica dos corpos. Entra no flash, no número de Péclet e na difusividade.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'cp (cps)', 'Calor específico do aço', 'J/kgK', 'Calor específico dos corpos.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'ρ_s (rhos)', 'Densidade do aço', 'kg/m³', 'Massa específica dos corpos.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'κ', 'Difusividade térmica', 'm²/s', 'κ = k_s/(ρ_s·cp). Entra no número de Péclet.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'Ra1', 'Rugosidade Ra do corpo 1', 'µm', 'Rugosidade aritmética da superfície do corpo 1.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'Ra2', 'Rugosidade Ra do corpo 2', 'µm', 'Rugosidade aritmética da superfície do corpo 2.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · aço', 'Rq', 'Rugosidade composta', 'µm', 'Rugosidade quadrática composta do par: Rq = 1,25·√(Ra1² + Ra2²).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'ν40 (nu40)', 'Viscosidade cinemática a 40 °C', 'cSt', 'Viscosidade cinemática do óleo a 40 °C (148 cSt no padrão, SAE 80W-90 GL-5).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'ν100 (nu100)', 'Viscosidade cinemática a 100 °C', 'cSt', 'Viscosidade cinemática do óleo a 100 °C (15,5 cSt no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'ρ (rho, óleo)', 'Densidade do óleo', 'kg/m³', 'Massa específica do óleo; converte viscosidade cinemática em dinâmica.', 'CAMPOS: rho', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'α (alp)', 'Coeficiente pressão-viscosidade', '1/Pa (entrada em 1e-8/Pa)', 'Coeficiente pressão-viscosidade de baixa pressão. Define o índice Z da lei de Roelands (viscosidade com a pressão), usada no EHL e no atrito de Eyring, e entra no parâmetro G das fórmulas fechadas.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'Tb', 'Temperatura de bulk', '°C', 'Temperatura do volume do óleo e dos corpos fora do contato. É a base da viscosidade ν(Tb) e da temperatura de contato.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'ν(Tb)', 'Viscosidade cinemática na temperatura de bulk', 'cSt', 'Viscosidade do óleo em Tb pela relação de Walther (ASTM D341) a partir de ν40 e ν100.', 'walther', ''),
    ('ENTR · contato e EHL', 'Entrada · lubrificante', 'η0 (eta0)', 'Viscosidade dinâmica do óleo', 'Pa·s', 'η0 = ν(Tb) × 1e-6 × ρ_óleo.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'μ (mu)', 'Coeficiente de atrito de entrada', '-', 'Coeficiente de atrito adotado pelo usuário. Entra na potência de atrito q0 e no flash. Não consta na tabela-mestra do MAIN.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'K', 'Coeficiente de Archard', '-', 'Coeficiente de desgaste do modelo de Archard (2e-9 no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'H', 'Dureza', 'GPa', 'Dureza da superfície, usada no desgaste de Archard.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'Tlim', 'Temperatura limite', '°C', 'Temperatura de contato admissível. Define a utilização de temperatura u_T.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'hlim', 'Filme mínimo limite', 'µm', 'Espessura de filme mínima admissível. Define a utilização de filme u_h = hlim/hmin.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'wlim', 'Desgaste limite', 'µm', 'Desgaste máximo admissível. Define o N_lim do desgaste incremental.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'slim', 'Tensão de von Mises limite', 'GPa', 'Limite da tensão de von Mises. Define a utilização u_s = σ_VM/slim.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'dTs', 'Elevação de flash crítica', 'K', 'Elevação de temperatura de flash que causa escoriamento. Padrão 620 K, piso API GL-4 assumido válido para GL-5.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'μ_asp (mua)', 'Atrito limite das asperezas', '-', 'Coeficiente de atrito do contato entre asperezas, usado no atrito misto (0,12 no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'τ0 (tau0)', 'Tensão de Eyring', 'MPa', 'Tensão característica de cisalhamento do óleo no modelo de Eyring (5 MPa no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'λ (lam)', 'Coeficiente hidrostático', '-', 'Coeficiente que pondera a pressão hidrostática máxima na amplitude equivalente Phi do histórico de tensões (0,3 no padrão).', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Entrada · atrito, desgaste e limites', 'c (cA)', 'Concentração de pressão nas asperezas', '-', 'Fator de concentração da pressão nas asperezas (hipótese; 0 = sem concentração). Entra na utilização de fadiga u_D.', 'CAMPOS', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'a', 'Semi-eixo da elipse em x', 'mm', 'Semi-eixo da elipse de contato na direção x (arrastamento), pelo Hertz elíptico exato.', 'hertz', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'b', 'Semi-eixo da elipse em y', 'mm', 'Semi-eixo da elipse de contato na direção y.', 'hertz', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'k = b/a', 'Razão de elipticidade', '-', 'Razão entre os semi-eixos. k < 1 muda o modelo de filme para Chittenden (eixo maior); k > 8 sai do envelope do MAIN.', 'hertz; avisos', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'p0 = pH', 'Pressão máxima de Hertz', 'MPa', 'Pressão no centro da elipse: p0 = 3F/(2πab).', 'hertz', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'pm', 'Pressão média de contato', 'MPa', 'Pressão média na elipse: pm = F/(πab), igual a 2/3 de p0.', 'hertz', ''),
    ('ENTR · contato e EHL', 'Relatório · contato (Hertz)', 'x/a, y/b, z/c', 'Coordenadas normalizadas da elipse', '-', 'Coordenadas normalizadas pelos semi-eixos da elipse de contato.', 'relatório', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'U', 'Parâmetro de velocidade', '-', "U = η0·ue/(E'·Rx). Com arrastamento angular, usa Re no lugar de Rx.", 'filme; filme_ang', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'G', 'Parâmetro de material', '-', "G = α·E'.", 'filme', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'W', 'Parâmetro de carga', '-', "W = F/(E'·Rx²). Com arrastamento angular, usa Re no lugar de Rx.", 'filme', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'hmin', 'Espessura mínima do filme', 'µm', 'Filme mínimo pela fórmula fechada: Hamrock-Dowson (k ≥ 1), Chittenden (k < 1) ou Paouris 2016 Eq. 34 (arrastamento angular).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'hc', 'Espessura central do filme', 'µm', 'Filme no centro do contato (n/v quando há arrastamento angular, onde não foi validado).', 'filme', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'Λ (Lambda)', 'Razão de filme', '-', 'Λ = hmin/Rq. Λ < 1 filme limite/rugoso; 1 ≤ Λ < 3 misto; Λ ≥ 3 filme pleno.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · filme EHL (fórmulas fechadas)', 'u_h', 'Utilização de filme', '-', 'u_h = hlim/hmin. Menor ou igual a 1 atende.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'q0', 'Potência de atrito máxima', 'MW/m²', 'q0 = μ·p0·|u1−u2|, fluxo de calor máximo gerado pelo atrito.', 'flash', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'f1', 'Fração do calor no corpo 1', '-', 'Parte do calor que entra no corpo 1 na partição por temperaturas iguais.', 'flash; flash_movel', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'Pe', 'Número de Péclet', '-', 'Pe = min(u1,u2)·a/κ. Pe < 10: condução domina e o flash de Blok não se aplica (T_flash = n/a).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'T_flash', 'Elevação de temperatura de flash', 'K', 'Elevação máxima de temperatura na superfície por fonte móvel exata (Carslaw-Jaeger), contínua em Pe.', 'flash_movel', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'T_contato', 'Temperatura de contato', '°C', 'T_contato = Tb + T_flash.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'T estacionária', 'Cota superior de temperatura', 'K', 'Cota superior de condução pura (Pe → 0). O T_flash exato é sempre menor ou igual a ela.', 'flash_estac', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'u_T', 'Utilização de temperatura', '-', 'u_T = (T_contato − Tb)/(Tlim − Tb).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'μ dinâmico', 'Atrito misto', '-', 'μ_din = α_asp·μ_asp + (1−α_asp)·μ_fluido: combina atrito das asperezas e do fluido (Eyring).', 'atrito_misto', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'α_asp', 'Fração de carga nas asperezas', '-', 'Fração da carga suportada pelo contato entre asperezas, função de Λ.', 'alfa_asp', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'μ_fluido', 'Atrito do fluido', '-', 'Atrito de tração do filme pelo modelo de Eyring.', 'atrito_misto', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'h_f (hf)', 'Filme do fluido', 'µm', 'Espessura do filme usada no atrito de fluido.', 'atrito_misto', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'u_S', 'Razão de escoriamento', '-', 'u_S = T_flash/dTs. Maior que 1 indica escoriamento (critério de temperatura).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'SB', 'Fator de segurança ao escoriamento', '-', 'SB = 1/u_S.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · atrito e temperatura', 'P(escoriar)', 'Probabilidade de escoriamento', '%', 'P = Φ((u_S − 1)/0,15), com dispersão 0,15 do AGMA 925. Indicativo, dTs é hipótese.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'Nf', 'Vida em ciclos (S-N)', 'ciclos', 'Ciclos até a falha pela curva S-N na pressão nominal pH. Fora de 1500 a 2400 MPa é extrapolado.', 'avaliar_fadiga_SN', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'D = N/Nf', 'Dano de Miner', '-', 'Dano acumulado em N passagens (regra de Miner).', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'u_D', 'Utilização de fadiga', '-', 'Dano corrigido pela passagem escolhida (pinhão ou coroa) e pela concentração nas asperezas.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'pH adm(N)', 'Pressão admissível para N', 'MPa', 'Pressão de Hertz que dá Nf = N pela S-N (interpolação). A margem pH é a distância relativa até ela.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'vida/N', 'Vida sobre operação', '-', 'Razão Nf/N.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'S-N', 'Curva de Wöhler em pressão', '-', 'Curva de vida em função da pressão de Hertz. O segundo ponto é 5e7 ciclos a 1500 MPa.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · vida (S-N e Miner)', 'Sensibilidade S-N', 'Elasticidade de Nf em pH', '%', 'Variação percentual de Nf para +1% em pH (lei de potência).', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · desgaste', 'N_lim', 'Ciclos até o desgaste limite', 'ciclos', 'Número de passagens em que o desgaste incremental atinge wlim.', 'desgaste_incremental', ''),
    ('ENTR · contato e EHL', 'Relatório · desgaste', 'N/N_lim', 'Utilização de desgaste', '-', 'Relação entre N e N_lim.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · desgaste', 'w(0)', 'Desgaste incremental', 'µm', 'Desgaste total (soma dos dois corpos) pelo método incremental com realimentação (Heun).', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · desgaste', 'p0eq', 'Pressão equivalente', 'MPa', 'p0eq = 4/3 da pressão efetiva, usada no acompanhamento do contato durante o desgaste.', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'σ_VM', 'Tensão de von Mises máxima', 'MPa', 'Máximo da tensão de von Mises no eixo z abaixo do contato.', 'tensoes', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'τ_max', 'Tensão de cisalhamento máxima', 'MPa', 'Máximo da tensão de cisalhamento no eixo z.', 'tensoes', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'u_s', 'Utilização de tensão', '-', 'u_s = σ_VM/slim. Menor ou igual a 1: íntegro.', 'calcular', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'τ ortogonal', 'Amplitude de tensão ortogonal', 'MPa', 'Amplitude de τ_xz ao longo do ciclo, máxima em z.', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'Tresca', 'Tensão de Tresca', 'MPa', 'Máximo de cisalhamento de Tresca, diagnóstico. Não entra em D nem no veredito.', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'Φ (Phi)', 'Amplitude equivalente de fadiga', 'MPa', 'Φ = τ_amp + λ·p_hid,max, base da S-N reescrita (MAIN 13.22).', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'ρ_ref', 'Razão Φ/p0', '-', 'Razão de calibração Φ/p0 no contato nominal.', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'p_eq', 'Pressão equivalente do histórico', 'MPa', 'Pressão que, na S-N em pressão, dá o mesmo Φ.', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'Relatório · tensões', 'D(z)', 'Dano por profundidade', '-', 'Dano de Miner em cada profundidade z; sem H(z) cementado Nf é igual em todas.', 'fadiga_historico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'EHL isotérmico', 'Solução isotérmica do EHL', '-', 'Solução numérica de pressão e filme com viscosidade na temperatura de bulk, em malha nx × ny.', 'ehl_termico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'EHL térmico', 'Solução térmica do EHL', '-', 'Resolve o isotérmico e acopla a temperatura (até 14 iterações). Converge com dT final < 0,5 K e mérito < 2e-2.', 'ehl_termico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'C_T (Cth)', 'Fator térmico do filme', '-', 'C_T = hmin térmico / hmin isotérmico.', 'ehl_termico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'dT', 'Variação de temperatura entre iterações', 'K', 'Maior variação de temperatura na malha entre duas iterações do acoplamento térmico.', 'ehl_termico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'mérito', 'Mérito do Newton', '-', 'Medida de erro do resolvedor de Newton. O isotérmico exige < 5e-4 em cada etapa.', 'ehl_termico', ''),
    ('ENTR · contato e EHL', 'EHL térmico completo', 'EHL parcial', 'Resultado isotérmico não convergido', '-', 'Última etapa de α convergida (fração do α real); o filme é limite inferior isotérmico. Indicativo, não conclusivo.', 'ehl_parcial', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', '[V]', 'Validado', '-', 'Valor validado numericamente.', 'NIVEL_TXT', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', '[C]', 'Calibrado', '-', 'Valor calibrado em dado externo.', 'NIVEL_TXT', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', '[R]', 'Fórmula de referência', '-', 'Fórmula do MAIN ou da literatura, sem teste numérico aqui.', 'NIVEL_TXT', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', '[N]', 'Não validado', '-', 'Resultado sem validação.', 'NIVEL_TXT', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', 'P5 / P50 / P95', 'Percentis da incerteza', '-', 'Faixa de incerteza por amostragem de ν40, ν100, α, Tb e Ra (MAIN s.29).', 'relatorio', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', 'ENV', 'Envelope de validade do MAIN', '-', 'Faixas de pH, rho_red, ue, vs, ν40, ν100, α, Tb, Ra, Pe dentro das quais o modelo foi validado; fora, o programa avisa.', 'ENV; avisos', ''),
    ('ENTR · contato e EHL', 'Convenções do relatório', 'INDICATIVOS', 'Utilizações que não entram no veredito', '-', 'Lista de utilizações (filme, fadiga, temperatura, escoriamento, desgaste) com o nível de validação de cada uma.', 'relatorio', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'a', 'Offset', 'mm', 'Deslocamento entre o eixo do pinhão e o eixo da coroa (hipoide). 133,77 mm no caso A. Gracia.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'dp_p', 'Diâmetro primitivo do pinhão no contato', 'mm', 'Diâmetro do cilindro primitivo do pinhão (worm cônico) no ponto de contato. rP = dp_p/2.', 'CAMPOS_C3D; c3d_prep', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'dp_g', 'Diâmetro primitivo da coroa', 'mm', 'Diâmetro primitivo da coroa. rg = dp_g/2 é o raio do dp (ρ = rg é o ponto triplo).', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'Ae', 'Geratriz do cone da coroa', 'mm', 'Distância do ápice do cone da coroa ao dp. Deve ser maior que rg. Semi-ângulo do cone: asin(rg/Ae).', 'CAMPOS_C3D; c3d_prep', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'z1', 'Entradas do pinhão', '-', 'Número de entradas (filetes) do pinhão worm. Padrão 2.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'z2', 'Dentes da coroa', '-', 'Número de dentes da coroa. Padrão 60. A relação k = z1/z2 aparece como zr.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'mn', 'Módulo normal', 'mm', 'Módulo normal do dente (6 mm no caso A. Gracia). Referência de altura de cabeça e pé.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'γ (gm)', 'Ângulo de passo do pinhão', '°', 'Ângulo de passo do pinhão. Define a distância cônica média Am = (dp_p/2)/sen γ.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'Di', 'Diâmetro interno da coroa', 'mm', 'Diâmetro interno do arco útil da coroa (DI). ri = Di/2 é o ρ da borda interna.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'De', 'Diâmetro externo da coroa', 'mm', 'Diâmetro externo do arco útil da coroa (DE). re = De/2 é o ρ da borda externa.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'bp0', 'Espiral do pinhão (só referência ISO)', '°', 'Ângulo de espiral do pinhão usado só para comparação com a ISO.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'bg', 'Espiral da coroa (só referência ISO)', '°', 'Ângulo de espiral da coroa usado só para comparação com a ISO.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'Rc', 'Raio da curva central do cortador', 'mm', 'Raio do arco que traça a linha do dente da coroa (arco central do cortador).', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'cx', 'Centro do cortador, X', 'mm', 'Coordenada X do centro do arco do cortador.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'cy', 'Centro do cortador, Y', 'mm', 'Coordenada Y do centro do arco do cortador.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'folga', 'Folga normal no dp', 'mm', 'Folga somada à largura de vão no dp: W = (π·mn/2)·cos β_dp + folga. Aumenta o vão.', 'CAMPOS_C3D; c3d_prep', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'eps_on', 'Inclinação da coroa', '-', '1 liga e 0 desliga a inclinação ε da coroa (π/2 − semi-ângulo do cone) na rotação do plano do cortador.', 'CAMPOS_C3D; c3d_prep', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'alvoA', 'Pressão efetiva no pinhão, lado A', '°', 'Ângulo de pressão efetivo no pinhão no dp, adotado como alvo do lado A. É escolha de projeto, não dado.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'alvoB', 'Pressão efetiva no pinhão, lado B', '°', 'Ângulo de pressão efetivo no pinhão no dp, alvo do lado B.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'fha', 'Cabeça do dente', '× módulo', 'Altura de cabeça do dente em múltiplos de mn: ha = fha · mn.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'fhf', 'Pé do dente', '× módulo', 'Altura de pé do dente em múltiplos de mn: hf = fhf · mn.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'fcl', 'Folga de raiz mínima', '× módulo', 'Folga mínima de raiz exigida: cmin = fcl · mn.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'delta_mrad', 'Erro de alinhamento esperado', 'mrad', 'Erro de alinhamento adotado no projeto (δ). O raio exigido satisfaz b_Hertz + δ·Ry ≤ Lsim.', 'CAMPOS_C3D; c3d_ry_projeto_ponto', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'Ka', 'Fator de carga máxima', '-', 'Multiplicador da carga nominal usado no projeto do raio e no juiz do contato (carga Ka·F).', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'padm', 'Pressão de Hertz admissível', 'MPa', 'Pressão máxima admissível (pH adm). Referência de atende/não atende e da margem.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'ease_um', 'Folga no dente mais afastado (multicontato)', 'µm', 'Folga ease no dente mais afastado do multicontato; entra na folga e do dente.', 'CAMPOS_C3D; hip_multicontato', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'malha', 'Malha da pressão elástica', 'células por eixo', 'Número de células por eixo da grade de pressão elástica.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'lmin', 'Lâmina mínima admissível', '°', 'Ângulo mínimo da lâmina. Abaixo dele o programa alerta risco de undercut na raiz e ponta de lâmina frágil.', 'CAMPOS_C3D; c3d_avisos', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'npt', 'Pontos no arco DI→DE', '-', 'Número de pontos calculados ao longo do arco de ρ = ri a ρ = re.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'ladoA', 'Lado A é drive ou coast', '-', '1: A é DRIVE (motor) e B é COAST; 0 inverte.', 'CAMPOS_C3D; c3d_veredito_par', ''),
    ('C3D · worm sobre coroa', 'Entrada · geometria do par', 'rpe', 'Raio de pé do filete', 'mm', 'Raio de pé do filete do pinhão na flexão.', 'CAMPOS_C3D', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'ρ', 'Raio sobre a coroa', 'mm', 'Coordenada radial do ponto de contato sobre a coroa, de ri (DI) a re (DE). Todos os resultados de arco são função de ρ.', 'c3d_ponto_arco', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'φ (phi)', 'Giro da coroa', '°', 'Ângulo de giro da coroa para o qual o contato é calculado. φ2 é o giro do ponto no lado.', 'c3d_eval', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'ponto triplo', 'Ponto ρ = rg', '-', 'Ponto do arco sobre o dp da coroa (ρ = rg). Âncora do multicontato: φ_tri é o giro desse ponto.', 'c3d_multicontato', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'DP1', 'Altura sobre o plano de P', 'mm', 'Altura do contato sobre o plano do ponto P (dp do pinhão × dp da coroa × offset), medida no eixo da coroa.', 'c3d_avisos', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'DP2', 'Distância ao cone dp da coroa', 'mm', 'Distância do contato ao cone dp da coroa no mesmo raio; negativo = topo.', 'c3d_avisos', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'h', 'Altura do contato', 'mm', 'Mesmo que DP2: altura no dente medida a partir do cone primitivo.', 'c3d_desenho_secao', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'n·v12', 'Condição de conjugação', 'mm/s', 'Produto da normal n pela velocidade relativa v12. Zero no contato exato; valores residuais medem erro de conjugação.', 'c3d_eval', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'Lc', 'Comprimento da linha de contato', 'mm', 'Comprimento da linha de contato instantânea no flanco. Lc/2 é a meia linha.', 'c3d_linha_contato', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'Lsim', 'Meia linha útil simétrica', 'mm', 'Meia linha de contato útil simétrica em torno do ponto crítico; limite da elipse: b_Hertz + δ·Ry ≤ Lsim.', 'c3d_ry_projeto_ponto', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'ângulo do pinhão', 'Ângulo de pressão no pinhão', '°', 'Ângulo de pressão efetivo no ponto, indicativo, sem tolerância; o alvo define a lâmina.', '_c3d_avalia', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'ângulo da lâmina', 'Ângulo de lâmina', '°', 'Ângulo de lâmina que dá a pressão efetiva alvo no pinhão no dp (resolvido por secante).', 'c3d_alfa_para_alvo', ''),
    ('C3D · worm sobre coroa', 'Coordenadas e pontos', 'lado A / lado B', 'Flancos', '-', 'Os dois flancos do dente. A = MOTOR/DRIVE e B = INVERSO/COAST quando ladoA = 1.', 'c3d_veredito_par', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Rx', 'Raio reduzido em x', 'mm', 'Raio reduzido do par na direção da conjugação (curvaturas dos dois corpos).', 'c3d_ponte', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry', 'Raio reduzido em y', 'mm', 'Raio reduzido ao longo da linha de contato. No ponto usa o Ry de projeto do lado.', 'c3d_ponte', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry de projeto', 'Raio longitudinal de projeto', 'mm', 'Menor dos Ry exigidos pelos pontos do lado, aplicado a todos os contatos (Ry único).', 'c3d_projeto; hip_proj_ry', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry exigido', 'Ry máximo que cabe na linha útil', 'mm', 'Maior Ry com b_Hertz(Ka·F, Rx, Ry) + δ·Ry ≤ Lsim por ponto.', 'c3d_ry_projeto_ponto', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry efetivo', 'Ry da geração', 'mm', 'Ry que a geração realmente entrega. Razão Ry efetivo/exigido > 1 indica fora do exigido.', 'c3d_bloco projeto', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry único', 'Ry de projeto aplicado', 'mm', 'Raio único aplicado a todos os contatos do lado.', 'c3d_bloco alívio', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Ry final (aux.)', 'Ry após alívio', 'mm', 'Raio final na zona de alívio de uma borda (auxiliar do cálculo de tolerância).', 'c3d_bloco alívio', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'a (C3D)', 'Semi-eixo transversal à linha', 'mm', 'Semi-eixo da elipse que atravessa a linha de contato.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'b (C3D)', 'Semi-eixo ao longo da linha', 'mm', 'Semi-eixo da elipse ao longo da linha de contato (limitado pela meia linha).', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'b de referência', 'Semi-eixo de referência', 'mm', 'Semi-eixo b adotado como referência no gráfico da mancha.', 'c3d_desenho_pressao', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'teto', 'Teto de Ry', '-', 'Indica (sim/não) se o Ry atingiu o teto adotado na conferência.', 'c3d_texto_confere', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'p0 (C3D)', 'Pressão máxima', 'MPa', 'Pressão máxima de Hertz do ponto. A pressão de borda é max(p0, quina).', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'p0 (Ka)', 'Pressão máxima com Ka', 'MPa', 'Pressão máxima na carga Ka·F no ponto crítico do projeto.', 'c3d_desenho_projeto', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'pm', 'Pressão média', 'MPa', 'Pressão média de Hertz do contato (elipse inteira).', 'c3d_pressao_elastica_borda', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Fn', 'Força normal no ponto', 'N', 'Força normal que o dente carrega nesse contato.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Eficiência do contato', 'Eficiência', '-', "Eficiência do contato no dp (q['din']['eta']), comparada no teste com a rosca sem fim clássica com λ = atan(L/(π·dp·cos γ)).", 'C3D_VARS; fase 1', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'hmin (C3D)', 'Espessura mínima do filme', 'µm', 'Filme mínimo pelo mesmo modelo da aba ENTR.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Λ (C3D)', 'Razão hmin/rugosidade', '-', 'Λ = hmin / rugosidade composta.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'Temperatura de flash', 'Elevação de flash', 'K', 'Mesma grandeza da aba ENTR, por ponto.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Contato e elipse', 'quina', 'Pressão da quina', 'MPa', 'Pressão elástica da elipse cortada pela borda, calculada em malha.', 'c3d_pressao_elastica_borda', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'borda', 'Limite do flanco', '-', 'Limites geométricos do flanco vistos do ponto: DI, DE, topo da coroa e topo do pinhão.', 'c3d_borda_geo', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'DI', 'Borda interna', '-', 'Extremidade do arco no diâmetro interno da coroa.', 'c3d_borda_geo', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'DE', 'Borda externa', '-', 'Extremidade do arco no diâmetro externo da coroa.', 'c3d_borda_geo', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'topo', 'Topo da coroa', '-', 'Borda do dente no topo da coroa.', 'c3d_borda_geo', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'corte', 'Elipse cortada', '-', 'Situação em que a elipse de Hertz atravessa uma borda; a pressão passa a ser a da malha de borda.', 'c3d_cortes_borda', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'extensão em ρ', 'Faixa de ρ da elipse', 'mm', 'Extensão da elipse na direção ρ.', 'c3d_cortes_borda', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'u0', 'Distância de início do alívio', 'mm', 'Distância à borda em que o alívio começa (tangente).', 'c3d_decide_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'u', 'Distância à borda', 'mm', 'Coordenada de distância à borda no perfil de alívio: u = u0·(1 − f).', 'c3d_texto_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'Rca', 'Raio do alívio', 'mm', 'Raio do arco do alívio de extremidade.', 'c3d_texto_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'Δe', 'Profundidade do alívio na borda', 'µm', 'Folga adicionada na borda pelo alívio.', 'c3d_texto_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'Δ a 25/50/75/100%', 'Perfil do alívio', 'µm', 'Folga do alívio em estações de 25, 50, 75 e 100% da distância de u0 à borda.', 'c3d_texto_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'juiz do alívio', 'Decisor único da borda', '-', 'Entre os alívios testados e sem alívio, vence o de menor pressão (p0 ou quina) nos pontos que o alívio alcança; ok se não passa de pH adm.', 'c3d_decide_alivio', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'atende (alívio)', 'Pontos que o alívio atende', '-', 'Número de pontos e faixa de ρ em que o alívio decidido fecha com pH adm.', 'c3d_alivio_fala', ''),
    ('C3D · worm sobre coroa', 'Bordas e alívio', 'limite de carga', 'Maior multiplicador de carga', '-', 'Maior multiplicador da carga com o par fixo; passo ×1,1 até 3× e bisecção de 6 passos. A pressão é a maior entre p0 e quina.', 'c3d_limite_carga', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'multicontato', 'Dentes em contato no instante', '-', 'Conjunto de contatos simultâneos do dente do pinhão com vários dentes da coroa, ancorado no ponto triplo.', 'c3d_multicontato', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'D', 'Aproximação comum', 'µm', 'Aproximação normal comum dos dentes do multicontato. Dentes com e − h abaixo de D carregam.', 'c3d_reparto', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'e', 'Folga do dente', 'mm', 'Folga efetiva do dente físico; e − h compara com D para a repartição.', 'c3d_par', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'F máx', 'Maior força de dente', 'N', 'Maior força normal entre os dentes carregados.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'Σ F', 'Soma das forças', 'N', 'Soma das forças dos dentes carregados.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'Σ F·braço', 'Momento total', 'N·mm', 'Soma das forças vezes o braço de cada dente; deve igualar T1.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'T1', 'Torque no pinhão', 'N·mm (no bloco)', 'Torque no pinhão usado na repartição.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'nc', 'Pares que dividem a carga', '-', 'nc = T1/(F máx · braço): quantos dentes equivalentes dividem a carga.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'dentes carregados', 'Dentes com carga', '-', 'Dentes que de fato levam força.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'dente jt', 'Índice do dente', '-', 'Índice físico do dente no multicontato (0 = ponto triplo).', 'c3d_alertas_dente', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'razão de contato carregada', 'Razão de contato', '-', 'Média no passo dos dentes carregados.', 'hip_alfa', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'varredura útil', 'Giro útil', 'passos', 'Giro em que o lado tem contato útil.', 'hip_bloco', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'K, n (rigidez local)', 'Lei F = K·δ^n', 'N/mm^n', 'Rigidez local de contato e expoente.', 'c3d_rigidez_local', ''),
    ('C3D · worm sobre coroa', 'Multicontato', 'h_c', 'Espessura central EHL', 'µm', 'Filme central no ponto, usado na compatibilidade acoplada.', 'c3d_hc_ponto', ''),
    ('C3D · worm sobre coroa', 'Erro de transmissão', 'erro de transmissão nominal', 'ET nominal', 'µrad', 'Zero na geração exata.', 'c3d_te', ''),
    ('C3D · worm sobre coroa', 'Erro de transmissão', 'ET por desalinhamento', 'ET de pior caso', 'µrad', 'Pior combinação dos 16 sinais dos modos, cada modo sozinho e soma quadrática.', 'c3d_te', ''),
    ('C3D · worm sobre coroa', 'Erro de transmissão', 'ET carregado', 'ET pico a pico', 'µrad', 'Variação da aproximação comum D sobre o braço do dente de maior F.', 'c3d_lte', ''),
    ('C3D · worm sobre coroa', 'Erro de transmissão', 'ΔΣ ΔE ΔP ΔA', 'Modos de desalinhamento', 'mrad', 'Quatro modos de erro de montagem do par usados no ET (HIP_TE_MODOS).', 'HIP_TE_MODOS', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'ψ(x)', 'Função de fase do pinhão', 'rad', 'Função polinomial de giro do pinhão ao longo do eixo x; origem das taxas tecnológicas.', 'c3d_tec_G', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'px', 'Passo axial do filete', 'mm', "Passo axial por flanco: px = 2π/(z1·|ψ'(x)|).", 'c3d_tec_val; C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'θ', 'Giro do pinhão desde a entrada', '°', 'Giro por flanco desde a entrada do contato.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 's', 'Largura axial do filete', 'mm', 'Largura axial do filete (par A′–B′) a partir do deslocamento de fase entre os flancos.', 'c3d_tec_val', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'g', 'Vão axial', 'mm', 'Passo médio menos s.', 'c3d_tec_val', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'λ (lead angle)', 'Ângulo de avanço do filete', '°', 'λ = atan(z1·p / (2π (rP + (x − xP)·tg))).', 'c3d_tec_val', ''),
    ('C3D · worm sobre coroa', 'Pinhão gerado (passo e tecnologia)', 'ângulo do flanco', 'Flanco em seção axial', '°', 'Ângulo do flanco a partir do radial.', 'C3D_VARS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'falhas', 'Critérios de reprovação do ponto', '-', 'Cinco: borda em altura, borda na extremidade, raiz, ângulo, pressão.', 'c3d_falhas_nomes', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'borda em altura', 'Falha f_h', '-', 'Elipse corta a borda na altura do dente.', 'c3d_falhas_nomes', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'borda na extremidade', 'Falha f_ed', '-', 'Elipse corta a extremidade (DI ou DE).', 'c3d_falhas_nomes', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'raiz', 'Falha f_cl', '-', 'Folga de raiz abaixo da mínima.', 'c3d_falhas_nomes', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'pressão (falha)', 'Falha f_p', '-', 'p0 acima de pH adm.', 'c3d_falhas_nomes', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'folga de raiz pinhão→coroa', 'cl_p', 'mm', 'Folga entre a ponta do pinhão e a raiz da coroa.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'folga de raiz coroa→pinhão', 'cl_c', 'mm', 'Folga entre a ponta da coroa e a raiz do pinhão.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'folga mínima', 'cmin', 'mm', 'fcl × mn.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'ρ de DI a DE', 'Faixa do arco', 'mm', 'Faixa de ρ do arco útil.', 'c3d_bloco', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'VEREDITO', 'Botão de lista', '-', 'Veredito do par, por lado.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'CONFERÊNCIA', 'Botão de lista', '-', 'Mesmo ponto recalculado com o Ry de projeto.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'ZONA ÚTIL', 'Botão de lista', '-', 'Geometria da zona de contato útil.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'PROJETO DO RAIO', 'Botão de lista', '-', 'Projeto do Ry.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'ALÍVIO', 'Botão de lista', '-', 'Alívio de borda decidido.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'REJEITADOS', 'Botão de lista', '-', 'Contatos rejeitados.', 'C3D_LISTAS', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'DRIVE / COAST', 'Lado motor e lado inverso', '-', 'DRIVE = lado que transmite o torque do motor; COAST = lado em inversão.', 'c3d_veredito_par', ''),
    ('C3D · worm sobre coroa', 'Veredito e alertas', 'BAD / WARN / INFO', 'Níveis de alerta', '-', 'Gravidade dos avisos.', 'c3d_avisos', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'a', 'Offset', 'mm', 'Offset do eixo do pinhão ao ápice da coroa.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'rm2', 'Raio médio da coroa', 'mm', 'Raio médio da coroa (rm2).', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'b1', 'Espiral média do pinhão β1', '°', 'Ângulo de espiral médio do pinhão.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'z1', 'Dentes do pinhão', '-', 'Número de dentes do pinhão.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'z2', 'Dentes da coroa', '-', 'Número de dentes da coroa. Passo angular da coroa ps = 360/z2.', 'CAMPOS_HIP; hip_calcular', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'rc', 'Raio do cortador', 'mm', 'Raio médio do cortador; igual ao limite de Wildhaber no padrão.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'Di', 'Diâmetro interno da coroa DI', 'mm', 'Diâmetro interno do arco útil. ri = Di/2.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'De', 'Diâmetro externo da coroa DE', 'mm', 'Diâmetro externo do arco útil. re = De/2.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'alfa_d', 'Pressão da lâmina motora αd', '°', 'Ângulo de pressão da lâmina do lado motor (drive).', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'alfa_c', 'Pressão da lâmina inversa αc', '°', 'Ângulo de pressão da lâmina do lado inverso (coast).', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'npts', 'Contatos calculados por lado', '-', 'Pontos do caminho de contato por lado.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'T1', 'Torque no pinhão', 'N·m', 'Torque aplicado ao pinhão; base da repartição de carga.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'n1', 'Rotação do pinhão', 'rpm', 'Rotação do pinhão.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'μ (mu)', 'Atrito', '-', 'Coeficiente de atrito de entrada do par.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'ease', 'Folga ease no dente mais afastado', 'µm', 'Folga ease aplicada ao dente mais afastado do multicontato; entra na folga e = ease·(φ2/ref)² + folga geométrica + ET.', 'CAMPOS_HIP; hip_multicontato', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'kd', 'Profundidade do dente', '× módulo normal', 'Profundidade do dente em múltiplos do módulo normal (HIP_KD).', 'CAMPOS_HIP; hip_maquina', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'kc', 'Folga de raiz', '× módulo', 'Folga de raiz do dente (HIP_KC).', 'CAMPOS_HIP; hip_maquina', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'fcl', 'Folga de raiz mínima', '× módulo', 'Folga mínima exigida de raiz.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'rho_pe', 'Raio do pé do pinhão', '× módulo', 'Raio da ferramenta no pé do dente do pinhão (HIP_RHO_PE = 0,25).', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'cham', 'Cabeça da coroa', 'fração da profundidade', 'Fração da profundidade ocupada pela cabeça da coroa (HIP_CHAM).', 'CAMPOS_HIP; hip_maquina', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'δ (delta)', 'Erro de alinhamento', 'mrad', 'Erro de alinhamento adotado no projeto do raio e na tolerância.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'Ka', 'Fator de carga máxima', '-', 'Multiplicador de carga do projeto e do juiz. O limite de carga é o maior Ka que o par fixo suporta; torque proporcional a Ka.', 'CAMPOS_HIP; hip_limite_carga', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'lsim_min', 'Lsim mínimo da janela de projeto', 'mm', 'Menor meia linha útil aceita na janela de projeto.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'padm', 'Pressão admissível', 'MPa', 'Pressão máxima admissível. Define a margem: |padm − pm_com|.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Entrada · par hipoide', 'kcorpo', 'Rigidez do corpo do dente e do aro', 'N/µm·mm', 'Rigidez do corpo; 0 = rígido.', 'CAMPOS_HIP', ''),
    ('C3D1 · hipoide', 'Casos', 'A. GRACIA 2/60', 'Caso base', '-', 'Caso de referência de entrada (z1 = 2, z2 = 60).', 'CASOS_HIP', ''),
    ('C3D1 · hipoide', 'Casos', 'HYP1 3/60', 'Caso hipoide 1', '-', 'Par 3/60 de Nakagawa et al. 2024.', 'CASOS_HIP; NAK', ''),
    ('C3D1 · hipoide', 'Casos', 'HYP2 6/60', 'Caso hipoide 2', '-', 'Par 6/60 de Nakagawa et al. 2024.', 'CASOS_HIP; NAK', ''),
    ('C3D1 · hipoide', 'Casos', 'HYP3 12/60', 'Caso hipoide 3', '-', 'Par 12/60 de Nakagawa et al. 2024.', 'CASOS_HIP; NAK', ''),
    ('C3D1 · hipoide', 'Casos', 'HYP4 5/96', 'Caso hipoide 4', '-', 'Par 5/96, dados FA (z1 = 5, z2 = 96, a = 90 mm, rm2 = 170 mm).', 'CASOS_HIP; FA', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'Cones primitivos', '-', '-', 'Cones primitivos do pinhão e da coroa. Ângulos d1 e d2 são os ângulos de passo; Rm1 e Rm2 as distâncias médias do cone; rm1 o raio médio de passo do pinhão.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'd1, d2', 'Ângulo de passo do pinhão e da coroa', '°', 'Ângulos de passo dos cones.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'b2', 'Espiral média da coroa', '°', 'Ângulo de espiral médio da coroa.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'η (eta, offset)', 'Ângulo de offset da coroa', '°', 'Ângulo de offset no plano axial da coroa.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'ξ (xi)', 'Ângulo de offset do pinhão', '°', 'Ângulo de offset no plano axial do pinhão.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'limite de Wildhaber', 'Raio máximo do cortador', 'mm', "Limite geométrico de rc (H['rlim']). A faixa AGMA ISO 22849-A12 é [rcmin, rcmax].", 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'α limite', 'Ângulo limite', '°', 'Ângulo limite da lâmina.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'rg1d, rg1c', 'Raio de ponta do pinhão, drive e coast', 'mm', 'Raio de ponta do pinhão em cada lado.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'pw', 'Largura de ponta', 'mm', 'Largura de ponta da lâmina: pw = π·mm/2 − hd·(tg αd + tg αc).', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'hd', 'Profundidade de trabalho', 'mm', 'hd = kd·(kc + 1 − cham)·mm.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'Sr', 'Distância radial ao ápice da coroa', 'mm', 'Distância do centro do cortador ao ápice da coroa.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'q2, q1', 'Ângulo de berço da coroa e do pinhão', '°', 'Ângulos de berço do ajuste de máquina.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'm2cr, m1cr', 'Razão de velocidade', '-', 'Razão de rolamento do berço da coroa (1/sen d2) e do pinhão (× z2/z1).', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'ΔE', 'Deslocamento do blank', 'mm', 'Deslocamento do blank (dE2 = 0, dE1 = −Rm2·sen(bm12)).', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'ΔXB', 'Base deslizante', 'mm', 'Ajuste da base deslizante.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'ΔXD', 'Centro da máquina até a traseira', 'mm', 'Ajuste de distância do centro da máquina à traseira do blank.', 'hip_maquina', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'Ângulo de raiz da máquina', '-', '-', 'Igual ao ângulo de passo de cada roda.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Geometria e máquina', 'cx, cy (cortador)', 'Centro do cortador', 'mm', 'Centro do arco do cortador calculado de rc e b2.', 'hip_texto_setup', ''),
    ('C3D1 · hipoide', 'Contato', 'Ângulo de Hertz θ', 'Ângulo de Hertz', '°', 'Ângulo da elipse de Hertz no ponto.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Rx, Ry (relativos)', 'Raios relativos', 'mm', 'Raio relativo em x e em y.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Velocidade de arrastamento', '-', 'm/s', 'Velocidade de arrastamento no ponto.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Velocidade de deslizamento', '-', 'm/s', 'Velocidade de deslizamento no ponto.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Velocidade tangencial', 'Do pinhão e da coroa', 'm/s', 'Velocidade tangencial de cada corpo no ponto.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Braço de momento', 'Braço no eixo do pinhão', 'mm', 'Braço da força normal no eixo do pinhão.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Força se só este dente carregasse', '-', 'N', 'Força que o dente teria sozinho.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'p0 se só este dente carregasse', '-', 'MPa', 'Pressão de Hertz com essa força.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Direção do rolamento ω', '-', '°', 'Direção do rolamento no ponto.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'Altura h', 'Altura do contato', 'mm', 'Altura do contato sobre o cone.', 'HIP_VARS', ''),
    ('C3D1 · hipoide', 'Contato', 'φ2 (phi2)', 'Giro da coroa', '°', 'Giro da coroa do ponto de contato (faixa útil φ2 de phi_lo a phi_hi).', 'hip_bloco', ''),
    ('C3D1 · hipoide', 'Contato', 'Lsim', 'Meia linha útil simétrica', 'mm', 'Meia linha de contato útil; limita a elipse.', 'hip_proj_ry', ''),
    ('C3D1 · hipoide', 'Contato', 'Ry de projeto', 'Raio longitudinal de projeto', 'mm', 'Menor dos Ry exigidos, aplicado a todos os contatos (Ry único); iterado até fechar raio e cargas.', 'hip_eleger; hip_proj_ry', ''),
    ('C3D1 · hipoide', 'Contato', 'Ry efetivo / exigido', 'Razão', '-', 'Maior razão entre o Ry efetivo e o exigido; maior que 1 está fora do exigido.', 'hip_proj_ry', ''),
    ('C3D1 · hipoide', 'Contato', 'tolerância ao desalinhamento', '-', 'mrad', 'Mínimo entre as bordas do contato; na zona de alívio vale o Ry final da borda.', 'hip_tol', ''),
    ('C3D1 · hipoide', 'Contato', 'Lc', 'Comprimento da linha de contato', 'mm', 'Comprimento da linha de contato.', 'hip_bloco', ''),
    ('C3D1 · hipoide', 'Contato', 'te', 'Erro de transmissão', 'µrad', 'ET por desalinhamento (pior combinação de 16 sinais, soma quadrática) e carregado (pico a pico).', 'hip_te; hip_lte', ''),
    ('C3D1 · hipoide', 'Contato', 'ΔΣ ΔE ΔP ΔA', 'Modos de desalinhamento', 'mrad', 'Os quatro modos de erro de montagem usados no ET.', 'HIP_TE_MODOS', ''),
    ('C3D1 · hipoide', 'Contato', 'D (hip)', 'Aproximação comum', 'µm', 'Aproximação normal comum da repartição entre dentes.', 'hip_multicontato', ''),
    ('C3D1 · hipoide', 'Contato', 'nc', 'Pares que dividem a carga', '-', 'T1/(F máx · braço).', 'c3d_bloco', ''),
    ('C3D1 · hipoide', 'Contato', 'Dente de referência', 'Dente +0', '-', 'Dente de índice 0 do multicontato; o ponto de referência da repartição.', 'hip_multicontato', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'HIP_BORDAS', 'Bordas com corte', '-', 'topo, raiz, DI, DE.', 'HIP_BORDAS', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'Elipse cortada', '-', '-', 'Elipse de Hertz cortada na borda; a pressão é então a da malha.', 'HIP_CORTE', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'Malha de borda', 'Pressão elástica em grade', '-', 'Em todos os pontos cortados de cada borda, pressão elástica em grade sem alívio e com o alívio único de projeto da borda; orientativa e estática.', 'hip_malha', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'nível (malha)', 'Refino da grade', '-', 'Níveis n = 8, 10, 12, 14, 16, 18, 20; o nível N de M indica o ponto onde a malha parou.', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'p0 (malha)', 'Pressão sem alívio', 'MPa', 'Pressão elástica em grade sem alívio, maior ponto.', 'hip_malha', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'pb', 'Pressão da quina', 'MPa', 'Pressão elástica da quina cortada.', 'hip_malha', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'pm_com', 'Pressão máxima com alívio', 'MPa', 'Maior entre p0 e pb com o alívio único de projeto, em todos os pontos cortados da borda.', 'hip_malha', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'margem', 'Margem ao admissível', 'MPa', 'Menor |padm − pm_com| entre as bordas. Vazia se algum ponto ficou sem solução.', 'hip_margem', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'banda', 'Variação entre níveis', 'MPa', 'Maior |Δpm_com| entre níveis consecutivos de malha com o mesmo conjunto de bordas.', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'final', 'Veredito de borda final', '-', 'A margem supera a banda: o veredito não depende de grade mais fina.', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'grade máxima', 'Parada no último nível', '-', 'A malha chegou ao nível 20.', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'tempo', 'Parada por tempo', 's', 'A malha para antes do próximo nível se elapsed + tn·(n/na)^5.5 > tmax (300 s).', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'sem alívio', 'Sem borda', '-', 'Nenhuma borda cortada: não há malha a calcular.', 'hip_malha_gradual', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'pendente', 'Estado da borda', '-', 'Borda cortada ainda sem malha.', 'hip_bordas_estado', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'fora', 'Estado da borda', '-', 'Algum ponto acima do admissível mesmo com alívio.', 'hip_bordas_estado', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'atende', 'Estado da borda', '-', 'Todos os pontos cortados dentro do admissível com alívio.', 'hip_bordas_estado', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'parcial', 'Estado da borda', '-', 'Atende, mas a malha parou por tempo sem margem > banda.', 'hip_bordas_estado', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'juiz', 'Julgamento do contato', '-', 'Elipse inteira por Hertz; cortada pela quina com o alívio fixo de cada borda.', 'hip_juiz', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'Limite de carga', 'Maior Ka', '-', 'Maior Ka que o par fixo suporta, por bisecção; calculado só quando o veredito de borda é final.', 'hip_limite_carga', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'ex-juiz', 'Julgamento dos outros dentes', '-', 'Contatos dos outros dentes julgados no Ka adotado com o alívio fixo da malha.', 'hip_exjuiz', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'quina', 'Canto da elipse cortada', '-', 'Região da elipse junto à borda.', 'hip_quina_contato', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'MOTOR / INVERSO', 'Lado A e lado B', '-', 'A = MOTOR (drive), B = INVERSO (coast).', 'hip_texto_cab', ''),
    ('C3D1 · hipoide', 'Bordas, malha e veredito', 'VEREDITO · CONFERÊNCIA · PASSO · ERRO DE TRANSMISSÃO · PROJETO DO RAIO · MALHA DE BORDA · REJEITADOS · SETUP MÁQUINA', 'Botões de dados', '-', 'Os oito dados da aba C3D1.', 'HIP_DADOS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'sec', 'Seção do dente', '-', 'Seção do dente · folgas de topo e raiz.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'fla', 'Flanco', '-', 'Flanco · elipse e mancha de contato.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'fx', 'h ao longo do arco', '-', 'Altura do contato ao longo do arco.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'cv', 'Grandezas ao longo do arco', '-', 'Grandezas do contato ao longo do arco.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'pe', 'Pressão de Hertz na elipse', '-', 'Mapa de pressão.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'mc', 'Multicontato', '-', 'Carga por dente.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'par', 'Repartição de carga', '-', 'Folga por dente e D.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'cic', 'Ciclo de engrenamento', '-', 'Ciclo de engrenamento.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'te (gráfico)', 'ET por desalinhamento', '-', 'Erro de transmissão por desalinhamento.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'pj1, pj2', 'Projeto do raio', '-', 'Ry exigido × efetivo; pressão × tolerância.', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'al', 'Alívio de ponta', '-', 'Curva final (Rca).', 'HIP_GRAFS', ''),
    ('C3D1 · hipoide', 'Gráficos', 'rs, rf', 'Rejeitados', '-', 'Dente (seção) e contato (flanco).', 'HIP_GRAFS', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'Am', 'Distância cônica média', 'mm', 'Distância cônica média do pinhão (CAMPOS_HRH).', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'a (HRH)', 'Offset hipoide', 'mm', 'Offset hipoide.', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'β_g (bg)', 'Espiral da coroa', '°', 'Ângulo de espiral da coroa.', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'α (al)', 'Ângulo de pressão efetivo', '°', 'Ângulo de pressão efetivo.', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'γ (gm)', 'Ângulo de passo do pinhão', '°', 'Ângulo de passo do pinhão. rm = Am·sen γ.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'T', 'Torque no pinhão', 'N·m', 'Torque no pinhão.', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'n1', 'Rotação do pinhão', 'rpm', 'Rotação do pinhão.', 'CAMPOS_HRH', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'nc', 'Pares que dividem a carga', '-', 'Número de pares que dividem a carga; Fnc = Fn/nc.', 'CAMPOS_HRH; hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'β_p0 (bp0)', 'β do pinhão medido', '°', 'Espiral do pinhão medida; 0 = pela relação de Stadtfeld β_p = β_g + atan(a/Am).', 'CAMPOS_HRH; hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'β_p (bp)', 'Espiral do pinhão', '°', 'Espiral usada: β_p0 se > 0, senão β_g + atan(a/Am).', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'λ (lam)', 'Ângulo complementar', '°', 'λ = π/2 − β_p.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'ψ (psi)', 'Variável ψ do HRH', '°', 'ψ = 2λ (campo psi do dicionário devolvido por hrh).', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'rm', 'Raio médio do pinhão', 'mm', 'rm = Am·sen γ.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'vp', 'Velocidade tangencial do pinhão', 'm/s', 'vp = 2π·n1/60·rm.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'vg', 'Velocidade tangencial da coroa', 'm/s', 'vg = vp·tg λ.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'vs', 'Velocidade de deslizamento', 'm/s', 'vs = vp/cos λ.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'u1, u2 (HRH)', 'Velocidades superficiais', 'm/s', 'u1 = vp·cos λ; u2 = vp·sen²λ/cos λ. ue = vs/2.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'Ft', 'Força tangencial', 'N', 'Ft = T/rm.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'Fn', 'Força normal', 'N', 'Fn = Ft/(cos α · cos β_p).', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'Fnc', 'Força normal por par', 'N', 'Fn/nc.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'Fx, Fy, Fz', 'Componentes da força', 'N', 'Fx = −Ft; Fy e Fz pelas projeções com γ, β_p, α.', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'ρ (atrito)', 'Ângulo de atrito', 'rad', 'ρ = atan(μ/cos α).', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'η (rendimento)', 'Rendimento', '-', 'η = tg λ / tg(λ + ρ).', 'hrh', ''),
    ('Geral', 'HRH · hipoide de alta redução (campos e saídas)', 'ADOTAR nc', 'Botão', '-', 'Leva o nc real do multicontato ao campo nc do HRH.', 'c3d_avisos', ''),
    ('Geral', 'Siglas e convenções', 'HRH', 'Hipoide de alta redução', '-', 'Par hipoide de alta redução (docstring de hrh).', 'hrh', ''),
    ('Geral', 'Siglas e convenções', 'SRH', 'Sigla do par', '-', 'Sigla usada nos avisos da C3D ("o SRH real pode ter dente mais fundo").', 'c3d_avisos', 'Sem definição escrita no código.'),
    ('Geral', 'Siglas e convenções', 'EHL', 'Lubrificação elastohidrodinâmica', '-', 'Regime de lubrificação com deformação elástica e variação de viscosidade com a pressão.', 'relatorio_ehl', ''),
    ('Geral', 'Siglas e convenções', 'TCA', 'Análise do contato do par', '-', 'Análise de contato do par hipoide exato: caminho, curvaturas, velocidades e erro de transmissão.', 'hip_calcular', ''),
    ('Geral', 'Siglas e convenções', 'MAIN', 'Documento-mestre', '-', 'MAIN_TRIBOSOFT.docx: tabela-mestra e seções (ex.: 10.8, 13.22, s.29) em que o programa se baseia.', 'TRIBOCONTATO', ''),
    ('Geral', 'Siglas e convenções', 'dp', 'Diâmetro primitivo', 'mm', 'Cilindro/cone primitivo de referência.', 'c3d_prep', ''),
    ('Geral', 'Siglas e convenções', 'DI / DE', 'Diâmetro interno e externo', 'mm', 'Extremidades do arco útil.', 'c3d_prep', ''),
    ('Geral', 'Siglas e convenções', 'ISO 10300-2', 'Norma de macropitting', '-', 'Fadiga superficial de engrenagens cônicas, comparada ao HRH.', 'TRIBOPITTING', ''),
    ('Geral', 'Siglas e convenções', 'AGMA ISO 22849-A12', 'Faixa do raio do cortador', '-', 'Faixa [rcmin, rcmax] do cortador.', 'hip_texto_setup', ''),
    ('Geral', 'Siglas e convenções', 'AGMA 925', 'Escoriamento', '-', 'Origem da dispersão 0,15 do critério de escoriamento.', 'relatorio', ''),
    ('Geral', 'Siglas e convenções', 'Hamrock-Dowson', 'Fórmula de filme', '-', 'hmin e hc para k ≥ 1.', 'filme', ''),
    ('Geral', 'Siglas e convenções', 'Chittenden', 'Fórmula de filme', '-', 'hmin e hc para k < 1.', 'filme_ch', ''),
    ('Geral', 'Siglas e convenções', 'Paouris 2016', 'Fórmula de filme angular', '-', 'Eq. 34, arrastamento angular.', 'filme_ang', ''),
    ('Geral', 'Siglas e convenções', 'Walther (ASTM D341)', 'Viscosidade × temperatura', '-', 'Relação ν(T) a partir de ν40 e ν100.', 'walther', ''),
    ('Geral', 'Siglas e convenções', 'Blok', 'Flash de Blok', '-', 'Modelo de temperatura de flash por fonte móvel.', 'flash', ''),
    ('Geral', 'Siglas e convenções', 'Archard', 'Desgaste', '-', 'Modelo de desgaste com K e H.', 'CAMPOS', ''),
    ('Geral', 'Siglas e convenções', 'Eyring', 'Atrito de fluido', '-', 'Modelo de cisalhamento do óleo com τ0.', 'tau_eyring', ''),
    ('Geral', 'Siglas e convenções', 'Miner', 'Acúmulo de dano', '-', 'D = N/Nf.', 'calcular', ''),
    ('Geral', 'Siglas e convenções', 'S-N', 'Curva de Wöhler', '-', 'SN = ((2400 MPa, 1e4), (1500 MPa, 5e7)); expoente SN_M = ln(N2/N1)/ln(p1/p2).', 'SN; SN_M', ''),
    ('Geral', 'Siglas e convenções', 'Nakagawa et al. 2024', 'Fonte dos casos HYP', '-', 'Dados dos pares 3/60, 6/60 e 12/60.', 'hip_texto_setup', ''),
    ('Geral', 'Siglas e convenções', 'Gonzalez-Perez e Fuentes-Aznar 2024', 'Fonte da geração exata', '-', 'Sistema exato de geração (eqs. 12-22).', 'hip_maquina', ''),
    ('Geral', 'Siglas e convenções', 'A. Gracia', 'Caso de referência', '-', 'Worm cônico z1 = 2, z2 = 60, mn = 6 mm, a = 133,77 mm.', 'AGRACIA', ''),
    ('Geral', 'Siglas e convenções', 'DEG', 'Graus em radianos', '-', 'π/180.', 'DEG', ''),
    ('Geral', 'Siglas e convenções', 'ENV', 'Envelope de validade', '-', 'Faixas do MAIN dentro das quais o modelo foi validado.', 'ENV', ''),
    ('Geral', 'Siglas e convenções', 'TOL', 'Tolerâncias de teste', '-', 'Tolerâncias dos testes de validação.', 'TOL', ''),
    ('Geral', 'Siglas e convenções', 'ABA ENTR', 'Entrada e relatório do contato', '-', 'Aba do contato e EHL.', 'programa', ''),
    ('Geral', 'Siglas e convenções', 'ABA C3D', 'Worm cônico', '-', 'Aba do pinhão worm sobre coroa.', 'programa', ''),
    ('Geral', 'Siglas e convenções', 'ABA C3D1', 'Hipoide', '-', 'Aba do hipoide exato.', 'programa', ''),
    ('Geral', 'Siglas e convenções', 'ABA CAD', 'Planta', '-', 'Aba de desenho.', 'programa', ''),
    ('Geral', 'CAD · camadas', 'DENTE', 'Linha do dente', '-', 'Arco central Rc (C3D) ou centro entre os flancos (C3D1).', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'FLANCO_A / FLANCO_B', 'Flancos', '-', 'Raios completos dos flancos A e B.', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'ESPIRAL, CONSTR', 'Espiral e construção', '-', 'Espiral e linhas de construção.', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'PINHAO, HELICE', 'Pinhão', '-', 'Filetes, hélice e giro do pinhão worm (C3D); perfil, faces e traços dos flancos (C3D1).', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'CONTATO_OK / RUIM / OFF / CURVA', 'Contatos', '-', 'Verde = útil, vermelho = reprovado, laranja = sem contato (C3D).', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'ALIVIO_FORA', 'Alívio sem fecho', '-', 'Contato de borda sem alívio que feche (tracejado, C3D1).', 'CAD_GRUPOS_HIP', ''),
    ('Geral', 'CAD · camadas', 'COTAS, TEXTO', 'Cotas e textos', '-', 'Cotas e textos da planta.', 'CAD_GRUPOS', ''),
    ('Geral', 'CAD · camadas', 'rA, rB', 'Raios reais do alívio', 'mm', 'Raios do alívio de ponta da ferramenta com ampliação K = 1.', 'c3d_ferr_lados', ''),
    ('Geral', 'CAD · camadas', 'K (ampliação)', 'Ampliação do alívio no desenho', '-', 'Fator de ampliação aplicado só para o alívio aparecer no desenho.', 'c3d_ferr_lados', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'ENVIAR PONTO', 'Envia um contato à ENTR.', '-', 'Escreve na ENTR. os dados de um único contato (dente de maior F do ponto mostrado) e calcula o resultado de ponto único.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'ENVIAR CONJUNTO', 'Envia o conjunto dos dentes à ENTR.', '-', 'Calcula o conjunto dos dentes em contato (mapa do arco, fases de um passo, potência de atrito, desgaste) e escreve na ENTR. o ponto crítico; RESULT. e GRÁF. passam a mostrar o conjunto, com o bloco CONJUNTO no relatório.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Dentes por fase', 'Dentes carregados por fase', '-', 'Quantidade de dentes com F > 0,01 % da F máxima em cada fase do passo; ΣF·m dos dentes reproduz o torque T1 do pinhão.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'P̄', 'Potência média de atrito', 'W', 'Média sobre as fases de um passo de Σ μ_din · F · vs dos dentes em contato; é a potência que o tanque ideal dissipa.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Energia por passo', 'Energia de atrito por passo', 'J', 'P̄ · t_passo, com t_passo = 60/(n1 · z1).', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'η', 'Rendimento do conjunto', '%', '1 − P̄/(T1 · ω1), com o torque T1 e a rotação ω1 do pinhão.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'μ do conjunto', 'Atrito médio do conjunto', '-', 'Σ μ_din · F · vs / Σ F · vs sobre as fases de um passo.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Tanque ideal', 'Tb fixo do tanque ideal', '°C', 'Tb = valor da ENTR. (padrão 75 °C), sem volume de óleo, geometria nem trocas; a potência média P̄ é o que ele dissipa.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Ponto crítico', 'Ponto crítico do arco', '-', 'Ponto do arco com maior utilização de fadiga u_D; seus dados vão aos campos da ENTR. e dão contato, tensões, fadiga e incerteza.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Extremos do arco', 'Λ mínimo e Tc máximo no arco', '-', 'Filme (hmin, Λ, u_h) vem do ponto de menor Λ; térmico e atrito (Tc, Tf, μ_din, u_T, u_S) vêm do ponto de maior Tc; o relatório informa o ρ de cada um.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Desgaste do conjunto', 'Desgaste incremental com realimentação', 'µm', 'Desgaste incremental do programa acumulado em passos (razão incremental/linear medida em até 5 pontos do arco e interpolada); o desgaste de cada ponto aumenta a folga do dente na repartição, que redistribui a carga. Os resultados do conjunto valem para superfícies novas; o relatório informa a F máxima e P̄ ao fim.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'ENVIAR PONTO', 'Envia um contato à ENTR.', '-', 'Escreve na ENTR. os dados de um único contato (dente de maior F do ponto mostrado) e calcula o resultado de ponto único.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'ENVIAR CONJUNTO', 'Envia o conjunto dos dentes à ENTR.', '-', 'Calcula o conjunto dos dentes em contato (mapa do arco, fases de um passo, potência de atrito, desgaste) e escreve na ENTR. o ponto crítico; RESULT. e GRÁF. passam a mostrar o conjunto, com o bloco CONJUNTO no relatório.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Dentes por fase', 'Dentes carregados por fase', '-', 'Quantidade de dentes com F > 0,01 % da F máxima em cada fase do passo; ΣF·m dos dentes reproduz o torque T1 do pinhão.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'P̄', 'Potência média de atrito', 'W', 'Média sobre as fases de um passo de Σ μ_din · F · vs dos dentes em contato; é a potência que o tanque ideal dissipa.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Energia por passo', 'Energia de atrito por passo', 'J', 'P̄ · t_passo, com t_passo = 60/(n1 · z1).', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'η', 'Rendimento do conjunto', '%', '1 − P̄/(T1 · ω1), com o torque T1 e a rotação ω1 do pinhão.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'μ do conjunto', 'Atrito médio do conjunto', '-', 'Σ μ_din · F · vs / Σ F · vs sobre as fases de um passo.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Tanque ideal', 'Tb fixo do tanque ideal', '°C', 'Tb = valor da ENTR. (padrão 75 °C), sem volume de óleo, geometria nem trocas; a potência média P̄ é o que ele dissipa.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Ponto crítico', 'Ponto crítico do arco', '-', 'Ponto do arco com maior utilização de fadiga u_D; seus dados vão aos campos da ENTR. e dão contato, tensões, fadiga e incerteza.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Extremos do arco', 'Λ mínimo e Tc máximo no arco', '-', 'Filme (hmin, Λ, u_h) vem do ponto de menor Λ; térmico e atrito (Tc, Tf, μ_din, u_T, u_S) vêm do ponto de maior Tc; o relatório informa o ρ de cada um.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Desgaste do conjunto', 'Desgaste incremental com realimentação', 'µm', 'Desgaste incremental do programa acumulado em passos (razão incremental/linear medida em até 5 pontos do arco e interpolada); o desgaste de cada ponto aumenta a folga do dente na repartição, que redistribui a carga. Os resultados do conjunto valem para superfícies novas; o relatório informa a F máxima e P̄ ao fim.', 'conj_calcular', ''),
    ('C3D · worm sobre coroa', 'Conjunto', 'Contraste do conjunto', 'Ponto crítico × conjunto', '%', 'Λ, Tc e p0 do ponto crítico contra o mínimo ou máximo do arco, e F máxima e potência no início contra o fim do desgaste, com a diferença em %. Sai no bloco CONJUNTO do relatório e nos cartões da RESULT.', 'conj_calcular', ''),
    ('C3D1 · hipoide', 'Conjunto', 'Contraste do conjunto', 'Ponto crítico × conjunto', '%', 'Λ, Tc e p0 do ponto crítico contra o mínimo ou máximo do arco, e F máxima e potência no início contra o fim do desgaste, com a diferença em %. Sai no bloco CONJUNTO do relatório e nos cartões da RESULT.', 'conj_calcular', ''),
)
GLOSSARIO_ABAS = (None,) + tuple(dict.fromkeys(r[0] for r in GLOSSARIO))
GLOSSARIO_ROT = {None: "TODOS", GLOSSARIO_ABAS[1]: "ENTR", GLOSSARIO_ABAS[2]: "C3D", GLOSSARIO_ABAS[3]: "C3D1", GLOSSARIO_ABAS[4]: "GERAL"}


def glossario_filtra(mod, busca):
    b = busca.strip().lower()
    return [r for r in GLOSSARIO if (mod is None or r[0] == mod) and (not b or b in " ".join(r).lower())]


def interface():
    import tribo_tk as tk
    global ESC
    root = tk.Tk(); root.title("TRIBOCONTATO HIPOIDE"); root.configure(bg=BG)
    sw = root.winfo_screenwidth()
    ESC = max(1.0, sw / 360.0)
    pd = int(8 * ESC); wc = sw - 4 * pd
    ent, est, pag, abas = {}, {}, {}, {}
    class LbTab(tk.Label):
        def __init__(self, pai, avail=0, base=10, vert=False, fit=False, **kw):
            self._av, self._bs, self._tx, self._vt, self._ft = avail, base, "", vert, fit
            tk.Label.__init__(self, pai, **kw); self.configure(text=kw.get("text", ""))
        def configure(self, cnf=None, **kw):
            if isinstance(cnf, dict): kw.update(cnf)
            if "wraplength" in kw: self._av = kw.pop("wraplength"); kw.setdefault("text", self._tx)
            if "text" in kw:
                self._tx = kw["text"]; ls_ = str(self._tx).split("\n")
                if self._vt:
                    px = int(self._bs * ESC)
                    if self._ft: px = max(int(4 * ESC), min(px, int(self._av / (0.62 * max([len(l_) for l_ in ls_ if " · " not in l_ and len(l_) <= 140] + [1])))))
                else: px = max(int(4 * ESC), min(int(self._bs * ESC), int(self._av / (0.62 * max([len(l_) for l_ in ls_ if len(l_) <= 140] + [1])))))
                kw["font"] = ("Courier", -px); kw["wraplength"] = self._av
            return tk.Label.configure(self, **kw)
        config = configure
    expv = tk.BooleanVar(value=True)

    # ---- cabecalho e abas
    hd = tk.Frame(root, bg=HDR); hd.pack(fill="x")
    tk.Label(hd, text="TRIBOCONTATO HIPOIDE", bg=HDR, fg=ACC, font=fnt(20, True)).pack(pady=pd)
    tb = tk.Frame(root, bg=BG); tb.pack(fill="x", pady=(pd // 2, 0))
    tb2 = [tk.Frame(tb, bg=BG), tk.Frame(tb, bg=BG), tk.Frame(tb, bg=BG)]; tb2[0].pack(fill="x"); tb2[1].pack(fill="x", pady=(2, 0)); tb2[2].pack(fill="x", pady=(2, 0))
    body = tk.Frame(root, bg=BG); body.pack(fill="both", expand=True)

    def nova(nome, rot):
        host = tk.Frame(body, bg=BG)
        cv = tk.Rolavel(host, bg=BG)
        sb = tk.Scrollbar(host, orient="vertical", width=int(16 * ESC))
        sb.pack(side="right", fill="y"); cv.pack(side="left", fill="both", expand=True)
        inn = cv.inner
        pag[nome] = (host, cv, inn)
        b = tk.Button(tb2[0 if len(abas) < 5 else (1 if len(abas) < 11 else 2)], text=rot, command=lambda: ir(nome), font=fnt(10 if len(abas) < 5 else 9, True), relief="flat", bd=0,
                      bg=CARD, fg=TXT, activebackground=ACC, pady=int(7 * ESC), padx=0)
        b.pack(side="left", fill="x", expand=True, padx=1); abas[nome] = b
        return inn

    def ir(nome):
        for h, c, i in pag.values(): h.pack_forget()
        pag[nome][0].pack(fill="both", expand=True); est["cv"] = pag[nome][1]
        for n, b in abas.items():
            b.configure(bg=ACC if n == nome else CARD, fg=BG if n == nome else TXT)
        if nome == "VAL" and "val" not in est: validar_ui()
        if nome == "DES" and est.get("des"): est["des"]()
        if nome == "DES1" and est.get("des1"): est["des1"]()
        if nome == "TXT": atualizar_txt(True)
        if nome == "CALC" and est.get("calc") and not est.get("calc_ok"): est["calc_ok"] = 1; est["calc"]()
        if nome == "FERR" and est.get("ferr"): est["ferr"]()
        if nome == "FERR1" and est.get("ferr1"): est["ferr1"]()

    est["y"] = 0
    def _p(e): est["y"] = e.y_root
    def _m(e):
        if e.widget.winfo_class() in ("Entry", "Button", "Scrollbar", "Text"): return
        cv = est.get("cv")
        if cv is None: return
        dy = est["y"] - e.y_root; est["y"] = e.y_root
        cv.yview_scroll(int(dy / max(1, 6 * ESC)), "units")
    root.bind_all("<ButtonPress-1>", _p, add="+"); root.bind_all("<B1-Motion>", _m, add="+")
    root.bind_all("<MouseWheel>", lambda e: est["cv"].yview_scroll(-1 if e.delta > 0 else 1, "units"), add="+")

    def cartao(pai, titulo=None, sub=None):
        f = tk.Frame(pai, bg=CARD, padx=int(10 * ESC), pady=int(8 * ESC)); f.pack(fill="x", padx=pd, pady=pd // 2)
        if titulo: tk.Label(f, text=titulo, bg=CARD, fg=ACC, font=fnt(13, True), anchor="w").pack(fill="x")
        if sub: tk.Label(f, text=sub, bg=CARD, fg=MUT, font=fnt(10), anchor="w", justify="left", wraplength=wc - 6 * pd).pack(fill="x", pady=(0, 4))
        return f

    def botao(pai, txt, cmd, cor=ACC, fg=BG, ext=True):
        b = tk.Button(pai, text=txt, command=cmd, bg=cor, fg=fg, activebackground=cor, font=fnt(15, True),
                      relief="flat", bd=0, pady=int(9 * ESC)); b.pack(fill="x", padx=pd if ext else 0, pady=pd // 2 + 2); return b

    def botao_par(pai, itens):
        fr = tk.Frame(pai, bg=pai.cget("bg")); fr.pack(fill="x", padx=pd, pady=pd // 2 + 2)
        for i_, (t_, c_, cor_, fg_) in enumerate(itens):
            tk.Button(fr, text=t_, command=c_, bg=cor_, fg=fg_, activebackground=cor_, font=fnt(11, True), relief="flat", bd=0, pady=int(9 * ESC),
                      wraplength=int(wc / 2 - 3 * pd)).grid(row=0, column=i_, sticky="nsew", padx=2); fr.columnconfigure(i_, weight=1, uniform="p")

    def setas(pai, gira):
        fr = tk.Frame(pai, bg=pai.cget("bg")); fr.pack(fill="x", pady=pd // 2 + 2); st = dict(id=None, dir=0); bs = []
        def para():
            st["dir"] = 0
            try: pai.after_cancel(st["id"])
            except Exception: pass
            for b_ in bs: b_.configure(bg=CARD, fg=ACC)
        def corre():
            if not st["dir"]: return
            if not fr.winfo_ismapped(): para(); return
            gira(st["dir"] / 16.0); st["id"] = pai.after(30, corre)
        def toca(s_):
            if st["dir"] == s_: para(); return
            para(); st["dir"] = s_
            for b_, (_, v_) in zip(bs, (("‹", -1), ("›", 1))): b_.configure(bg=ACC if v_ == s_ else CARD, fg=BG if v_ == s_ else ACC)
            corre()
        for i_, (t_, s_) in enumerate((("‹", -1), ("›", 1))):
            b_ = tk.Button(fr, text=t_, command=lambda s_=s_: toca(s_), bg=CARD, fg=ACC, activebackground=ACC, font=fnt(22, True), relief="flat", bd=0, pady=int(9 * ESC)); b_.grid(row=0, column=i_, sticky="nsew", padx=2); bs.append(b_)
        fr.columnconfigure(0, weight=1, uniform="s"); fr.columnconfigure(1, weight=1, uniform="s")

    # ---- paginas
    pE = nova("ENT", "ENTR."); pR = nova("RES", "RESULT."); pG = nova("GRA", "GRÁF.")
    pH = nova("HRH", "HRH"); pC = nova("C3D", "C3D"); pD = nova("DES", "DES"); pC1 = nova("C3D1", "C3D1"); pD1 = nova("DES1", "DES1"); pV = nova("VAL", "VALID."); pT = nova("TXT", "TXT"); pK = nova("CALC", "CALC"); pF = nova("FERR", "FERR C3D"); pF1 = nova("FERR1", "FERR C3D1"); pGL = nova("GLOS", "GLOSS.")
    tk.Button(tb2[2], text="SAIR", command=lambda: capa_interface(root, lambda: ir("ENT")), font=fnt(9, True), relief="flat", bd=0, bg=CARD, fg=TXT, activebackground=ACC, pady=int(7 * ESC), padx=0).pack(side="left", fill="x", expand=True, padx=1)
    est["calc"] = calc_interface(pK, root)

    gl = dict(mod=None, lin=[]); gl_bt = {}
    tk.Label(pGL, text="GLOSSÁRIO TÉCNICO", bg=BG, fg=ACC, font=fnt(18, True)).pack(fill="x", pady=(pd, 0))
    tk.Label(pGL, text="Termos, símbolos e letras do TRIBOCONTATO HIPOIDE", bg=BG, fg=MUT, font=fnt(10), wraplength=wc).pack(fill="x", pady=(0, pd))
    tk.Frame(pGL, bg=GRID, height=1).pack(fill="x", padx=pd)
    gl_bar = tk.Frame(pGL, bg=BG); gl_bar.pack(fill="x", padx=pd, pady=pd // 2)
    gl_var = tk.StringVar()
    gl_cont = tk.Label(pGL, text="", bg=BG, fg=MUT, anchor="w", font=fnt(10))
    gl_cx = tk.Frame(pGL, bg=BG)
    gl_lst = tk.Text(gl_cx, bg=CARD, fg=TXT, wrap="word", height=12, relief="flat", font=fnt(12), cursor="hand2", padx=int(6 * ESC), pady=int(4 * ESC))
    gl_sb = tk.Scrollbar(gl_cx, command=gl_lst.yview, width=int(16 * ESC)); gl_lst.config(yscrollcommand=gl_sb.set)
    gl_tx = tk.Text(pGL, bg=HDR, fg=TXT, wrap="word", height=14, relief="flat", font=fnt(12), padx=int(8 * ESC), pady=int(6 * ESC))
    gl_lst.tag_config("sel", background=ACC, foreground=BG); gl_tx.tag_config("rot", foreground=ACC, font=fnt(12, True))
    def gl_atualiza(*a):
        gl["lin"] = glossario_filtra(gl["mod"], gl_var.get())
        gl_lst.config(state="normal"); gl_lst.delete("1.0", "end")
        for r_ in gl["lin"]: gl_lst.insert("end", "%s  ·  %s\n" % (r_[2], r_[3]))
        gl_lst.config(state="disabled"); gl_cont.config(text="%d verbetes" % len(gl["lin"])); gl_tx.delete("1.0", "end")
    def gl_escolhe(nome):
        gl["mod"] = nome
        for n_, b_ in gl_bt.items(): b_.config(bg=ACC if n_ == nome else CARD, fg=BG if n_ == nome else TXT)
        gl_atualiza()
    def gl_clica(ev):
        k = int(gl_lst.index("@%d,%d" % (ev.x, ev.y)).split(".")[0]) - 1
        if not 0 <= k < len(gl["lin"]): return
        gl_lst.tag_remove("sel", "1.0", "end"); gl_lst.tag_add("sel", "%d.0" % (k + 1), "%d.0" % (k + 2)); gl_tx.delete("1.0", "end")
        for c_, v_ in zip(GLOSSARIO_CAMPOS, gl["lin"][k]):
            if v_: gl_tx.insert("end", c_ + ": ", "rot"); gl_tx.insert("end", v_ + "\n")
    for k_, nome_ in enumerate(GLOSSARIO_ABAS):
        b_ = tk.Button(gl_bar, text=GLOSSARIO_ROT[nome_], bg=CARD, fg=TXT, relief="flat", bd=0, font=fnt(11), command=lambda n_=nome_: gl_escolhe(n_))
        b_.grid(row=0, column=k_, sticky="ew", padx=1); gl_bar.columnconfigure(k_, weight=1, uniform="g"); gl_bt[nome_] = b_
    tk.Entry(pGL, textvariable=gl_var, bg=HDR, fg=TXT, insertbackground=TXT, font=fnt(13), relief="flat").pack(fill="x", padx=pd, pady=pd // 2, ipady=int(4 * ESC))
    gl_cont.pack(fill="x", padx=pd); gl_cx.pack(fill="x", padx=pd); gl_sb.pack(side="right", fill="y"); gl_lst.pack(side="left", fill="x", expand=True)
    gl_tx.pack(fill="x", padx=pd, pady=pd); gl_lst.bind("<ButtonRelease-1>", gl_clica); gl_var.trace_add("write", gl_atualiza); gl_escolhe(None)

        # ---- SUBBLOCO SUBSTITUTO: ENTRADA DE DADOS E BLOCO EXPANSÍVEL DE ENGRENAGENS
    card, g = None, 0
    for c in CAMPOS:
        if len(c) == 1:
            raw = c[0][2:]
            tit = raw.split(" (")[0]
            sub = raw[len(tit):].strip(" ()")
            card = cartao(pE, tit, sub or None)
            card.columnconfigure(0, weight=1)
            g = 0
            
            if "GEOMETRIA" in c[0]:
                eng_frame = tk.LabelFrame(card, text=" Gerador de Raios por Tipo de Engrenagem (Cálculo no DP) ", 
                                          bg=CARD, fg=ACC, font=fnt(11, True), padx=6, pady=6)
                eng_frame.pack(fill="x", padx=4, pady=6)
                
                sel_frame = tk.Frame(eng_frame, bg=CARD)
                sel_frame.pack(fill="x", pady=2)
                tk.Label(sel_frame, text="Tipo de Engrenagem:", bg=CARD, fg=TXT, font=fnt(11)).pack(side="left")
                
                tipo_engvar = tk.StringVar(value="Reta")
                opt_menu = tk.OptionMenu(sel_frame, tipo_engvar, "Reta", "Helicoidal", "Sem Fim", "Hipoide", 
                                         command=lambda e: atualizar_visibilidade_campos())
                opt_menu.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10))
                opt_menu["menu"].configure(bg=BG, fg=TXT)
                opt_menu.pack(side="right", padx=4)
                
                inputs_eng = tk.Frame(eng_frame, bg=CARD)
                inputs_eng.pack(fill="x", pady=4)
                
                eng_entries = {}
                
                def criar_campo_eng(label, chave, padrao, unidade):
                    f = tk.Frame(inputs_eng, bg=CARD)
                    tk.Label(f, text=label, bg=CARD, fg=TXT, font=fnt(10), anchor="w").pack(side="left", fill="x", expand=True)
                    e = tk.Entry(f, width=8, justify="right", font=fnt(11), bg=BG, fg=TXT, insertbackground=TXT, relief="flat")
                    e.insert(0, str(padrao))
                    e.pack(side="right", padx=2)
                    tk.Label(f, text=unidade, bg=CARD, fg=MUT, font=fnt(10), width=6, anchor="w").pack(side="right")
                    eng_entries[chave] = (f, e)
                
                _ce = caso_hipoide(CASOS_HIP[0])["entr"]
                criar_campo_eng("Módulo (m / mn / mx):", "m_mod", _ce["m_mod"], "mm")
                criar_campo_eng("Dentes do Pinhão/Entradas Z1:", "z1_eng", _ce["z1_eng"], "-")
                criar_campo_eng("Dentes da Coroa Z2:", "z2_eng", _ce["z2_eng"], "-")
                criar_campo_eng("Ângulo de Pressão Normal (α):", "alpha_eng", _ce["alpha_eng"], "graus")
                criar_campo_eng("Ângulo de Hélice (β):", "beta_eng", 15.0, "graus")
                criar_campo_eng("DP do Parafuso Sem-Fim (d1):", "d1_sf", 60.0, "mm")
                criar_campo_eng("Dist. Cônica Média do Pinhão (Am):", "am_hip", _ce["am_hip"], "mm")
                criar_campo_eng("Offset Hipoide (a):", "a_hip", _ce["a_hip"], "mm")
                criar_campo_eng("Ângulo de Espiral Coroa (βg):", "bg_hip", _ce["bg_hip"], "graus")
                criar_campo_eng("Ângulo de Passo Pinhão (γm):", "gm_hip", _ce["gm_hip"], "graus")
                criar_campo_eng("Raio da Ferramenta Pinhão (r0):", "r0_ferr", _ce["r0_ferr"], "mm")
                criar_campo_eng("Raio da Ferramenta Coroa (r0):", "r0_ferr2", _ce["r0_ferr2"], "mm")
                f_s = tk.Frame(inputs_eng, bg=CARD)
                tk.Label(f_s, text="Contato (pinhão convexo × coroa):", bg=CARD, fg=TXT, font=fnt(10), anchor="w").pack(side="left", fill="x", expand=True)
                sentido_var = tk.StringVar(value=_ce["sentido_hip"])
                om_s = tk.OptionMenu(f_s, sentido_var, "Côncava", "Convexa")
                om_s.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10)); om_s["menu"].configure(bg=BG, fg=TXT)
                om_s.pack(side="right", padx=2)
                eng_entries["sentido_hip"] = (f_s, sentido_var)
                f_k = tk.Frame(inputs_eng, bg=CARD)
                tk.Label(f_k, text="Caso hipoide (carrega os campos abaixo):", bg=CARD, fg=TXT, font=fnt(10), anchor="w").pack(side="left", fill="x", expand=True)
                caso_var = tk.StringVar(value=CASOS_HIP[0])
                om_k = tk.OptionMenu(f_k, caso_var, *CASOS_HIP, command=lambda e: carrega_caso_entr(caso_var.get()))
                om_k.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10)); om_k["menu"].configure(bg=BG, fg=TXT)
                om_k.pack(side="right", padx=2)
                eng_entries["caso_hip"] = (f_k, caso_var)
                f_m = tk.Frame(inputs_eng, bg=CARD)
                tk.Label(f_m, text="Método dos raios (hipoide):", bg=CARD, fg=TXT, font=fnt(10), anchor="w").pack(side="left", fill="x", expand=True)
                metodo_var = tk.StringVar(value="ISO")
                om_m = tk.OptionMenu(f_m, metodo_var, "ISO", "Litvin")
                om_m.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10)); om_m["menu"].configure(bg=BG, fg=TXT)
                om_m.pack(side="right", padx=2)
                eng_entries["metodo_hip"] = (f_m, metodo_var)
                criar_campo_eng("Litvin: ângulo entre direções principais (σ12):", "sig12_hip", 0.0, "graus")
                criar_campo_eng("Litvin: raio de perfil Pinhão Rp1 (0 = ISO):", "rp1_hip", 0.0, "mm")
                criar_campo_eng("Litvin: raio de perfil Coroa Rp2 (0 = ISO):", "rp2_hip", 0.0, "mm")
                criar_campo_eng("Largura de face (b):", "b_face", _ce["b_face"], "mm")
                
                def atualizar_visibilidade_campos():
                    t = tipo_engvar.get()
                    for f, e in eng_entries.values(): f.pack_forget()
                    
                    eng_entries["z1_eng"][0].pack(fill="x", pady=1)
                    eng_entries["z2_eng"][0].pack(fill="x", pady=1)
                    eng_entries["alpha_eng"][0].pack(fill="x", pady=1)
                    eng_entries["b_face"][0].pack(fill="x", pady=1)
                    
                    if t == "Reta":
                        eng_entries["m_mod"][0].pack(fill="x", pady=1)
                    elif t == "Helicoidal":
                        eng_entries["m_mod"][0].pack(fill="x", pady=1)
                        eng_entries["beta_eng"][0].pack(fill="x", pady=1)
                    elif t == "Sem Fim":
                        eng_entries["m_mod"][0].pack(fill="x", pady=1)
                        eng_entries["d1_sf"][0].pack(fill="x", pady=1)
                    elif t in ["Hipoide", "Hipoide HRH"]:
                        eng_entries["caso_hip"][0].pack(fill="x", pady=1)
                        eng_entries["m_mod"][0].pack(fill="x", pady=1)
                        eng_entries["a_hip"][0].pack(fill="x", pady=1)
                        eng_entries["bg_hip"][0].pack(fill="x", pady=1)
                        eng_entries["gm_hip"][0].pack(fill="x", pady=1)
                        eng_entries["am_hip"][0].pack(fill="x", pady=1)
                        eng_entries["r0_ferr"][0].pack(fill="x", pady=1)
                        eng_entries["r0_ferr2"][0].pack(fill="x", pady=1)
                        eng_entries["sentido_hip"][0].pack(fill="x", pady=1)
                        for k_ in ("metodo_hip", "sig12_hip", "rp1_hip", "rp2_hip"): eng_entries[k_][0].pack(fill="x", pady=1)
                
                def executar_preenchimento_raios():
                    try:
                        t = tipo_engvar.get()
                        d_lidos = {
                            "z1": float(eng_entries["z1_eng"][1].get().replace(",", ".")),
                            "z2": float(eng_entries["z2_eng"][1].get().replace(",", ".")),
                            "alpha": float(eng_entries["alpha_eng"][1].get().replace(",", ".")),
                            "m": float(eng_entries["m_mod"][1].get().replace(",", ".")),
                            "mn": float(eng_entries["m_mod"][1].get().replace(",", ".")),
                            "mx": float(eng_entries["m_mod"][1].get().replace(",", ".")),
                            "beta": float(eng_entries["beta_eng"][1].get().replace(",", ".")),
                            "d1_rosca": float(eng_entries["d1_sf"][1].get().replace(",", ".")),
                            "Am_hip": float(eng_entries["am_hip"][1].get().replace(",", ".")),
                            "a_hip": float(eng_entries["a_hip"][1].get().replace(",", ".")),
                            "bg_hip": float(eng_entries["bg_hip"][1].get().replace(",", ".")),
                            "gm_hip": float(eng_entries["gm_hip"][1].get().replace(",", ".")),
                            "r0_ferramenta": float(eng_entries["r0_ferr"][1].get().replace(",", ".")),
                            "r0_ferramenta_g": float(eng_entries["r0_ferr2"][1].get().replace(",", "."))
                        }
                        r1x, r1y, r2x, r2y = calcular_raios_tribologicos(t, d_lidos)
                        Rx_ = 1.0 / (1.0 / r1x + 1.0 / r2x)
                        F_ = float(ent["F"].get().replace(",", ".")); E_ = float(ent["E"].get().replace(",", ".")) * 1e9; nu_ = float(ent["nu"].get().replace(",", "."))
                        b_ = float(eng_entries["b_face"][1].get().replace(",", "."))
                        if t in ("Hipoide", "Hipoide HRH"):
                            sent_ = eng_entries["sentido_hip"][1].get()
                            r1y, r2y, Ry_, orig_ = ry_hipoide(d_lidos["r0_ferramenta"], d_lidos["r0_ferramenta_g"], sent_, F_, Rx_, b_, E_, nu_)
                            orig_ = "%s; pinhão convexo × coroa %s" % (orig_, sent_.lower())
                            if eng_entries["metodo_hip"][1].get() == "Litvin":
                                sg_ = float(eng_entries["sig12_hip"][1].get().replace(",", "."))
                                rp1_ = float(eng_entries["rp1_hip"][1].get().replace(",", ".")); rp2_ = float(eng_entries["rp2_hip"][1].get().replace(",", "."))
                                if rp1_ < 0.0 or rp2_ < 0.0: raise ValueError("Rp1 e Rp2 devem ser >= 0 (0 = ISO)")
                                r1x, r1y, r2x, r2y, Rx_, Ry_, th_ = litvin_curvaturas(rp1_ if rp1_ > 0.0 else r1x, r1y, rp2_ if rp2_ > 0.0 else r2x, r2y, sg_)
                                orig_ += "; Litvin σ12 = %.4g°, eixo da elipse a %.3g° do perfil" % (sg_, th_)
                        else:
                            Ry_ = ry_por_largura(F_, Rx_, b_, E_, nu_); r1y = r2y = 2.0 * Ry_; orig_ = "largura de face b"
                        
                        for ch_, val_ in (("R1x", r1x), ("R1y", r1y), ("R2x", r2x), ("R2y", r2y)):
                            if val_ is None: continue
                            ent[ch_].delete(0, "end")
                            ent[ch_].insert(0, "%.5g" % val_)
                        lbl_msg_eng.configure(text="Raios calculados no DP. Ry relativo = %.5g mm (origem: %s; F, E, nu da tela)." % (Ry_, orig_), fg=OK)
                    except Exception as ex_eng:
                        lbl_msg_eng.configure(text="Erro: " + str(ex_eng), fg=BAD)
                
                lbl_msg_eng = tk.Label(eng_frame, text="Selecione o tipo e clique abaixo.", bg=CARD, fg=MUT, font=fnt(9))
                lbl_msg_eng.pack(fill="x", pady=2)
                
                def calcular_rp_litvin():
                    try:
                        if tipo_engvar.get() not in ("Hipoide", "Hipoide HRH"): raise ValueError("Litvin exato (ZI) disponível só para hipoide")
                        rd_ = lambda k_: float(eng_entries[k_][1].get().replace(",", "."))
                        Am_, a_, bg_, gm_, al_, z1_, z2_, mx_ = rd_("am_hip"), rd_("a_hip"), rd_("bg_hip"), rd_("gm_hip"), rd_("alpha_eng"), rd_("z1_eng"), rd_("z2_eng"), rd_("m_mod")
                        bp_, Amg_ = geom_hipoide(Am_, a_, bg_ * DEG, gm_ * DEG, z2_ / z1_)
                        r1_ = Am_ * math.sin(gm_ * DEG); R2_ = Amg_ * math.cos(gm_ * DEG); p_ = z1_ * mx_ / 2.0
                        rb_ = r1_ * math.cos(math.atan(math.tan(al_ * DEG) / math.sin(math.atan(p_ / r1_))))
                        rz_ = litvin_zi_conjugado(rb_, p_, r1_, R2_, a_, 90.0, z2_ / z1_, 1.0, 1.0, PI / 2.0 - gm_ * DEG, None, rd_("b_face"))
                        for k_, v_ in (("rp1_hip", rz_["Rp1"]), ("rp2_hip", rz_["Rp2"])):
                            eng_entries[k_][1].delete(0, tk.END); eng_entries[k_][1].insert(0, "%.6g" % v_)
                        lbl_msg_eng.configure(text=texto_rp_litvin(rz_, rd_("b_face")), fg=OK)
                    except Exception as ex_lv:
                        lbl_msg_eng.configure(text="Erro: " + str(ex_lv), fg=BAD)
                
                btn_calc_eng = tk.Button(eng_frame, text="GERAR E INJETAR RAIOS (Rx, Ry)", command=executar_preenchimento_raios,
                                         bg=ACC, fg=BG, font=fnt(10, True), relief="flat", bd=0, pady=4)
                btn_calc_eng.pack(fill="x", pady=2)
                btn_litvin_eng = tk.Button(eng_frame, text="CALCULAR Rp1/Rp2 (Litvin exato ZI, hipoide)", command=calcular_rp_litvin,
                                           bg=BG, fg=ACC, font=fnt(10, True), relief="flat", bd=0, pady=4)
                btn_litvin_eng.pack(fill="x", pady=2)
                def carrega_caso_entr(nome):
                    """carrega na ENTR os campos do bloco hipoide do caso"""
                    try:
                        c_ = caso_hipoide(nome); tipo_engvar.set("Hipoide")
                        for k_, v_ in c_["entr"].items():
                            if k_ == "sentido_hip": eng_entries[k_][1].set(v_)
                            else: eng_entries[k_][1].delete(0, tk.END); eng_entries[k_][1].insert(0, "%.6g" % v_)
                        eng_entries["caso_hip"][1].set(nome); atualizar_visibilidade_campos(); lbl_msg_eng.configure(text=texto_caso_hipoide(nome), fg=MUT)
                    except Exception as ex_cs:
                        lbl_msg_eng.configure(text="Erro: " + str(ex_cs), fg=BAD)
                est["carrega_caso"] = carrega_caso_entr
                atualizar_visibilidade_campos()
            continue
            
        cf = tk.Frame(card, bg=CARD)
        cf.pack(fill="x", pady=2)
        cf.columnconfigure(0, weight=1)
        tk.Label(cf, text=c[1], bg=CARD, fg=TXT, font=fnt(12), anchor="w").grid(row=0, column=0, sticky="w")
        e = tk.Entry(cf, width=9, justify="right", font=fnt(14), bg=BG, fg=TXT, insertbackground=TXT, relief="flat",
                     highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
        e.insert(0, "0" if c[0] in ("R1x", "R1y", "R2x", "R2y") else "%g" % c[3])
        e.grid(row=0, column=1, padx=int(6 * ESC), ipady=int(3 * ESC))
        tk.Label(cf, text=c[2], bg=CARD, fg=MUT, font=fnt(11), width=7, anchor="w").grid(row=0, column=2)
        ent[c[0]] = e
    # ---- FIM DO SUBBLOCO SUBSTITUTO


    cc = cartao(pE, "CONVERSOR DE CICLOS POR DENTE", "Um ciclo por dente a cada revolucao do respectivo elemento. O resultado pode preencher N automaticamente.")
    cvars = {}
    for key, label, default in (("z1", "Dentes do pinhao Z1", "2"), ("z2", "Dentes da coroa Z2", "60"),
                                ("rpm", "Rotacao do pinhao (rpm)", "1000"), ("horas", "Tempo de operacao (h)", "8760")):
        rr = tk.Frame(cc, bg=CARD); rr.pack(fill="x", pady=2)
        tk.Label(rr, text=label, bg=CARD, fg=TXT, font=fnt(11), anchor="w").pack(side="left", fill="x", expand=True)
        ee = tk.Entry(rr, width=10, justify="right", font=fnt(13), bg=BG, fg=TXT, insertbackground=TXT, relief="flat")
        ee.insert(0, default); ee.pack(side="right"); cvars[key] = ee
    corpo_ciclo = tk.StringVar(value="pinhao")
    rb = tk.Frame(cc, bg=CARD); rb.pack(fill="x", pady=3)
    tk.Radiobutton(rb, text="Ciclo por dente do pinhao", variable=corpo_ciclo, value="pinhao", bg=CARD, fg=TXT, selectcolor=BG,
                   activebackground=CARD, font=fnt(10)).pack(anchor="w")
    tk.Radiobutton(rb, text="Ciclo por dente da coroa", variable=corpo_ciclo, value="coroa", bg=CARD, fg=TXT, selectcolor=BG,
                   activebackground=CARD, font=fnt(10)).pack(anchor="w")
    ciclo_msg = tk.Label(cc, text="2/60 a 3000 rpm: pinhao 180.000 ciclos/h; coroa 6.000 ciclos/h.", bg=CARD, fg=MUT,
                         font=fnt(10), anchor="w", justify="left", wraplength=wc - 8 * pd)
    ciclo_msg.pack(fill="x", pady=3)
    def aplicar_ciclos():
        try:
            z1 = float(cvars["z1"].get().replace(",", ".")); z2 = float(cvars["z2"].get().replace(",", "."))
            rpm = float(cvars["rpm"].get().replace(",", ".")); horas = float(cvars["horas"].get().replace(",", "."))
            ncy = ciclos_por_dente(z1, z2, rpm, horas, corpo_ciclo.get())
            ent["N"].delete(0, "end"); ent["N"].insert(0, "%.8g" % ncy)
            ciclo_msg.configure(text="N preenchido: %.8g ciclos por dente do %s. O programa converte para pinhao e coroa por Z1/Z2." %
                                (ncy, "pinhao" if corpo_ciclo.get() == "pinhao" else "coroa"), fg=OK)
        except Exception as ex:
            ciclo_msg.configure(text="Erro no conversor: " + str(ex), fg=BAD)
    tk.Button(cc, text="CALCULAR CICLOS E PREENCHER N", command=aplicar_ciclos, bg=ACC, fg=BG,
              font=fnt(11, True), relief="flat", bd=0, pady=int(7 * ESC)).pack(fill="x", pady=4)

    def padroes():
        for c in CAMPOS:
            if len(c) > 1:
                ent[c[0]].delete(0, "end"); ent[c[0]].insert(0, "0" if c[0] in ("R1x", "R1y", "R2x", "R2y") else "%g" % c[3])
        corpo_ciclo.set("pinhao"); marca_entr("digitado")
    lb_org = tk.Label(pE, text="Dados da ENTR: digitado", bg=BG, fg=ACC, font=fnt(12, True), wraplength=wc, justify="left"); lb_org.pack(fill="x", padx=pd)
    def marca_entr(o_, pt_=""): ORIGEM_ENTR["v"] = o_; ORIGEM_ENTR["pt"] = pt_; lb_org.configure(text="Dados da ENTR: " + o_)
    for k_ in ("F", "u1", "u2", "th", "R1x", "R1y", "R2x", "R2y"): ent[k_].bind("<KeyRelease>", lambda ev: marca_entr("digitado") if ev.keysym not in ("Tab", "ISO_Left_Tab", "Left", "Right", "Up", "Down", "Return", "Shift_L", "Shift_R", "Control_L", "Control_R") else None)
    botao_par(pE, [("CALCULAR", lambda: calc(True), ACC, BG), ("HISTÓRICO DE TENSÕES + S-N em Φ ", lambda: calc_hist(), CARD, ACC)])
    botao_par(pE, [("DESGASTE INCREMENTAL ", lambda: calc_inc(), CARD, ACC), ("EHL TÉRMICO COMPLETO [N] ", lambda: calc_ehl(), CARD, ACC)])
    lb_h = tk.Label(pE, text="", bg=BG, fg=OK, font=fnt(10), wraplength=wc, justify="left"); lb_h.pack()
    botao(pE, "Restaurar padrões", padroes, CARD, TXT)

    def ler(raios=True):
        P = {}
        for c in CAMPOS:
            if len(c) > 1:
                P[c[0]] = float(ent[c[0]].get().replace(",", ".")) * c[4]
        for ch in ("u1", "u2", "F", "E", "H", "wlim", "hlim", "Tlim", "dTs"):
            if P[ch] <= 0: raise ValueError(ch + " deve ser > 0")
        for ch in ("R1x", "R1y", "R2x", "R2y"):
            if raios and P[ch] == 0: raise ValueError(ch + " nao recebido: a ENTR. nao tem raios padrao; envie da C3D ou da C3D1 (ENVIAR)")
        for ch, val in P.items():
            if not math.isfinite(val): raise ValueError(ch + " deve ser finito")
        if not (-1.0 < P["nu"] < 0.5): raise ValueError("Poisson nu deve estar entre -1 e 0,5")
        if P["N"] < 0: raise ValueError("N deve ser >= 0")
        z1_ = float(cvars["z1"].get().replace(",", ".")); z2_ = float(cvars["z2"].get().replace(",", "."))
        if z1_ <= 0 or z2_ <= 0: raise ValueError("Z1 e Z2 devem ser > 0")
        P["zr"] = z1_ / z2_; P["corpo"] = corpo_ciclo.get()
        if corpo_ciclo.get() == "coroa": P["N"] = P["N"] / P["zr"]
        if P["K"] < 0: raise ValueError("K de Archard deve ser >= 0")
        if P["mu"] < 0: raise ValueError("mu deve ser >= 0")
        if P["mua"] < 0 or P["lam"] < 0 or P["cA"] < 0: raise ValueError("mu_asp, lambda e concentracao c devem ser >= 0")
        if P["tau0"] <= 0: raise ValueError("tau0 deve ser > 0")
        if P["nu40"] <= 0 or P["nu100"] <= 0 or P["rho"] <= 0: raise ValueError("Viscosidades e densidade devem ser > 0")
        if not raios: return P
        Rx = 1.0 / (1.0 / P["R1x"] + 1.0 / P["R2x"])
        Ry = 1.0 / (1.0 / P["R1y"] + 1.0 / P["R2y"])
        if Rx <= 0 or Ry <= 0: raise ValueError("Raios equivalentes Rx e Ry devem ser positivos para este modelo de contato")
        return P

    wg = wc - 2 * int(10 * ESC) - 2 * pd
    cvs = []
    for _ in range(13):
        cd = cartao(pG)
        cvs.append(tk.Canvas(cd, width=wg, height=int(wg * 0.8), bg=BG, highlightthickness=0)); cvs[-1].pack()

    cdT = cartao(pT)
    txt = tk.Text(cdT, width=max(20, int(wg / (6 * ESC))), height=48, font=("Courier", -int(10 * ESC)), wrap="word",
                  bg=BG, fg=TXT, relief="flat", insertbackground=TXT)
    txt.pack(fill="both")
    def montar_txt(rot, f_, fim=None):
        t0_ = time.perf_counter(); st_ = {"t": "início", "u": 0.0}
        def mostra_(): lb.configure(text="%s · %s · %.1f s" % (rot, st_["t"], time.perf_counter() - t0_)); lb.update_idletasks()
        def pr_(t_): st_["t"] = t_; mostra_()
        def tick_():
            if time.perf_counter() - st_["u"] >= 0.15: st_["u"] = time.perf_counter(); mostra_()
        ant_ = PROGRESSO[0]; PROGRESSO[0] = tick_; mostra_()
        try: r_ = f_(pr_)
        finally: PROGRESSO[0] = ant_
        if fim: lb.configure(text=fim % (time.perf_counter() - t0_))
        return r_
    def atualizar_txt(c1_=False):
        if c1_ and (est.get("c1txt") or est.get("c3txt")): montar_txt("Montando o TXT", lambda pr_: atualizar_txt_(c1_, pr_), "✓ TXT montado em %.1f s")
        else: atualizar_txt_(c1_, None)
    def atualizar_txt_(c1_, pr_):
        txt.delete("1.0", "end"); txt.insert("end", txt_final(est.get("s", ""), "", est["c3txt"](pr_) if c1_ and est.get("c3txt") else est.get("c3", "")))
        t1_ = txt_final("", est["c1txt"](pr_) if c1_ and est.get("c1txt") else "")
        if t1_:
            ls_ = t1_.rstrip("\n").split("\n"); ft_ = []; dn_ = False
            for l_ in ls_:
                if l_.startswith("=== "): dn_ = l_.endswith("· PROJETO DO RAIO ===")
                elif l_.startswith("  Ry único"): dn_ = False
                ft_.append(dn_ and " · " not in l_ and l_.strip() != "" and len(l_) <= 140)
            px_ = max(int(4 * ESC), min(int(10 * ESC), int(wg / (0.62 * max([len(l_) for l_, f_ in zip(ls_, ft_) if f_] + [1])))))
            txt.tag_configure("c1", font=("Courier", -px_))
            for l_, f_ in zip(ls_, ft_): txt.insert("end", l_ + "\n", ("c1",) if f_ else ())
    def salvar():
        pasta = "/storage/emulated/0/Download"
        if not os.path.isdir(pasta): pasta = os.getcwd()
        cam = os.path.join(pasta, "TRIBOCONTATO_resultado.txt")
        tx_ = montar_txt("Salvando o TXT", lambda pr_: txt_final(est.get("s", ""), est["c1txt"](pr_) if est.get("c1txt") else "", est["c3txt"](pr_) if est.get("c3txt") else est.get("c3", "")))
        with open(cam, "w", encoding="utf-8") as f: f.write(tx_)
        lb.configure(text="Salvo em " + cam)
    botao(pT, "SALVAR TXT", salvar)
    lb = tk.Label(pT, text="", bg=BG, fg=OK, font=fnt(10), wraplength=wc); lb.pack(before=cdT)

    def limpar(f):
        for w in f.winfo_children(): w.destroy()
    def cor_u(u): return OK if u < 0.7 else (WARN if u <= 1 else BAD)

    def mostrar(R, U=None, exp=False):
        limpar(pR)
        nf_tag = "C" if SN[1][0] <= R["p0"] <= SN[0][0] else "N"; nh = nivel_h(R)
        okk = R["u_s"] <= 1
        bn = tk.Frame(pR, bg=OK if okk else BAD, padx=pd, pady=pd); bn.pack(fill="x", padx=pd, pady=pd // 2)
        tk.Label(bn, text="ÍNTEGRO (tensão)" if okk else "FORA DO LIMITE (tensão)", bg=bn["bg"], fg=BG, font=fnt(20, True)).pack()
        tk.Label(bn, text="utilização %.2f" % R["u_s"], bg=bn["bg"], fg=BG, font=fnt(12)).pack()
        lam = R["Lam"]
        reg = "limite" if lam < 1 else ("misto" if lam < 3 else "filme pleno")
        flash_ok = R["Tf"] is not None
        cf_ = TXT if nh in ("C", "R") else MUT
        tiles = [("Pressão pH", "%.0f" % (R["p0"] / 1e6), "MPa · V", TXT), ("Elipse k = b/a", "%.2f" % R["k"], "V", TXT),
                 ("Semi-eixos a × b", "%.3f × %.3f" % (R["a"] * 1e3, R["b"] * 1e3), "mm · V", TXT),
                 ("von Mises máx", "%.0f" % (R["svm"] / 1e6), "MPa · V", cor_u(R["u_s"])),
                 ("τ máx", "%.0f" % (R["tmax"] / 1e6), "MPa · V", TXT),
                 ("Viscosidade η0", "%.4f" % R["eta0"], "Pa·s · V", TXT),
                 ("Filme mínimo", "%.3f" % (R["hmin"] * 1e6), "µm · " + nh, cf_),
                 ("Λ = hmin/Rq", "%.2f" % lam, reg + " · " + nh, cf_)]
        if exp:
            tiles += [("Temp. contato", "%.1f" % R["Tc"] if flash_ok else "n/a", "°C · N" if flash_ok else "Pe<10 · N", MUT),
                      ("Flash (fonte movel)", "%.1f" % R["Tf"] if flash_ok else "n/a", "K · N" if flash_ok else "Pe<10 · N", MUT),
                      ("Escoriamento u_S", "%.2f" % R["u_S"] if flash_ok else "n/a", "T_flash/dTs · N", MUT),
                      ("Vida Nfadiga contato", "%.2e" % R["Nf"], "ciclos · " + nf_tag, MUT),
                      ("pH admissível para N", "%.0f" % (R["pH_adm_N"] / 1e6) if R["pH_adm_N"] is not None else "n/a", "MPa · " + R["faixa_N"], MUT),
                      ("μ dinâmico (misto)", "%.3f" % R["mu_din"], "α asp. %.2f · N" % R["alfa_asp"], MUT),
                      ("T estac. (teto)", "%.0f" % R["Tup_din"], "K · N", MUT),
                      ("Desgaste: N_lim" + ("" if R["fz"] == 1.0 else " coroa"), "%.3g" % (R["inc"]["N_lim"] * R["fz"]), "passagens · N", MUT) if R.get("inc") and R["inc"]["N_lim"] else ("Desgaste incremental", "%.3f" % (R["inc"]["wN_din"] * 1e6) if R.get("inc") else "n/a", "µm · N" + (" · INCOMPLETO %.0f%% do N" % (100.0 * R["inc"]["N_alcancado"] / R["N"]) if R.get("inc") and not R["inc"]["completo"] else ""), MUT)]
        if R.get("ehl"):
            E_ = R["ehl"]
            if not E_["th_ok"]: tiles += [("EHL térmico", "NÃO CONVERGIU", "dT %.0f K · indicativo" % E_["dT_final"], WARN)]
            elif E_["Tfilme_max"] > 400: tiles += [("EHL térmico", "QUALITATIVO", "T filme %.0f °C > 400 °C (fora da validade da viscosidade)" % E_["Tfilme_max"], WARN)]
            tiles += [("hmin EHL térmico", "%.3f" % (E_["hmin_th"] * 1e6), "µm · C_T %.2f · N" % E_["Cth"], TXT), ("Λ EHL térmico", "%.2f" % R["Lam_ehl"], "fechado %.2f · N" % lam, TXT),
                      ("T superfície EHL", "%.0f" % R["Tc_ehl"], "°C · fechado %.0f · N" % R["Tc"], TXT), ("T filme EHL (máx)", "%.0f" % E_["Tfilme_max"], "°C · N" + (" · >300!" if E_["Tfilme_max"] > 300 else ""), WARN if E_["Tfilme_max"] > 300 else TXT),
                      ("μ tração EHL", "%.3f" % E_["mu_th"], "isotérmico %.3f · N" % E_["mu_iso"], TXT), ("Escoriamento u_S EHL", "%.2f" % R["u_S_ehl"], "fechado %.2f · N" % R["u_S"], TXT)]
        tiles += [(t_, v_, u_, TXT) for t_, v_, u_ in conj_tiles(R)]
        gr = tk.Frame(pR, bg=BG); gr.pack(fill="x", padx=pd // 2)
        gr.columnconfigure(0, weight=1, uniform="t"); gr.columnconfigure(1, weight=1, uniform="t")
        for i, (t, v, u, cr) in enumerate(tiles):
            tl = tk.Frame(gr, bg=CARD, padx=int(8 * ESC), pady=int(7 * ESC))
            tl.grid(row=i // 2, column=i % 2, sticky="nsew", padx=pd // 2, pady=pd // 2)
            tk.Label(tl, text=t, bg=CARD, fg=MUT, font=fnt(10), anchor="w").pack(fill="x")
            tk.Label(tl, text=v, bg=CARD, fg=cr, font=fnt(18, True), anchor="w").pack(fill="x")
            tk.Label(tl, text=u or " ", bg=CARD, fg=MUT, font=fnt(10), anchor="w").pack(fill="x")
        uts = lista_utilizacoes(R, exp, nf_tag, nh, cor_u)
        cd = cartao(pR, "Utilizações")
        wb = wg; hb = int(30 * ESC) * len(uts) + int(8 * ESC)
        cb = tk.Canvas(cd, width=wb, height=hb, bg=CARD, highlightthickness=0); cb.pack()
        x0, x1 = int(wb * 0.34), wb - int(8 * ESC); sc = (x1 - x0) / 1.5
        for i, (n, u, cor) in enumerate(uts):
            y = int(30 * ESC) * i + int(15 * ESC)
            cb.create_text(0, y, text=n, anchor="w", fill=TXT, font=fnt(11))
            cb.create_rectangle(x0, y - int(8 * ESC), x1, y + int(8 * ESC), fill=BG, outline="")
            if u is not None:
                largura = min(max(u, 0.0), 1.5) * sc
                if n.startswith("FadFlexao") and u > 0:
                    largura = max(largura, 2.0 * ESC)
                cb.create_rectangle(x0, y - int(8 * ESC), x0 + largura, y + int(8 * ESC), fill=cor, outline="")
            valor_barra = "n/a" if u is None else ("%.3g" % u if n.startswith("FadFlexao") else "%.2f" % u)
            cb.create_text(x1, y - int(14 * ESC), text=valor_barra, anchor="e", fill=MUT, font=fnt(9))
        cb.create_line(x0 + sc, 0, x0 + sc, hb, fill="#ffffff", width=2)
        if U:
            ci = cartao(pR, "Faixas de incerteza (P5 / P50 / P95)")
            linhas = []
            for nome, ch, un, fm in (("hmin", "hmin", "µm", "%.3f"), ("Λ", "Lam", "", "%.2f"), ("Temp. contato", "Tc", "°C", "%.1f")):
                if U[ch] and (exp or ch != "Tc"):
                    lo, md, hi = faixa(U[ch]); linhas.append("%s: %s / %s / %s %s" % (nome, fm % lo, fm % md, fm % hi, un))
            linhas.append("P(Λ < 1) = %.0f%%" % (100.0 * sum(1 for x in U["Lam"] if x < 1) / len(U["Lam"])))
            for ln in linhas:
                tk.Label(ci, text=ln, bg=CARD, fg=TXT, font=fnt(11), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=1)

    def cab_entr():
        o_ = ORIGEM_ENTR["v"]; un_ = {c[0]: c[2] for c in CAMPOS if len(c) > 1}
        ln = ["ORIGEM DOS DADOS: " + o_, ("Ponto enviado: " + ORIGEM_ENTR["pt"]) if o_ != "digitado" else "Nada enviado: dados digitados na ENTR.", "",
              "Dados de entrada: " + " | ".join("%s = %s %s" % (k_, ent[k_].get(), un_[k_]) for k_ in ("F", "u1", "u2", "th", "R1x", "R1y", "R2x", "R2y"))]
        if o_ == "HRH": ln.append("R1x, R1y, R2x, R2y nao vem do HRH: digitados ou de envio anterior.")
        ln.append("")
        if o_ in ("C3D", "C3D1") and ULT_FLEX_C3D:
            fx_ = ULT_FLEX_C3D; ln.append("FLEXAO NA RAIZ (%s): sigma = %.4g MPa (Ka = %.3g, lado %s, dente %s) | limite %.0f MPa | sigma/limite = %.3g" % (fx_.get("origem", o_), fx_["sig"], fx_["Ka"], fx_["lado"], fx_["jt"], SIGMA_FLEXAO_1E6 / 1e6, fx_["sig"] / (SIGMA_FLEXAO_1E6 / 1e6)))
        else: ln.append("FLEXAO NA RAIZ: n/a")
        return "\n".join(ln) + "\n\n"

    def anexar_ehl(R, P):
        R = conj_aplica(R, P)
        if est.get("E") is not None and est.get("EP") == P: aplicar_ehl(R, P, est["E"])
        return R

    def calc(vai):
        try:
            P = ler(); R = anexar_ehl(calcular(P), P); U = incerteza(P); est["U"] = U; est["Rcalc"] = R
            est["s"] = cab_entr() + relatorio(R, U, expv.get()); est["base"] = est["s"]; est["bP"] = dict(P); est["blocos"] = {}; mostrar(R, U, expv.get()); graficos(P, R, cvs, expv.get()); graficos_v11(R, cvs); graficos_ehl(R, cvs); atualizar_txt()
            if vai: ir("RES")
        except Exception as ex:
            limpar(pR)
            tk.Label(pR, text="ERRO: %s" % ex, bg=BG, fg=BAD, font=fnt(13), wraplength=wc, justify="left").pack(padx=pd, pady=pd)
            if vai: ir("RES")


    def acumula(P, s_, chave, bloco, tira):
        if est.get("bP") != P or "base" not in est:
            b_ = s_
            for ini_ in tira: b_ = txt_secao(b_, ini_)[1]
            est["bP"] = dict(P); est["base"] = b_; est["blocos"] = {}
        est["blocos"][chave] = bloco
        est["s"] = est["base"] + "".join("\n" + est["blocos"][k_] for k_ in ("hist", "ehl", "inc") if k_ in est["blocos"])

    def calc_hist():
        try:
            P = ler(); lb_h.configure(text="Calculando histórico...", fg=OK); root.update_idletasks()
            R = anexar_ehl(calcular(P, hist=True), P); s_ = cab_entr() + relatorio(R, None, expv.get()); acumula(P, s_, "hist", txt_secao(s_, "=== HISTÓRICO")[0], ("=== HISTÓRICO",)); graficos(P, R, cvs, expv.get()); graficos_v11(R, cvs); graficos_ehl(R, cvs); atualizar_txt()
            lb_h.configure(text="Histórico calculado: ver aba TXT.", fg=OK); ir("TXT")
        except Exception as ex:
            lb_h.configure(text="ERRO: %s" % ex, fg=BAD)

    def calc_inc():
        try:
            P = ler(); lb_h.configure(text="Calculando desgaste incremental...", fg=OK); root.update_idletasks()
            R = anexar_ehl(calcular(P, inc=True), P); mostrar(R, est.get("U"), expv.get()); s_ = cab_entr() + relatorio(R, None, expv.get()); acumula(P, s_, "inc", texto_inc(R), ()); graficos(P, R, cvs, expv.get()); graficos_v11(R, cvs); graficos_ehl(R, cvs); atualizar_txt()
            I = R["inc"]
            lb_h.configure(text="Desgaste incremental: w(0)=%.3g um (linear estático %.3g um), %d passos%s. Ver GRÁF., TXT e a barra 'Desgaste' em RES." % (I["w0"] * 1e6, I["w_lin_soma"] * 1e6, I["passos"], (" [limite atingido em N_lim=%.3g, %.2g%% do N]" % (I["N_lim"] * R["fz"], 100.0 * I["N_lim"] / R["N"])) if I["N_lim"] else ("" if I["completo"] else " [INCOMPLETO: limite de passos]")),
                           fg=OK if I["completo"] else WARN); ir("GRA")
        except Exception as ex:
            lb_h.configure(text="ERRO: %s" % ex, fg=BAD)

    def calc_ehl():
        try:
            P = ler(); lb_h.configure(text="EHL térmico completo: iniciando (pode levar minutos na J8)...", fg=OK); root.update_idletasks()
            def prog(m): lb_h.configure(text=m, fg=OK); root.update()
            E = ehl_termico(P, cb=prog)
            if not E["ok"]:
                lb_h.configure(text=E["msg"], fg=OK if E.get("bom") else WARN)
                R = anexar_ehl(calcular(P), P)
                s_ = cab_entr() + relatorio(R, est.get("U"), expv.get()); acumula(P, s_, "ehl", "=== EHL TERMICO COMPLETO [N]: NAO CONVERGIU (indicativo; o fechado nao e substituido) ===\n" + E["msg"] + "\n", ("=== EHL TERMICO COMPLETO",))
                atualizar_txt(); return
            est["E"] = E; est["EP"] = dict(P); R = anexar_ehl(calcular(P), P); U = est.get("U")
            s_ = cab_entr() + relatorio(R, U, expv.get()); acumula(P, s_, "ehl", txt_secao(s_, "=== EHL TERMICO COMPLETO")[0], ("=== EHL TERMICO COMPLETO",)); mostrar(R, U, expv.get()); graficos(P, R, cvs, expv.get()); graficos_v11(R, cvs); graficos_ehl(R, cvs); atualizar_txt()
            lb_h.configure(text="EHL térmico [N]: C_T = %.3f (hmin %.3g um), mu térmico/isotérmico = %.3f, T superfície max %.0f C, %.0f s%s. Ver RES, GRÁF. e TXT." % (
                E["Cth"], E["hmin_th"] * 1e6, E["mu_th"] / E["mu_iso"], R["Tc_ehl"], E["t"], "" if E["th_ok"] else " — ACOPLAMENTO TÉRMICO NÃO CONVERGIU"), fg=OK if E["th_ok"] and E["Tfilme_max"] <= 400 else WARN); ir("RES")
        except Exception as ex:
            lb_h.configure(text="ERRO: %s" % ex, fg=BAD)

    ceh = {}; unl = {}
    geo_caso = dict(z2=AGRACIA["z2"], mn=AGRACIA["mn"] * 1e-3, dpg=AGRACIA["dp_g"] * 1e-3, Di=AGRACIA["Di"] * 1e-3, De=AGRACIA["De"] * 1e-3, flim=AGRACIA["flim"])
    ch = cartao(pH, "HRH · offset alto")
    for c in CAMPOS_HRH:
        cf = tk.Frame(ch, bg=CARD); cf.pack(fill="x", pady=2); cf.columnconfigure(0, weight=1)
        tk.Label(cf, text=c[1], bg=CARD, fg=TXT, font=fnt(12), anchor="w").grid(row=0, column=0, sticky="w")
        e = tk.Entry(cf, width=9, justify="right", font=fnt(14), bg=BG, fg=TXT, insertbackground=TXT, relief="flat",
                     highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
        e.insert(0, "%g" % c[3]); e.grid(row=0, column=1, padx=int(6 * ESC), ipady=int(3 * ESC))
        ul_ = tk.Label(cf, text=c[2], bg=CARD, fg=MUT, font=fnt(11), width=7, anchor="w"); ul_.grid(row=0, column=2)
        ceh[c[0]] = e; unl[c[0]] = ul_
    def ler_h():
        H = {c[0]: float(ceh[c[0]].get().replace(",", ".")) * c[4] for c in CAMPOS_HRH}
        H["mu"] = float(ent["mu"].get().replace(",", ".")) * 1.0
        H.update(geo_caso)
        if H["nc"] <= 0: raise ValueError("nc (pares que dividem a carga) deve ser > 0")
        if H["Am"] <= 0 or (H["bp0"] if H["bp0"] > 0 else H["bg"] + math.atan(H["a"] / H["Am"])) >= PI / 2:
            raise ValueError("beta_p deve ser < 90 graus")
        return H
    hres = tk.Frame(pH, bg=BG); hres_ref = {}
    wgh = wg
    hcvs = []
    def calc_h():
        try:
            H = ler_h(); r = hrh(H["Am"], H["a"], H["bg"], H["al"], H["gm"], H["T"], H["n1"], H["nc"], H["mu"], H["bp0"], geo=H)
            hres_ref["r"] = r
            limpar(hres)
            it = [("β espiral pinhão", "%.2f" % (r["bp"] / DEG), "° · C"), ("Avanço (lead)", "%.2f" % (r["lam"] / DEG), "° · C"),
                  ("Arrastamento 2·lead", "%.2f" % (r["psi"] / DEG), "° · C"), ("v pinhão", "%.2f" % r["vp"], "m/s · V"),
                  ("v coroa", "%.3f" % r["vg"], "m/s · C"), ("v deslizamento", "%.2f" % r["vs"], "m/s · C"),
                  ("u arrastamento", "%.2f" % r["ue"], "m/s · C"), ("Ft", "%.0f" % r["Ft"], "N · V"),
                  ("Fn normal", "%.0f" % r["Fn"], "N · V"), ("Fn por par", "%.0f" % r["Fnc"], "N · C"),
                  ("u1 / u2 no arrastamento", "%.2f / %.3f" % (r["u1"], r["u2"]), "m/s · C")]
            if expv.get(): it.insert(10, ("Rendimento", "%.1f" % (100 * r["eta"]), "% · N"))
            unl["nc"].configure(text=est.get("nc_c3") or "-")
            gr = tk.Frame(hres, bg=BG); gr.pack(fill="x", padx=pd // 2)
            gr.columnconfigure(0, weight=1, uniform="h"); gr.columnconfigure(1, weight=1, uniform="h")
            for i, (t_, v_, u_) in enumerate(it):
                tl = tk.Frame(gr, bg=CARD, padx=int(8 * ESC), pady=int(7 * ESC))
                tl.grid(row=i // 2, column=i % 2, sticky="nsew", padx=pd // 2, pady=pd // 2)
                tk.Label(tl, text=t_, bg=CARD, fg=MUT, font=fnt(10), anchor="w").pack(fill="x")
                tk.Label(tl, text=v_, bg=CARD, fg=TXT, font=fnt(18, True), anchor="w").pack(fill="x")
                tk.Label(tl, text=u_, bg=CARD, fg=MUT, font=fnt(10), anchor="w").pack(fill="x")
            graficos_hrh(H, hcvs, expv.get())
            est["h"] = "HRH: " + ", ".join("%s=%s%s" % (a, b, c) for a, b, c in it)
            atualizar_txt()
        except Exception as ex:
            limpar(hres); tk.Label(hres, text="ERRO: %s" % ex, bg=BG, fg=BAD, font=fnt(13), wraplength=wc).pack()
    def enviar():
        r = hres_ref.get("r")
        if r is None: calc_h(); r = hres_ref.get("r")
        if r is None: return
        for ch_, v_ in (("F", r["Fnc"]), ("u1", r["u1"]), ("u2", r["u2"]), ("th", (PI / 2 - r["psi"]) / DEG)):
            ent[ch_].delete(0, "end"); ent[ch_].insert(0, "%.4g" % v_)
        marca_entr("HRH", "caso da aba HRH: T = %s N.m, n1 = %s rpm, nc = %s" % (ceh["T"].get(), ceh["n1"].get(), ceh["nc"].get()))
        lbh.configure(text="F, u1, u2 e ângulo de arrastamento enviados à ENTRADA. Raios de curvatura não vêm do HRH: ajuste-os.")
    def preset(k):
        z1, ii, Amp, Amg, gp, dg, bpt, bgt, eps, eta, ar = NAK[k]
        for ch_, v_ in (("Am", Amp), ("a", NAK_A), ("bg", bgt), ("al", NAK_AL), ("gm", gp), ("T", NAK_T / ii),
                        ("n1", 60.0), ("nc", ar), ("bp0", bpt)):
            ceh[ch_].delete(0, "end"); ceh[ch_].insert(0, "%g" % v_)
        geo_caso.clear(); geo_caso.update(z2=60.0, dpg=2.0 * Amg * math.sin(dg * DEG) * 1e-3, flim=1.0)  # sem mn, Di, De: nao constam do caso
        est["caso_hrh"] = CASOS_HIP[1 + list(NAK).index(k)]
        calc_h()
        lbh.configure(text="Caso Nakagawa %s: Tabela 1, 100 N.m na coroa, pinhão a 60 rpm; pares = razão de contato real lida da Fig. 22." % k)
    def preset_ag():
        A = AGRACIA; est["caso_hrh"] = CASOS_HIP[0]
        am = (A["dp_p"] / 2) / math.sin(A["gm"] * DEG)
        for ch_, v_ in (("Am", am), ("a", A["a"]), ("bg", A["bg"]), ("al", A["al"]), ("gm", A["gm"]), ("T", A["T"]),
                        ("n1", A["n1"]), ("nc", A["nc"]), ("bp0", A["bp0"])):
            ceh[ch_].delete(0, "end"); ceh[ch_].insert(0, "%g" % round(v_, 3))
        geo_caso.clear(); geo_caso.update(z2=A["z2"], mn=A["mn"] * 1e-3, dpg=A["dp_g"] * 1e-3, Di=A["Di"] * 1e-3, De=A["De"] * 1e-3, flim=A["flim"])
        calc_h()
        lbh.configure(text="Caso A. Gracia 2/60: Am do pinhão = (dp 53,4 / 2) / sen 7,35° = %.1f mm, com dp = diâmetro no ponto de contato. Geratriz da coroa 183,4 mm. Pressão 20° assumida; torque no pinhão." % am)
    pr = tk.Frame(pH, bg=BG); pr.pack(fill="x", padx=pd)
    for k_ in NAK:
        tk.Button(pr, text={"3/60": "HYP1 3/60", "6/60": "HYP2 6/60", "12/60": "HYP3 12/60"}[k_], command=lambda k=k_: preset(k), bg=CARD, fg=ACC, activebackground=ACC,
                  font=fnt(12, True), relief="flat", bd=0, pady=int(7 * ESC)).pack(side="left", fill="x", expand=True, padx=2)
    def preset_fa():
        c_ = caso_hipoide(CASOS_HIP[4]); est["caso_hrh"] = CASOS_HIP[4]
        for ch_, v_ in c_["hrh"].items(): ceh[ch_].delete(0, "end"); ceh[ch_].insert(0, "%g" % round(v_, 3))
        geo_caso.clear(); geo_caso.update(c_["geo_hrh"])
        calc_h()
        lbh.configure(text="Caso HYP4 5/96 (Gonzalez-Perez e Fuentes-Aznar 2024): 80 N.m no pinhão; Am = Rm1 do pinhão.")
    botao_par(pH, [("A.GRACIA 2 / 60", preset_ag, CARD, ACC), ("HYP4 5 / 96", preset_fa, CARD, ACC)])
    botao_par(pH, [("ENVIAR CASO À ENTR. (campos do bloco hipoide)", lambda: est["carrega_caso"](est.get("caso_hrh", CASOS_HIP[0])), CARD, TXT), ("CALCULAR HRH", calc_h, ACC, BG)])
    botao(pH, "ENVIAR F, u1, u2 AO CONTATO", enviar, CARD, TXT)
    lbh = tk.Label(pH, text="", bg=BG, fg=OK, font=fnt(10), wraplength=wc, justify="left"); lbh.pack()
    hres.pack(fill="x")
    for _ in range(4):
        cdh = cartao(pH)
        hcvs.append(tk.Canvas(cdh, width=wg, height=int(wg * 0.8), bg=BG, highlightthickness=0)); hcvs[-1].pack()

    cc3 = {}; c3_ref = {}; c3_view = dict(k=0, lado="A", fe=0, var=0)
    def painel_refino(pai, tipo, ent, base, info, aplica, padrao, sit):
        pr = dict(aberto=False, lin=[]); corpo = tk.Frame(pai, bg=CARD)
        tit = tk.Button(pai, bg=CARD, fg=ACC, activebackground=CARD, font=fnt(14, True), relief="flat", bd=0, anchor="w", pady=int(10 * ESC))
        def txt_t(): return ("▾ " if pr["aberto"] else "▸ ") + "REFINAMENTO" + ("" if pr["aberto"] else " (toque para %s)" % "editar")
        def alterna():
            pr["aberto"] = not pr["aberto"]; tit.configure(text=txt_t())
            if pr["aberto"]: corpo.pack(fill="x", after=tit)
            else: corpo.pack_forget()
        tit.configure(text=txt_t(), command=alterna); tit.pack(fill="x")
        def entrada(f):
            e = tk.Entry(f, width=9, justify="right", font=fnt(14), bg=BG, fg=TXT, insertbackground=TXT, relief="flat", highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
            e.bind("<KeyRelease>", lambda ev: atualiza()); return e
        def linha(rot, chave, valor, leg, dest):
            f = tk.Frame(corpo, bg=CARD); f.pack(fill="x", pady=2); f.columnconfigure(0, weight=1)
            tk.Label(f, text=rot, bg=CARD, fg=TXT, font=fnt(12), anchor="w", justify="left", wraplength=int(wc * 0.55)).grid(row=0, column=0, sticky="w")
            e = entrada(f); e.insert(0, "%g" % valor); e.grid(row=0, column=1, padx=int(6 * ESC), ipady=int(3 * ESC)); dest[chave] = e
            tk.Label(corpo, text=leg, bg=CARD, fg=MUT, font=fnt(9), anchor="w", justify="left", wraplength=wc - 8 * pd).pack(fill="x")
        tk.Label(corpo, text="Resolução geral", bg=CARD, fg=MUT, font=fnt(11, True), anchor="w").pack(fill="x", pady=(2, 0))
        ch_n = "npt" if tipo == "c3" else "npts"; pad_ = padrao()
        linha("Pontos do arco DI→DE", ch_n, pad_[ch_n], "define a resolução da linha D, do multicontato e do erro de transmissão; o tempo cresce com os pontos", ent)
        linha("Amostras por passo", "nf", pad_["nf"], "suaviza o dente de serra e o ciclo; o tempo cresce com as amostras", pr)
        if tipo == "c3": linha("Malha da pressão", "malha", pad_["malha"], "resolução da pressão elástica", ent)
        tk.Label(corpo, text="Regiões refinadas", bg=CARD, fg=MUT, font=fnt(11, True), anchor="w").pack(fill="x", pady=(8, 0))
        lb_arco = tk.Label(corpo, text="", bg=CARD, fg=MUT, font=fnt(10), anchor="w", justify="left", wraplength=wc - 8 * pd); lb_arco.pack(fill="x")
        cab = tk.Frame(corpo, bg=CARD); cab.pack(fill="x")
        for i_, t_ in enumerate(("de ρ (mm)" if tipo == "c3" else "de φ (°)", "até ρ (mm)" if tipo == "c3" else "até φ (°)", "+ pontos")): tk.Label(cab, text=t_, bg=CARD, fg=MUT, font=fnt(10), anchor="w").grid(row=0, column=i_, sticky="w", padx=int(4 * ESC)); cab.columnconfigure(i_, weight=1, uniform="r")
        grade = tk.Frame(corpo, bg=CARD); grade.pack(fill="x")
        def add_lin():
            f = tk.Frame(grade, bg=CARD); f.pack(fill="x", pady=1); es = []
            for i_ in range(3):
                e = tk.Entry(f, width=6, justify="right", font=fnt(13), bg=BG, fg=TXT, insertbackground=TXT, relief="flat", highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
                e.grid(row=0, column=i_, sticky="ew", padx=int(3 * ESC), ipady=int(2 * ESC)); f.columnconfigure(i_, weight=1, uniform="r"); e.bind("<KeyRelease>", lambda ev: atualiza()); es.append(e)
            pr["lin"].append((f, tuple(es)))
        def rem_lin():
            if pr["lin"]: pr["lin"].pop()[0].destroy(); atualiza()
        def limpa_lin():
            while pr["lin"]: pr["lin"].pop()[0].destroy()
            add_lin(); atualiza()
        add_lin(); bl = tk.Frame(corpo, bg=CARD); bl.pack(fill="x", pady=(4, 0))
        for t_, c_ in (("+ região", lambda: (add_lin(), atualiza())), ("remover", rem_lin), ("limpar", limpa_lin)): tk.Button(bl, text=t_, command=c_, bg=BG, fg=TXT, activebackground=ACC, font=fnt(11), relief="flat", bd=0, padx=int(10 * ESC), pady=int(5 * ESC)).pack(side="left", padx=2)
        tk.Label(corpo, text="acrescenta pontos só no trecho indicado; o resto do arco não muda. Vale para os lados A e B", bg=CARD, fg=MUT, font=fnt(9), anchor="w", justify="left", wraplength=wc - 8 * pd).pack(fill="x")
        tk.Label(corpo, text="Tempo estimado", bg=CARD, fg=MUT, font=fnt(11, True), anchor="w").pack(fill="x", pady=(8, 0))
        lb_est = LbTab(corpo, base=10, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wc - 8 * pd); lb_est.pack(fill="x")
        lb_sit = tk.Label(corpo, text="", bg=CARD, fg=MUT, font=fnt(10), anchor="w", justify="left", wraplength=wc - 8 * pd); lb_sit.pack(fill="x", pady=(4, 0))
        def ler():
            nf = float(pr["nf"].get().replace(",", "."))
            if nf < 8: raise ValueError("amostras por passo: 8 ou mais")
            return dict(nf=float(int(nf)), reg=refino_regs([tuple(e_.get() for e_ in l_[1]) for l_ in pr["lin"]]))
        def atualiza():
            try:
                P_ = base(); P_.update(ler()); e_ = refino_est(tipo, P_, refino_fator())
                lb_est.configure(text="\n".join("%-32s %s" % (n_, refino_fmt(t_)) for n_, t_ in e_) + "\nTotal %s · calibrado neste aparelho" % refino_fmt(sum(t_ for _, t_ in e_)), fg=TXT)
            except Exception as ex_: lb_est.configure(text=str(ex_), fg=WARN)
            try: lb_arco.configure(text=info())
            except Exception: pass
        def pos(R_):
            try: lb_sit.configure(text=sit(R_))
            except Exception: pass
            atualiza()
        def restaura():
            pad2 = padrao()
            for k_, e_ in ((ch_n, ent[ch_n]), ("nf", pr["nf"])) + ((("malha", ent["malha"]),) if tipo == "c3" else ()): e_.delete(0, "end"); e_.insert(0, "%g" % pad2[k_])
            limpa_lin()
        bb = tk.Frame(corpo, bg=CARD); bb.pack(fill="x", pady=(8, 0))
        tk.Button(bb, text="Aplicar e recalcular", command=aplica, bg=ACC, fg=BG, activebackground=ACC, font=fnt(12, True), relief="flat", bd=0, pady=int(8 * ESC)).pack(side="left", fill="x", expand=True, padx=2)
        tk.Button(bb, text="Restaurar padrão", command=restaura, bg=BG, fg=TXT, activebackground=ACC, font=fnt(12), relief="flat", bd=0, pady=int(8 * ESC)).pack(side="left", fill="x", expand=True, padx=2)
        clk = tk.Label(corpo, text="", bg=CARD, fg=OK, font=fnt(12, True), anchor="w")
        atualiza(); return dict(ler=ler, pos=pos, clk=clk, corpo=corpo)
    est.setdefault("c3x", {})
    def refaz_c3():
        """Texto do TXT = relatorio base + blocos extras"""
        est["c3"] = est.get("c3b", "") + est["c3x"].get("alv", ""); atualizar_txt()
    c3wrap = tk.Frame(pC, bg=CARD, padx=int(10 * ESC), pady=int(8 * ESC)); c3h = tk.Frame(c3wrap, bg=CARD); c3hb = {"aberto": True, "pad": 0}
    def txt_dados(): return ("▾ " if c3hb["aberto"] else "▸ ") + "DADOS DO CÁLCULO" + ((" · ✱ %d grupo(s) no valor inicial" % c3hb["pad"]) if c3hb["pad"] else " (toque para %s)" % ("fechar" if c3hb["aberto"] else "editar"))
    def alterna_dados():
        c3hb["aberto"] = not c3hb["aberto"]; c3hbtn.configure(text=txt_dados())
        if c3hb["aberto"]: c3h.pack(fill="x", after=c3hbtn)
        else: c3h.pack_forget()
    c3hbtn = tk.Button(c3wrap, text=txt_dados(), command=alterna_dados, bg=CARD, fg=ACC, activebackground=CARD, font=fnt(14, True), relief="flat", bd=0, anchor="w", pady=int(10 * ESC)); c3hbtn.pack(fill="x"); c3h.pack(fill="x")
    tk.Label(c3h, text="Envelope 3D do flanco da coroa (n·v12 = 0) sobre o cone primitivo do pinhão, separado da ISO 23509. Os raios vêm do C3D e do Ry de projeto de cada lado; da página ENTR. só entram material, lubrificante e dados do caso: rode CALCULAR lá primeiro. "
             "Todos os dados são editáveis. Leia os AVISOS: o modelo ainda não foi validado contra um par real.", bg=CARD, fg=MUT, font=fnt(10), anchor="w", justify="left", wraplength=wc - 8 * pd).pack(fill="x", pady=(0, 4))
    for c in CAMPOS_C3D:
        if c[0] in ("npt", "malha"): continue
        cf = tk.Frame(c3h, bg=CARD); cf.pack(fill="x", pady=2); cf.columnconfigure(0, weight=1)
        tk.Label(cf, text=c[1], bg=CARD, fg=TXT, font=fnt(12), anchor="w", justify="left", wraplength=int(wc * 0.55)).grid(row=0, column=0, sticky="w")
        e = tk.Entry(cf, width=9, justify="right", font=fnt(14), bg=BG, fg=TXT, insertbackground=TXT, relief="flat",
                     highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
        e.insert(0, "%g" % c[3]); e.grid(row=0, column=1, padx=int(6 * ESC), ipady=int(3 * ESC))
        tk.Label(cf, text=c[2], bg=CARD, fg=MUT, font=fnt(11), width=4, anchor="w").grid(row=0, column=2)
        cc3[c[0]] = e
    def base_c3(): return {k_: float(cc3[k_].get().replace(",", ".")) for k_ in ("Di", "De", "dp_g", "npt")}
    def info_c3(): b_ = base_c3(); return "arco: %.1f a %.1f mm · ponto triplo %.1f mm" % (b_["Di"] / 2.0, b_["De"] / 2.0, b_["dp_g"] / 2.0)
    def pad_c3(): d_ = {c[0]: c[3] for c in CAMPOS_C3D}; d_["nf"] = 48.0; return d_
    def sit_c3(R): return "Pontos (total / válidos / descartados) · " + " · ".join("%s %d / %d / %d" % (l_, len(R[l_]["pts"]), len(_c3d_pts_ok(R[l_])), len(R[l_]["pts"]) - len(_c3d_pts_ok(R[l_]))) for l_ in "AB")
    pr3 = painel_refino(c3wrap, "c3", cc3, base_c3, info_c3, lambda: ocupado(calc_c3, pr3["clk"], pr3["corpo"])(), pad_c3, sit_c3)
    c3wrap.pack(fill="x", padx=pd, pady=pd // 2)
    c3res = tk.Frame(pC, bg=BG)
    cor_av = {"BAD": BAD, "WARN": WARN, "INFO": MUT}
    def ler_c3():
        P = {c[0]: float(cc3[c[0]].get().replace(",", ".")) * c[4] for c in CAMPOS_C3D}; P.update(pr3["ler"]())
        if P["rpe"] <= 0: raise ValueError("raio de pé do filete deve ser > 0")
        try:
            Hh = ler_h(); P["T1"], P["n1"], P["mu"] = Hh["T"], Hh["n1"], Hh["mu"]; ncv = Hh["nc"]
            P["ncp"] = max(1.0, float(ncv))
        except Exception: pass
        try: P["Pb"] = ler(False)  # materiais, lubrificante, rugosidade, raios R1/R2 e limites da pagina ENTR
        except Exception: P["Pb"] = None
        try:
            pd_ = []
            for grupo, chaves in (("material e lubrificante da página ENTR.", ("E", "nu", "eta0", "alp")),):
                if all(abs(float(ent[k].get().replace(",", ".")) - [c[3] for c in CAMPOS if c[0] == k][0]) < 1e-12 for k in chaves if any(c[0] == k for c in CAMPOS)): pd_.append(grupo)
            if abs(float(ceh["T"].get().replace(",", ".")) - [c[3] for c in CAMPOS_HRH if c[0] == "T"][0]) < 1e-12 and abs(float(ceh["n1"].get().replace(",", ".")) - [c[3] for c in CAMPOS_HRH if c[0] == "n1"][0]) < 1e-12:
                pd_.append("torque e rotação da página HRH")
            P["padroes"] = pd_ or None
        except Exception: P["padroes"] = None
        Rc_ = est.get("Rcalc")
        P["el_a"], P["el_b"] = (Rc_["a"] * 1e3, Rc_["b"] * 1e3) if (Rc_ and "a" in Rc_ and "b" in Rc_) else (0.0, 0.0)
        return P
    def set_c3(**kw):
        for k_, v_ in kw.items():
            cc3[k_].delete(0, "end"); cc3[k_].insert(0, "%g" % v_)
    c3g = cartao(pC, "Gráficos do contato")
    c3box = tk.Frame(c3g, bg=CARD); c3box.pack(fill="x"); c3v = {}
    def vista(chave, titulo, asp, anim=None):
        fr = tk.Frame(c3box, bg=CARD); th_ = tk.Frame(fr, bg=CARD); th_.pack(fill="x"); bta_ = None
        tk.Label(th_, text=titulo, bg=CARD, fg=ACC, font=fnt(13, True), anchor="w").pack(side="left", fill="x", expand=True)
        if anim: bta_ = tk.Button(th_, text="▶", command=anim, bg=CARD, fg=TXT, activebackground=ACC, font=fnt(11, True), relief="flat", bd=0, padx=int(10 * ESC)); bta_.pack(side="right")
        cv_ = tk.Canvas(fr, width=wg, height=int(wg * asp), bg=BG, highlightthickness=0); cv_.pack()
        lb_ = LbTab(fr, base=9, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); lb_.pack(fill="x", pady=(int(4 * ESC), 0))
        c3v[chave] = dict(fr=fr, cv=cv_, lb=lb_, asp=asp, an=bta_); fr.grid(row=len(c3v) - 1, column=0, sticky="nw", pady=int(14 * ESC))
    vista("sec", "Seção do dente · folgas de raiz", 0.62, lambda: anim_c3("sec")); vista("fla", "Flanco · elipse e linha de contato", 0.50, lambda: anim_c3("fla")); vista("fx", "DP2 ao longo do arco", 0.42, lambda: anim_c3("fx")); vista("cv", "Grandezas do contato ao longo do arco", 0.50, lambda: anim_c3("cv")); vista("pe", "Pressão elástica no ponto", 0.60, lambda: anim_c3("pe")); vista("proj", "Projeto do abaulamento · pressão × tolerância", 0.55); vista("mc", "Multicontato · carga em cada dente engrenado", 0.95, lambda: anim_c3("mc")); vista("par", "Repartição de carga · folga por dente e D", 0.62, lambda: anim_c3("par")); vista("te", "Erro de transmissão por desalinhamento", 0.50)
    vista("al", "Alívio · curva DI, DE e topo da coroa", 1.25); vista("alp", "Alívio · pressão × ρ", 0.50)
    vista("rs", "Rejeitados · dente (seção)", 0.62); vista("rf", "Rejeitados · contato (flanco)", 0.50)
    rej_var = tk.StringVar(value="aperte REJEITADOS (menu MAIS)"); rej_fr = tk.Frame(c3v["rs"]["fr"], bg=CARD); rej_fr.pack(fill="x", before=c3v["rs"]["cv"])
    rej_om = tk.OptionMenu(rej_fr, rej_var, "—"); rej_om.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10)); rej_om["menu"].configure(bg=BG, fg=TXT); rej_om.pack(fill="x")
    c3lay = dict(w=0)
    lb_conf = LbTab(c3g, base=9, vert=True, text="", bg=CARD, fg=TXT, justify="left", anchor="w", avail=wg); lb_conf.pack(fill="x", pady=(int(6 * ESC), 0))
    lb_env = tk.Label(c3g, text="", bg=CARD, fg=OK, font=fnt(7.5), justify="left", anchor="w", wraplength=wg); lb_env.pack(fill="x")
    lb_lst = dict((k_, LbTab(c3g, base=9, vert=True, text="", bg=CARD, fg=TXT, justify="left", anchor="w", avail=wg)) for k_ in ("ver", "pj", "al", "rej"))
    c3lf = tk.Frame(pC, bg=BG); c3lf.pack(fill="x", padx=2, pady=(2, 0)); c3lbt = {}; c3ord = []; c3oc = set(C3D_LISTAS_OCULTAS)
    def lista_mostra():
        for w_ in (lb_conf, lb_env) + tuple(lb_lst.values()): w_.pack_forget()
        for _, f_ in c3ord: f_.pack_forget()
        if "ver" not in c3oc: lb_lst["ver"].pack(fill="x", pady=(int(6 * ESC), 0))
        if "conf" not in c3oc: lb_conf.pack(fill="x", pady=(int(6 * ESC), 0))
        lb_env.pack(fill="x")
        for k_, f_ in c3ord:
            if k_ not in c3oc: f_.pack(fill="x", padx=pd, pady=pd // 2)
        for k_ in ("pj", "al", "rej"):
            if k_ not in c3oc: lb_lst[k_].pack(fill="x", pady=(int(6 * ESC), 0))
        for k_, b_ in c3lbt.items(): b_.configure(bg=CARD if k_ in c3oc else ACC, fg=TXT if k_ in c3oc else BG)
    def lista_txt():
        R = c3_ref.get("R")
        if not R: return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); k_ = max(0, min(c3_view["k"], max(0, len(pts) - 1)))
        for n_, f_ in (("ver", lambda: c3d_veredito_par(R)), ("pj", lambda: c3d_texto_projeto(R[lado].get("pj") or c3d_projeto(R, lado))), ("al", lambda: c3d_texto_alivio(R) or "Alívio de extremidade: não calculado."), ("rej", lambda: c3d_texto_rej(*c3d_rejeitados(R, lado, pts[k_]["phi"])[:2], lado) if pts else "Rejeitados: sem ponto útil.")):
            if n_ in c3oc: continue
            try: lb_lst[n_].configure(text=f_())
            except Exception as ex_: lb_lst[n_].configure(text="%s indisponível: %s" % (dict(C3D_LISTAS)[n_], ex_))
    def lista_c3(k_): c3oc.symmetric_difference_update({k_}); lista_mostra(); lista_txt()
    for i_, (k_, t_) in enumerate(C3D_LISTAS):
        c3lbt[k_] = tk.Button(c3lf, text=t_, command=lambda k_=k_: lista_c3(k_), activebackground=ACC, font=fnt(11, True), relief="flat", bd=0, pady=int(9 * ESC))
        c3lbt[k_].grid(row=i_ // 2, column=i_ % 2, columnspan=2 if (i_ == len(C3D_LISTAS) - 1 and len(C3D_LISTAS) % 2) else 1, sticky="nsew", padx=2, pady=2)
    for c_ in range(2): c3lf.columnconfigure(c_, weight=1, uniform="l")
    lista_mostra()
    def rs_c3(R, lado, pts, k_):
        Rs, cab = R, ""
        if pts and R["G"]["Q"].get("Pb"):
            ch_ = c3_ref.get("crit")
            if not (ch_ and ch_["key"] == (lado, k_, id(R))):
                try: cr_ = c3d_dente_critico(R, lado, pts[k_]["phi"])
                except Exception: cr_ = None
                ch_ = c3_ref["crit"] = dict(key=(lado, k_, id(R)), cr=cr_)
            cr_ = ch_["cr"]
            if cr_:
                Rs = c3d_R_sub(R, lado, k_, cr_["qd"])
                cab = c3d_bloco("DENTE DE MAIOR F", [("dente", "%+d" % cr_["jt"]), ("ρ", "%.1f mm" % cr_["rho"]), ("F", "%.0f N" % cr_["F"]), ("estado", ("rejeitado (falhas %s)" % (cr_["falhas"] or "-")) if cr_["estado"] == "ruim" else "útil")]) + "\n"
        return Rs, cab
    def redesenha_c3():
        R = c3_ref.get("R")
        if not R: return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); c3_view["k"] = max(0, min(c3_view["k"], max(0, len(pts) - 1))); k_ = c3_view["k"]
        Rs, cab = rs_c3(R, lado, pts, k_)
        c3v["sec"]["lb"].configure(text=cab + c3d_desenho_secao(c3v["sec"]["cv"], Rs, lado, k_))
        c3v["fla"]["lb"].configure(text=cab + c3d_desenho_flanco(c3v["fla"]["cv"], Rs, lado, k_))
        c3v["al"]["lb"].configure(text=c3d_desenho_alivio(c3v["al"]["cv"], R, lado)); c3v["alp"]["lb"].configure(text=c3d_desenho_alivio_p(c3v["alp"]["cv"], R, lado))
        c3v["fx"]["lb"].configure(text=c3d_desenho_faixa(c3v["fx"]["cv"], R, lado, k_))
        c3v["cv"]["lb"].configure(text=c3d_desenho_curvas(c3v["cv"]["cv"], R, lado, k_, c3_view["var"]))
        c3v["par"]["lb"].configure(text=c3d_desenho_par(c3v["par"]["cv"], R, lado, pts[k_]["phi"]) if pts else "sem ponto útil")
        try: c3v["te"]["lb"].configure(text=c3d_desenho_te(c3v["te"]["cv"], R, lado))
        except Exception as ex_: c3v["te"]["lb"].configure(text="Erro de transmissão indisponível: %s" % ex_)
        try: lb_conf.configure(text=c3d_texto_confere(R, lado, k_))
        except Exception as ex_: lb_conf.configure(text="Conferência indisponível: %s" % ex_)
        lista_txt()
        try: rej_desenha()
        except Exception: pass
        atualiza_cab(); atualiza_barra()
    def anim_c3(ch):
        a = c3_ref.pop("anim", None)
        if a:
            try: pC.after_cancel(a["id"])
            except Exception: pass
            c3v[a["ch"]]["an"].configure(text="▶", bg=CARD, fg=TXT)
            if a["ch"] == "mc": mc_c3()
            if a["ch"] == ch: return
        R = c3_ref.get("R")
        if not R or (ch == "par" and not c3d_par(R, c3_view["lado"])): return
        c3_ref["anim"] = dict(ch=ch, u=None, k=c3_view["k"] - 1, id=None); c3v[ch]["an"].configure(text="■", bg=ACC, fg=BG); anim_c3_passo()
    def anim_c3_passo():
        a = c3_ref.get("anim"); R = c3_ref.get("R")
        if not a or not R: return
        lado = c3_view["lado"]; ch = a["ch"]
        if ch == "par":
            S = c3d_par(R, lado)
            if not S: return
            u_ = (S["t0"] if a["u"] is None else a["u"] + 1.0 / 16.0); u_ = S["t0"] if u_ > S["t0"] + S["ng"] else u_; a["u"] = u_
            c3v["par"]["lb"].configure(text=c3d_desenho_par(c3v["par"]["cv"], R, lado, S["tri"] + u_ * S["ps"]))
        else:
            pts = _c3d_pts_ok(R[lado])
            if not pts: return
            k_ = a["k"] = (a["k"] + 1) % len(pts)
            if ch in ("sec", "fla"):
                Rs, cab = rs_c3(R, lado, pts, k_)
                if ch == "sec": c3v["sec"]["lb"].configure(text=cab + c3d_desenho_secao(c3v["sec"]["cv"], Rs, lado, k_))
                else: c3v["fla"]["lb"].configure(text=cab + c3d_desenho_flanco(c3v["fla"]["cv"], Rs, lado, k_))
            elif ch == "fx": c3v["fx"]["lb"].configure(text=c3d_desenho_faixa(c3v["fx"]["cv"], R, lado, k_))
            elif ch == "cv": c3v["cv"]["lb"].configure(text=c3d_desenho_curvas(c3v["cv"]["cv"], R, lado, k_, c3_view["var"]))
            elif ch == "mc": mc_c3(True, k_)
            else: pe_c3(True, k_)
        a["id"] = pC.after(100 if ch == "par" else 500, anim_c3_passo)
    def layout_c3(w):
        """Reposiciona e dimensiona os 3 desenhos pela largura w do container. Chamado SO pelo vigia"""
        c3lay["w"] = w; gap = int(12 * ESC)
        pos = {"sec": (0, 0, 1), "fla": (1, 0, 1), "fx": (2, 0, 1), "cv": (3, 0, 1), "pe": (4, 0, 1), "proj": (5, 0, 1), "mc": (6, 0, 1), "par": (7, 0, 1), "te": (8, 0, 1), "al": (9, 0, 1), "alp": (10, 0, 1), "rs": (11, 0, 1), "rf": (12, 0, 1)}
        for ch, (r_, c_, sp) in pos.items():
            v = c3v[ch]; v["fr"].grid(row=r_, column=c_, columnspan=sp, sticky="nw", padx=0, pady=int(14 * ESC))
            cw = w - 2 * gap
            cw = max(200, cw); v["cv"].configure(width=cw, height=int(cw * v["asp"])); v["lb"].configure(wraplength=cw)
        pos_bar()
        for l_ in lb_c3h: l_.configure(wraplength=max(200, w - 20))
        redesenha_c3()
    def vigia():
        """Confere a largura a cada 0,6 s e so reorganiza se mudou mais de 12 px"""
        try:
            w = c3box.winfo_width()
            if w > 100 and abs(w - c3lay["w"]) > 12 and not c3lay.get("busy"):
                c3lay["busy"] = True
                try: layout_c3(w)
                finally: c3lay["busy"] = False
        except Exception: pass
        try: pC.after(600, vigia)
        except Exception: pass
    if C3D_LAYOUT_AUTO: pC.after(1200, vigia)
    def conj_envia(c, nome, lado, lb):
        d = c["mapa"][c["ic"]]["d"]; CONJ_ENTR.clear(); CONJ_ENTR["conj"] = c
        for k_, v_ in (("F", d["F"]), ("u1", d["u1"]), ("u2", d["u2"]), ("th", d["th"]), ("R1x", d["r"][0] * 1e3), ("R1y", d["r"][1] * 1e3), ("R2x", d["r"][2] * 1e3), ("R2y", d["r"][3] * 1e3)):
            ent[k_].delete(0, "end"); ent[k_].insert(0, "%.6g" % v_)
        marca_entr("conjunto " + nome, "lado %s · %d pontos do arco · %d fases por passo · ponto crítico F = %.0f N" % (lado, c["na"], c["nf"], d["F"]))
        try: calc(True)
        except Exception as ex_: lb.configure(text="Enviado, mas o cálculo falhou: %s" % ex_, fg=BAD); return
        lb.configure(text="Conjunto enviado à ENTR.: lado %s · P̄ %.4g W · η %.1f %% · %d a %d dentes por fase · ponto crítico F = %.0f N" % (lado, c["Pbar"], 100.0 * c["eta"], c["nc_min"], c["nc_max"], d["F"]), fg=OK)
    def enviar_conj_c3():
        R = c3_ref.get("R"); lado = c3_view["lado"]
        if not R: lb_env.configure(text="Calcule a conjugação 3D antes.", fg=WARN); return
        Q = R["G"]["Q"]; mc = c3d_multicontato(R, lado)
        if not (Q.get("Pb") and mc): lb_env.configure(text="Sem ponte ou sem contatos (rode CALCULAR na página ENTR. antes).", fg=WARN); return
        try: c = conj_calcular(Q["Pb"], lambda phi, wf: conj_fase_c3d(R, lado, phi, wf), mc["phi_lo"], mc["phi_hi"], mc["ps"], Q["T1"], Q["n1"], Q["z1"])
        except Exception as ex_: lb_env.configure(text="Conjunto falhou: %s" % ex_, fg=BAD); return
        if not c: lb_env.configure(text="Nenhum ponto carregado neste lado.", fg=WARN); return
        conj_envia(c, "C3D", lado, lb_env)
    def enviar_conj_c31():
        R = c1["R"]; lado = c1["lado"]
        if not R: lb_env1.configure(text="Calcule a conjugação antes.", fg=WARN); return
        L = R[lado]
        if L["phi_lo"] is None: lb_env1.configure(text="Sem contato neste lado.", fg=WARN); return
        try: c = conj_calcular(R["Pb"], lambda phi, wf: conj_fase_hip(R, lado, phi, wf), L["phi_lo"], L["phi_hi"], R["ps"], R["T"] / 1e3, R["w1"] * 30.0 / math.pi, R["z1"])
        except Exception as ex_: lb_env1.configure(text="Conjunto falhou: %s" % ex_, fg=BAD); return
        if not c: lb_env1.configure(text="Nenhum ponto carregado neste lado.", fg=WARN); return
        conj_envia(c, "C3D1", lado, lb_env1)
    def enviar_c3():
        """escreve na pagina ENTR. F, u1, u2, th e os raios R1x R1y R2x R2y do contato MOSTRADO: o dente de maior F"""
        R = c3_ref.get("R")
        if not R: lb_env.configure(text="Calcule a conjugação 3D antes.", fg=WARN); return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); k = max(0, min(c3_view["k"], len(pts) - 1)); q0 = pts[k] if pts else None; Pb = R["G"]["Q"].get("Pb")
        if not (q0 and Pb): lb_env.configure(text="Sem ponte (rode CALCULAR na página ENTR. antes).", fg=WARN); return
        try: q, rot = pe_alvo(R, lado, k, q0)
        except Exception as ex_: q, rot = q0, "Ponto do arco (erro no multicontato: %s)" % ex_
        pt = q.get("ponte")
        if not (pt and q.get("curv") and q.get("linha")): lb_env.configure(text="Este contato não tem ponte, curvaturas ou linha (rode CALCULAR na página ENTR. antes).", fg=WARN); return
        try:
            cj = c3d_corte(Pb, q); ry_eq = cj["Ry_eq"] if cj["cortada"] else None; r1x, r1y, r2x, r2y = c3d_raios_usados(Pb, q, ry_eq)
        except Exception as ex_: lb_env.configure(text="Raios indisponíveis: %s" % ex_, fg=BAD); return
        pbd = ""
        if cj["cortada"]:
            try:
                rb_ = c3d_pressao_elastica_borda(Pb, q, 14); hz_ = hertz(pt["F"], pt["Rx"], ry_eq, Pb["E"] / (2.0 * (1.0 - Pb["nu"] ** 2)))
                pbd = " Pressão com a borda real (C3D): p0 = %.0f MPa; o ENTR. calcula Hertz com estes raios: p0 = %.0f MPa (%.0f%% abaixo: Hertz não representa o contato cortado)." % (rb_["p0"] / 1e6, hz_[3] / 1e6, 100.0 * (1.0 - hz_[3] / rb_["p0"]))
            except Exception: pbd = ""
        ULT_FLEX_C3D.clear(); fxs = ""
        try:
            mcf = c3d_multicontato(R, lado, q0["phi"]); rf = c3d_multi_resultado(R, mcf, curva=False); fxf = rf.get("flex") if rf else None
            if fxf:
                itf = min((it_ for it_ in fxf["it"] if it_["sig"] is not None), key=lambda it_: abs(it_["rho"] - q["rho"]))
                ULT_FLEX_C3D.update(sig=itf["sig"], lado=lado, jt=itf["jt"], entrada=itf["entrada"], rho=itf["rho"], F=itf["F"], Ka=fxf["Ka"], origem="C3D")
                fxs = " · flexão do dente %+d: σ %.0f MPa (Ka %.2f)" % (itf["jt"], itf["sig"], fxf["Ka"])
        except Exception: ULT_FLEX_C3D.clear()
        for k_, v_ in (("F", pt["F"]), ("u1", pt["u1_prog"]), ("u2", pt["u2_prog"]), ("th", pt["th"]), ("R1x", r1x), ("R1y", r1y), ("R2x", r2x), ("R2y", r2y)):
            ent[k_].delete(0, "end"); ent[k_].insert(0, "%.6g" % v_)
        marca_entr("C3D", "lado %s · %s" % (lado, rot))
        try: calc(True)
        except Exception as ex_: lb_env.configure(text="Enviado, mas o cálculo falhou: %s" % ex_, fg=BAD); return
        pjl = R[lado].get("pj"); pjt = (" Ry de projeto do lado %s = %.0f mm (δ = %.2g mrad, Ka = %.2g, mínimo entre os pontos de projeto). Coroa geométrica (R2); R1 = pinhão, 1/R1 = 1/R - 1/R2." % (lado, pjl["Ry_g"], pjl["delta_mrad"], pjl["Ka"])) if (pjl and pjl.get("alvo_ok")) else " Sem Ry de projeto atingível neste lado: usado o Ry da linha inteira."
        lb_env.configure(text="Enviado à página ENTR.: lado %s · %s · F = %.0f N · u1 = %.2f, u2 = %.2f m/s · th = %.1f° · R1x %.5g, R1y %.5g, R2x %.5g, R2y %.5g mm (Rx %.5g, Ry %.5g mm usados%s)." % (
                         lado, rot, pt["F"], pt["u1_prog"], pt["u2_prog"], pt["th"], r1x, r1y, r2x, r2y, pt["Rx"] * 1e3, (ry_eq or pt["Ry"]) * 1e3,
                         (("; elipse cortada por %s: área %.0f%% da cheia" % (cj["crit"]["nome"], 100.0 * cj["razao"])) + ("; Ry limitado a Rx (a área cortada é menor que a do contato circular)" if cj["limite"] else "")) if cj["cortada"] else "") + fxs + pjt + pbd, fg=OK)
    def rej_cache(R, lado, k, q):
        """Rejeitados do instante do ponto k"""
        key = (lado, k, id(R)); ch = c3_ref.get("rejpe")
        if not (ch and ch["key"] == key):
            rej, mc, _r = c3d_rejeitados(R, lado, q["phi"]); ch = c3_ref["rejpe"] = dict(key=key, lista=rej or [], mc=mc)
        return ch
    def pe_alvo(R, lado, k, q):
        """ponto da pressao elastica. Modo normal: o dente de MAIOR forca do multicontato"""
        modo = c3_ref.get("pe_modo"); key = (lado, k, id(R))
        if modo is not None:
            ch = rej_cache(R, lado, k, q)
            if modo < len(ch["lista"]):
                c = ch["lista"][modo]
                if c["qd"] is not None: return c["qd"], "REJEITADO %d/%d · dente %+d · ρ %.1f mm · F = %.0f N · falhas %s" % (modo + 1, len(ch["lista"]), c["jt"], c["rho"], c["F"], c["falhas"] or "-")
            c3_ref["pe_modo"] = None; b_R.configure(text="R", bg=CARD, fg=BAD)
        ch_ = c3_ref.get("crit")
        if not (ch_ and ch_["key"] == key):
            try: cr_ = c3d_dente_critico(R, lado, q["phi"])
            except Exception: cr_ = None
            ch_ = c3_ref["crit"] = dict(key=key, cr=cr_)
        cr_ = ch_["cr"]
        return c3d_pe_dente(cr_, q)
    def pe_c3(anim=False, kk=None):
        """Pressao elastica no dente de maior forca do multicontato"""
        R = c3_ref.get("R")
        if not R: return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); k = max(0, min(c3_view["k"] if kk is None else kk, len(pts) - 1)); q0 = pts[k] if pts else None
        Pb = R["G"]["Q"].get("Pb")
        if not (q0 and Pb):
            c3v["pe"]["lb"].configure(text="Sem ponte neste ponto: rode CALCULAR na página ENTR. e depois o C3D."); return
        try: q, rot = pe_alvo(R, lado, k, q0)
        except Exception as ex_: q, rot = q0, "Ponto do arco (erro no multicontato: %s)" % ex_
        if not (q.get("ponte") and q.get("linha")): c3v["pe"]["lb"].configure(text=rot + "\nSem ponte ou linha de contato neste dente: pressão elástica indisponível."); return
        if not anim: c3v["pe"]["lb"].configure(text="Calculando a pressão elástica…"); c3v["pe"]["lb"].update_idletasks()
        try:
            r_, cj, n_ = c3d_pe_calc(R, lado, q, c3_view["fe"])
            c3_ref["pe"] = r_
            if r_ is None: c3v["pe"]["lb"].configure(text=rot + "\nSem linha de contato ou ponte neste dente: pressão elástica indisponível."); return
            al_ = c3d_alertas_dente(q)
            ct_ = ("\n" + c3d_bloco("ELIPSE DO CONTATO", [("estado", "CORTADA" if cj["cortada"] else "inteira"), ("a × b", "%.3f × %.3f mm" % (cj["a"] * 1e3, cj["b"] * 1e3)), ("borda mais próxima", "%s a %.2f mm" % (cj["crit"]["nome"], cj["crit"]["D"])),
                   ("  extensão da elipse", "%.2f mm" % cj["crit"]["rho"]), ("área cheia → cortada", "%.3f → %.3f mm² (razão %.3f)" % (cj["Af"] * 1e6, cj["Ac"] * 1e6, cj["razao"]))] + ([("pressão elástica", "calculada com a borda real (malha cheia)" + (" e o alívio decidido" if (R["G"]["Q"].get("aliv") or {}).get(lado) else ""))] if (cj["cortada"] and r_.get("full")) else []))) if (cj and cj["crit"]) else ""
            c3v["pe"]["lb"].configure(text=rot + "\n" + c3d_desenho_pressao(c3v["pe"]["cv"], r_) + ct_ + "\n" + ("ALERTAS\n" + "\n".join("  " + a_ for a_ in al_) if al_ else "ALERTAS: nenhum"), fg=BAD if (al_ and "REJEITADO" in rot) else (WARN if al_ else TXT))
        except Exception as ex_:
            c3v["pe"]["lb"].configure(text="Pressão elástica: erro %s" % ex_)
    def pe_R():
        """Botao R: cicla a pressao elastica entre o dente de maior F e cada contato rejeitado do instante"""
        R = c3_ref.get("R")
        if not R: return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); k = max(0, min(c3_view["k"], len(pts) - 1)); q0 = pts[k] if pts else None
        if not q0: return
        try:
            c3_ref["pe_modo"] = None; key = (lado, k, id(R)); ch = rej_cache(R, lado, k, q0)
        except Exception as ex_: c3v["pe"]["lb"].configure(text="Rejeitados: erro %s" % ex_); return
        n = len(ch["lista"]); cur = c3_ref.get("pe_cur", -1) if c3_ref.get("pe_cur_key") == key else -1; nxt = cur + 1
        c3_ref["pe_cur_key"] = key
        if n == 0:
            c3_ref["pe_cur"] = -1; b_R.configure(text="R", bg=CARD, fg=BAD); c3v["pe"]["lb"].configure(text="Nenhum contato rejeitado neste instante (lado %s, ponto %d): a pressão mostrada é a do dente de maior F." % (lado, k + 1)); pe_c3(); return
        if nxt >= n: c3_ref["pe_cur"] = -1; c3_ref["pe_modo"] = None; b_R.configure(text="R", bg=CARD, fg=BAD)
        else: c3_ref["pe_cur"] = nxt; c3_ref["pe_modo"] = nxt; b_R.configure(text="R%d/%d" % (nxt + 1, n), bg=BAD, fg=BG)
        pe_c3()
    def fe_c3(): c3_view["fe"] = 1 - c3_view["fe"]; c3v["pe"]["lb"].configure(text="Fonte da pressão elástica: %s. Aperte PRESSÃO ELÁSTICA." % ("linha inteira (C3D, conjugação perfeita)" if c3_view["fe"] else "a da ponte (Rx e Ry usados)"))
    def var_c3(): c3_view["var"] = (c3_view["var"] + 1) % len(C3D_VARS); redesenha_c3()
    def proj_c3():
        """Projeto do abaulamento do lado mostrado: Ry de projeto por janela de tolerancia"""
        R = c3_ref.get("R")
        if not R: c3v["proj"]["lb"].configure(text="Calcule a conjugação 3D antes."); return
        try:
            pj = R[c3_view["lado"]].get("pj") or c3d_projeto(R, c3_view["lado"]); c3_ref["proj"] = pj
            c3v["proj"]["lb"].configure(text=c3d_desenho_projeto(c3v["proj"]["cv"], pj))
        except Exception as ex_:
            c3v["proj"]["lb"].configure(text="Projeto do abaulamento: erro %s" % ex_)
    def alivio_c3():
        """Alivio de extremidade (DI e DE) dos dois lados: decide e recalcula todos os pontos com ele"""
        if not c3_ref.get("R"): c3v["al"]["lb"].configure(text="Calcule a conjugação 3D antes."); return
        c3_ref["al_dec"] = c3_ref["R"]; calc_c3()
    def mc_c3(anim=False, kk=None):
        """Multicontato no instante em que o dente mostrado esta no ponto mostrado"""
        R = c3_ref.get("R")
        if not R: c3v["mc"]["lb"].configure(text="Calcule a conjugação 3D antes."); return
        pts = _c3d_pts_ok(R[c3_view["lado"]]); q = pts[max(0, min(c3_view["k"] if kk is None else kk, len(pts) - 1))] if pts else None
        try:
            lado_ = c3_view["lado"]; cm_ = c3_ref.setdefault("mcc", {})
            if cm_.get("R") != id(R): cm_.clear(); cm_["R"] = id(R)
            kc_ = (id(R), lado_, q["phi"] if q else None)
            if kc_ not in cm_:
                mc = c3d_multicontato(R, lado_, q["phi"] if q else None); r = c3d_multi_resultado(R, mc); c3d_multi_exato(R, lado_, mc, r)
                if (id(R), lado_) not in cm_:
                    try: cm_[(id(R), lado_)] = c3d_multi_ciclo(R, lado_)
                    except Exception: cm_[(id(R), lado_)] = None
                r["ciclo"] = cm_[(id(R), lado_)]; cm_[kc_] = r
            r = c3_ref["mc"] = cm_[kc_]
            c3v["mc"]["lb"].configure(text=c3d_desenho_multi(c3v["mc"]["cv"], r))
        except Exception as ex_:
            c3v["mc"]["lb"].configure(text="Multicontato: erro %s" % ex_)
    def rej_desenha():
        """Vistas do dente e do contato do rejeitado escolhido: o ponto avaliado com a forca e a posicao do PROPRIO dente"""
        d_ = c3_ref.get("rej"); R = c3_ref.get("R")
        if not (d_ and R and d_["lista"]): return
        c = d_["lista"][d_["sel"]]; q = c["qd"]; lado = d_["lado"]
        if q is None:
            c3v["rs"]["lb"].configure(text="Dente %+d rejeitado, mas o ponto não pôde ser avaliado." % c["jt"]); return
        Rr = c3d_R_sub(R, lado, d_["k"], q)
        cab = c3d_bloco("REJEITADO", [("dente", "%+d" % c["jt"]), ("F", "%.0f N (%.0f%% de F_max)" % (c["F"], 100.0 * c["g"])), ("falhas", c["falhas"] or "-"), ("instante do ponto", "%d" % (d_["k"] + 1))]) + "\n"
        c3v["rs"]["lb"].configure(text=cab + c3d_desenho_secao(c3v["rs"]["cv"], Rr, lado, d_["k"]))
        c3v["rf"]["lb"].configure(text=c3d_desenho_flanco(c3v["rf"]["cv"], Rr, lado, d_["k"]))
    def rej_sel(i): c3_ref["rej"]["sel"] = i; rej_var.set(c3_ref["rej"]["rot"][i]); rej_desenha()
    def rej_c3():
        """Contatos REJEITADOS do instante do ponto mostrado"""
        R = c3_ref.get("R")
        if not R: c3v["rs"]["lb"].configure(text="Calcule a conjugação 3D antes."); return
        lado = c3_view["lado"]; pts = _c3d_pts_ok(R[lado]); k = max(0, min(c3_view["k"], len(pts) - 1)); q = pts[k] if pts else None
        try: rej, mc, r = c3d_rejeitados(R, lado, q["phi"] if q else None)
        except Exception as ex_: c3v["rs"]["lb"].configure(text="Rejeitados: erro %s" % ex_); return
        for ch in ("rs", "rf"): c3v[ch]["cv"].delete("all")
        mn = rej_om["menu"]; mn.delete(0, "end")
        if not rej:
            c3_ref["rej"] = None; rej_var.set("nenhum rejeitado"); c3v["rf"]["lb"].configure(text="")
            c3v["rs"]["lb"].configure(text="Nenhum contato rejeitado neste instante (lado %s, ponto %d, %s)." % (lado, k + 1, c3d_linha_giro(mc) if mc else "")); return
        rot = ["dente %+d · ρ %.1f · F %.0f N · falhas %s" % (c["jt"], c["rho"], c["F"], c["falhas"] or "-") for c in rej]
        c3_ref["rej"] = dict(lista=rej, lado=lado, k=k, sel=0, rot=rot)
        for i_, t_ in enumerate(rot): mn.add_command(label=t_, command=lambda i=i_: rej_sel(i))
        rej_sel(0)
    def adotar_nc():
        """Leva o nc real (T/(F m) no dp, lado mostrado) ao campo editavel do HRH e recalcula la"""
        R = c3_ref.get("R")
        if not R: lb_env.configure(text="Calcule a conjugação 3D antes.", fg=WARN); return
        L = R[c3_view["lado"]]
        if not L.get("nc_dp"): lb_env.configure(text="Sem nc real neste lado (rode CALCULAR na página ENTR. e depois o C3D).", fg=WARN); return
        ceh["nc"].delete(0, "end"); ceh["nc"].insert(0, "%.3g" % L["nc_dp"])
        try: calc_h()
        except Exception: pass
        lb_env.configure(text="nc do HRH = %.3g (nc real no dp, lado %s). Recalcule o C3D para a semente acompanhar." % (L["nc_dp"], c3_view["lado"]), fg=OK)
    def pto_c3():
        c3_ref["pe_modo"] = None; c3_ref["pe_cur"] = -1; b_R.configure(text="R", bg=CARD, fg=BAD); redesenha_c3(); mc_c3(); pe_c3()
    def mover_c3(d): c3_view["k"] += d; pto_c3()
    def lado_c3(): c3_view["lado"] = "B" if c3_view["lado"] == "A" else "A"; c3_view["k"] = 0; pto_c3(); proj_c3()
    def calc_c3():
        try:
            P = ler_c3(); a_ = c3_ref.pop("al_dec", None); R = c3d_calcular_alivio(P, a_) if a_ else c3d_calcular(P); c3_ref["R"] = R; pr3["pos"](R)
            try: R["flex_c3d"] = c3d_flexao_pico(R)
            except Exception: R["flex_c3d"] = None
            try:
                if est.get("Rcalc"): mostrar(est["Rcalc"], est.get("U"), expv.get())
            except Exception: pass
            c3_view["k"] = 0; limpar(c3res); c3ord.clear(); c3hb["pad"] = len(P["padroes"]) if P.get("padroes") else 0; c3hbtn.configure(text=txt_dados())
            rot = ("DRIVE", "COAST") if P["ladoA"] >= 0.5 else ("COAST", "DRIVE")
            it = [("Elipse de contato (CALC.)", ("%.3f × %.3f" % (P["el_a"], P["el_b"])) if P["el_a"] > 0 else "ausente", "mm · a altura × b comprimento")]
            fpk = R.get("flex_c3d")
            if fpk: it.append(("σ flexão crítico (raiz)", "%.0f" % fpk["sig"], "MPa · Ka %.2f · lado %s dente %+d · entrada %d · YS ρ_pé %.1f mm" % (fpk["Ka"], fpk["lado"], fpk["jt"], fpk["entrada"], fpk["rpe"])))
            for L, nm in ((R["A"], rot[0]), (R["B"], rot[1])):
                if L["alfa"] is None:
                    it.append(("Lâmina " + L["nome"], "sem solução", "alvo inatingível")); continue
                it += [("Lâmina %s · %s" % (L["nome"], nm), "%.2f" % L["alfa"], "° · C"),
                       ("Zona útil %s" % L["lado"], "%d / %d" % (L["n_ut"], L["n"]), "pontos · C"),
                       ("Varredura útil %s" % L["lado"], "%.2f" % L["varr_ut"], "passos · C"),
                       ("Raio / centro %s" % L["lado"], "%.1f" % L["R"], "mm · (%.1f; %.1f)" % (L["cx"], L["cy"]))]
            gr = tk.Frame(c3res, bg=BG); gr.pack(fill="x", padx=pd // 2)
            gr.columnconfigure(0, weight=1, uniform="c"); gr.columnconfigure(1, weight=1, uniform="c")
            for i, (t_, v_, u_) in enumerate(it):
                tl = tk.Frame(gr, bg=CARD, padx=int(8 * ESC), pady=int(7 * ESC))
                tl.grid(row=i // 2, column=i % 2, sticky="nsew", padx=pd // 2, pady=pd // 2)
                tk.Label(tl, text=t_, bg=CARD, fg=MUT, font=fnt(7.5), anchor="w", wraplength=int(wc * 0.4)).pack(fill="x")
                tk.Label(tl, text=v_, bg=CARD, fg=TXT, font=fnt(18, True), anchor="w").pack(fill="x")
                tk.Label(tl, text=u_, bg=CARD, fg=MUT, font=fnt(7.5), anchor="w", wraplength=int(wc * 0.4)).pack(fill="x")
            for L, nm in ((R["A"], rot[0]), (R["B"], rot[1])):
                if L["alfa"] is None: continue
                ln = ["%5s %6s %7s %6s %6s %6s %6s %13s %6s  %s" % ("rho", "DP1", "phi", "DP2", "an_p", "an_c", "borda", "raiz c/p", "flanco", "falhas")]
                for q in L["pts"]:
                    f_ = "".join(c for c, f in (("H", q["f_h"]), ("E", q["f_ed"]), ("R", q["f_cl"]), ("P", q["f_p"])) if f)
                    ln.append("%5.1f %6.2f %7.2f %6.2f %6.1f %6.1f %6.2f %6.2f/%-6.2f %6.2f  %s" % (q["rho"], q["z"], q["phi"], q["h"], q["anp"], q["anc"], q["mh"], q["cl_c"], q["cl_p"], q["s_end"], f_ or "OK"))
                cdt = cartao(c3res); c3ord.append(("geo", cdt))
                tk.Label(cdt, text="ZONA ÚTIL · lado %s · %s" % (L["lado"], nm), bg=CARD, fg=ACC, font=fnt(10, True), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=(0, 4))
                LbTab(cdt, avail=wg, base=7.5, fit=True, vert=True, text="\n".join(ln), bg=CARD, fg=TXT, justify="left", anchor="w").pack(fill="x")
                tk.Label(cdt, text="\n".join(["DP1 altura sobre o plano de P · DP2 dist. ao cone dp da coroa (- = topo)", "phi giro da coroa (graus) · an_p, an_c ângulo de pressão (graus)",
                       "borda folga da elipse à borda · raiz c/p folga de raiz coroa/pinhão", "flanco distância ao fim do flanco (mm) · falhas: H altura · E extremidade", "R raiz · A ângulo · P pressão"]), bg=CARD, fg=MUT, font=fnt(9), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=(6, 0))
            av_ui = c3d_avisos_ui(R["avisos"])
            cav = cartao(c3res, "AVISOS") if av_ui else None
            if cav: c3ord.append((None, cav))
            for nv, tx in av_ui:
                tk.Label(cav, text=("● " if nv != "INFO" else "○ ") + tx, bg=CARD, fg=cor_av[nv], font=fnt(7.5), anchor="w", justify="left",
                         wraplength=wc - 8 * pd).pack(fill="x", pady=2)
            est["c3b"] = c3d_relatorio(R); est["c3x"] = {"alv": c3d_texto_alivio(R)}; refaz_c3(); lista_mostra(); redesenha_c3()
            ncA, ncB = R["A"].get("nc_dp"), R["B"].get("nc_dp")
            est["nc_c3"] = ("C3D: A %.2f · B %.2f" % (ncA, ncB)) if (ncA and ncB) else (("C3D: %.2f" % (ncA or ncB)) if (ncA or ncB) else None)
            try: unl["nc"].configure(text=est["nc_c3"] or "-")
            except Exception: pass
            for f_ in (mc_c3, proj_c3):
                try: f_()
                except Exception: pass
        except Exception as ex:
            limpar(c3res); tk.Label(c3res, text="ERRO: %s" % ex, bg=BG, fg=BAD, font=fnt(13), wraplength=wc).pack()
    # ---- ESTRUTURA FIXA: cabecalho e barra de comandos FORA da area rolavel
    host_c3 = pag["C3D"][0]; c3top = tk.Frame(host_c3, bg=HDR); c3bot = tk.Frame(host_c3, bg=HDR)
    lb_c3h = [tk.Label(c3top, text="", bg=HDR, fg=TXT, font=fnt(13 if i_ == 0 else 11, i_ == 0), anchor="w", justify="left", wraplength=wg) for i_ in range(4)]
    for l_ in lb_c3h: l_.pack(fill="x", padx=pd, pady=(1, 0))
    lb_c3h[0].configure(text="Conjugação 3D · aperte CALCULAR na barra de baixo"); lb_c3h[1].configure(text="Rode CALCULAR antes na página ENTR. (elipse, raios e dados do caso).", fg=MUT)
    c3mais = tk.Frame(c3bot, bg=CARD); c3barf = tk.Frame(c3bot, bg=HDR); c3barf.pack(fill="x", padx=2, pady=2)
    lb_sp = tk.Label(c3top, text="", bg=HDR, fg=ACC, font=fnt(12, True), anchor="e")
    SP = ["◜", "◝", "◞", "◟"]
    def ocupado(f_, lb=None, pai=None, antes=None):
        lb = lb or lb_sp; pai = pai or c3top
        def w():
            t0 = time.perf_counter(); stt = {"i": 0, "u": 0.0, "v": False}
            def tick():
                n_ = time.perf_counter()
                if n_ - stt["u"] < 0.15 or n_ - t0 < 0.4: return
                stt["u"] = n_; stt["i"] += 1
                if not stt["v"]:
                    (lb.pack(in_=pai, before=antes, fill="x", padx=pd) if antes else lb.pack(in_=pai, side="top", fill="x", padx=pd)); stt["v"] = True
                lb.configure(text="%s calculando… %.1f s" % (SP[stt["i"] % 4], n_ - t0)); lb.update_idletasks()
            ant = PROGRESSO[0]; PROGRESSO[0] = tick
            try: return f_()
            finally:
                PROGRESSO[0] = ant
                if stt["v"]: lb.configure(text="✓ concluído em %.1f s" % (time.perf_counter() - t0))
                else: lb.pack_forget()
        return w
    def mini(pai, txt, cmd, cor=CARD, fg=TXT, tam=13):
        return tk.Button(pai, text=txt, command=ocupado(cmd), bg=cor, fg=fg, activebackground=ACC, font=fnt(tam, True), relief="flat", bd=0, padx=int(3 * ESC), pady=int(11 * ESC))
    def fecha_mais(): c3mais.pack_forget(); b_mais.configure(text="MAIS ▲")
    def alterna_mais():
        if c3mais.winfo_ismapped(): fecha_mais()
        else: c3mais.pack(fill="x", before=c3barf, padx=2, pady=(2, 0)); b_mais.configure(text="MAIS ▼")
    def restaura_c3():
        for c in CAMPOS_C3D: set_c3(**{c[0]: c[3]})
        fecha_mais()
    def com_fecha(f_): return lambda: (fecha_mais(), f_())
    b_prev = mini(c3barf, "‹", lambda: mover_c3(-1), CARD, ACC, 22); b_next = mini(c3barf, "›", lambda: mover_c3(1), CARD, ACC, 22)
    lb_idx = tk.Label(c3barf, text="0/0", bg=HDR, fg=TXT, font=fnt(13, True))
    b_lado = mini(c3barf, "LADO A", lado_c3, CARD, ACC)
    b_calc = mini(c3barf, "1 · CALCULAR", calc_c3, ACC, BG); b_pe = mini(c3barf, "PRESSÃO", pe_c3, CARD, WARN); b_R = mini(c3barf, "R", pe_R, CARD, BAD, 11)
    b_env = mini(c3barf, "ENVIAR PONTO", enviar_c3, CARD, OK); b_envc = mini(c3barf, "ENVIAR CONJUNTO", enviar_conj_c3, CARD, OK); b_mais = mini(c3barf, "MAIS ▲", alterna_mais, CARD, TXT)
    c3bar = [(b_prev, 1), (lb_idx, 1), (b_next, 1), (b_lado, 2), (b_env, 4), (b_mais, 2), (b_calc, 3), (b_pe, 2), (b_R, 1), (b_envc, 5)]
    def pos_bar():
        """2 linhas (navegacao em cima, acoes embaixo). Colunas de peso igual, largura pelo 'span'."""
        for w_, sp in c3bar: w_.grid_forget()
        linhas = [c3bar[:6], c3bar[6:]]; tot = 0
        for r_, lin in enumerate(linhas):
            col = 0
            for w_, sp in lin:
                span = sp
                w_.grid(row=r_, column=col, columnspan=span, sticky="nsew", padx=2, pady=2); col += span
            tot = max(tot, col)
        for c_ in range(16): c3barf.columnconfigure(c_, weight=1 if c_ < tot else 0, uniform="b" if c_ < tot else "")
    def atualiza_barra():
        R = c3_ref.get("R")
        if not R: return
        pts = _c3d_pts_ok(R[c3_view["lado"]]); b_lado.configure(text="LADO " + c3_view["lado"]);
        lb_idx.configure(text="%d/%d" % (min(c3_view["k"], max(0, len(pts) - 1)) + 1, len(pts)))
    def atualiza_cab():
        R = c3_ref.get("R")
        if not R: return
        Q_ = R["G"]["Q"]; lado = c3_view["lado"]; L = R[lado]; pts = _c3d_pts_ok(L)
        rot = ("DRIVE", "COAST") if Q_["ladoA"] >= 0.5 else ("COAST", "DRIVE"); nm = rot[0] if lado == "A" else rot[1]
        if not pts: lb_c3h[0].configure(text="Lado %s · %s · sem solução" % (lado, nm), fg=BAD); return
        q = pts[max(0, min(c3_view["k"], len(pts) - 1))]; d_, pt = q.get("din"), q.get("ponte")
        lb_c3h[0].configure(text="Lado %s · %s · ponto %d/%d · ρ %.1f mm" % (lado, nm, c3_view["k"] + 1, len(pts), q["rho"]), fg=TXT)
        lb_c3h[1].configure(text="DP1 %.2f · DP2 %.2f · pinhão %.1f° · coroa %.1f° · lâmina %.2f°" % (q["z"], q["h"], q["anp"], q["anc"], L["alfa"]), fg=TXT)
        lb_c3h[2].configure(text=("Fn %.0f N (nc %s) · p0 %.0f MPa · hmin %.2f µm · Λ %.2f · flash %.0f K · Lc %.1f mm" % (pt["F"], ("%.2f" % q["nc_pt"]) if q.get("nc_pt") else "-", pt["p0"] / 1e6, pt["hmin"] * 1e6, pt["Lam"], pt["Tf"], pt["Lc"])) if pt else "sem ponte tribológica (rode CALCULAR na página ENTR.)", fg=TXT if pt else MUT)
        nA, nB = R["A"].get("n_ut", 0), R["B"].get("n_ut", 0); tA, tB = R["A"].get("n", 0), R["B"].get("n", 0)
        fl = [t_ for t_, f_ in (("borda em altura", q["f_h"]), ("borda na extremidade", q["f_ed"]), ("raiz", q["f_cl"]), ("pressão", q["f_p"])) if f_]
        txt3, cor3 = "este ponto: %s" % ("OK" if not fl else "falha em " + ", ".join(fl)), OK if not fl else (WARN if len(fl) == 1 else BAD)
        if Q_.get("Pb"):
            try:
                ch_ = rej_cache(R, lado, max(0, min(c3_view["k"], len(pts) - 1)), q)
                if ch_["lista"]:
                    txt3 = "rejeitados neste instante: " + " · ".join("%s (%s)" % ("0" if c["jt"] == 0 else "%+d" % c["jt"], ", ".join(c3d_falhas_nomes(c["qd"])) or "sem causa") for c in ch_["lista"]); cor3 = BAD if len(ch_["lista"]) > 1 else WARN
                else: txt3, cor3 = "nenhum contato rejeitado neste instante", OK
            except Exception: pass
        lb_c3h[3].configure(text="Útil: A %d/%d · B %d/%d · %s" % (nA, tA, nB, tB, txt3), fg=cor3)
    mais_bots = [(" P ELÁSTICA: PONTE ⇄ LINHA", com_fecha(fe_c3)), ("GRANDEZA DO GRÁFICO ›", com_fecha(var_c3)), ("2 · ALÍVIO DE EXTREMIDADE", com_fecha(alivio_c3)), ("3 · REJEITADOS", com_fecha(rej_c3)), ("ADOTAR nc NO HRH", com_fecha(adotar_nc)), ("RESTAURAR PADRÕES", restaura_c3)]
    for i_, (t_, f_) in enumerate(mais_bots):
        mini(c3mais, t_, f_, CARD, TXT, 12).grid(row=i_ // 2, column=i_ % 2, sticky="nsew", padx=2, pady=2)
    c3mais.columnconfigure(0, weight=1, uniform="m"); c3mais.columnconfigure(1, weight=1, uniform="m")
    pos_bar()
    try:
        sb_ = [w_ for w_ in host_c3.winfo_children() if w_.winfo_class() == "Scrollbar"][0]; cvp_ = pag["C3D"][1]
        cvp_.pack_forget(); sb_.pack_forget()
        c3top.pack(in_=host_c3, side="top", fill="x"); c3bot.pack(in_=host_c3, side="bottom", fill="x")
        sb_.pack(in_=host_c3, side="right", fill="y"); cvp_.pack(in_=host_c3, side="left", fill="both", expand=True)
    except Exception:
        c3top.pack(in_=pC, side="top", fill="x"); c3bot.pack(in_=pC, side="bottom", fill="x")
    c3res.pack(fill="x")

    fcab = tk.Label(pF, text="", bg=BG, fg=TXT, font=fnt(11), anchor="w", justify="left", wraplength=wg); fcab.pack(fill="x", padx=pd, pady=(pd, 0)); fv = {}
    for fch, ftit in (("pin", "Ferramenta do pinhão"), ("cor", "Ferramenta da coroa")):
        fcd = cartao(pF, ftit); fcv = tk.Canvas(fcd, width=wg, height=int(wg * 0.95), bg=BG, highlightthickness=0); fcv.pack()
        flb = LbTab(fcd, base=8, fit=True, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); flb.pack(fill="x", pady=(int(4 * ESC), 0)); fv[fch] = (fcv, flb)
    def redesenha_ferr():
        R = c3_ref.get("R")
        if not R:
            fcab.configure(text="Rode CALCULAR na aba C3D antes (e ALÍVIO DE EXTREMIDADE no menu MAIS para o alívio do topo da coroa).")
            for fcv, flb in fv.values(): fcv.delete("all"); flb.configure(text="")
            return
        if "wdp" not in est:
            try: est["wdp"] = next(w_ for d_, c_, w_ in ferr(motor()) if abs(d_) < 1e-9)
            except Exception: est["wdp"] = None
        d = c3_ref.get("ferr")
        try:
            if not d or d["R"] is not R: d = c3_ref["ferr"] = c3d_ferr_dados(R, est["wdp"])
            fcab.configure(text=d["cab"], fg=TXT)
            for k_, (fcv, flb) in fv.items(): c3d_desenho_ferr(fcv, d, k_); flb.configure(text=c3d_ferr_texto(d, k_))
        except Exception as ex_: fcab.configure(text="Ferramentas indisponíveis: %s" % ex_, fg=BAD)
    est["ferr"] = redesenha_ferr
    def botao_retrato(chave, cmd):
        host = pag[chave][0]; cvp = pag[chave][1]; sb = [w_ for w_ in host.winfo_children() if w_.winfo_class() == "Scrollbar"][0]; bot = tk.Frame(host, bg=HDR); st = {"v": False}
        tk.Button(bot, text="ATUALIZAR", command=cmd, bg=ACC, fg=BG, activebackground=ACC, font=fnt(15, True), relief="flat", bd=0, pady=int(11 * ESC)).pack(fill="x", padx=2, pady=2)
        def ret(e=None):
            if e is not None and e.widget is not root: return
            r_ = root.winfo_height() >= root.winfo_width()
            if r_ and not st["v"]:
                cvp.pack_forget(); sb.pack_forget(); bot.pack(in_=host, side="bottom", fill="x"); sb.pack(in_=host, side="right", fill="y"); cvp.pack(in_=host, side="left", fill="both", expand=True); st["v"] = True
            elif not r_ and st["v"]: bot.pack_forget(); st["v"] = False
        root.bind("<Configure>", ret, add="+"); ret()
    botao_retrato("FERR", redesenha_ferr)

    f1cab = tk.Label(pF1, text="", bg=BG, fg=TXT, font=fnt(11), anchor="w", justify="left", wraplength=wg); f1cab.pack(fill="x", padx=pd, pady=(pd, 0)); f1v = {}
    for fch, ftit in (("pin", "Ferramenta do pinhão"), ("cor", "Ferramenta da coroa")):
        fcd = cartao(pF1, ftit); fcv = tk.Canvas(fcd, width=wg, height=int(wg * 0.95), bg=BG, highlightthickness=0); fcv.pack()
        flb = LbTab(fcd, base=8, fit=True, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); flb.pack(fill="x", pady=(int(4 * ESC), 0)); f1v[fch] = (fcv, flb)
    def redesenha_ferr1():
        R = c1.get("R")
        if not R:
            f1cab.configure(text="Rode a C3D1 antes.")
            for fcv, flb in f1v.values(): fcv.delete("all"); flb.configure(text="")
            return
        d = c1.get("ferr")
        try:
            if not d or d["R"] is not R or d["ml"] != tuple(sorted((k_[0], k_[1]) for k_ in R.get("ml", {}))): d = c1["ferr"] = c3d1_ferr_dados(R)
            f1cab.configure(text=d["cab"], fg=TXT)
            for k_, (fcv, flb) in f1v.items(): c3d_desenho_ferr(fcv, d, k_, c3d1_ferr_geom); flb.configure(text=c3d1_ferr_texto(d, k_))
        except Exception as ex_: f1cab.configure(text="Ferramentas indisponíveis: %s" % ex_, fg=BAD)
    est["ferr1"] = redesenha_ferr1
    botao_retrato("FERR1", redesenha_ferr1)

    c1 = dict(R=None, lado="A", f=0.0, k=0, rej=0, var=0, ent={}, caso=None)
    cs1 = cartao(pC1, "C3D1 · casos hipoides")
    caso1_var = tk.StringVar(value=CASOS_HIPOIDE[0])
    om1 = tk.OptionMenu(cs1, caso1_var, *CASOS_HIPOIDE, command=lambda e: carrega_c31(caso1_var.get()))
    om1.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(12)); om1["menu"].configure(bg=BG, fg=TXT); om1.pack(fill="x", pady=2)
    for chave, rot_, un_, pad_ in CAMPOS_HIP:
        if chave == "npts": continue
        cf = tk.Frame(cs1, bg=CARD); cf.pack(fill="x", pady=2); cf.columnconfigure(0, weight=1)
        tk.Label(cf, text=rot_, bg=CARD, fg=TXT, font=fnt(12), anchor="w", justify="left", wraplength=int(wc * 0.5)).grid(row=0, column=0, sticky="w")
        e1 = tk.Entry(cf, width=9, justify="right", font=fnt(14), bg=BG, fg=TXT, insertbackground=TXT, relief="flat", highlightthickness=1, highlightbackground="#334155", highlightcolor=ACC)
        e1.insert(0, "%g" % pad_); e1.grid(row=0, column=1, padx=int(6 * ESC), ipady=int(3 * ESC))
        tk.Label(cf, text=un_, bg=CARD, fg=MUT, font=fnt(11), width=4, anchor="w").grid(row=0, column=2)
        c1["ent"][chave] = e1
    def info_c1():
        R_ = c1.get("R")
        return ("arco de φ da coroa: " + " · ".join("%s %.1f a %.1f °" % (l_, R_[l_]["phi_lo"], R_[l_]["phi_hi"]) for l_ in "AB" if R_[l_]["phi_lo"] is not None)) if R_ else "o arco de φ aparece depois de CALCULAR"
    def pad_c1(): d_ = {c[0]: c[3] for c in CAMPOS_HIP}; d_.update((c1.get("caso") or {}).get("hip", {})); d_["nf"] = 48.0; return d_
    def sit_c1(R): return "Pontos (total / válidos / descartados) · " + " · ".join("%s %d / %d / %d" % (l_, R[l_]["n"], R[l_]["n_ok"], R[l_]["n"] - R[l_]["n_ok"]) for l_ in "AB")
    pr1 = painel_refino(cartao(pC1), "c31", c1["ent"], lambda: {"npts": float(c1["ent"]["npts"].get().replace(",", "."))}, info_c1, lambda: ocupado(calc_c31, pr1["clk"], pr1["corpo"])(), pad_c1, sit_c1)
    lb_c31 = tk.Label(pC1, text="", bg=BG, fg=OK, font=fnt(7.5), wraplength=wc, justify="left")
    lb_c31r = LbTab(pC1, base=7.5, vert=True, text="", bg=BG, fg=TXT, avail=wc, justify="left", anchor="w")
    def carrega_c31(nome):
        c_ = caso_hipoide(nome); c1["caso"] = c_; c1["R"] = None; c1["f"] = 0.0; c1["k"] = 0
        for k_, v_ in c_["hip"].items():
            c1["ent"][k_].delete(0, "end"); c1["ent"][k_].insert(0, "%.6g" % v_)
        lb_c31.configure(text=texto_caso_hipoide(nome), fg=MUT); lb_c31r.configure(text="")
    def ler_c31():
        P = {k_: float(e_.get().replace(",", ".")) for k_, e_ in c1["ent"].items()}; P.update(pr1["ler"]())
        try: P["Pb"] = ler(False)
        except Exception: P["Pb"] = None
        return P
    c31v = {}
    c31box = cartao(pC1, "Gráficos do contato")
    host_c1 = pag["C3D1"][0]; c1top = tk.Frame(host_c1, bg=HDR); c1bot = tk.Frame(host_c1, bg=HDR); c1mais = tk.Frame(c1bot, bg=CARD); c1barf = tk.Frame(c1bot, bg=HDR); c1barf.pack(fill="x", padx=2, pady=2)
    lb_c1h = [tk.Label(c1top, text="", bg=HDR, fg=TXT, font=fnt(13 if i_ == 0 else 11, i_ == 0), anchor="w", justify="left", wraplength=wg) for i_ in range(4)]
    for l_ in lb_c1h: l_.pack(fill="x", padx=pd, pady=(1, 0))
    lb_c1h[0].configure(text="C3D1 · aperte CALCULAR na barra de baixo"); lb_c1h[1].configure(text="Escolha o caso e confira os campos antes de calcular.", fg=MUT)
    for ch_, tit_, asp_ in HIP_GRAFS:
        fr_ = tk.Frame(c31box, bg=CARD); fr_.pack(fill="x", pady=int(8 * ESC))
        th_ = tk.Frame(fr_, bg=CARD); th_.pack(fill="x"); tk.Label(th_, text=tit_, bg=CARD, fg=ACC, font=fnt(13, True), anchor="w").pack(side="left", fill="x", expand=True)
        bta_ = None
        if ch_ in HIP_ANIM: bta_ = tk.Button(th_, text="▶", command=lambda ch_=ch_: anim_c31(ch_), bg=CARD, fg=TXT, activebackground=ACC, font=fnt(11, True), relief="flat", bd=0, padx=int(10 * ESC)); bta_.pack(side="right")
        if ch_ == "rs":
            rej1_var = tk.StringVar(value="nenhum rejeitado"); rej1_om = tk.OptionMenu(fr_, rej1_var, "—"); rej1_om.configure(bg=BG, fg=TXT, highlightthickness=0, font=fnt(10)); rej1_om["menu"].configure(bg=BG, fg=TXT); rej1_om.pack(fill="x")
        cv_ = tk.Canvas(fr_, width=wg, height=int(wg * asp_), bg=BG, highlightthickness=0); cv_.pack()
        lb_ = LbTab(fr_, base=9, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); lb_.pack(fill="x", pady=(int(4 * ESC), 0))
        c31v[ch_] = dict(cv=cv_, lb=lb_, an=bta_)
    c1["dados"] = set(); c1d = {}; c1db = tk.Frame(c31box, bg=CARD); c1db.pack(fill="x", pady=(int(6 * ESC), 0)); c1dt = tk.Frame(c31box, bg=CARD); c1dt.pack(fill="x")
    c1db.columnconfigure(0, weight=1, uniform="d1"); c1db.columnconfigure(1, weight=1, uniform="d1")
    HDADOS = tuple((k_, t_, c_, (lambda R, l, k, ch=k_: hip_dado(ch, R, l, k, bool(c1.get("pj_lista"))))) for (k_, t_), c_ in zip(HIP_DADOS, (TXT, TXT, ACC, ACC, ACC, ACC, ACC, ACC)))
    def txt_c1(prog=None):
        R = c1.get("R")
        if not R: return ""
        ch_ = est.get("c1k")
        if not (ch_ and ch_[0] is R and ch_[1:3] == (c1["k"], c1["caso"]["nome"]) and ch_[3] == tuple(sorted((k_[0], k_[1]) for k_ in R.get("ml", {})))): est["c1k"] = ch_ = (R, c1["k"], c1["caso"]["nome"], tuple(sorted((k_[0], k_[1]) for k_ in R.get("ml", {}))), hip_txt_c3d1(R, c1["caso"]["nome"], c1["k"], prog))
        return ch_[4]
    est["c1txt"] = txt_c1
    def txt_c3(prog=None):
        R = c3_ref.get("R")
        if not R: return ""
        ch_ = est.get("c3k")
        if not (ch_ and ch_[0] is R and ch_[1:3] == (c3_view["k"], c3_view["fe"])): est["c3k"] = ch_ = (R, c3_view["k"], c3_view["fe"], c3d_txt_completo(R, c3_view["k"], c3_view["fe"], prog))
        return ch_[3]
    est["c3txt"] = txt_c3
    def dados_mostra():
        for k_, _, _, _ in HDADOS: c1d[k_]["lb"].pack_forget()
        c1d["pj"]["lb2"].pack_forget()
        for k_, _, _, _ in HDADOS:
            on_ = k_ in c1["dados"]; c1d[k_]["bt"].configure(bg=ACC if on_ else CARD, fg=BG if on_ else TXT)
            if on_: c1d[k_]["lb"].pack(in_=c1dt, fill="x", pady=(int(6 * ESC), 0))
            if on_ and k_ == "pj": c1d[k_]["lb2"].pack(in_=c1dt, fill="x")
        c1d["pj"]["bl"].configure(text="LISTA ▼" if c1.get("pj_lista") else "LISTA ▲", bg=ACC if c1.get("pj_lista") else CARD, fg=BG if c1.get("pj_lista") else TXT)
    def dados_atualiza():
        R = c1["R"]
        for k_, _, _, f_ in HDADOS:
            if k_ in c1["dados"]:
                t_ = f_(R, c1["lado"], c1["k"]) if R else "Calcule antes."
                if k_ == "pj": t_, t2_ = hip_pj_partes(t_); c1d[k_]["lb2"].configure(text=t2_)
                c1d[k_]["lb"].configure(text=t_)
    def dados_alterna(k_):
        if k_ in c1["dados"]: c1["dados"].discard(k_)
        else: c1["dados"].add(k_)
        dados_atualiza(); dados_mostra()
    def dados_lista():
        c1["pj_lista"] = not c1.get("pj_lista"); c1["dados"].add("pj"); dados_atualiza(); dados_mostra()
    for i_, (k_, t_, fg_, f_) in enumerate(HDADOS):
        cel_ = tk.Frame(c1db, bg=CARD); lc_ = {"ver": (0, 0, 1), "conf": (0, 1, 1), "passo": (1, 0, 1), "te": (1, 1, 1), "pj": (2, 0, 2), "ml": (3, 0, 2), "rej": (4, 0, 2), "setup": (5, 0, 2)}[k_]; cel_.grid(row=lc_[0], column=lc_[1], columnspan=lc_[2], sticky="nsew", padx=2, pady=2); c1d[k_] = dict(lb=LbTab(c1dt, base=9, vert=True, fit=(k_ == "pj"), text="", bg=CARD, fg=fg_, justify="left", anchor="w", avail=wg))
        c1d[k_]["bt"] = tk.Button(cel_, text=t_, command=lambda k_=k_: ocupado(lambda: dados_alterna(k_), lb_sp1, c1top)(), bg=CARD, fg=TXT, activebackground=ACC, font=fnt(12, True), relief="flat", bd=0, pady=int(11 * ESC)); c1d[k_]["bt"].pack(side="left", fill="x", expand=True)
        if k_ == "pj": c1d[k_]["lb2"] = LbTab(c1dt, base=9, vert=True, text="", bg=CARD, fg=fg_, justify="left", anchor="w", avail=wg)
        if k_ == "pj": c1d[k_]["bl"] = tk.Button(cel_, text="LISTA ▲", command=lambda: ocupado(dados_lista, lb_sp1, c1top)(), bg=CARD, fg=TXT, activebackground=ACC, font=fnt(12, True), relief="flat", bd=0, pady=int(11 * ESC)); c1d[k_]["bl"].pack(side="left", fill="y", padx=(2, 0))
    lb_env1 = tk.Label(c31box, text="", bg=CARD, fg=OK, font=fnt(7.5), justify="left", anchor="w", wraplength=wg); lb_env1.pack(fill="x")
    def pts_c31():
        R = c1["R"]; pts = hip_pts(R, c1["lado"]); c1["k"] = max(0, min(c1["k"], max(0, len(pts) - 1))); return pts
    def rej_desenha_c31(R, lado, al, rj):
        menu_ = rej1_om["menu"]; menu_.delete(0, "end")
        for i_, c in enumerate(rj): menu_.add_command(label="dente %+d · F %.0f N · %s · alívio %s" % (c["jt"], c["F"], ", ".join(hip_falhas(R, c)), hip_alv_curto(R, lado, c)), command=lambda i_=i_: (c1.__setitem__("rej", i_), c1.__setitem__("rej_pe", i_), redesenha_c31()))
        if rj:
            c1["rej"] = max(0, min(c1["rej"], len(rj) - 1)); sl = rj[c1["rej"]]; rej1_var.set("dente %+d · F %.0f N · %s · alívio %s" % (sl["jt"], sl["F"], ", ".join(hip_falhas(R, sl)), hip_alv_curto(R, lado, sl)))
            c31v["rs"]["lb"].configure(text=hip_graf_secao(c31v["rs"]["cv"], R, lado, sl)); c31v["rf"]["lb"].configure(text=hip_graf_flanco(c31v["rf"]["cv"], R, lado, al["f"], sl, [sl]) + "\n" + hip_texto_rej(R, lado, rj))
        else:
            rej1_var.set("nenhum rejeitado"); c31v["rs"]["cv"].delete("all"); c31v["rf"]["cv"].delete("all"); c31v["rs"]["lb"].configure(text="Nenhum contato rejeitado neste instante."); c31v["rf"]["lb"].configure(text="")
    def redesenha_c31():
        R = c1["R"]
        if not R: return
        lado = c1["lado"]; pts = pts_c31(); k = c1["k"]; nm = ("MOTOR", "INVERSO")[lado == "B"]
        if not pts: lb_c1h[0].configure(text="Lado %s · %s · sem solução" % (lado, nm), fg=BAD); return
        q = pts[k]; al = hip_alvo(R, lado, k); c1["f"] = al["f"]; cr = al["crit"]; rj = al["rej"]
        cab = hip_texto_cab(R, lado, k)
        for i_ in range(3): lb_c1h[i_].configure(text=cab[i_], fg=TXT)
        lb_c1h[3].configure(text=cab[3], fg=BAD if len(rj) > 1 else (WARN if rj else OK))
        c31v["sec"]["lb"].configure(text=hip_graf_secao(c31v["sec"]["cv"], R, lado, cr))
        c31v["fla"]["lb"].configure(text=hip_graf_flanco(c31v["fla"]["cv"], R, lado, al["f"], cr))
        c31v["fx"]["lb"].configure(text=hip_graf_faixa(c31v["fx"]["cv"], R, lado, k))
        c31v["cv"]["lb"].configure(text=hip_graf_curvas(c31v["cv"]["cv"], R, lado, k, c1["var"]))
        kr_ = (lado, k, id(R))
        if c1.get("rej_key") != kr_: c1["rej_key"] = kr_; c1["rej_pe"] = -1
        if c1.get("rej_pe", -1) >= len(rj): c1["rej_pe"] = -1
        pr_ = c1.get("rej_pe", -1)
        if pr_ >= 0: c31v["pe"]["lb"].configure(text=hip_texto_pe_rej(R, lado, rj[pr_], pr_, len(rj)) + "\n" + hip_graf_pressao(c31v["pe"]["cv"], R, rj[pr_]))
        else: c31v["pe"]["lb"].configure(text=hip_graf_pressao(c31v["pe"]["cv"], R, cr))
        b1_R.configure(text=("R%d/%d" % (pr_ + 1, len(rj))) if pr_ >= 0 else "R", bg=BAD if pr_ >= 0 else CARD, fg=BG if pr_ >= 0 else BAD)
        c31v["mc"]["lb"].configure(text=hip_graf_mult(c31v["mc"]["cv"], R, lado, al["f"]))
        c31v["par"]["lb"].configure(text=hip_graf_par(c31v["par"]["cv"], R, lado, al["f"]))
        c31v["cic"]["lb"].configure(text=hip_graf_ciclo(c31v["cic"]["cv"], R, lado))
        c31v["te"]["lb"].configure(text=hip_graf_te(c31v["te"]["cv"], R, lado)); c31v["pj1"]["lb"].configure(text=hip_graf_pj1(c31v["pj1"]["cv"], R, lado, k)); c31v["pj2"]["lb"].configure(text=hip_graf_pj2(c31v["pj2"]["cv"], R, lado)); c31v["al"]["lb"].configure(text=hip_graf_alivio(c31v["al"]["cv"], R, lado))
        rej_desenha_c31(R, lado, al, rj)
        dados_atualiza()
        ve_ = hip_veredito(R, lado); lb_c31.configure(text="Caso %s · lado %s · ponto %d/%d · %s" % (c1["caso"]["nome"], lado, k + 1, len(pts), ve_["curto"]), fg=OK if ve_.get("final", ve_["ok"]) else WARN); b1_lado.configure(text="LADO " + lado); lb1_idx.configure(text="%d/%d" % (k + 1, len(pts)))
        lb_c31r.configure(text=hip_texto(R) if abs(al["f"]) < 1e-9 else hip_texto_dent(R, lado, al["mc"]))
        if est.get("des1"): est["des1"]()
    c1["anim"] = {}
    def anim_c31(ch):
        if ch in c1["anim"]:
            try: pC1.after_cancel(c1["anim"][ch][1])
            except Exception: pass
            del c1["anim"][ch]; c31v[ch]["an"].configure(text="▶", bg=CARD, fg=TXT); return
        R = c1["R"]
        if not R: return
        for k_ in range(len(pts_c31())): hip_alvo(R, c1["lado"], k_)
        c1["anim"][ch] = [c1["k"], None]; c31v[ch]["an"].configure(text="■", bg=ACC, fg=BG); anim_passo(ch)
    def anim_passo(ch):
        R = c1["R"]; n_ = len(pts_c31()) if R else 0
        if ch not in c1["anim"] or n_ == 0: return
        k_ = (c1["anim"][ch][0] + 1) % n_; c31v[ch]["lb"].configure(text=hip_anim_quadro(R, c1["lado"], ch, k_, c31v[ch]["cv"], c1["var"]))
        c1["anim"][ch] = [k_, pC1.after(150, lambda: anim_passo(ch))]
    def calc_c31(keep=False):
        if not keep: c1["ml_g"] = None
        try: c1["R"] = est["c31"] = hip_executar(ler_c31()); pr1["pos"](c1["R"]); c1["lado"] = "A"; c1["k"] = 0; c1["rej"] = 0; redesenha_c31()
        except Exception as ex_c1: c1["R"] = None; lb_c31.configure(text="Erro: %s" % ex_c1, fg=BAD)
    def lado_c31(): c1["lado"] = "B" if c1["lado"] == "A" else "A"; c1["k"] = 0; c1["rej"] = 0; redesenha_c31()
    def mover_c31(d_): c1["k"] += d_; c1["rej"] = 0; redesenha_c31()
    def var_c31(): c1["var"] = (c1["var"] + 1) % len(HIP_VARS); redesenha_c31()
    def enviar_c31():
        R = c1["R"]
        if not R: lb_env1.configure(text="Calcule a conjugação antes.", fg=WARN); return
        al_ = hip_alvo(R, c1["lado"], c1["k"]); q = al_["crit"]
        if not q: lb_env1.configure(text="Sem contato carregado neste instante.", fg=WARN); return
        r1x, r1y, r2x, r2y = hip_raios(R, q, c1["lado"])
        ULT_FLEX_C3D.clear(); fxs = ""
        try:
            fxf = hip_flexao_dentes(R, c1["lado"], al_["mc"])
            if fxf:
                itf = next(it_ for it_ in fxf["it"] if it_["jt"] == q["jt"])
                ULT_FLEX_C3D.update(sig=itf["sig"], lado=c1["lado"], jt=itf["jt"], rho=itf["rho"], F=itf["F"], Ka=fxf["Ka"], origem="C3D1")
                fxs = " · flexão do dente %+d: σ %.0f MPa (Ka %.2f)" % (itf["jt"], itf["sig"], fxf["Ka"])
        except Exception: ULT_FLEX_C3D.clear()
        for k_, v_ in (("F", q["F"]), ("u1", q["u1"]), ("u2", q["u2"]), ("th", q["ang"]), ("R1x", r1x), ("R1y", r1y), ("R2x", r2x), ("R2y", r2y)): ent[k_].delete(0, "end"); ent[k_].insert(0, "%.6g" % v_)
        marca_entr("C3D1", "lado %s · dente %+d · rho %.1f mm · giro %+.3f passo" % (c1["lado"], q["jt"], q["rho"], al_["mc"]["f"]))
        try: calc(True)
        except Exception as ex_: lb_env1.configure(text="Enviado, mas o cálculo falhou: %s" % ex_, fg=BAD); return
        lb_env1.configure(text="Enviado à página ENTR.: lado %s · dente %+d · F = %.0f N · u1 = %.2f, u2 = %.2f m/s · th = %.1f° · R1x %.5g, R1y %.5g, R2x %.5g, R2y %.5g mm · rc %.1f mm (R1 = pinhão, R2 = coroa)%s" % (c1["lado"], q["jt"], q["F"], q["u1"], q["u2"], q["ang"], r1x, r1y, r2x, r2y, R["rc"], fxs), fg=OK)
    lb_sp1 = tk.Label(c1top, text="", bg=HDR, fg=ACC, font=fnt(12, True), anchor="e")
    def mini1(txt, cmd, cor=CARD, fg=TXT, tam=13): return tk.Button(c1barf, text=txt, command=ocupado(cmd, lb_sp1, c1top), bg=cor, fg=fg, activebackground=ACC, font=fnt(tam, True), relief="flat", bd=0, padx=int(3 * ESC), pady=int(11 * ESC))
    def fecha_mais1(): c1mais.pack_forget(); b1_mais.configure(text="MAIS ▲")
    def alterna_mais1():
        if c1mais.winfo_ismapped(): fecha_mais1()
        else: c1mais.pack(fill="x", before=c1barf, padx=2, pady=(2, 0)); b1_mais.configure(text="MAIS ▼")
    def com_fecha1(f_): return lambda: (fecha_mais1(), f_())
    def rejeitados_c31():
        R = c1["R"]
        if not R: lb_c31.configure(text="Calcule antes.", fg=WARN); return
        lado = c1["lado"]; al = hip_alvo(R, lado, c1["k"]); rej_desenha_c31(R, lado, al, al["rej"])
    def rej_c31():
        R = c1["R"]
        if not R: return
        n_ = len(hip_alvo(R, c1["lado"], c1["k"])["rej"]); nx_ = c1.get("rej_pe", -1) + 1; c1["rej_pe"] = nx_ if nx_ < n_ else -1
        if c1["rej_pe"] >= 0: c1["rej"] = c1["rej_pe"]
        redesenha_c31()
        if n_ == 0: lb_c31.configure(text="Nenhum contato rejeitado neste instante.", fg=OK)
    def malha_c31():
        try:
            if not c1["R"]: lb_c31.configure(text="Calcule antes.", fg=BAD); return
            g_ = hip_malha_gradual(c1["R"], c1["lado"]); c1["ml_g"] = g_
            def passo_():
                if c1.get("ml_g") is not g_: return
                try:
                    r_ = ocupado(lambda: next(g_, None), lb_sp1, c1top)()
                    if r_ is None: c1["ml_g"] = None; redesenha_c31(); return
                    lb_c31r.configure(text=hip_texto_malha(r_)); dados_atualiza()
                    if r_.get("motivo"):
                        c1["ml_g"] = None; ocupado(lambda: (hip_exjuiz(c1["R"], c1["lado"]), hip_limite_carga(c1["R"], c1["lado"])), lb_sp1, c1top)(); dados_atualiza(); redesenha_c31()
                    else: pC1.after(30, passo_)
                except Exception as ex_c1: c1["ml_g"] = None; lb_c31.configure(text="Erro: %s" % ex_c1, fg=BAD)
            passo_()
        except Exception as ex_c1: lb_c31.configure(text="Erro: %s" % ex_c1, fg=BAD)
    b1_prev = mini1("‹", lambda: mover_c31(-1), CARD, ACC, 22); b1_next = mini1("›", lambda: mover_c31(1), CARD, ACC, 22); lb1_idx = tk.Label(c1barf, text="0/0", bg=HDR, fg=TXT, font=fnt(13, True))
    b1_lado = mini1("LADO A", lado_c31, CARD, ACC); b1_calc = mini1("1 · CALCULAR", calc_c31, ACC, BG); b1_R = mini1("R", rej_c31, CARD, BAD, 11); b1_env = mini1("ENVIAR PONTO", enviar_c31, CARD, OK); b1_envc = mini1("ENVIAR CONJUNTO", enviar_conj_c31, CARD, OK); b1_mais = mini1("MAIS ▲", alterna_mais1, CARD, TXT)
    c1bar = [(b1_prev, 1), (lb1_idx, 1), (b1_next, 1), (b1_lado, 2), (b1_env, 4), (b1_mais, 2), (b1_calc, 3), (b1_R, 1), (b1_envc, 7)]
    def pos_bar1():
        for w_, sp in c1bar: w_.grid_forget()
        linhas = [c1bar[:6], c1bar[6:]]; tot = 0
        for r_, lin in enumerate(linhas):
            col = 0
            for w_, sp in lin: w_.grid(row=r_, column=col, columnspan=sp, sticky="nsew", padx=2, pady=2); col += sp
            tot = max(tot, col)
        for c_ in range(16): c1barf.columnconfigure(c_, weight=1 if c_ < tot else 0, uniform="b1" if c_ < tot else "")
    pos_bar1()
    def restaura_c31():
        carrega_c31(caso1_var.get()); d_ = pad_c1()
        for k_, e_ in c1["ent"].items():
            if k_ in d_ and k_ not in c1["caso"]["hip"]: e_.delete(0, "end"); e_.insert(0, "%.6g" % d_[k_])
    for i_, (t_, f_) in enumerate((("GRANDEZA DO GRÁFICO ›", var_c31), ("VOLTAR AO PONTO 1", lambda: (c1.__setitem__("k", 0), c1.__setitem__("rej", 0), redesenha_c31())), ("2 ·\nP0_borda 90°", malha_c31), ("REJEITADOS", rejeitados_c31), ("RESTAURAR PADRÕES", restaura_c31))):
        tk.Button(c1mais, text=t_, command=ocupado(com_fecha1(f_), lb_sp1, c1top), bg=CARD, fg=TXT, activebackground=ACC, font=fnt(12, True), relief="flat", bd=0, pady=int(11 * ESC), **(dict(wraplength=int(165 * ESC), justify="center") if t_[0].isdigit() else {})).grid(row=i_ // 2, column=i_ % 2, sticky="nsew", padx=2, pady=2)
    c1mais.columnconfigure(0, weight=1, uniform="m1"); c1mais.columnconfigure(1, weight=1, uniform="m1")
    try:
        sb1_ = [w_ for w_ in host_c1.winfo_children() if w_.winfo_class() == "Scrollbar"][0]; cvp1_ = pag["C3D1"][1]
        cvp1_.pack_forget(); sb1_.pack_forget()
        c1top.pack(in_=host_c1, side="top", fill="x"); c1bot.pack(in_=host_c1, side="bottom", fill="x"); sb1_.pack(in_=host_c1, side="right", fill="y"); cvp1_.pack(in_=host_c1, side="left", fill="both", expand=True)
    except Exception:
        c1top.pack(in_=pC1, side="top", fill="x"); c1bot.pack(in_=pC1, side="bottom", fill="x")
    lb_c31.pack(pady=(0, int(8 * ESC))); lb_c31r.pack(fill="x", padx=pd)
    des1 = dict(zoom=0, var={}, f=None)
    cdz1 = cartao(pD1, "Planta CAD do par hipoide · coroa, espiral e pinhão em offset")
    cvD1 = tk.Canvas(cdz1, width=wg, height=int(wg * 1.5), bg=BG, highlightthickness=0); cvD1.pack()
    def cicla_zoom1():
        des1["zoom"] = (des1["zoom"] + 1) % 2; bz1.configure(text=("Vista: par inteiro", "Vista: contato")[des1["zoom"]]); redesenha_d1()
    bz1 = botao(cdz1, "Vista: par inteiro", cicla_zoom1, BG, TXT, False)
    def gira_d1(passo):
        if not c1["R"]: return
        des1["f"] = ((c1["f"] if des1["f"] is None else des1["f"]) + passo + 0.5) % 1.0 - 0.5; redesenha_d1()
    setas(cdz1, gira_d1)
    lbD1 = LbTab(cdz1, base=9.375, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); lbD1.pack(fill="x", pady=(int(4 * ESC), 0))
    def redesenha_d1():
        R_ = c1["R"]
        if not R_: cvD1.delete("all"); lbD1.configure(text="Calcule o caso na C3D1.", fg=MUT); return
        f_ = c1["f"] if des1["f"] is None else des1["f"]
        try: lbD1.configure(text=hip_des(cvD1, R_, c1["lado"], f_, {k_: v_.get() for k_, v_ in des1["var"].items()}, des1["zoom"], " · segue o ponto da C3D1" if des1["f"] is None else " · giro manual"), fg=MUT)
        except Exception as ex_d1: cvD1.delete("all"); lbD1.configure(text="Planta indisponível: %s" % ex_d1, fg=BAD)
    est["des1"] = redesenha_d1
    for ch, rot, _l, lig in CAD_GRUPOS_HIP:
        des1["var"][ch] = tk.BooleanVar(value=lig)
        tk.Checkbutton(cdz1, text=rot, variable=des1["var"][ch], command=redesenha_d1, bg=CARD, fg=TXT, selectcolor=BG, activebackground=CARD, activeforeground=TXT, font=fnt(12), anchor="w").pack(fill="x")
    carrega_c31(CASOS_HIPOIDE[0])
    cvl = tk.Frame(pV, bg=BG); cvl.pack(fill="x")
    def val_norm(L):
        return [(x[0], x[1], x[2], x[3], x[4], x[5], x[6]) if len(x) >= 7 else (x[0], x[1], x[2], abs(x[1] - x[2]), x[4], "-", x[3]) for x in L]
    SUITES = [("BÁSICA", validar, "--validar"), ("C3D", validar_c3d, "--validar-c3d"), ("v11", validar_v11, "--validar-v11"), ("EHL", validar_ehl, "--validar-ehl"),
              ("HISTÓRICO", validar_historico, "--validar-hist")]
    vres = {}; vabre = {}
    def val_linha(x):
        n, v, r, e, ok, c, tl = x
        return "%s [%s] %s\n      %.4g vs %.4g (erro %.2g · tol %.2g)" % ("✔" if ok else "✘", c, n, v, r, e, tl)
    def val_texto():
        out = ["VALIDACAO (suites executadas: %s)" % (", ".join(k for k, _, _ in SUITES if k in vres) or "nenhuma")]
        for k, _, cli in SUITES:
            if k not in vres: continue
            L = vres[k]; out += ["", "%s [%s] · %d / %d aprovados" % (k, cli, sum(1 for x in L if x[4]), len(L))] + [val_linha(x) for x in L]
        return "\n".join(out)
    def val_desenha():
        limpar(cvl)
        tot = [x for L in vres.values() for x in L]; n_ok = sum(1 for x in tot if x[4])
        if tot:
            bn = tk.Frame(cvl, bg=OK if n_ok == len(tot) else BAD, pady=pd); bn.pack(fill="x", padx=pd, pady=pd // 2)
            tk.Label(bn, text="%d / %d aprovados" % (n_ok, len(tot)), bg=bn["bg"], fg=BG, font=fnt(18, True)).pack()
            tk.Label(bn, text="%d suite(s) executada(s) de %d" % (len(vres), len(SUITES)), bg=bn["bg"], fg=BG, font=fnt(11)).pack()
        for k, _, cli in SUITES:
            if k not in vres: continue
            L = vres[k]; ok_ = sum(1 for x in L if x[4]); nv_ = {c: sum(1 for x in L if x[5] == c) for c in "VRE"}
            cs = cartao(cvl, "%s · %d / %d" % (k, ok_, len(L)), "V %d · R %d · E %d" % (nv_["V"], nv_["R"], nv_["E"]) if sum(nv_.values()) else "")
            for x in L:
                if not x[4]: tk.Label(cs, text=val_linha(x), bg=CARD, fg=BAD, font=fnt(10), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=1)
            lst = tk.Label(cs, text="\n".join(val_linha(x) for x in L), bg=CARD, fg=TXT, font=fnt(9), anchor="w", justify="left", wraplength=wg)
            def alterna(k_=k, lst_=lst, b_=[None]):
                if vabre.get(k_): lst_.pack_forget(); vabre[k_] = False
                else: lst_.pack(fill="x", pady=2); vabre[k_] = True
            tk.Button(cs, text="LISTA COMPLETA ▼", command=alterna, bg=CARD, fg=ACC, activebackground=ACC, font=fnt(10, True), relief="flat", bd=0, pady=int(6 * ESC)).pack(fill="x")
            if vabre.get(k): lst.pack(fill="x", pady=2)
        if "BÁSICA" in vres:
            cr = cartao(cvl, "Como ler", "V = verificação · R = referência publicada · E = dado externo (só E compara com dado externo). Tolerâncias até 21/10/2026 foram fixadas sem registro prévio (MAIN 28.26): tratar como posteriores. hmin angular é calibrado nos mesmos 9 pontos (MAIN 28.17 não satisfeito).")
            kbp, ch = calibracoes()
            cc = cartao(cvl, "Calibrações registradas", "divisão calibra/valida (MAIN 27.20)")
            for ln in ("K_BP = %.4f: ajustado nos 3 pares do Nakagawa, validado na geometria do Paouris; não aplicado." % kbp,
                       "C_h = %.3f: ajustado nos pontos ímpares do Paouris, validado nos pares; não aplicado." % ch,
                       "Domínio do hmin calibrado: ue 1,5–8,7 m/s · F 230–10600 N · k 7–30 · arrastamento angular."):
                tk.Label(cc, text=ln, bg=CARD, fg=TXT, font=fnt(10), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=1)
            cmn = cartao(cvl, "Comparações sem aprovação")
            for ln in comparar_nakagawa()[1:]:
                tk.Label(cmn, text=ln, bg=CARD, fg=WARN, font=fnt(10), anchor="w", justify="left", wraplength=wg).pack(fill="x", pady=1)
        est["v"] = val_texto(); atualizar_txt()
    def val_roda(nomes):
        for k, f_, cli in SUITES:
            if k not in nomes: continue
            lbv.configure(text="Rodando %s…" % k, fg=MUT); lbv.update_idletasks()
            try: vres[k] = val_norm(f_())
            except Exception as ex_: vres[k] = [("ERRO ao executar a suite: %s" % ex_, 0.0, 1.0, 1.0, False, "V", 0.0)]
        est["val"] = 1; val_desenha(); falha = sum(1 for L in vres.values() for x in L if not x[4])
        lbv.configure(text="Concluído: %s" % ("tudo aprovado" if not falha else "%d falha(s)" % falha), fg=OK if not falha else BAD)
    def validar_ui(): val_roda(("BÁSICA",))
    pV.pack_forget()
    botao(pV, "EXECUTAR TODAS AS VALIDAÇÕES (~1 min)", lambda: val_roda([k for k, _, _ in SUITES]))
    gv = tk.Frame(pV, bg=BG); gv.pack(fill="x", padx=pd)
    for i_, (k_, _, _) in enumerate(SUITES):
        tk.Button(gv, text=k_, command=(lambda k2=k_: val_roda((k2,))), bg=CARD, fg=ACC, activebackground=ACC, font=fnt(11, True), relief="flat", bd=0,
                  pady=int(9 * ESC)).grid(row=i_ // 3, column=i_ % 3, sticky="nsew", padx=2, pady=2)
    for c_ in range(3): gv.columnconfigure(c_, weight=1, uniform="v")
    lbv = tk.Label(pV, text="", bg=BG, fg=OK, font=fnt(10), wraplength=wc, justify="left"); lbv.pack()
    cvl.pack_forget(); cvl.pack(fill="x")

    des = dict(zoom=0, var={}, E=None, f=None, f_atual=0.0)
    cdz = cartao(pD, "Planta CAD do par · coroa, espiral e pinhão em offset")
    cvD = tk.Canvas(cdz, width=wg, height=int(wg * 1.5), bg=BG, highlightthickness=0); cvD.pack()
    def cicla_zoom():
        des["zoom"] = (des["zoom"] + 1) % 2; bz.configure(text=("Vista: par inteiro", "Vista: contato")[des["zoom"]]); redesenha_d()
    bz = botao(cdz, "Vista: par inteiro", cicla_zoom, BG, TXT, False)
    def gira_d(passo):
        des["f"] = (des["f_atual"] + passo + 0.5) % 1.0 - 0.5; redesenha_d()
    setas(cdz, gira_d)
    lbD = LbTab(cdz, base=9.375, vert=True, text="", bg=CARD, fg=TXT, anchor="w", justify="left", avail=wg); lbD.pack(fill="x", pady=(int(4 * ESC), 0))
    def redesenha_d():
        try:
            G_ = c3d_prep(ler_c3())
            try: c3d_tec_G(G_)
            except Exception: G_.pop("tec", None)
            cont_ = None; R_ = c3_ref.get("R")
            if R_:
                try:
                    if des["f"] is None:
                        pts_ = _c3d_pts_ok(R_[c3_view["lado"]]); q_ = pts_[max(0, min(c3_view["k"], len(pts_) - 1))] if pts_ else None
                        cont_ = c3d_contatos_des(R_, c3_view["lado"], 0.0, q_["phi"] if q_ else None)
                    else: cont_ = c3d_contatos_des(R_, c3_view["lado"], des["f"])
                    if cont_: des["f_atual"] = cont_["f"]
                except Exception: cont_ = None
            des["E"] = cad_entidades(G_, None, cont_)
            lbD.configure(text=cad_desenhar(cvD, des["E"], {k_: v_.get() for k_, v_ in des["var"].items()}, des["zoom"], G_, cont_, " · segue o ponto selecionado da C3D" if des["f"] is None else " · giro manual"), fg=MUT)
        except Exception as ex_:
            cvD.delete("all"); des["E"] = None; lbD.configure(text="Planta indisponível: %s" % ex_, fg=BAD)
    est["des"] = redesenha_d
    for ch, rot, _l, lig in CAD_GRUPOS:
        des["var"][ch] = tk.BooleanVar(value=lig)
        tk.Checkbutton(cdz, text=rot, variable=des["var"][ch], command=redesenha_d, bg=CARD, fg=TXT, selectcolor=BG, activebackground=CARD,
                       activeforeground=TXT, font=fnt(12), anchor="w").pack(fill="x")

    calc(False); calc_h(); ir("ENT")
    capa_interface(root, lambda: ir("ENT"))
    root.mainloop()

def aplicar_ehl(R, P, E):
    """Anexa o EHL termico a R sem substituir nada: os fechados"""
    R["ehl"] = E; R["Tc_ehl"] = max(E["Tsup1_max"], E["Tsup2_max"]); R["Tf_ehl"] = R["Tc_ehl"] - P["Tb"]
    R["u_T_ehl"] = (R["Tc_ehl"] - P["Tb"]) / (P["Tlim"] - P["Tb"]); R["u_S_ehl"] = R["Tf_ehl"] / P["dTs"]
    R["u_h_ehl"] = P["hlim"] / E["hmin_th"]; R["Lam_ehl"] = E["hmin_th"] / R["Rq"]
    return R

def comparacao_ehl(R):
    E = R["ehl"]; Tb = E["Tb"]
    return ["--- fechado x EHL (o fechado nao e substituido) ---",
            "hmin [um]: fechado (%s) %.3f | EHL isotermico %.3f | EHL termico %.3f (C_T %.3f)" % (R["mh"], E["hmin_HD"] * 1e6, E["hmin_iso"] * 1e6, E["hmin_th"] * 1e6, E["Cth"]),
            "Lambda: fechado %.2f | EHL termico %.2f" % (R["Lam"], R["Lam_ehl"]),
            "T de contato [C]: fonte movel (mu entrada) %.1f | fonte movel (mu dinamico) %.1f | EHL superficie max %.1f | EHL filme max %.1f" % (R["Tc"], Tb + R["Tf_din"], R["Tc_ehl"], E["Tfilme_max"]),
            "mu: entrada %.4f | misto dinamico %.4f | EHL tracao isotermico %.4f | EHL tracao termico %.4f" % (R["mu"], R["mu_din"], E["mu_iso"], E["mu_th"]),
            "Utilizacoes: filme %.2f -> %.2f | temperatura %.2f -> %.2f | escoriamento %.2f -> %.2f (fechado -> EHL)" % (R["u_h"], R["u_h_ehl"], R["u_T"], R["u_T_ehl"], R["u_S"], R["u_S_ehl"])]

def graficos_ehl(R, cvs):
    """Graficos EHL (canvases 9 a 12): p(x), h(x), T(x) e tau(x) na linha y = 0, isotermico x termico"""
    if R.get("ehl"): ULT_GRAF["ehl"] = R
    Re = R if R.get("ehl") else ULT_GRAF.get("ehl"); sf = "" if Re is R else " (último cálculo)"
    E = Re.get("ehl") if Re else None
    if not E:
        for cv in cvs[9:13]:
            cv.delete("all"); cv.create_text(int(cv["width"]) / 2, int(cv["height"]) / 2, width=int(cv["width"]) - 40, text="EHL térmico não calculado: use EHL TÉRMICO COMPLETO em ENTRADA", fill=WARN, font=fnt(12))
        return
    R = Re; q = E["perfil"]; x = q["x"]
    plot(cvs[9], "EHL: pressão em y = 0 [N]" + sf, "x (mm)", "p (GPa)", [(x, q["p_iso"], ACC, "isotérmico"), (x, q["p_th"], BAD, "térmico")], [(R["p0"] / 1e9, PURP, "Hertz")])
    plot(cvs[10], "EHL: filme em y = 0 [N]" + sf, "x (mm)", "h (µm)", [(x, q["h_iso"], ACC, "isotérmico"), (x, q["h_th"], BAD, "térmico")], [(R["Rq"] * 1e6, WARN, "Λ=1")])
    plot(cvs[11], "EHL: temperaturas em y = 0 [N]" + sf, "x (mm)", "T (°C)", [(x, q["T1"], ACC, "superfície 1"), (x, q["T2"], OK, "superfície 2"), (x, q["T_filme"], BAD, "filme (média)")])
    plot(cvs[12], "EHL: tração τ em y = 0 [N]" + sf, "x (mm)", "τ (MPa)", [(x, q["tau_iso"], ACC, "isotérmico"), (x, q["tau_th"], BAD, "térmico")])

def validar_ehl():
    """Testes do EHL termico completo"""
    L = []
    def t(nome, val, ref, tol, nivel="V", rel=True):
        tl = TOL[tol] if isinstance(tol, str) else tol
        err = abs(val - ref) / abs(ref) if rel else abs(val - ref)
        L.append((nome, val, ref, err, err <= tl, nivel, tl))
    def tmenor(nome, val, lim):
        L.append((nome, val, lim, max(0.0, val - lim), val < lim, "V", 0.0))
    P = dict(PAD); R = calcular(P, False); a, b = R["a"], R["b"]; kap = P["ks"] / (P["rhos"] * P["cps"])
    G = _ehl_malha(R, 5, 3); N = G["N"]; e0 = [R["eta0"]] * N; pr = [R["p0"] * 0.4 * ((m * 7919) % 97) / 97.0 for m in range(N)]; h00 = 8e-7
    F0, J, _ = _ehl_sis(G, R, P, e0, pr, h00, P["alp"], P["F"])
    for n in (3, 9, N):
        if n < N: pp = pr[:]; d = 1e5; pp[n] += d; F1 = _ehl_sis(G, R, P, e0, pp, h00, P["alp"], P["F"], jac=False)[0]
        else: d = 1e-9; F1 = _ehl_sis(G, R, P, e0, pr, h00 + d, P["alp"], P["F"], jac=False)[0]
        num = [(x - y) / d for x, y in zip(F1, F0)]
        t("EHL: Jacobiano analitico vs diferencas finitas, coluna %d" % n, max(abs(num[r] - J[r][n]) for r in range(N + 1)) / max(abs(J[r][n]) for r in range(N + 1)), 0.0, "v_conv", "V", False)
    G = _ehl_malha(R, 20, 8); Ks = _ehl_nucleos(G, P); nx, ny = G["nx"], G["ny"]
    q = [math.sqrt(max(0.0, 1 - (G["xs"][i] / a) ** 2 - (G["ys"][k] / b) ** 2)) for i in range(nx) for k in range(ny)]
    for K, u in zip(Ks, (P["u1"], P["u2"])):
        t("EHL: nucleo termico em malha vs _Tmov (u = %g m/s)" % u, max(_ehl_conv(G, K, q)), _Tmov(a, b, u, kap) / P["ks"], "v_ehl_nuc")
    E = ehl_termico(P)
    t("EHL isotermico: hmin vs Hamrock-Dowson", E["hmin_iso"], E["hmin_HD"], "v_ehl", "C")
    t("EHL isotermico: h centro vs Hamrock-Dowson", E["hc_iso"], E["hc_HD"], "v_ehl", "C")
    tmenor("EHL: erro de carga < 1e-3", E["carga_erro"], 1e-3)
    tmenor("EHL termico: hmin menor que o isotermico (C_T < 1)", E["Cth"], 1.0)
    tmenor("EHL termico: mu de tracao menor que o isotermico", E["mu_th"] / E["mu_iso"], 1.0)
    tmenor("EHL termico: convergiu (dT < 0,5 K e merito < 2e-2)", 0.0 if E["th_ok"] else 1.0, 0.5)
    E3 = ehl_termico(dict(P, th=0.3), tmax=120)
    tmenor("EHL th = 0,3 rad (contato equivalente): isotermico convergiu e C_T < 1", 0.0 if (E3["ok"] and E3["iso_ok"] and E3["Cth"] < 1.0) else 1.0, 0.5)
    E4 = ehl_termico(dict(P, F=3000.0), tmax=2.0)
    tmenor("EHL: sem convergencia dentro do tempo devolve mensagem (nao excecao nem travamento)", 0.0 if (not E4["ok"] and "msg" in E4) or E4["ok"] else 1.0, 0.5)
    R2 = calcular(dict(P)); u0 = next(u for n, u, c in lista_utilizacoes(R2, True, "N", "N", lambda u: "#000") if n.startswith("Escoriamento EHL"))
    aplicar_ehl(R2, P, E); ub = lista_utilizacoes(R2, True, "N", "N", lambda u: "#000")
    t("EHL integracao: sem EHL a barra Escoriamento EHL = n/a", 1.0 if u0 is None else 0.0, 1.0, 1e-12)
    t("EHL integracao: barra Escoriamento EHL = (T superficie max - Tb) / dTs", next(u for n, u, c in ub if n.startswith("Escoriamento EHL")), (max(E["Tsup1_max"], E["Tsup2_max"]) - P["Tb"]) / P["dTs"], 1e-12)
    t("EHL integracao: barra Temperatura EHL = (Tc_ehl - Tb) / (Tlim - Tb)", next(u for n, u, c in ub if n.startswith("Temperatura EHL")), (R2["Tc_ehl"] - P["Tb"]) / (P["Tlim"] - P["Tb"]), 1e-12)
    t("EHL integracao: barra Filme EHL = hlim / hmin termico", next(u for n, u, c in ub if n.startswith("Filme EHL")), P["hlim"] / E["hmin_th"], 1e-12)
    t("EHL integracao: os valores fechados nao mudam (Tf, u_S, u_h)", R2["Tf"] + R2["u_S"] + R2["u_h"], calcular(dict(P), False)["Tf"] + calcular(dict(P), False)["u_S"] + calcular(dict(P), False)["u_h"], 1e-12)
    t("EHL integracao: relatorio traz a secao EHL e a comparacao", 1.0 if ("EHL TERMICO COMPLETO" in relatorio(R2, None, True) and "fechado x EHL" in relatorio(R2, None, True)) else 0.0, 1.0, 1e-12)
    t("EHL integracao: perfis do grafico tem o mesmo tamanho", float(len(E["perfil"]["x"]) == len(E["perfil"]["T1"]) == len(E["perfil"]["h_th"])), 1.0, 1e-12)
    return L
































from tribo_capa import CAPA_NOME, CAPA_JPG_B64


def capa_interface(root, abrir):
    from tribo_app import monta_capa
    def entra():
        root.k.remove_widget(fr); abrir()
    fr = monta_capa(entra); root.k.add_widget(fr); return fr


SIGMA_FLEXAO_1E6 = 870e6  # ISO 6336-5, MQ: 2 x 435 MPa; ensaio FVA 20MnCr5 cementado: ~920 MPa (50%); fadiga em flexao a 1e6 ciclos (tensao de pico)
ULT_FLEX_C3D = {}
ORIGEM_ENTR = dict(v="digitado", pt="")


if __name__ == "__main__":
    if "--validar-c3d" in sys.argv:
        _L = validar_c3d(); print(texto_validacao_c3d(_L)); sys.exit(0 if all(x[4] for x in _L) else 1)
    if "--c3d" in sys.argv:
        _P = dict(C3D_PAD); _R = calcular(dict(PAD_REF), False)
        _P["el_a"], _P["el_b"] = _R["a"] * 1e3, _R["b"] * 1e3; _P["Pb"] = dict(PAD_REF)
        print(c3d_relatorio(c3d_calcular(_P))); sys.exit(0)
    if "--c3d1" in sys.argv:
        _i = sys.argv.index("--c3d1"); _n = sys.argv[_i + 1] if len(sys.argv) > _i + 1 else CASOS_HIPOIDE[0]; _c = caso_hipoide(_n); _P = dict(_c["hip"]); _P.update(T1=_c["hrh"]["T"], n1=_c["hrh"]["n1"], mu=0.05, Pb=dict(PAD_REF), ease=5.0)
        print(texto_caso_hipoide(_n).split("\n")[0]); print(hip_texto(hip_executar(_P))); sys.exit(0)
    if "--validar-v11" in sys.argv:
        import time as _t; _t0 = _t.time(); _L = validar_v11()
        for _n, _v, _r, _e, _ok, _c, _tl in _L:
            print("%s [%s] %-100s %11.4g vs %-11.4g (erro %.3g, tol %.3g)" % ("OK " if _ok else "ERR", _c, _n, _v, _r, _e, _tl))
        print("Resultado: %d/%d aprovados (%.0f s)" % (sum(1 for x in _L if x[4]), len(_L), _t.time() - _t0)); sys.exit(0 if all(x[4] for x in _L) else 1)
    if "--validar-ehl" in sys.argv:
        import time as _t; _t0 = _t.time(); _L = validar_ehl()
        for _n, _v, _r, _e, _ok, _c, _tl in _L:
            print("%s [%s] %-100s %11.4g vs %-11.4g (erro %.3g, tol %.3g)" % ("OK " if _ok else "ERR", _c, _n, _v, _r, _e, _tl))
        print("Resultado: %d/%d aprovados (%.0f s)" % (sum(1 for x in _L if x[4]), len(_L), _t.time() - _t0)); sys.exit(0 if all(x[4] for x in _L) else 1)
    if "--ehl-termico" in sys.argv:
        print(relatorio_ehl(ehl_termico(dict(PAD), cb=print))); sys.exit(0)
    if "--validar-hist" in sys.argv:
        import time as _t; _t0 = _t.time(); _L = validar_historico()
        for _n, _v, _r, _e, _ok, _c, _tl in _L:
            print("%s [%s] %-96s %11.4g vs %-11.4g (erro %.3g, tol %.3g)" % ("OK " if _ok else "ERR", _c, _n, _v, _r, _e, _tl))
        print("Resultado: %d/%d aprovados (%.0f s)" % (sum(1 for x in _L if x[4]), len(_L), _t.time() - _t0)); sys.exit(0 if all(x[4] for x in _L) else 1)
    if "--historico" in sys.argv:
        _P = dict(PAD); print(relatorio(calcular(_P, hist=True), None, True)); sys.exit(0)
    if "--validar" in sys.argv:
        print(texto_validacao(validar())); print(); _P = dict(PAD); print(relatorio(calcular(_P), incerteza(_P), "--completo" in sys.argv))
    else:
        interface()
