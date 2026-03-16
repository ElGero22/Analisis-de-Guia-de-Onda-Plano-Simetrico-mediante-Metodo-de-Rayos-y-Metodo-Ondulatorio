"""
Taller 1 - Guia de Onda Plano Simetrico
Analisis por Metodo de Rayos (Parte 1) y Metodo Ondulatorio (Parte 2)

Universidad Nacional de Colombia - Sede Medellin
Parametros: n_co=1.5, n_cl=n_s=1.0, h=1 mum, lambda0=1 mum
"""

import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches

# ============================================================
# PARAMETROS DEL GUIA DE ONDA
# ============================================================
n_co    = 1.5        # Indice de refraccion del nucleo
n_cl    = 1.0        # Indice de refraccion del revestimiento (= sustrato)
h       = 1.0e-6     # Ancho del nucleo [m]
lambda0 = 1.0e-6     # Longitud de onda en vacio [m]
k0      = 2*np.pi / lambda0   # Numero de onda en vacio [rad/m]

# Parametros derivados
NA      = np.sqrt(n_co**2 - n_cl**2)          # Apertura numerica
V       = k0 * (h/2) * NA                      # Parametro V normalizado
R       = k0 * NA                              # Radio del circulo (= V en unidades normalizadas)
theta_c = np.arcsin(n_cl/n_co)                # Angulo critico [rad]

print("=" * 55)
print("    PARAMETROS DEL GUIA DE ONDA")
print("=" * 55)
print(f"  n_co    = {n_co}")
print(f"  n_cl    = {n_cl}")
print(f"  h       = {h*1e6:.1f} mum")
print(f"  lambda0 = {lambda0*1e6:.1f} mum")
print(f"  NA      = {NA:.6f}")
print(f"  V       = {V:.6f}")
print(f"  theta_c = {np.degrees(theta_c):.6f}deg")
print()


# ============================================================
# PARTE 1 - METODO DE RAYOS
# ============================================================
# Fase de reflexion TE en TIR (theta = angulo con la normal de la interfaz)
def phi_TE(theta):
    val = np.sin(theta)**2 - (n_cl/n_co)**2
    if val <= 0:
        return np.nan
    return np.arctan(np.sqrt(val) / np.cos(theta))

# Fase de reflexion TM en TIR (formula estandar de Fresnel)
def phi_TM(theta):
    val = np.sin(theta)**2 - (n_cl/n_co)**2
    if val <= 0:
        return np.nan
    return np.arctan(np.sqrt(val) / (np.cos(theta) * (n_cl/n_co)**2))

# Ecuacion de autoconsistencia (guia simetrico)
# n_co * k0 * h * cos(theta) - 2*phi - m*pi = 0
def f_TE_ray(theta, m):
    p = phi_TE(theta)
    return np.nan if np.isnan(p) else n_co*k0*h*np.cos(theta) - 2*p - m*np.pi

def f_TM_ray(theta, m):
    p = phi_TM(theta)
    return np.nan if np.isnan(p) else n_co*k0*h*np.cos(theta) - 2*p - m*np.pi

# Busqueda de raices en (theta_c, 90deg)
eps       = 1e-8
theta_arr = np.linspace(theta_c + eps, np.pi/2 - eps, 500_000)

modos_TE_ray = []
modos_TM_ray = []

print("=" * 55)
print("    METODO DE RAYOS")
print("=" * 55)
print("  Modos TE:")
for m in range(10):
    fvals = np.array([f_TE_ray(t, m) for t in theta_arr])
    for j in range(len(theta_arr) - 1):
        if np.isfinite(fvals[j]) and np.isfinite(fvals[j+1]) and fvals[j]*fvals[j+1] < 0:
            try:
                th   = brentq(f_TE_ray, theta_arr[j], theta_arr[j+1], args=(m,))
                neff = n_co * np.sin(th)
                phi  = phi_TE(th)
                modos_TE_ray.append({'m': m, 'theta': th, 'neff': neff, 'phi': phi})
                print(f"    TE_{m}: theta = {np.degrees(th):.6f}deg,  "
                      f"neff = {neff:.8f},  phi_TE = {np.degrees(phi):.4f}deg")
            except Exception:
                pass

print("  Modos TM:")
for m in range(10):
    fvals = np.array([f_TM_ray(t, m) for t in theta_arr])
    for j in range(len(theta_arr) - 1):
        if np.isfinite(fvals[j]) and np.isfinite(fvals[j+1]) and fvals[j]*fvals[j+1] < 0:
            try:
                th   = brentq(f_TM_ray, theta_arr[j], theta_arr[j+1], args=(m,))
                neff = n_co * np.sin(th)
                phi  = phi_TM(th)
                modos_TM_ray.append({'m': m, 'theta': th, 'neff': neff, 'phi': phi})
                print(f"    TM_{m}: theta = {np.degrees(th):.6f}deg,  "
                      f"neff = {neff:.8f},  phi_TM = {np.degrees(phi):.4f}deg")
            except Exception:
                pass


# ============================================================
# PARTE 2 - METODO ONDULATORIO
# ============================================================
# Ecuaciones caracteristicas TE
def ce_TE_even(kappa):
    g2 = R**2 - kappa**2
    if g2 <= 0:
        return 1e10
    t = np.tan(kappa * h/2)
    return np.sqrt(g2) - kappa * t if np.isfinite(t) else 1e10

def ce_TE_odd(kappa):
    g2 = R**2 - kappa**2
    if g2 <= 0:
        return 1e10
    t = np.tan(kappa * h/2)
    return np.sqrt(g2) + kappa / t if abs(t) > 1e-12 and np.isfinite(t) else 1e10

# Ecuaciones caracteristicas TM
def ce_TM_even(kappa):
    g2 = R**2 - kappa**2
    if g2 <= 0:
        return 1e10
    t = np.tan(kappa * h/2)
    return np.sqrt(g2) - (n_co/n_cl)**2 * kappa * t if np.isfinite(t) else 1e10

def ce_TM_odd(kappa):
    g2 = R**2 - kappa**2
    if g2 <= 0:
        return 1e10
    t = np.tan(kappa * h/2)
    return np.sqrt(g2) + (n_co/n_cl)**2 * kappa / t if abs(t) > 1e-12 and np.isfinite(t) else 1e10

kappa_arr   = np.linspace(eps, R - eps, 2_000_000)
modos_TE_w  = []
modos_TM_w  = []

print()
print("=" * 55)
print("    METODO ONDULATORIO")
print("=" * 55)
for label, f_ev, f_od, lst in [
        ('TE', ce_TE_even, ce_TE_odd, modos_TE_w),
        ('TM', ce_TM_even, ce_TM_odd, modos_TM_w)]:
    print(f"  Modos {label}:")
    for func, tipo in [(f_ev, 'par'), (f_od, 'impar')]:
        fv = np.array([func(k) for k in kappa_arr])
        for j in range(len(kappa_arr) - 1):
            cond_sign  = fv[j]*fv[j+1] < 0
            cond_jump  = abs(fv[j] - fv[j+1]) < 2*R
            cond_fin   = np.isfinite(fv[j]) and np.isfinite(fv[j+1])
            if cond_fin and cond_jump and cond_sign:
                try:
                    kap = brentq(func, kappa_arr[j], kappa_arr[j+1])
                    gam = np.sqrt(max(R**2 - kap**2, 0))
                    bs  = np.sqrt(max((n_co*k0)**2 - kap**2, 0))
                    ne  = bs / k0
                    if n_cl < ne < n_co:
                        th = np.arcsin(ne / n_co)
                        lst.append({'kappa': kap, 'gamma': gam,
                                    'neff': ne, 'theta': th, 'type': tipo})
                        print(f"    {label} ({tipo}): "
                              f"kappa = {kap/1e6:.6f} mum??,  "
                              f"gamma = {gam/1e6:.6f} mum??,  "
                              f"neff = {ne:.8f},  "
                              f"theta = {np.degrees(th):.6f}deg")
                except Exception:
                    pass

    lst.sort(key=lambda x: -x['neff'])
    for i, m in enumerate(lst):
        m['m'] = i

# ============================================================
# COMPARACION
# ============================================================
print()
print("=" * 55)
print("    COMPARACION RAYOS vs. ONDULATORIO")
print("=" * 55)
header = f"{'Modo':<8} {'theta_R(deg)':<14} {'neff_R':<14} {'theta_W(deg)':<14} {'neff_W':<14} {'Delta(%)'}"
print(header)
for r, w in zip(modos_TE_ray, modos_TE_w):
    err = abs(r['neff'] - w['neff']) / w['neff'] * 100
    print(f"TE_{r['m']}     {np.degrees(r['theta']):.6f}    {r['neff']:.8f}    "
          f"{np.degrees(w['theta']):.6f}    {w['neff']:.8f}    {err:.4f}")
for r, w in zip(modos_TM_ray, modos_TM_w):
    err = abs(r['neff'] - w['neff']) / w['neff'] * 100
    print(f"TM_{r['m']}     {np.degrees(r['theta']):.6f}    {r['neff']:.8f}    "
          f"{np.degrees(w['theta']):.6f}    {w['neff']:.8f}    {err:.4f}")


# ============================================================
# FIGURA 1 - Autoconsistencia (Metodo de Rayos)
# ============================================================
fig, axes = plt.subplots(1, 2, figsize=(14, 5))
tp = np.linspace(theta_c + 1e-5, np.pi/2 - 1e-5, 4000)
colores = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728']

for ax, func, modos, titulo in [
        (axes[0], f_TE_ray, modos_TE_ray, 'Metodo de Rayos - Modos TE'),
        (axes[1], f_TM_ray, modos_TM_ray, 'Metodo de Rayos - Modos TM')]:
    for m in range(4):
        fv = [func(t, m) for t in tp]
        ax.plot(np.degrees(tp), fv, color=colores[m], label=f'$m={m}$', lw=1.8)
    ax.axhline(0, color='k', lw=0.8)
    ax.axvline(np.degrees(theta_c), color='r', ls='--', lw=1.5,
               label=f'$\\theta_c={np.degrees(theta_c):.1f}deg$')
    for mo in modos:
        ax.axvline(np.degrees(mo['theta']), color='gray', ls=':', alpha=0.6)
    ax.set_xlim(40, 92); ax.set_ylim(-15, 20)
    ax.set_xlabel('$\\theta$ (deg)', fontsize=13)
    ax.set_ylabel('$f(\\theta, m)$ (rad)', fontsize=13)
    ax.set_title(titulo, fontsize=13)
    ax.legend(fontsize=10); ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.savefig('fig1_rayos.png', dpi=160, bbox_inches='tight')
plt.close()

# ============================================================
# FIGURA 2 - Solucion Grafica TE
# ============================================================
fig, ax = plt.subplots(figsize=(8, 7))
kh2_vec = np.linspace(0.01, V + 0.3, 3000)
ax.plot(kh2_vec, np.sqrt(np.maximum(V**2 - kh2_vec**2, 0)),
        'k-', lw=2.5, label=f'$R = V = {V:.3f}$')
for p in range(5):
    seg = np.linspace(p*np.pi + 0.01, min(p*np.pi + np.pi/2 - 0.01, V + 0.3), 800)
    if len(seg) > 1:
        gv = seg * np.tan(seg)
        ax.plot(seg, np.where(gv > 0, gv, np.nan), 'b-', lw=1.8,
                label='TE par' if p == 0 else '')
    seg2 = np.linspace(p*np.pi + np.pi/2 + 0.01, min(p*np.pi + np.pi - 0.01, V + 0.3), 800)
    if len(seg2) > 1:
        t2 = np.tan(seg2)
        gv2 = np.where(abs(t2) > 1e-10, -seg2/t2, np.nan)
        ax.plot(seg2, np.where(gv2 > 0, gv2, np.nan), 'r-', lw=1.8,
                label='TE impar' if p == 0 else '')
for mo in modos_TE_w:
    kh = mo['kappa']*h/2; gh = mo['gamma']*h/2
    ax.plot(kh, gh, 'go', ms=11, zorder=6)
    ax.annotate(f"TE$_{mo['m']}$\n$n_{{eff}}={mo['neff']:.4f}$",
                xy=(kh, gh), xytext=(kh + 0.08, gh + 0.18),
                fontsize=9.5, color='darkgreen',
                arrowprops=dict(arrowstyle='->', color='darkgreen'))
ax.set_xlim(0, V + 0.3); ax.set_ylim(0, V + 0.3)
ax.set_aspect('equal')
ax.set_xlabel('$\\kappa h/2$', fontsize=14)
ax.set_ylabel('$\\gamma h/2$', fontsize=14)
ax.set_title('Solucion Grafica - Modos TE', fontsize=13)
ax.legend(fontsize=11); ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('fig2_ondulatorio_TE.png', dpi=160, bbox_inches='tight')
plt.close()

# ============================================================
# FIGURA 3 - Solucion Grafica TM
# ============================================================
fig, ax = plt.subplots(figsize=(8, 7))
ax.plot(kh2_vec, np.sqrt(np.maximum(V**2 - kh2_vec**2, 0)),
        'k-', lw=2.5, label=f'$R = V = {V:.3f}$')
ratio = (n_co/n_cl)**2
for p in range(5):
    seg = np.linspace(p*np.pi + 0.01, min(p*np.pi + np.pi/2 - 0.01, V + 0.3), 800)
    if len(seg) > 1:
        gv = ratio * seg * np.tan(seg)
        ax.plot(seg, np.where(gv > 0, gv, np.nan), 'b-', lw=1.8,
                label='TM par' if p == 0 else '')
    seg2 = np.linspace(p*np.pi + np.pi/2 + 0.01, min(p*np.pi + np.pi - 0.01, V + 0.3), 800)
    if len(seg2) > 1:
        t2 = np.tan(seg2)
        gv2 = np.where(abs(t2) > 1e-10, -ratio*seg2/t2, np.nan)
        ax.plot(seg2, np.where(gv2 > 0, gv2, np.nan), 'r-', lw=1.8,
                label='TM impar' if p == 0 else '')
for mo in modos_TM_w:
    kh = mo['kappa']*h/2; gh = mo['gamma']*h/2
    ax.plot(kh, gh, 'ms', ms=11, zorder=6)
    ax.annotate(f"TM$_{mo['m']}$\n$n_{{eff}}={mo['neff']:.4f}$",
                xy=(kh, gh), xytext=(kh + 0.08, gh - 0.3),
                fontsize=9.5, color='purple',
                arrowprops=dict(arrowstyle='->', color='purple'))
ax.set_xlim(0, V + 0.3); ax.set_ylim(0, V + 0.3)
ax.set_aspect('equal')
ax.set_xlabel('$\\kappa h/2$', fontsize=14)
ax.set_ylabel('$\\gamma h/2$', fontsize=14)
ax.set_title('Solucion Grafica - Modos TM', fontsize=13)
ax.legend(fontsize=11); ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('fig3_ondulatorio_TM.png', dpi=160, bbox_inches='tight')
plt.close()

# ============================================================
# FIGURAS 4 & 5 - Distribuciones de campo
# ============================================================
x_co  = np.linspace(-h/2,  h/2,    600)
x_pos = np.linspace( h/2,  h/2 + 2.5e-6, 400)
x_neg = np.linspace(-h/2 - 2.5e-6, -h/2, 400)
x_all = np.concatenate([x_neg, x_co, x_pos])

def campo_TE(mo):
    kap, gam = mo['kappa'], mo['gamma']
    if mo['type'] == 'par':
        C0 = np.cos(kap*h/2)
        Ey_co = np.cos(kap*x_co)
        Ey_p  = C0 * np.exp(-gam*(x_pos - h/2))
        Ey_n  = C0 * np.exp(-gam*(-x_neg - h/2))
    else:
        C0 = np.sin(kap*h/2)
        Ey_co = np.sin(kap*x_co)
        Ey_p  =  C0 * np.exp(-gam*(x_pos - h/2))
        Ey_n  = -C0 * np.exp(-gam*(-x_neg - h/2))
    Ey = np.concatenate([Ey_n, Ey_co, Ey_p])
    Ey /= np.max(np.abs(Ey))
    om  = 2*np.pi*3e8/lambda0; mu0 = 4*np.pi*1e-7
    Hx  = -mo['neff']*k0/(om*mu0) * Ey
    Hx /= np.max(np.abs(Hx))
    return Ey, Hx

def campo_TM(mo):
    kap, gam = mo['kappa'], mo['gamma']
    if mo['type'] == 'par':
        C0 = np.cos(kap*h/2)
        Hy_co = np.cos(kap*x_co)
        Hy_p  = C0 * np.exp(-gam*(x_pos - h/2))
        Hy_n  = C0 * np.exp(-gam*(-x_neg - h/2))
    else:
        C0 = np.sin(kap*h/2)
        Hy_co = np.sin(kap*x_co)
        Hy_p  =  C0 * np.exp(-gam*(x_pos - h/2))
        Hy_n  = -C0 * np.exp(-gam*(-x_neg - h/2))
    Hy = np.concatenate([Hy_n, Hy_co, Hy_p])
    Hy /= np.max(np.abs(Hy))
    eps_all = np.concatenate([np.full_like(x_neg, n_cl**2),
                               np.full_like(x_co, n_co**2),
                               np.full_like(x_pos, n_cl**2)])
    eps0 = 8.854e-12; om = 2*np.pi*3e8/lambda0
    Ex = -mo['neff']*k0/(om*eps0*eps_all) * Hy
    Ex /= np.max(np.abs(Ex))
    return Hy, Ex

xp = x_all * 1e6

# Fig 4 - TE
fig, axes = plt.subplots(3, 2, figsize=(12, 11))
for idx, mo in enumerate(modos_TE_w):
    Ey, Hx = campo_TE(mo)
    for ax, campo, ylabel, color, fcolor in [
            (axes[idx,0], Ey, '$\\mathcal{E}_y$', 'b', 'steelblue'),
            (axes[idx,1], Hx, '$\\mathcal{H}_x$', 'r', 'salmon')]:
        ax.fill_between([-0.5, 0.5], [-1.5, 1.5], alpha=0.1, color=fcolor)
        ax.plot(xp, campo, color=color, lw=2.2)
        ax.axhline(0, color='k', lw=0.6)
        ax.axvline(-0.5, color=color, lw=1, ls='--')
        ax.axvline( 0.5, color=color, lw=1, ls='--')
        ax.set_ylim(-1.4, 1.4)
        ax.set_xlabel('$x$ (mum)', fontsize=12)
        ax.set_ylabel(f'{ylabel} (norm.)', fontsize=12)
        tipo = mo['type']
        ax.set_title(f'TE$_{idx}$ ({tipo}) -- {ylabel},  $n_{{eff}}={mo["neff"]:.5f}$', fontsize=11)
        ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('fig4_campos_TE.png', dpi=160, bbox_inches='tight')
plt.close()

# Fig 5 - TM
fig, axes = plt.subplots(3, 2, figsize=(12, 11))
for idx, mo in enumerate(modos_TM_w):
    Hy, Ex = campo_TM(mo)
    for ax, campo, ylabel, color, fcolor in [
            (axes[idx,0], Hy, '$\\mathcal{H}_y$', 'g', 'limegreen'),
            (axes[idx,1], Ex, '$\\mathcal{E}_x$', 'darkorange', 'moccasin')]:
        ax.fill_between([-0.5, 0.5], [-1.5, 1.5], alpha=0.1, color=fcolor)
        ax.plot(xp, campo, color=color, lw=2.2)
        ax.axhline(0, color='k', lw=0.6)
        ax.axvline(-0.5, color=color, lw=1, ls='--')
        ax.axvline( 0.5, color=color, lw=1, ls='--')
        ax.set_ylim(-1.4, 1.4)
        ax.set_xlabel('$x$ (mum)', fontsize=12)
        ax.set_ylabel(f'{ylabel} (norm.)', fontsize=12)
        tipo = mo['type']
        ax.set_title(f'TM$_{idx}$ ({tipo}) -- {ylabel},  $n_{{eff}}={mo["neff"]:.5f}$', fontsize=11)
        ax.grid(True, alpha=0.3)
plt.tight_layout()
plt.savefig('fig5_campos_TM.png', dpi=160, bbox_inches='tight')
plt.close()

print()
print("Todas las figuras guardadas correctamente.")
