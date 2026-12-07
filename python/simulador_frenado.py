import sys
import os
import math
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else "graficos"
os.makedirs(OUT, exist_ok=True)

g = 9.81
m = 1103.0
a_f = 6.0
t_r = 1.0
L_ejes = 2.50
h_cg = 0.55
w_del = 0.60
mu = 0.8
largo = 4.25
c_fe = 460.0
gamma = 0.90
m_disco = 5.0
P_max = 80.0
t75 = 0.36
mejora_acerada = 0.25
a_mejorada = 8.0

C1, C2, C3, ROJO = "#2a78d6", "#eb6834", "#1baf7a", "#e30513"
INK2, GRID = "#52514e", "#e6e5e1"
plt.rcParams.update({
    "font.family": "Liberation Sans", "font.size": 10,
    "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.8, "lines.linewidth": 2,
    "legend.frameon": False, "figure.dpi": 200,
})


def kmh(v):
    return v / 3.6


def guardar(fig, nombre):
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, nombre), dpi=200)
    plt.close(fig)


def posicion(t, v0, a=a_f):
    return v0 * t - 0.5 * a * t ** 2


def velocidad(t, v0, a=a_f):
    return v0 - a * t


def distancia_frenado(v0, a=a_f):
    return v0 ** 2 / (2 * a)


def distancia_detencion(v0, a=a_f, tr=t_r):
    return tr * v0 + v0 ** 2 / (2 * a)


def derivada_detencion(v0, a=a_f, tr=t_r):
    return tr + v0 / a


R = {}

tabla = []
for V in (40, 60, 80, 100):
    v0 = kmh(V)
    tabla.append({
        "V": V,
        "t_frenado": v0 / a_f,
        "d_frenado": distancia_frenado(v0),
        "d_detencion": distancia_detencion(v0),
        "D_prima_m_por_kmh": derivada_detencion(v0) / 3.6,
        "Ec_kJ": 0.5 * m * v0 ** 2 / 1000,
    })
R["velocidad"] = tabla

F = m * a_f
v0 = kmh(100)
R["masa"] = {
    "F_N": F,
    "d_prima_m_por_kg": v0 ** 2 / (2 * F),
    "casos": [{"m": mm, "a": F / mm, "d": mm * v0 ** 2 / (2 * F)} for mm in (1103, 1178, 1460)],
    "d_neumatico": v0 ** 2 / (2 * mu * g),
}

W = m * g
dW = m * a_f * h_cg / L_ejes
phi = (w_del * W + dW) / W
R["carga"] = {"dW_N": dW, "delantero_estatico_N": w_del * W, "delantero_frenando_N": w_del * W + dW, "phi": phi}

Ec = 0.5 * m * v0 ** 2
Q = gamma * phi * Ec / 2
k = gamma * phi * m * a_f / (2 * m_disco * c_fe)
R["temperatura"] = {
    "Ec_kJ": Ec / 1000,
    "Q_por_disco_kJ": Q / 1000,
    "k_C_por_m": k,
    "dT_por_frenada": Q / (m_disco * c_fe),
    "dTdt_max": k * v0,
    "dT_prima_por_kg": -Q / (m_disco ** 2 * c_fe),
    "dT_disco_20pct": Q / (1.2 * m_disco * c_fe),
}

tau_goma = t75 / math.log(4)
tau_acero = tau_goma * (1 - mejora_acerada)
R["presion"] = {
    "tau_goma": tau_goma,
    "tau_acero": tau_acero,
    "dPdt_max_goma": P_max / tau_goma,
    "dPdt_max_acero": P_max / tau_acero,
    "t90_goma": tau_goma * math.log(10),
    "t90_acero": tau_acero * math.log(10),
    "ahorro_m_100kmh": v0 * (tau_goma - tau_acero),
}


def flujo(v, a=a_f, L=largo, tr=t_r):
    return 3600 * v / (L + tr * v + v ** 2 / (2 * a))


def derivada_flujo(v, a=a_f, L=largo, tr=t_r):
    s = L + tr * v + v ** 2 / (2 * a)
    return 3600 * (L - v ** 2 / (2 * a)) / s ** 2


v_opt = math.sqrt(2 * a_f * largo)
v_opt2 = math.sqrt(2 * a_mejorada * largo)
R["optimizacion"] = {
    "v_opt_kmh": v_opt * 3.6,
    "q_max": flujo(v_opt),
    "q_prima_antes": derivada_flujo(0.5 * v_opt),
    "q_prima_despues": derivada_flujo(1.5 * v_opt),
    "v_opt_mejorada_kmh": v_opt2 * 3.6,
    "q_max_mejorada": flujo(v_opt2, a_mejorada),
}

ts = np.linspace(0, v0 / a_f, 300)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].plot(ts, velocidad(ts, v0) * 3.6, color=C1)
ax[0].set_xlabel("t (s)")
ax[0].set_ylabel("v(t) = x′(t) (km/h)")
ax[1].plot(ts, posicion(ts, v0), color=C1)
ax[1].set_xlabel("t (s)")
ax[1].set_ylabel("x(t) (m)")
ax[1].annotate(f"{distancia_frenado(v0):.1f} m".replace(".", ","), (ts[-1], posicion(ts[-1], v0)), xytext=(-44, 6), textcoords="offset points", color=INK2, fontsize=8)
guardar(fig, "g1_frenado_v_x.png")

Vs = np.linspace(0, 120, 200)
vv = kmh(Vs)
fig, ax = plt.subplots(figsize=(6.4, 3.0))
ax.plot(Vs, distancia_detencion(vv), color=C1, label="Detención total (reacción 1 s + frenado)")
ax.plot(Vs, distancia_frenado(vv), color=C2, label="Solo frenado")
for r in tabla:
    ax.plot(r["V"], r["d_detencion"], "o", color=C1, ms=5, mec="white", mew=1.2)
    ax.annotate(f"{r['d_detencion']:.0f} m", (r["V"], r["d_detencion"]), xytext=(-10, 7), textcoords="offset points", fontsize=8, color=INK2)
ax.set_xlabel("Velocidad inicial (km/h)")
ax.set_ylabel("Distancia (m)")
ax.legend(fontsize=8, loc="upper left")
guardar(fig, "g2_distancia_velocidad.png")

tp = np.linspace(0, 1.2, 300)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
for tau, col, lab in ((tau_goma, C2, f"Manguera de goma (τ = {tau_goma:.2f} s)"), (tau_acero, C1, f"Línea acerada (τ = {tau_acero:.2f} s)")):
    ax[0].plot(tp, P_max * (1 - np.exp(-tp / tau)), color=col, label=lab.replace(".", ","))
    ax[1].plot(tp, P_max / tau * np.exp(-tp / tau), color=col)
ax[0].axhline(0.75 * P_max, color=INK2, lw=1, ls="--")
ax[0].set_xlabel("t (s)")
ax[0].set_ylabel("P(t) (bar)")
ax[0].legend(fontsize=8, loc="lower right")
ax[1].set_xlabel("t (s)")
ax[1].set_ylabel("P′(t) (bar/s)")
guardar(fig, "g3_presion.png")

tt = np.linspace(0, v0 / a_f, 200)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].plot(tt, k * velocidad(tt, v0), color=C2)
ax[0].plot(0, k * v0, "o", color=ROJO, ms=6, mec="white", mew=1.2)
ax[0].set_xlabel("t (s)")
ax[0].set_ylabel("dT/dt (°C/s)")
ax[1].plot(tt, 20 + k * posicion(tt, v0), color=C2)
ax[1].set_xlabel("t (s)")
ax[1].set_ylabel("T(t) del disco (°C)")
guardar(fig, "g4_temperatura_frenada.png")

mds = np.linspace(3, 9, 200)
fig, ax = plt.subplots(figsize=(6.4, 3.0))
ax.plot(mds, Q / (mds * c_fe), color=C2)
for md, col in ((m_disco, ROJO), (1.2 * m_disco, C3)):
    y = Q / (md * c_fe)
    ax.plot(md, y, "o", color=col, ms=6, mec="white", mew=1.2)
    ax.annotate(f"{md:.0f} kg: {y:.0f} °C", (md, y), xytext=(8, 6), textcoords="offset points", fontsize=8, color=INK2)
ax.set_xlabel("Masa de cada disco delantero (kg)")
ax.set_ylabel("Aumento de temperatura por frenada (°C)")
guardar(fig, "g5_temperatura_masa_disco.png")

Vq = np.linspace(1, 120, 400)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9))
ax[0].plot(Vq, flujo(kmh(Vq)), color=C1, label="a = 6 m/s²")
ax[0].plot(Vq, flujo(kmh(Vq), a_mejorada), color=C3, label="a = 8 m/s²")
ax[0].plot(v_opt * 3.6, flujo(v_opt), "o", color=ROJO, ms=6, mec="white", mew=1.2)
ax[0].axvline(v_opt * 3.6, color=ROJO, lw=1, ls="--")
ax[0].set_xlabel("v (km/h)")
ax[0].set_ylabel("q(v) (autos/h)")
ax[0].legend(fontsize=8, loc="lower right")
ax[1].plot(Vq, derivada_flujo(kmh(Vq)), color=C1)
ax[1].axhline(0, color=INK2, lw=1, ls="--")
ax[1].axvline(v_opt * 3.6, color=ROJO, lw=1, ls="--")
ax[1].plot(v_opt * 3.6, 0, "o", color=ROJO, ms=6, mec="white", mew=1.2)
ax[1].set_xlabel("v (km/h)")
ax[1].set_ylabel("q′(v)")
guardar(fig, "g6_optimizacion.png")

if __name__ == "__main__":
    print(json.dumps(R, indent=1, ensure_ascii=False))
