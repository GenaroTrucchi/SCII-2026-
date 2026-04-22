import numpy as np
import pandas as pd
from bokeh.layouts import column
from bokeh.models import Div
from bokeh.plotting import figure, output_file, show
from pathlib import Path
from scipy import signal


def base_dir() -> Path:
	# Carpeta raiz del proyecto (un nivel arriba de python/).
	return Path(__file__).resolve().parents[1]


def read_xls_5cols(file_name: str) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
	# Lee archivo de medicion y devuelve 5 columnas numericas.
	file_path = base_dir() / file_name
	if not file_path.exists():
		raise FileNotFoundError(f"No se encontro el archivo: {file_path}")

	df = pd.read_excel(file_path, header=None, engine="xlrd")
	if df.shape[1] < 5:
		raise ValueError(f"Se esperaban al menos 5 columnas en {file_path}")

	t = df.iloc[:, 0].to_numpy(dtype=float)
	c2 = df.iloc[:, 1].to_numpy(dtype=float)
	c3 = df.iloc[:, 2].to_numpy(dtype=float)
	c4 = df.iloc[:, 3].to_numpy(dtype=float)
	c5 = df.iloc[:, 4].to_numpy(dtype=float)
	return t, c2, c3, c4, c5


def nearest_index(t: np.ndarray, t_ref: float) -> int:
	# Busca el indice de muestra mas cercano a un tiempo deseado.
	return int(np.argmin(np.abs(t - t_ref)))


def chen_tf_2nd_order_with_zero(
	K: float,
	k1: float,
	k2: float,
	k3: float,
	t1: float,
	t_delay: float,
) -> tuple[np.ndarray, np.ndarray, tuple[float, float, float]]:
	# Implementacion algebraica de Chen para:
	# G(s) = K*(T3*s + 1) / ((T1*s + 1)*(T2*s + 1)).
	b = 4 * k1**3 * k3 - 3 * k1**2 * k2**2 - 4 * k2**3 + k3**2 + 6 * k1 * k2 * k3
	if b < 0:
		raise ValueError("Metodo de Chen invalido: b < 0. Ajustar puntos de muestreo.")

	den_aux = 2 * (k1**2 + k2)
	if den_aux == 0:
		raise ValueError("Metodo de Chen invalido: denominador nulo en calculo de alphas.")

	a1 = (k1 * k2 + k3 - np.sqrt(b)) / den_aux
	a2 = (k1 * k2 + k3 + np.sqrt(b)) / den_aux

	if a1 <= 0 or a2 <= 0 or np.isclose(a1, a2):
		raise ValueError("Metodo de Chen invalido: alphas fuera de rango para logaritmo.")

	beta = (k1 + a2) / (a1 - a2)

	dt = t1 - t_delay
	if dt <= 0:
		raise ValueError("Metodo de Chen invalido: t1 debe ser mayor que el tiempo de retardo.")

	T1 = -dt / np.log(a1)
	T2 = -dt / np.log(a2)
	T3 = beta * (T1 - T2) + T1

	num = K * np.array([T3, 1.0], dtype=float)
	den = np.convolve([T1, 1.0], [T2, 1.0]).astype(float)
	return num, den, (float(T1), float(T2), float(T3))


def _step_edges(u: np.ndarray) -> np.ndarray:
	# Detecta indices donde la entrada cambia bruscamente.
	amp = float(np.max(np.abs(u)))
	thr = 0.2 * amp if amp > 0 else 0.0
	return np.where(np.abs(np.diff(u)) > thr)[0] + 1


def main() -> None:
	# Carga Excel de RLC: t, i, vC, u y columna adicional (no usada en Chen).
	t, i_meas, vc_meas, u_meas, _ = read_xls_5cols("Curvas_Medidas_RLC_2026.xls")

	edges = _step_edges(u_meas)
	if edges.size == 0:
		raise ValueError("No se detectaron escalones en la entrada u(t).")

	# Se identifica sobre el primer escalon de subida para usar un tramo casi escalon.
	du = np.diff(u_meas)
	i_step = int(edges[0])
	for ie in edges:
		if du[int(ie) - 1] > 0:
			i_step = int(ie)
			break

	edge_pos = np.where(edges == i_step)[0]
	next_edge = int(edges[int(edge_pos[0]) + 1]) if edge_pos.size and int(edge_pos[0]) + 1 < edges.size else t.size - 1

	# Niveles pre y post escalon para normalizar la respuesta.
	pre_n = min(200, i_step)
	post_n = min(400, max(1, next_edge - i_step))
	u0 = float(np.mean(u_meas[i_step - pre_n:i_step])) if pre_n > 0 else float(u_meas[0])
	u1 = float(np.mean(u_meas[next_edge - post_n:next_edge])) if next_edge - post_n >= 0 else float(u_meas[-1])
	du_step = u1 - u0
	if np.isclose(du_step, 0.0):
		raise ValueError("No se pudo estimar amplitud de escalon distinta de cero.")

	y0 = float(np.mean(vc_meas[i_step - pre_n:i_step])) if pre_n > 0 else float(vc_meas[0])
	y1 = float(np.mean(vc_meas[next_edge - post_n:next_edge])) if next_edge - post_n >= 0 else float(vc_meas[-1])
	K_vc = (y1 - y0) / du_step
	if np.isclose(K_vc, 0.0):
		raise ValueError("Ganancia K para v_C cercana a cero; Chen no aplicable.")

	# Tiempos de muestreo de Chen dentro del primer semiperiodo del escalon.
	t_step = float(t[i_step])
	seg_dur = max(float(t[next_edge] - t_step), 10.0 * float(t[1] - t[0]))
	dt = 0.08 * seg_dur
	t1 = t_step + dt
	t2 = t_step + 2.0 * dt
	t3 = t_step + 3.0 * dt

	# Si quedaran muy cerca del siguiente cambio, se retraen para mantener consistencia.
	t_guard = t_step + 0.9 * seg_dur
	if t3 >= t_guard:
		dt = 0.2 * seg_dur
		t1 = t_step + 0.2 * dt
		t2 = t1 + dt
		t3 = t2 + dt

	i1 = nearest_index(t, t1)
	i2 = nearest_index(t, t2)
	i3 = nearest_index(t, t3)

	p = np.array([vc_meas[i1], vc_meas[i2], vc_meas[i3]], dtype=float)
	t_pts = np.array([t[i1], t[i2], t[i3]], dtype=float)

	# Coeficientes adimensionales de Chen para salida de capacitor.
	k = (p - y0) / (du_step * K_vc) - 1.0

	num_vc, den_vc, (T1, T2, T3) = chen_tf_2nd_order_with_zero(
		K_vc,
		float(k[0]),
		float(k[1]),
		float(k[2]),
		float(t_pts[0]),
		t_step,
	)

	# Simulacion con entrada desplazada para respetar condicion inicial del tramo medido.
	_, vc_rel, _ = signal.lsim((num_vc, den_vc), U=(u_meas - u0), T=t)
	vc_chen = y0 + vc_rel

	# Estimacion de parametros fisicos del RLC usando:
	#   G_vC(s) = 1 / (L*C*s^2 + R*C*s + 1)
	# de donde: LC = den_vc[0], RC = den_vc[1].
	lc_est = float(den_vc[0])
	rc_est = float(den_vc[1])

	# Se estima C desde la relacion i = C * dvC/dt, sobre el tramo del primer escalon.
	dvc_dt = np.gradient(vc_meas, t)
	i_seg = i_meas[i_step:next_edge]
	dvc_seg = dvc_dt[i_step:next_edge]

	thr_dvc = 0.05 * float(np.max(np.abs(dvc_seg))) if dvc_seg.size else 0.0
	valid = np.abs(dvc_seg) > thr_dvc
	if not np.any(valid):
		raise ValueError("No se pudo estimar C a partir de i = C*dvC/dt.")

	c_samples = np.abs(i_seg[valid] / dvc_seg[valid])
	C_est = float(np.median(c_samples))
	if np.isclose(C_est, 0.0):
		raise ValueError("C estimada cercana a cero; no se pueden calcular R y L.")

	R_est = rc_est / C_est
	L_est = lc_est / C_est

	# Corriente de Chen a partir de i = C * dvC/dt.
	i_chen = C_est * np.gradient(vc_chen, t)

	print("\n--- RLC identificado por Chen (salida v_C) ---")
	print(f"K_vC = {K_vc:.6g}")
	print(f"T1   = {T1:.6g}")
	print(f"T2   = {T2:.6g}")
	print(f"T3   = {T3:.6g}")
	print(f"R    = {R_est:.6g} ohm")
	print(f"L    = {L_est:.6g} H")
	print(f"C    = {C_est:.6g} F")

	# Panel HTML con resultados numericos para que queden visibles en el reporte.
	results_html = Div(
		text=(
			"<h3>Parametros identificados (Chen)</h3>"
			f"<p><b>K_vC:</b> {K_vc:.6g} &nbsp; "
			f"<b>T1:</b> {T1:.6g} s &nbsp; "
			f"<b>T2:</b> {T2:.6g} s &nbsp; "
			f"<b>T3:</b> {T3:.6g} s</p>"
			f"<p><b>R:</b> {R_est:.6g} ohm &nbsp; "
			f"<b>L:</b> {L_est:.6g} H &nbsp; "
			f"<b>C:</b> {C_est:.6g} F</p>"
		),
		width=950,
	)

	manual_steps_html = Div(
		text=(
			"<h3>Paso a paso para hacerlo a mano</h3>"
			"<ol>"
			"<li>Cargar del Excel las señales t, i(t), vC(t) y u(t).</li>"
			"<li>Detectar el instante del primer escalon de subida en u(t): t0.</li>"
			"<li>Calcular niveles pre/post escalon: u0, u1, y0, y1 en ventanas antes y despues de t0.</li>"
			"<li>Obtener la ganancia estatica de vC: K = (y1 - y0) / (u1 - u0).</li>"
			"<li>Elegir tres tiempos luego del escalon (t1, t2, t3) dentro del mismo semiperiodo.</li>"
			"<li>Tomar p1=vC(t1), p2=vC(t2), p3=vC(t3) y normalizar: k_i = (p_i - y0)/(K*(u1-u0)) - 1.</li>"
			"<li>Aplicar ecuaciones de Chen para hallar T1, T2 y T3.</li>"
			"<li>Armar el modelo: G_vC(s)=K*(T3*s+1)/((T1*s+1)(T2*s+1)).</li>"
			"<li>Simular el modelo con la entrada medida u(t) y comparar con vC medida.</li>"
			"<li>Obtener parametros fisicos: LC=coef s^2, RC=coef s; estimar C con i=C*dvC/dt, luego R=RC/C y L=LC/C.</li>"
			"</ol>"
			f"<p><b>Valores usados en esta corrida:</b> u0={u0:.6g}, u1={u1:.6g}, y0={y0:.6g}, y1={y1:.6g}, t0={t_step:.6g} s.</p>"
		),
		width=950,
	)

	# Grafica 1: entrada medida tomada directamente del Excel.
	p_u = figure(
		title="Entrada u(t) medida (Excel)",
		x_axis_label="Tiempo [s]",
		y_axis_label="Voltaje [V]",
		width=950,
		height=240,
		tools="pan,wheel_zoom,box_zoom,reset,save,hover",
	)
	p_u.line(t, u_meas, line_width=2, color="royalblue")

	# Grafica 2: comparacion de salida medida vs salida obtenida por Chen.
	p_cmp = figure(
		title="v_C(t): medida vs modelo Chen",
		x_axis_label="Tiempo [s]",
		y_axis_label="Voltaje [V]",
		width=950,
		height=280,
		tools="pan,wheel_zoom,box_zoom,reset,save,hover",
	)
	p_cmp.line(t, vc_meas, line_width=2, color="royalblue", legend_label="v_C medida (Excel)")
	p_cmp.line(t, vc_chen, line_width=2, color="darkorange", line_dash="dashed", legend_label="v_C modelo Chen")
	p_cmp.scatter(t_pts, p, size=8, color="darkorange", legend_label="Puntos Chen")
	p_cmp.legend.location = "top_right"

	# Tercera figura opcional: corriente medida para referencia del caso.
	p_i = figure(
		title="Corriente i(t) medida (Excel)",
		x_axis_label="Tiempo [s]",
		y_axis_label="Corriente [A]",
		width=950,
		height=220,
		tools="pan,wheel_zoom,box_zoom,reset,save,hover",
	)
	p_i.line(t, i_meas, line_width=2, color="royalblue", legend_label="i medida (Excel)")
	p_i.line(t, i_chen, line_width=2, color="darkorange", line_dash="dashed", legend_label="i modelo Chen")
	p_i.legend.location = "top_right"

	output_file("rlc_identificacion_bokeh.html", title="RLC identificacion Chen - Bokeh")
	show(column(results_html, manual_steps_html, p_u, p_cmp, p_i))


if __name__ == "__main__":
	main()
