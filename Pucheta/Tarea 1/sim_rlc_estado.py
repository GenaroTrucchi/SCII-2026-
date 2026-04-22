from __future__ import annotations

import numpy as np
from bokeh.layouts import column
from bokeh.models import Span
from bokeh.plotting import figure, output_file, show
from scipy import signal


def _extrema_points(t: np.ndarray, y: np.ndarray) -> list[tuple[float, float, str]]:
    # Busca los indices de maximo y minimo para marcarlos en la grafica.
    i_max = int(np.argmax(y))
    i_min = int(np.argmin(y))
    points = [(float(t[i_max]), float(y[i_max]), "max")]
    if i_min != i_max:
        points.append((float(t[i_min]), float(y[i_min]), "min"))
    return points


def _plot_all_bokeh(signals: list[dict[str, object]]) -> None:
    # Se arma una figura por cada senal para que queden separadas y faciles de leer.
    bokeh_figs = []
    t_ref: np.ndarray | None = None
    u_ref: np.ndarray | None = None
    vo_ref: np.ndarray | None = None

    for s in signals:
        t = s["t"]
        y = s["y"]

        if s["title"] == "Entrada u(t)":
            t_ref = t
            u_ref = y
        elif s["title"] == "Salida v_o(t) = v_R(t)":
            vo_ref = y

        p = figure(
            title=f" - {s['title']}",
            x_axis_label="Tiempo [s]",
            y_axis_label=str(s["y_label"]),
            width=950,
            height=280,
            tools="pan,wheel_zoom,box_zoom,reset,save,hover",
        )
        p.line(t, y, line_width=2)
        if bool(s["mark_peaks"]):
            for tx, yy, kind in _extrema_points(t, y):
                color = "red" if kind == "max" else "magenta"
                p.scatter([tx], [yy], size=8, color=color)
                p.add_layout(Span(location=tx, dimension="height", line_alpha=0.2))
        bokeh_figs.append(p)

    # Grafica comparativa pedida: entrada cuadrada vs salida de voltaje en la misma figura.
    if t_ref is not None and u_ref is not None and vo_ref is not None:
        p_cmp = figure(
            title="Comparacion: entrada cuadrada u(t) vs salida v_o(t)",
            x_axis_label="Tiempo [s]",
            y_axis_label="Voltaje [V]",
            width=950,
            height=320,
            tools="pan,wheel_zoom,box_zoom,reset,save,hover",
        )
        p_cmp.line(t_ref, vo_ref, line_width=2.5, color="black", legend_label="v_o(t) = v_R(t)")
        p_cmp.line(t_ref, u_ref, line_width=2.5, color="red", line_dash="dashed", legend_label="u(t)")
        p_cmp.legend.location = "top_right"
        bokeh_figs.append(p_cmp)

    output_file("rlc_plots.html", title="RLC")
    show(column(*bokeh_figs))


def _signals_for_plots(
    tout: np.ndarray,
    u: np.ndarray,
    i: np.ndarray,
    vc: np.ndarray,
    vR: np.ndarray,
) -> list[dict[str, object]]:
    # Estructura comun para graficar todas las variables del RLC en Bokeh.
    return [
        {
            "t": tout,
            "y": u,
            "title": "Entrada u(t)",
            "y_label": "Voltaje [V]",
            "mark_peaks": False,
        },
        {
            "t": tout,
            "y": i,
            "title": "Corriente i(t)",
            "y_label": "Corriente [A]",
            "mark_peaks": True,
        },
        {
            "t": tout,
            "y": vc,
            "title": "Voltaje en capacitor v_C(t)",
            "y_label": "Voltaje [V]",
            "mark_peaks": True,
        },
        {
            "t": tout,
            "y": vR,
            "title": "Salida v_o(t) = v_R(t)",
            "y_label": "Voltaje [V]",
            "mark_peaks": True,
        },
    ]


def main() -> None:
    # Parametros del circuito RLC y amplitud de la entrada cuadrada.
    R = 2200.0
    L = 500e-3
    C = 10e-6
    Vi = 12.0

    # Modelo por funcion de transferencia (como en el item 1 del caso 1 en MATLAB).
    # Denominador comun del RLC serie:
    #   L*C*s^2 + R*C*s + 1
    den = [L * C, R * C, 1.0]

    # Transferencias respecto de la entrada u(t):
    #   I(s)/U(s)    = (C*s) / (L*C*s^2 + R*C*s + 1)
    #   VC(s)/U(s)   = 1 / (L*C*s^2 + R*C*s + 1)
    #   VR(s)/U(s)   = (R*C*s) / (L*C*s^2 + R*C*s + 1)
    sys_i = signal.TransferFunction([C, 0.0], den)
    sys_vc = signal.TransferFunction([1.0], den)
    sys_vR = signal.TransferFunction([R * C, 0.0], den)

    # Calculo de paso de integracion (h) y tiempo de simulacion (tF) desde polos,
    # siguiendo el criterio del informe del caso 1.
    poles = np.roots(den)
    real_poles = np.real(poles)

    # Para sistemas estables, la dinamica rapida tiene |lambda| mayor
    # y la lenta |lambda| menor.
    lambda_fast = float(real_poles[np.argmax(np.abs(real_poles))])
    lambda_slow = float(real_poles[np.argmin(np.abs(real_poles))])

    tR = np.log(0.95) / lambda_fast
    tL = np.log(0.05) / lambda_slow
    h = tR / 2.0
    tF = tL * 2.0

    # Ti es el periodo de la onda cuadrada de entrada u(t).
    # Se mantiene en 20 ms para conservar el caso de excitacion usado antes.
    Ti = 20e-3

    # Malla temporal definida por h y tF calculados desde los polos.
    t = np.arange(0.0, tF + h, h)

    # Entrada cuadrada de amplitud Vi.
    # signal.square devuelve +/-1, por eso se multiplica por Vi.
    u = Vi * signal.square(2.0 * np.pi / Ti * t)

    # Simulacion temporal de cada variable por funcion de transferencia.
    tout, i, _ = signal.lsim(sys_i, U=u, T=t)
    _, vc, _ = signal.lsim(sys_vc, U=u, T=t)
    _, vR, _ = signal.lsim(sys_vR, U=u, T=t)

    print(
        f"Polos={poles}, lambda_fast={lambda_fast:.6g}, lambda_slow={lambda_slow:.6g}, "
        f"h={h:.6g} s, tF={tF:.6g} s"
    )


    signals = _signals_for_plots(tout, u, i, vc, vR,)

    # Genera un HTML con todas las curvas para explorarlas en navegador.
    _plot_all_bokeh(signals)


if __name__ == "__main__":
    main()
