"""Painel Matplotlib. Todas as temperaturas da interface estão em kelvin."""

from dataclasses import replace

import matplotlib.pyplot as plt
from matplotlib.widgets import Button, TextBox
import numpy as np

from .operation import OBJECTIVES, heat_rates

INK, BLUE, GREEN, RED = "#16334b", "#2468ae", "#007864", "#b33a25"
GRAY, PAPER = "#496477", "#f3f7fa"


def _axes(ax, title, xlabel, ylabel):
    ax.clear()
    ax.set_title(title, loc="left", color=INK, weight="bold", pad=10, size=11)
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.tick_params(colors=GRAY, labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color("#c1ceda")
    ax.grid(alpha=0.18)


def _curves(axes, case):
    p, sol = case.params, case.solution
    heat, temp, species = axes
    _axes(heat, "Balanço térmico", "Temperatura do tanque (K)", "Potência (kW)")
    roots = [pt.temperature for pt in case.points] or [sol.y[-1, -1]]
    grid = np.linspace(max(1, min(roots) - 12), max(roots) + 12, 321)
    qg, qr = np.array([heat_rates(t, p) for t in grid]).T / 1000
    heat.plot(grid, qg, color=RED, lw=2, label="Gerada")
    heat.plot(grid, qr, color=BLUE, lw=2, label="Removida")
    for i, pt in enumerate(case.points):
        xy = pt.temperature, pt.heat_W / 1000
        color = GREEN if i == case.best else (GRAY if pt.stability == "estável" else RED)
        heat.scatter(*xy, s=63, color=color, edgecolor="white", zorder=5)
        heat.annotate(f"P{i+1}", xy, xytext=(6, -13), textcoords="offset points",
                      color=color, weight="bold", fontsize=9)
    heat.legend(frameon=False, fontsize=8, loc="upper left")

    _axes(temp, "Partida do reator", "Tempo (s)", "Temperatura (K)")
    temp.plot(sol.t, sol.y[5], color=BLUE, lw=2)
    if case.limit is not None:
        temp.axhline(case.limit, color=RED, ls="--", label="Limite")
    if case.target is not None:
        temp.axhline(case.target, color=GREEN, ls=":", label="Alvo")
    peak = case.metrics["max_temperature"]
    temp.scatter(case.metrics["time_max_temperature"], peak, color=RED, s=24,
                 zorder=3, label=f"Pico de {peak:.2f} K")
    temp.legend(frameon=False, fontsize=8)
    _axes(species, "Composição do tanque", "Tempo (s)", "Concentração (mol/L)")
    for line, name in zip(sol.y[:5], "ABCIP"):
        species.plot(sol.t, line, lw=1.8, label=name)
    species.legend(frameon=False, ncol=3, fontsize=8)


def show_dashboard(initial, calculate, *, show=True):
    fig = plt.figure(figsize=(13, 7.5), facecolor=PAPER)
    fig.canvas.manager.set_window_title("Reator flexível • CSTR")
    fig.text(.04, .943, "CSTR   /   A + B ⇌ C → I → P", weight="bold", size=16, color=INK)
    fig.text(.96, .947, "TEMPERATURAS EM KELVIN", ha="right", color=GRAY, size=9)
    p = initial.params
    values = [p.T0, p.T_in, p.T_coolant, initial.target, initial.limit,
              None if initial.min_conversion is None else initial.min_conversion * 100]
    fields = []
    for j, (name, v) in enumerate(zip(["T inicial", "T entrada", "T camisa", "T alvo (opcional)",
                                       "T limite (opcional)", "X mín. de A (%)"], values)):
        left = .04 + .13*j
        fig.text(left, .882, name, color=GRAY, size=9)
        fields.append(TextBox(fig.add_axes([left, .818, .109, .048]), "",
                              initial="" if v is None else f"{v:.10g}", color="white"))
    button = Button(fig.add_axes([.82, .818, .14, .048]), "Recalcular",
                    color=INK, hovercolor=BLUE)
    button.label.set_color("white")
    msg = fig.text(.04, .781, "", color=GRAY, size=9)
    axes = [fig.add_axes([.068 + j * .322, .403, .256, .286]) for j in range(3)]
    table = fig.add_axes([.04, .064, .92, .214])
    status = fig.text(.04, .033, "", size=10, color=INK, weight="bold")
    warning = fig.text(.96, .033, "", size=9, color=RED, ha="right")

    def render(case):
        _curves(axes, case)
        msg.set_color(GRAY)
        msg.set_text("O alvo recalcula a camisa. Apague o alvo para editar a camisa diretamente."
                     f"     •     Critério em regime: {OBJECTIVES[case.objective]}.")
        table.clear()
        table.axis("off")
        table.set_title("Pontos de operação   /   estabilidade local em malha aberta",
                        loc="left", size=11, color=INK, weight="bold")
        rows = []
        for j, (pt, note) in enumerate(zip(case.points, case.notes), 1):
            x = "n/d" if pt.conversion_A is None else f"{pt.conversion_A:.2%}"
            target = case.target is not None and abs(pt.temperature - case.target) < 1e-6
            rows.append([f"P{j}" + (" • alvo" if target else ""), f"{pt.temperature:.3f}", x, f"{pt.net_product_mol_s:.5g}",
                         f"{pt.max_real_eigenvalue:+.3g}", pt.stability, note])
        if rows:
            height = min(.97, .27*(1+len(rows)))
            grid = table.table(cellText=rows, colLabels=["Ponto", "T (K)", "Conversão A",
                               "P líquido (mol/s)", "máx Re(λ) (1/s)", "Estabilidade", "Avaliação"],
                               colWidths=[.065, .09, .105, .135, .125, .115, .365],
                               cellLoc="center", bbox=[0, 1-height, 1, height])
            grid.auto_set_font_size(False)
            grid.set_fontsize(9)
            for (row, col), cell in grid.get_celld().items():
                cell.set_edgecolor(PAPER)
                cell.set_facecolor(INK if not row else "white")
                cell.get_text().set_color("white" if not row else INK)
                if row and col == 6:
                    note = case.notes[row-1]
                    color = GREEN if row-1 == case.best else GRAY if note == "alternativa estável" else RED
                    cell.get_text().set_color(color)
        else:
            table.text(0, .7, "Nenhuma raiz física encontrada.")
        status.set_text(case.status())
        if case.peak_exceeded:
            warning.set_text("A trajetória excedeu o limite de T.")
        elif case.target is not None and (case.reached is None or
                abs(case.points[case.reached].temperature-case.target) > 1e-6):
            warning.set_text("A partida não confirmou o alvo.")
        else:
            warning.set_text("Estabilidade local não garante segurança operacional.")
        fig.canvas.draw_idle()

    def update(_event):
        try:
            t0, inlet, jacket, target, limit, xmin = [
                float(box.text.strip().replace(",", ".")) if box.text.strip() else None
                for box in fields]
            if t0 is None or inlet is None or (target is None and jacket is None):
                raise ValueError("Informe T inicial, T da entrada e T da camisa ou do alvo.")
            params = replace(p, T0=t0, T_in=inlet, T_coolant=p.T_coolant if target is not None else jacket)
            case = calculate(params, target=target, limit=limit, objective=initial.objective,
                             min_conversion=None if xmin is None else xmin/100,
                             duration=initial.solution.t[-1])
            fields[2].set_val(f"{case.params.T_coolant:.10g}")
            render(case)
        except (ValueError, ArithmeticError, RuntimeError) as exc:
            msg.set_color(RED)
            msg.set_text(f"Resultado anterior mantido. {exc}")
            fig.canvas.draw_idle()

    button.on_clicked(update)
    fig.controls = fields, button, update  # mantém os widgets ativos durante o uso
    render(initial)
    if show:
        plt.show()
    return fig
