"""Execute com python -m cstr_estireno. Nenhuma entrada altera o reator flexível."""

import argparse

import matplotlib.pyplot as plt

from .model import (T_DESIGN, T_HIGH, UA, VOLUME, X_LOW, nominal_eigenvalues, run)


def compare(t0=422.):
    return [
        ("Referência", run(), "#2169a2"),
        (f"Partida a {t0:g} K", run(t0), "#007862"),
        ("Sem resfriamento", run(cooling=False), "#b83d26"),
    ]


def plot(cases, *, show=True):
    fig = plt.figure(figsize=(12, 7), facecolor="#f5f8fa")
    ink = "#183349"
    fig.canvas.manager.set_window_title("Estireno • CSTR independente")
    fig.text(.05, .925, "Estireno   /   Perda do regime de operação",
             color=ink, weight="bold", size=17)
    fig.text(.05, .87, "CSTR em malha aberta   •   Referência de projeto CS-101"
             "   •   O ponto nominal é instável neste modelo reduzido.", color=ink, size=10)
    for j, (name, case, color) in enumerate(cases):
        x = .05 + .317*j
        fig.text(x, .788, name, color=color, weight="bold", size=11)
        fig.text(x, .74, f"{case.reason.capitalize()} em {case.seconds[-1]/60:.2f} min",
                 color=ink, size=10)
    for j, (title, attr, unit, line) in enumerate([
        ("Temperatura do tanque", "temperature", "K", T_HIGH),
        ("Conversão no tanque", "conversion", "%", 100*X_LOW),
        ("Calor líquido", "net_heat_kW", "kW", 0)]):
        ax = fig.add_axes([.07 + .318*j, .245, .253, .38])
        ax.set_title(title, loc="left", weight="bold", fontsize=11, color=ink, pad=12)
        ax.grid(alpha=.2)
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["bottom", "left"]].set_color("#c6d1d8")
        ax.tick_params(labelsize=8, colors=ink)
        ax.set_ylabel(unit, size=9)
        ax.set_xlabel("Tempo (min)", size=9)
        ax.axhline(line, color="#7c8992", lw=1, ls="--")
        for name, case, color in cases:
            data = getattr(case, attr) * (100 if j == 1 else 1)
            ax.plot(case.seconds/60, data, lw=2, color=color, label=name)
            ax.scatter(case.seconds[-1]/60, data[-1], color=color, zorder=3, s=24)
    fig.text(.05, .105, "As curvas terminam no primeiro critério didático ou ao fim de 90 min."
             " A interrupção da simulação não representa o desligamento físico.", color=ink, size=9)
    fig.text(.05, .056, "Contexto histórico: Wingles, França (2010). As curvas não reproduzem a planta."
             " O modelo não prevê pressão, ruptura ou explosão.", color=ink, size=9)
    if show:
        plt.show()
    return fig


def main(argv=None):
    parser = argparse.ArgumentParser(description="Estudo independente de polimerização de estireno")
    parser.add_argument("--t0", type=float, default=T_DESIGN-1,
                        help="T inicial da curva de comparação, em K (padrão 422)")
    parser.add_argument("--sem-grafico", action="store_true")
    args = parser.parse_args(argv)
    try:
        cases = compare(args.t0)
    except (ValueError, RuntimeError) as exc:
        parser.error(str(exc))
    print("CSTR de estireno | Modelo reduzido a partir de Rase, CS-101")
    print(f"V = {VOLUME:.2f} L   UA = {UA:.2f} W/K")
    alpha = nominal_eigenvalues().real.max()
    print(f"Ponto nominal em malha aberta: {T_DESIGN:g} K, X = 40%, máx Re(λ) = {alpha:+.5g} /s.")
    print("Instável neste modelo. Sem perturbação, o estado exato pode permanecer estacionário.")
    for name, case, _ in cases:
        print(f"{name:22s} {case.seconds[-1]/60:6.2f} min   {case.temperature[-1]:7.2f} K"
              f"   X = {case.conversion[-1]:6.2%}   {case.reason}")
    print("O primeiro evento encerra o cálculo. Não há previsão de ruptura ou explosão.")
    print("Wingles (França, 2010): a perda de utilidades foi seguida de fuga térmica e parada.")
    print("As curvas são didáticas. Registro histórico independente: ARIA 38617, ver README.")
    if not args.sem_grafico:
        plot(cases)


if __name__ == "__main__":
    main()
