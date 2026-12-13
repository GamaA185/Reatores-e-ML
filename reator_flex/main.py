"""Interface de terminal: python -m reator_flex.main --help."""

from __future__ import annotations

import argparse
from dataclasses import dataclass

from .model import ReactorParams
from .operation import (OBJECTIVES, find_operating_points, for_target_temperature,
                        rank_points, reached_point)
from .balances import audit_balances
from .reporting import summarize
from .simulation import simulate


@dataclass
class Study:
    params: ReactorParams
    solution: object
    metrics: dict
    points: list
    best: int | None
    notes: list
    reached: int | None
    objective: str
    limit: float | None
    min_conversion: float | None
    target: float | None

    @property
    def peak_exceeded(self):
        return self.limit is not None and self.metrics["max_temperature"] > self.limit + 1e-8

    def status(self):
        best = "nenhum" if self.best is None else f"P{self.best + 1}"
        reached = "sem confirmação" if self.reached is None else f"P{self.reached + 1}"
        return f"Preferido em regime: {best}     |     Partida simulada: {reached}"


def study(params, *, target=None, limit=None, min_conversion=None,
          objective="produto", duration=2000.0, display=False):
    if target is not None:
        params = for_target_temperature(params, target)
    points = find_operating_points(params)
    best, notes = rank_points(points, objective=objective, max_temperature=limit,
                              min_conversion=min_conversion)
    solution = simulate(params, t_final=duration)
    metrics = summarize(solution, params, display=display)["metrics"]
    reached = reached_point(solution, points, metrics["steady_state"])
    case = Study(params, solution, metrics, points, best, notes, reached, objective,
                 limit, min_conversion, target)
    if display:
        errors = audit_balances(solution, params)
        print("\nResíduos máximos de fechamento nos passos da integração")
        print(f"Inventário de A: {errors['max_inventory_A_residual_mol']:.3e} mol")
        print(f"Inventário de B: {errors['max_inventory_B_residual_mol']:.3e} mol")
        print(f"Entalpia total: {errors['max_enthalpy_residual_J']:.3e} J")
        print(f"\nPartida {params.T0:g} K  |  Entrada {params.T_in:g} K  |  Camisa {params.T_coolant:.4f} K")
        print("Pontos de operação em malha aberta. Critério:", OBJECTIVES[objective])
        print("ID     T (K)      X_A       P líquido (mol/s)    máx Re(λ) (/s)    Estabilidade e avaliação")
        for j, (pt, note) in enumerate(zip(points, notes), 1):
            x = "n/d" if pt.conversion_A is None else f"{pt.conversion_A:.2%}"
            tag = " [alvo]" if target is not None and abs(pt.temperature-target) < 1e-6 else ""
            diag = f"estável, {note}" if pt.stability == "estável" else note
            print(f"P{j:<3} {pt.temperature:8.3f}  {x:>8}  {pt.net_product_mol_s:16.6g}"
                  f"       {pt.max_real_eigenvalue:+.4e}       {diag}{tag}")
        print(case.status())
        if target is not None and (reached is None or abs(points[reached].temperature-target) > 1e-6):
            print("A partida não confirmou o alvo. A camisa calculada só fecha o balanço estacionário.")
        if case.peak_exceeded:
            print(f"ATENÇÃO: a trajetória ultrapassou o limite informado de {limit:g} K.")
        print("Estabilidade local não garante segurança operacional.")
    return case


def main(argv=None):
    parser = argparse.ArgumentParser(description="CSTR A + B ⇌ C → I → P. Temperaturas em K.")
    default = ReactorParams()
    parser.add_argument("--t0", type=float, default=default.T0, help="temperatura inicial no tanque")
    parser.add_argument("--entrada", type=float, default=default.T_in, help="temperatura da alimentação")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--camisa", type=float, default=default.T_coolant, help="temperatura da camisa")
    group.add_argument("--alvo", type=float, help="calcular a camisa para esta T estacionária do tanque")
    parser.add_argument("--t-max", type=float, help="limite superior de T, inclusive na partida")
    parser.add_argument("--x-min", type=float, help="conversão mínima de A em porcentagem (0 a 100)")
    parser.add_argument("--objetivo", choices=OBJECTIVES, default="produto")
    parser.add_argument("--tempo", type=float, default=2000, help="duração da partida em segundos")
    parser.add_argument("--sem-grafico", action="store_true")
    args = parser.parse_args(argv)
    try:
        params = ReactorParams(T0=args.t0, T_in=args.entrada, T_coolant=args.camisa)
        case = study(params, target=args.alvo, limit=args.t_max, objective=args.objetivo,
                     min_conversion=None if args.x_min is None else args.x_min/100,
                     duration=args.tempo, display=True)
    except (ValueError, ArithmeticError, RuntimeError) as exc:
        parser.error(str(exc))
    if not args.sem_grafico:
        from .dashboard import show_dashboard
        show_dashboard(case, study)
    return case.solution


if __name__ == "__main__":
    main()
