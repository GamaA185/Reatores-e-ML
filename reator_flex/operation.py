"""Estados estacionários físicos do CSTR e estabilidade local em malha aberta."""

from __future__ import annotations

from dataclasses import dataclass, replace
from math import isfinite, sqrt

import numpy as np
from scipy.optimize import brentq

from .model import ReactorParams, kinetic_constants, reactor_jacobian, reactor_rhs


@dataclass(frozen=True)
class OperatingPoint:
    state: tuple[float, ...]  # CA, CB, CC, CI, CP (mol/L), T (K)
    conversion_A: float | None
    net_product_mol_s: float
    heat_W: float
    max_real_eigenvalue: float  # 1/s
    stability: str

    @property
    def temperature(self):
        return self.state[-1]


def _check_cstr(p):
    if p.mode.upper() != "CSTR" or p.F <= 0:
        raise ValueError("A análise estacionária requer um CSTR com F > 0.")


def _material(T, p):
    """Resolve os cinco balanços molares com T prescrita. Retorna estado e Qg."""
    k = kinetic_constants(T, p)
    D = p.F / p.V
    k2, k3 = k["k2"], k["k3"]
    denom = D + k2 + k["k1r"]
    # x = r1/D. Após eliminar CC, z = x + offset obedece a
    # z = alpha (CA_in + offset - z)(CB_in + offset - z).
    offset = (k["k1r"] / denom) * p.CC_in
    alpha = (k["k1f"] / D) * ((D + k2) / denom)
    delta = abs(p.CA_in - p.CB_in)
    small = min(p.CA_in, p.CB_in) + offset
    # Raiz física para a concentração do reagente menos abundante.
    linear = 1 + alpha * delta
    low = 2 * small / (linear + sqrt(linear**2 + 4 * alpha * small))
    a, b = (low, low + delta) if p.CA_in <= p.CB_in else (low + delta, low)
    z = (alpha * low) * (low + delta)
    x = z - offset
    c_total = z + ((D + k2) / denom) * p.CC_in
    c = (D / (D + k2)) * c_total
    x2 = (k2 / (D + k2)) * c_total
    i_total = x2 + p.CI_in
    i = (D / (D + k3)) * i_total
    x3 = (k3 / (D + k3)) * i_total
    # Extensões por litro alimentado: evita subtrair taxas diretas e
    # reversas quase iguais ao calcular a potência térmica.
    qg = -p.F * (p.dH1 * x + p.dH2 * x2 + p.dH3 * x3)
    return (a, b, c, i, p.CP_in + x3, float(T)), qg, p.F * x3


def heat_rates(T: float, p: ReactorParams):
    """Potências gerada e removida [W] após fechar os balanços molares."""
    _check_cstr(p)
    _, qg, _ = _material(T, p)
    qr = p.rho_cp * p.F * (T - p.T_in) + p.UA * (T - p.T_coolant)
    return qg, qr


def for_target_temperature(p: ReactorParams, target: float) -> ReactorParams:
    """Calcula a camisa constante que torna T alvo uma raiz, sem impor estabilidade."""
    _check_cstr(p)
    if p.UA == 0:
        raise ValueError("Sem troca térmica (UA = 0), a camisa não ajusta a temperatura.")
    qg, _ = heat_rates(target, p)
    jacket = target + (p.rho_cp * p.F * (target - p.T_in) - qg) / p.UA
    if not isfinite(jacket) or jacket <= 0:
        raise ValueError("A temperatura alvo exigiria uma camisa inviável (verifique UA e T).")
    return replace(p, T_coolant=jacket)


def _bounds(p):
    # Limites estequiométricos, inclusive reação reversa com C na entrada.
    limiting = min(p.CA_in, p.CB_in)
    extents = [(-p.CC_in, limiting), (0, limiting + p.CC_in),
               (0, limiting + p.CC_in + p.CI_in)]
    base = p.F * p.rho_cp * p.T_in + p.UA * p.T_coolant
    lower = upper = base
    for h, pair in zip((p.dH1, p.dH2, p.dH3), extents):
        powers = [-p.F * h * x for x in pair]
        lower += min(powers)
        upper += max(powers)
    conductance = p.F * p.rho_cp + p.UA
    return max(1e-6, lower / conductance - 1), upper / conductance + 1


def _roots(p, bounds, samples):
    conductance = p.F * p.rho_cp + p.UA

    def residual(t):
        qg, qr = heat_rates(t, p)
        return (qg - qr) / conductance  # K

    def slope(t):
        # Diferencia implicitamente f_m(C(T), T) = 0.
        state, _, _ = _material(t, p)
        jac = reactor_jacobian(state, p)
        dc = np.linalg.solve(jac[:5, :5], -jac[:5, 5])
        return jac[5, 5] + jac[5, :5] @ dc

    grid = np.linspace(*bounds, samples)
    values = np.array([residual(t) for t in grid])
    if not np.isfinite(values).all():
        raise ValueError("Balanço térmico não finito. Confira a faixa e os parâmetros.")
    # Inclui extremos entre amostras: uma dobra pode tocar o zero sem
    # mudança de sinal ou esconder duas raízes dentro de um único passo.
    nodes = list(zip(grid, values))
    changes = np.diff(values)
    for j in np.flatnonzero(np.diff(np.sign(changes))) + 1:
        left, right = grid[j - 1], grid[j + 1]
        if slope(left) * slope(right) <= 0:
            t = brentq(slope, left, right, xtol=1e-12)
            nodes.append((t, residual(t)))
    nodes.sort()
    roots = []
    for i, (t, v) in enumerate(nodes):
        if abs(v) < 1e-10:
            roots.append(float(t))
        elif i and abs(nodes[i - 1][1]) >= 1e-10 and v * nodes[i - 1][1] < 0:
            roots.append(brentq(residual, nodes[i - 1][0], t, xtol=1e-12))
    return [t for i, t in enumerate(roots) if i == 0 or t - roots[i - 1] > 1e-7]


def find_operating_points(p: ReactorParams, bounds=None, *, samples=801):
    """Procura estados por T crescente. bounds=(Tmin, Tmax) em K é opcional."""
    _check_cstr(p)
    lo, hi = _bounds(p) if bounds is None else bounds
    if not (isfinite(lo) and isfinite(hi) and 0 < lo < hi):
        raise ValueError("Use uma faixa de temperaturas finitas com 0 < Tmin < Tmax.")
    if not isinstance(samples, (int, np.integer)) or samples < 3:
        raise ValueError("A malha requer pelo menos três pontos.")
    points = []
    for t in _roots(p, (lo, hi), samples):
        state, qg, production = _material(t, p)
        rates = reactor_rhs(0, state, p)
        if (not np.isfinite(rates).all() or min(state) < 0
                or np.max(np.abs(rates[:5])) > 1e-8 or abs(rates[5]) > 1e-6):
            raise ArithmeticError(f"Não foi possível verificar os seis balanços a {t:.6g} K.")
        dominant = float(np.max(np.linalg.eigvals(reactor_jacobian(state, p)).real))
        tol = 1e-7 * p.F / p.V
        status = "estável" if dominant < -tol else "instável" if dominant > tol else "inconclusivo"
        points.append(OperatingPoint(
            state, 1 - state[0] / p.CA_in if p.CA_in else None,
            production, qg, dominant, status,
        ))
    return points


OBJECTIVES = {"produto": "maior produção líquida de P", "conversao": "maior conversão de A",
              "temperatura": "menor temperatura"}


def rank_points(points, *, objective="produto", max_temperature=None, min_conversion=None):
    """Retorna o índice preferido (ou None) e um diagnóstico por ponto."""
    if objective not in OBJECTIVES:
        raise ValueError("Objetivo desconhecido.")
    if max_temperature is not None and not (isfinite(max_temperature) and max_temperature > 0):
        raise ValueError("O limite de temperatura deve ser positivo e finito.")
    if min_conversion is not None and not 0 <= min_conversion <= 1:
        raise ValueError("A conversão mínima deve estar entre 0 e 1.")
    notes, scores = [], {}
    for i, point in enumerate(points):
        reasons = []
        if point.stability != "estável":
            reasons.append(point.stability)
        if max_temperature is not None and point.temperature > max_temperature + 1e-8:
            reasons.append("acima do limite de T")
        if point.conversion_A is None and (objective == "conversao" or min_conversion is not None):
            reasons.append("conversão indefinida")
        elif min_conversion is not None and point.conversion_A < min_conversion - 1e-10:
            reasons.append("conversão insuficiente")
        if not reasons:
            scores[i] = {"produto": point.net_product_mol_s, "conversao": point.conversion_A,
                         "temperatura": -point.temperature}[objective]
        notes.append(", ".join(reasons) or "alternativa estável")
    best = max(scores, key=scores.get) if scores else None
    if best is not None:
        notes[best] = "preferido"
    return best, notes


def reached_point(sol, points, steady):
    """Só associa o final da trajetória se o histórico e os seis estados concordam."""
    if not steady:
        return None
    matches = [i for i, pt in enumerate(points)
               if np.allclose(sol.y[:, -1], pt.state, rtol=1e-6, atol=[1e-6]*5 + [1e-4])]
    return matches[0] if len(matches) == 1 else None
