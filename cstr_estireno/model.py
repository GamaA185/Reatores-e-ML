"""CSTR de polimerização térmica de estireno, reduzido a partir de Rase, CS-101.

Este modelo de estudo não representa a planta de Wingles. Unidades: mol, g,
L, K, s e J. As fronteiras de simulação não são limites certificados de processo.
"""

from dataclasses import dataclass
from math import exp, isfinite

import numpy as np
from scipy.integrate import solve_ivp

# Valores arredondados do exemplo de projeto (pp. 7–10).
T_DESIGN, T_IN, T_JACKET = 423., 303., 318.
X_DESIGN = 0.4
MOLAR_MASS = 104.                # g/mol
FEED = 641. / MOLAR_MASS         # mol/s
M0 = 4.9506 / (1 - X_DESIGN)    # mol/L equivalentes à densidade fixa de projeto
CP = 0.451 * 4.184 * MOLAR_MASS  # J/(mol K) por mol de unidades de monômero
HEAT = 17500. * 4.184            # J/mol liberados


def rate(x, t):
    """Consumo de monômero em mol/(L s). Rase, tabela CS-1.1 e eq. CS-1.11."""
    if not (0 <= x <= 1 and isfinite(t) and t > 0):
        raise ValueError("Estado inválido na cinética do estireno.")
    a1 = 2.57 - 5.05e-3*t
    a2 = 9.56 - 1.76e-2*t
    a3 = -3.03 + 7.85e-3*t
    a = 1.964e5 * exp(-10040/t + a1*x + a2*x**2 + a3*x**3)
    return a * (M0 * (1 - x))**2.5


# Dimensionamento estacionário sem arredondar V e UA durante a integração.
VOLUME = FEED * X_DESIGN / rate(X_DESIGN, T_DESIGN)
UA = FEED * (HEAT*X_DESIGN - CP*(T_DESIGN-T_IN)) / (T_DESIGN-T_JACKET)
HOLDUP = VOLUME * M0   # mol de unidades de monômero, livres ou incorporadas
CAPACITY = HOLDUP * CP


def powers(x, t, cooling):
    """Geração, remoção pelas correntes e remoção pela camisa em W."""
    return (HEAT*VOLUME*rate(x, t), FEED*CP*(t - T_IN),
            UA*(t - T_JACKET) if cooling else 0.)


def rhs(_time, state, cooling=True):
    x, t = state
    generated, stream, jacket = powers(x, t, cooling)
    return [(generated/HEAT - FEED*x) / HOLDUP, (generated - stream - jacket) / CAPACITY]


def nominal_eigenvalues():
    """Linearização local do modelo em malha aberta, com a camisa nominal."""
    x, t = X_DESIGN, T_DESIGN
    r = rate(x, t)
    rx = r * ((2.57-5.05e-3*t) + 2*(9.56-1.76e-2*t)*x
              + 3*(-3.03+7.85e-3*t)*x**2 - 2.5/(1-x))
    rt = r * (10040/t**2 - 5.05e-3*x - 1.76e-2*x**2 + 7.85e-3*x**3)
    jac = [[(VOLUME*rx-FEED)/HOLDUP, VOLUME*rt/HOLDUP],
           [HEAT*VOLUME*rx/CAPACITY, (HEAT*VOLUME*rt-FEED*CP-UA)/CAPACITY]]
    return np.linalg.eigvals(jac)


# Critérios exclusivamente didáticos de interrupção do cálculo.
T_HIGH, T_LOW, X_LOW, X_HIGH = 433., 373., 0.30, 0.45
STOPS = ("limite térmico", "perda de produção", "T abaixo da faixa", "X acima da faixa")


@dataclass(frozen=True)
class Run:
    seconds: np.ndarray
    conversion: np.ndarray
    temperature: np.ndarray
    cooling: bool
    reason: str

    @property
    def net_heat_kW(self):
        q = np.array([powers(x, t, self.cooling)
                      for x, t in zip(self.conversion, self.temperature)])
        return (q[:, 0] - q[:, 1] - q[:, 2]) / 1000


def run(t0=T_DESIGN, *, cooling=True, duration=5400.):
    """Estuda uma perturbação a partir de X=0,40. O primeiro evento encerra o cálculo."""
    if not T_LOW < t0 < T_HIGH:
        raise ValueError(f"Para o estudo, use {T_LOW:g} < T inicial < {T_HIGH:g} K.")
    if not isfinite(duration) or duration <= 0:
        raise ValueError("A duração deve ser positiva e finita.")

    events = [lambda s, y: T_HIGH - y[1], lambda s, y: y[0] - X_LOW,
              lambda s, y: y[1] - T_LOW, lambda s, y: X_HIGH - y[0]]
    for event in events:
        event.terminal = True
        event.direction = -1
    sol = solve_ivp(lambda time, y: rhs(time, y, cooling),
                    (0, duration), [X_DESIGN, t0], events=events, method="DOP853",
                    max_step=15., rtol=1e-10, atol=[1e-12, 1e-9])
    if not sol.success:
        raise RuntimeError(sol.message)
    reason = next((label for label, ts in zip(STOPS, sol.t_events) if len(ts)),
                  "fim do intervalo")
    return Run(sol.t, sol.y[0], sol.y[1], cooling, reason)
