"""Modelo de reator flexível Batch/CSTR."""

from .model import ReactorParams, arrhenius, kinetic_constants, reaction_rates, reactor_rhs
from .simulation import simulate
from .balances import audit_balances
from .reporting import summarize
from .plotting import plot_results
from .model import reactor_jacobian
from .operation import (OperatingPoint, find_operating_points, for_target_temperature,
                        heat_rates, rank_points, reached_point)

__all__ = [
    "ReactorParams",
    "arrhenius",
    "kinetic_constants",
    "reaction_rates",
    "reactor_rhs",
    "simulate",
    "audit_balances",
    "summarize",
    "plot_results",
    "reactor_jacobian",
    "OperatingPoint",
    "find_operating_points",
    "for_target_temperature",
    "heat_rates",
    "rank_points",
    "reached_point",
]
