"""Raízes, estabilidade, critérios de operação e comparação com o livro."""

from dataclasses import replace
from math import exp
import unittest

import numpy as np
from scipy.optimize import brentq

from reator_flex import (ReactorParams, arrhenius, find_operating_points,
                         for_target_temperature, heat_rates, rank_points, reactor_jacobian,
                         reactor_rhs, simulate)
from reator_flex.main import study
from reator_flex.model import R


def davis_961():
    # Exemplo 9.6.1. C representa um par de produtos 2C, sem efeito nos
    # balanços de A, B ou T. Conversão do livro é a de B. Unidades SI + litro.
    energy = 20_000 * 4.184
    return ReactorParams(V=1, F=.1/60, CA_in=20, CB_in=3, CA0=20, CB0=3,
                         T0=290, T_in=290, T_coolant=360, rho_cp=650*4.184,
                         UA=25*4.184/60, k1r_ref=0, k2_ref=0, k3_ref=0,
                         k1f_ref=33e9/60 * exp(-energy/(R*330)),
                         E1f=energy, dH1=-energy, dH2=0, dH3=0)


class OperatingTests(unittest.TestCase):
    def test_reference_table_and_full_balances(self):
        p = davis_961()
        pts = find_operating_points(p)
        self.assertEqual([pt.stability for pt in pts], ["estável", "instável", "estável"])
        # O livro lê T de um gráfico. Não se exige coincidência na última casa.
        np.testing.assert_allclose([pt.temperature for pt in pts], [314.2, 340., 368.8], atol=.6)
        np.testing.assert_allclose([1-pt.state[1]/3 for pt in pts], [.079, .460, .888], atol=.01)
        for pt in pts:
            np.testing.assert_allclose(reactor_rhs(0, pt.state, p), 0, atol=1e-12)
            qg, qr = heat_rates(pt.temperature, p)
            self.assertAlmostEqual(qg, qr, places=8)

    def test_nominal_and_startup_limit(self):
        result = study(ReactorParams(), limit=336.6)
        self.assertEqual((len(result.points), result.best, result.reached), (1, 0, 0))
        self.assertTrue(result.peak_exceeded)
        self.assertAlmostEqual(result.points[0].temperature, 336.541492, places=5)
        self.assertAlmostEqual(result.points[0].net_product_mol_s, .114686, places=6)
        np.testing.assert_allclose(result.solution.y[:, -1], result.points[0].state, atol=1e-8)
        self.assertIsNone(study(ReactorParams(), duration=10).reached)

    def test_target_and_constraints(self):
        p = ReactorParams()
        adjusted = for_target_temperature(p, 340)
        self.assertAlmostEqual(adjusted.T_coolant, 352.005725, places=5)
        self.assertAlmostEqual(find_operating_points(adjusted)[0].temperature, 340, places=8)
        self.assertEqual(p.T_coolant, 300)
        pts = find_operating_points(davis_961())
        self.assertEqual(rank_points(pts, objective="conversao")[0], 2)
        self.assertEqual(rank_points(pts, objective="temperatura")[0], 0)
        self.assertIsNone(rank_points(pts, max_temperature=350, min_conversion=.05)[0])
        self.assertIsNone(rank_points(pts[1:2])[0])

    def test_neutral_fold_and_two_close_roots(self):
        p = davis_961()

        def diff(t):
            qg, qr = heat_rates(t, p)
            return qg - qr

        h = 1e-4
        t = brentq(lambda t: diff(t+h) - diff(t-h), 315, 335)
        folded = for_target_temperature(p, t)
        points = find_operating_points(folded, samples=80)
        self.assertEqual(len(points), 2)
        self.assertAlmostEqual(points[0].temperature, t, places=6)
        self.assertEqual(points[0].stability, "inconclusivo")
        near = replace(folded, T_coolant=folded.T_coolant-.0001)
        self.assertEqual(len(find_operating_points(near, samples=80)), 3)

    def test_reverse_and_product_in_feed(self):
        for a, b in [(0., 0.), (.4, 2.), (2., .4)]:
            p = ReactorParams(CA_in=a, CB_in=b, CC_in=.3, CI_in=.2, CP_in=.4)
            pt, = find_operating_points(p)
            np.testing.assert_allclose(pt.state, simulate(p, t_final=4000).y[:, -1], atol=2e-8)
            self.assertAlmostEqual(pt.net_product_mol_s, p.F*(pt.state[4]-.4))
            if a == 0:
                self.assertIsNone(pt.conversion_A)
                self.assertIsNone(rank_points([pt], objective="conversao")[0])

    def test_no_reaction_and_bounds(self):
        p = ReactorParams(CA_in=0, CB_in=0)
        t = (p.F*p.rho_cp*p.T_in + p.UA*p.T_coolant)/(p.F*p.rho_cp + p.UA)
        self.assertAlmostEqual(find_operating_points(p)[0].temperature, t)
        self.assertEqual(find_operating_points(p, (200, 250)), [])
        self.assertEqual(len(find_operating_points(p, (t, t+5))), 1)
        self.assertAlmostEqual(find_operating_points(replace(p, UA=0))[0].temperature, p.T_in)

    def test_jacobian_against_central_differences(self):
        y = np.array([.45, .82, .28, .13, .09, 348.])
        for p in [ReactorParams(), ReactorParams(mode="BATCH", UA=0), davis_961()]:
            cols = []
            for dy in np.eye(6) * np.array([1e-5]*5 + [1e-3]):
                cols.append((reactor_rhs(0, y+dy, p) - reactor_rhs(0, y-dy, p))/(2*dy.sum()))
            np.testing.assert_allclose(reactor_jacobian(y, p), np.array(cols).T,
                                       atol=1e-9, rtol=2e-7)

    def test_invalid_inputs(self):
        for p in [ReactorParams(mode="BATCH"), ReactorParams(F=0)]:
            with self.assertRaises(ValueError):
                find_operating_points(p)
        for p, t in [(ReactorParams(UA=0), 330), (ReactorParams(), 200),
                     (ReactorParams(), float("nan"))]:
            with self.assertRaises(ValueError):
                for_target_temperature(p, t)
        with self.assertRaises(ValueError):
            rank_points([], min_conversion=1.01)
        with self.assertRaises(ValueError):
            find_operating_points(ReactorParams(), (330, 300))
        for k, ref in [(1, 1), (1e308, 330)]:
            with self.assertRaises(ValueError):
                arrhenius(k, 45_000, 350, ref)
