"""Testes independentes do segundo reator."""

import unittest

import numpy as np
from scipy.integrate import solve_ivp

from cstr_estireno import model as m


class StyreneTests(unittest.TestCase):
    def test_rase_reference(self):
        self.assertAlmostEqual(m.VOLUME, 2752.7, delta=.05)
        self.assertAlmostEqual(m.UA/4.184, 80.5, delta=.01)
        self.assertAlmostEqual(m.rate(.4, 423), 1.64243e-5 * 4.9506**2.5, delta=1e-9)
        qg, qs, qj = m.powers(.4, 423, True)
        self.assertAlmostEqual(qg, qs+qj, places=8)
        np.testing.assert_allclose(m.rhs(0, [.4, 423]), 0., atol=1e-14)
        np.testing.assert_allclose(m.run().temperature, 423., atol=1e-7, rtol=0)

    def test_open_loop_stability(self):
        y = np.array([.4, 423.])
        cols = [(np.array(m.rhs(0, y+d))-m.rhs(0, y-d))/(2*d.sum())
                for d in np.diag([1e-6, 1e-3])]
        eig = np.linalg.eigvals(np.array(cols).T)
        np.testing.assert_allclose(sorted(m.nominal_eigenvalues()), sorted(eig), rtol=1e-7)
        self.assertGreater(max(eig.real), 0)

    def test_cooling_loss_enthalpy_and_stop(self):
        case = m.run(cooling=False)
        self.assertEqual(case.reason, "limite térmico")
        self.assertAlmostEqual(case.temperature[-1], m.T_HIGH)
        self.assertGreater(case.net_heat_kW[-1], case.net_heat_kW[0])
        # Sem camisa, a combinação T - Q X/Cp segue diluição pura.
        z = case.temperature - m.HEAT*case.conversion/m.CP
        exact = m.T_IN + (z[0]-m.T_IN)*np.exp(-m.FEED*case.seconds/m.HOLDUP)
        np.testing.assert_allclose(z, exact, atol=1e-8, rtol=0)

    def test_cold_perturbation_and_independent_solver(self):
        case = m.run(422.)
        self.assertEqual(case.reason, "perda de produção")
        self.assertAlmostEqual(case.conversion[-1], .3)
        ref = solve_ivp(m.rhs, (0, case.seconds[-1]), [.4, 422.],
                        method="Radau", atol=1e-11, rtol=1e-10)
        self.assertTrue(ref.success)
        np.testing.assert_allclose(ref.y[:, -1], [.3, case.temperature[-1]], rtol=1e-8)
        for t in [m.T_HIGH, m.T_LOW, float("nan")]:
            with self.assertRaises(ValueError):
                m.run(t)
