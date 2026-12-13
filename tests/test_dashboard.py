"""Fluxo de uso do painel em backend sem janela."""

import unittest

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from reator_flex import ReactorParams, plot_results, simulate
from reator_flex.dashboard import show_dashboard
from reator_flex.main import study


class PanelTests(unittest.TestCase):
    def tearDown(self):
        plt.close("all")

    def test_target_refresh_error_and_recovery(self):
        fig = show_dashboard(study(ReactorParams()), study, show=False)
        fields, _, update = fig.controls
        fields[3].set_val("340,0")
        fields[4].set_val("339")
        update(None)
        self.assertAlmostEqual(float(fields[2].text), 352.005725, places=5)
        self.assertIn("excedeu", fig.texts[-1].get_text())
        fields[0].set_val("-1")
        update(None)
        self.assertTrue(any("anterior mantido" in line.get_text() for line in fig.texts))
        fields[0].set_val("330")
        fields[3].set_val("")
        fields[2].set_val("300")
        update(None)
        self.assertIn("Partida simulada: P1", fig.texts[-2].get_text())
        self.assertFalse(any("anterior mantido" in line.get_text() for line in fig.texts))

    def test_inactive_streams_are_not_plotted(self):
        p = ReactorParams(UA=0, F=0)
        _, axes = plot_results(simulate(p, t_final=100), p, show=False)
        self.assertEqual([line.get_label() for line in axes[1].lines], ["T"])
