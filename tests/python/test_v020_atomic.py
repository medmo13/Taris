"""Sprint 2 (v0.2.0) verification tests: Dirac-Slater atomic SCF, core holes, ionicity, SO splittings."""

from __future__ import annotations

import math
import unittest
import numpy as np

import taris


def loggrid_integral(r: np.ndarray, y: np.ndarray) -> float:
    n = r.size
    h = math.log(float(r[-1] / r[0])) / float(n - 1)
    w = np.ones(n, dtype=np.float64)
    w[0] = w[-1] = 3.0 / 8.0
    w[1] = w[-2] = 7.0 / 6.0
    w[2] = w[-3] = 23.0 / 24.0
    return float(np.sum(w * h * r * y))


class TestAtomicSCF(unittest.TestCase):
    def test_hydrogen_exact_nr_and_dirac(self) -> None:
        h_nr = taris.solve_atom("H", relativistic=False, alpha_xalpha=0.0)
        self.assertTrue(h_nr.converged)
        self.assertAlmostEqual(h_nr.orbitals[0].eigenvalue_ry, -1.0, places=6)

        h_rel = taris.solve_atom(1, relativistic=True, alpha_xalpha=0.0)
        self.assertTrue(h_rel.converged)
        a2 = taris.FINE_STRUCTURE ** 2
        exact_rel = 2.0 * (taris.SPEED_OF_LIGHT_AU ** 2) * (math.sqrt(1.0 - a2) - 1.0)
        self.assertAlmostEqual(h_rel.orbitals[0].eigenvalue_ry, exact_rel, places=6)

    def test_periodic_ladder_convergence_and_norms(self) -> None:
        elements = ("H", "C", "O", "Mg", "Si", "Cu", "Ag", "W", "Au", "U")
        for sym in elements:
            at = taris.solve_atom(sym, relativistic=True)
            self.assertTrue(at.converged, f"{sym} failed to converge (res={at.max_dv_residual})")
            q_tot = loggrid_integral(at.r, at.rho_rad)
            self.assertAlmostEqual(q_tot, float(at.z), delta=1e-5)
            for orb in at.orbitals:
                norm = loggrid_integral(at.r, orb.p ** 2 + orb.q ** 2)
                self.assertAlmostEqual(norm, 1.0, delta=1e-6)

    def test_spin_orbit_splittings(self) -> None:
        def split_ev(sym: str, n: int, l: int) -> float:
            at = taris.solve_atom(sym, relativistic=True)
            e_m = next(o.eigenvalue_ev for o in at.orbitals if o.n == n and o.l == l and o.kappa == l)
            e_p = next(o.eigenvalue_ev for o in at.orbitals if o.n == n and o.l == l and o.kappa == -(l + 1))
            return e_p - e_m

        self.assertGreater(split_ev("Cu", 2, 1), 17.0)
        self.assertLess(split_ev("Cu", 2, 1), 24.0)
        self.assertGreater(split_ev("Ag", 3, 2), 4.5)
        self.assertLess(split_ev("Ag", 3, 2), 8.0)
        self.assertGreater(split_ev("W", 4, 3), 1.5)
        self.assertLess(split_ev("W", 4, 3), 3.2)
        self.assertGreater(split_ev("Au", 4, 3), 2.8)
        self.assertLess(split_ev("Au", 4, 3), 4.6)

    def test_core_hole_relaxation_and_ionicity(self) -> None:
        cu_gs = taris.solve_atom("Cu", core_hole=None)
        cu_ex = taris.solve_atom("Cu", core_hole="2p", charge_relaxation=True)
        cu_ion = taris.solve_atom("Cu", core_hole="2p", charge_relaxation=False)

        self.assertTrue(cu_ex.converged)
        self.assertTrue(cu_ion.converged)
        self.assertAlmostEqual(loggrid_integral(cu_ex.r, cu_ex.rho_rad), 29.0, delta=1e-5)
        self.assertAlmostEqual(loggrid_integral(cu_ion.r, cu_ion.rho_rad), 28.0, delta=1e-5)

        e2p_gs = next(o.eigenvalue_ev for o in cu_gs.orbitals if o.n == 2 and o.l == 1 and o.kappa == -2)
        e2p_ex = next(o.eigenvalue_ev for o in cu_ex.orbitals if o.n == 2 and o.l == 1 and o.kappa == -2)
        # Core-hole creation decreases screening -> deeper (more negative) 2p eigenvalue
        self.assertLess(e2p_ex, e2p_gs)

        mg_cat = taris.solve_atom("Mg", ionicity=+1.5)
        o_an = taris.solve_atom("O", ionicity=-1.0)
        self.assertTrue(mg_cat.converged and o_an.converged)
        self.assertAlmostEqual(loggrid_integral(mg_cat.r, mg_cat.rho_rad), 10.5, delta=1e-5)
        self.assertAlmostEqual(loggrid_integral(o_an.r, o_an.rho_rad), 9.0, delta=1e-5)


if __name__ == "__main__":
    unittest.main()
