"""M4b-1 regression for an unmultiplied convolution below the binary64 range."""

from fractions import Fraction as Q
from math import comb, factorial, ulp
import os
import sys
import unittest
from unittest.mock import patch

import numpy as np
import scipy

import xpsloss as x
from xpsloss import _loss_orders as orders, _loss_panels as lp, _loss_reference_models as refs
from xpsloss._order_quadrature import Polynomials, ScaledPanels, _quadrature, convolution_units


def material(strength):
    return x.Material("tiny", 0.0, (x.Oscillator(15.0, strength, 2.0, 0.0),))


def spectrum(strength, multiplier, m, edges=(990., 1001.), n=2):
    return x.multiple_loss_spectrum(
        material(strength), 1000., x.DeltaPrimary([1000.], [1.]), edges,
        loss_window_eV=(2., 3.), weight_length_A=20., epsilon_momentum="k_total",
        model=x.MULTIPLE_LOSS_MODEL_ID, max_order=n, epsrel=1e-7, multiplier=multiplier, multiplier_A=m,
    )


# Constant densities on [1, 2]. The first eight columns include signed terms;
# no_hole, hole and total are nonzero so every detector component is exercised.
BOX = np.array([8, 2, 1, -2, 3, 1, -1, 2, 12, -3, 9]) / 64
EDGES = (4.5, 5.5, 6.5, 7.5, 8.5)


def box_chain(k, model=x.MULTIPLE_LOSS_MODEL_ID, column_shift=0):
    heights = np.ldexp(BOX, -k)
    heights[1:] = np.ldexp(heights[1:], -column_shift)

    def kernel(t, side):
        values = np.repeat(heights[:, None], len(t), axis=1)
        return values, np.ldexp(abs(values), -32)

    kw = dict(features={}, weight_length_A=1., primary=x.DeltaPrimary([10.], [1.]),
              output_edges_eV=EDGES, multiplier="external", multiplier_A=2.**k, max_order=3, model=model)
    if model == x.MULTIPLE_LOSS_MODEL_ID:
        return orders.integrate_orders(kernel, (1., 2.), **kw)[0]
    return refs.integrate_orders_reference(kernel, (1., 2.), **kw)


# The order-two control at strength 1e-96, captured from 0ed4961/src (before
# the P2 fix) on one Windows PC with the project venv, in a single KE bin.
CONTROL_AREAS = (1.3645554695349083e-05, -0.0005846844095945908, 0.0031195234736343404,
                 0.0008716955616910061, -2.042813183200327e-05, -0.00029869188067287595,
                 0.000674389514543001, -8.146068744148951e-05, 0.0006763543406618894,
                 0.003017634654360847, 0.0036939889950227366)
CONTROL_BINS = (0.003693988995022737, 0.0006763543406618894, 0.003017634654360847)


def loss_cdf(n, t):
    """CDF of the sum of n independent unit-width uniforms on [1, 2]."""
    return sum((-1)**j * comb(n, j) * max(Q(t) - n - j, 0)**n
               for j in range(n + 1)) / factorial(n)


class OrderUnderflow(unittest.TestCase):
    def test_area_product_and_scale_exchange_in_each_bin(self):
        edges = (994., 994.5, 995.25, 996.)  # three bins partition the order-two support
        for strength, convention, m, equivalent in (
            (1e-196, "inverse_window_area", None, None),
            (1e-196, "external", 1e200, 1e100),
            (1e-160, "external", 1e160, 1e96),
            (1e-150, "external", 1e150, 1e96),
        ):
            with self.subTest(strength=strength, convention=convention):
                r = spectrum(strength, convention, m, edges)
                other = spectrum(1e-96, convention, equivalent, edges).orders[1]
                first, second = r.orders
                for c in lp.COLUMNS:
                    target = Q(first.area[c]) * Q(r.order_area_ratio["value"])
                    self.assertNotEqual(second.area[c], 0.)
                    self.assertLessEqual(abs(Q(second.area[c]) - target), Q(second.area_error[c]))
                    self.assertLessEqual(abs(Q(second.area[c]) - Q(other.area[c])),
                                         Q(second.area_error[c]) + Q(other.area_error[c]))
                for c in lp.COMPONENTS:
                    bins = getattr(second, c)
                    errors = getattr(second, c + "_error")
                    self.assertTrue(np.all(bins != 0))
                    expected = getattr(other, c)
                    self.assertTrue(np.all(abs(bins - expected) <= errors + getattr(other, c + "_error")))
                    target = Q(first.area[c]) * Q(r.order_area_ratio["value"])
                    self.assertLessEqual(abs(sum(map(Q, bins)) - target), sum(map(Q, errors)))

    def test_control_values_within_errors(self):
        # Runs everywhere. Another machine may differ from the capture in the
        # last bits (the GitHub Windows runner did, by 1 ulp, with the same
        # numpy and scipy; locally, turning off numpy's CPU-dispatched loops
        # changes the last bits too), but not beyond the returned errors.
        o = spectrum(1e-96, "inverse_window_area", None).orders[1]
        for c, expected in zip(lp.COLUMNS, CONTROL_AREAS):
            self.assertLessEqual(abs(Q(o.area[c]) - Q(expected)), Q(o.area_error[c]), c)
        for c, expected in zip(lp.COMPONENTS, CONTROL_BINS):
            self.assertLessEqual(abs(Q(getattr(o, c)[0]) - Q(expected)), Q(getattr(o, c + "_error")[0]), c)
        # The errors must not grow to pass the checks above: for this control
        # each is positive and below the requested epsrel (1e-7) of its value,
        # and the two captured totals hold within 1 % (machines differ there
        # at about 1e-7 relative).
        for c in lp.COLUMNS:
            self.assertTrue(0 < o.area_error[c] <= 1e-7 * abs(o.area[c]), c)
        for c in lp.COMPONENTS:
            self.assertTrue(0 < getattr(o, c + "_error")[0] <= 1e-7 * abs(getattr(o, c)[0]), c)
        self.assertLess(abs(o.area_error["total"] / 2.7198388472306265e-11 - 1), 1e-2)
        self.assertLess(abs(o.total_error[0] / 3.652633251468792e-11 - 1), 1e-2)

    @unittest.skipUnless(os.environ.get("XPSLOSS_M4B1_BITWISE") == "1" and sys.platform == "win32"
                         and np.__version__ == "2.5.5" and scipy.__version__ == "1.18.1",
                         "bitwise control: set XPSLOSS_M4B1_BITWISE=1 on the PC that captured it "
                         "(Windows, numpy 2.5.5, scipy 1.18.1); recapture on another PC or versions")
    def test_control_values_from_main(self):
        # Compare packed doubles, including the sign. The same versions on the
        # GitHub Windows runner differed by 1 ulp in term_14 (run 46257469999).
        o = spectrum(1e-96, "inverse_window_area", None).orders[1]
        for c, expected in zip(lp.COLUMNS, CONTROL_AREAS):
            self.assertEqual(o.area[c].hex(), expected.hex())
        for c, expected in zip(lp.COMPONENTS, CONTROL_BINS):
            self.assertEqual(getattr(o, c)[0].hex(), expected.hex())
        self.assertEqual(o.area_error["total"].hex(), (2.7198388472306265e-11).hex())
        self.assertEqual(o.total_error[0].hex(), (3.652633251468792e-11).hex())

    def test_power_of_two_exchange_all_orders(self):
        nominal = box_chain(0)
        for k in (400, 520, 700, -500):
            scaled = box_chain(k)
            for a, b in zip(scaled.orders, nominal.orders):
                with self.subTest(k=k, order=a.order):
                    if a.order >= 2:
                        self.assertNotEqual(a.mesh["panel_scale_exponent"], 0)
                        self.assertNotIn("panel_scale_exponent", b.mesh)
                    for c in lp.COLUMNS:
                        self.assertEqual(a.area[c].hex(), b.area[c].hex(), c)
                        self.assertEqual(a.area_error[c].hex(), b.area_error[c].hex(), c)
                    for c in lp.COMPONENTS:
                        for key in (c, c + "_error"):
                            self.assertEqual(getattr(a, key).tobytes(), getattr(b, key).tobytes(), key)
                            for side in ("low", "high"):
                                self.assertEqual(a.outside[side][key].hex(), b.outside[side][key].hex(), key)

    def test_weak_first_event_columns(self):
        # Only 13a is repeated. Each other column thus carries its reduction
        # exactly once at every order, including the folded detector regions.
        # (400, 600) takes a change of units and stays in the normal range.
        # (200, 700) and (200, 760) take no change of units, so the weak
        # columns underflow inside the public path: values may round to zero,
        # but the returned errors must still enclose the exact targets.
        for k, shift in ((400, 600), (200, 700), (200, 760)):
            base = box_chain(k)
            weak = box_chain(k, column_shift=shift)
            lost = 0
            for a, b in zip(weak.orders, base.orders):
                for c in lp.COLUMNS:
                    factor = Q(1) if c == "term_13a" else Q(2)**-shift
                    with self.subTest(k=k, shift=shift, order=a.order, column=c):
                        target = Q(b.area[c]) * factor
                        self.assertNotEqual(target, 0)
                        lost += a.area[c] == 0
                        self.assertLessEqual(abs(Q(a.area[c]) - target), Q(a.area_error[c]))
                        if c in lp.COMPONENTS:
                            for val, ref, err in zip(getattr(a, c), getattr(b, c), getattr(a, c + "_error")):
                                lost += val == 0 and ref != 0
                                self.assertLessEqual(abs(Q(val) - Q(ref) * factor), Q(err))
                            for side in ("low", "high"):
                                target = Q(b.outside[side][c]) * factor
                                self.assertLessEqual(abs(Q(a.outside[side][c]) - target),
                                                     Q(a.outside[side][c + "_error"]))
            if k == 400:
                self.assertEqual(lost, 0)
                self.assertIn("panel_scale_exponent", weak.orders[1].mesh)
            else:
                # The underflow branch is actually exercised: some nonzero
                # targets come back as zero with an enclosing error.
                self.assertGreater(lost, 0)
                self.assertNotIn("panel_scale_exponent", weak.orders[1].mesh)

    def test_factorial_and_excess_scaled_boxes(self):
        repeat = Q(BOX[0])
        for model in (refs.FACTORIAL, refs.EXCESS):
            result = box_chain(700, model)
            nominal = box_chain(0, model)
            for o, base in zip(result.orders, nominal.orders):
                n = o.order
                if n >= 2:
                    self.assertNotEqual(o.mesh["panel_scale_exponent"], 0)
                areas = {}
                for c in ("total", "no_hole"):
                    a = Q(BOX[lp.COLUMNS.index(c)])
                    if model == refs.FACTORIAL:
                        areas[c] = a**n / factorial(n)
                    else:
                        areas[c] = sum((a - repeat)**j * repeat**(n-j) / factorial(j) for j in range(n+1))
                areas["hole"] = areas["total"] - areas["no_hole"]
                for c, target in areas.items():
                    with self.subTest(model=model, order=n, column=c):
                        self.assertLessEqual(abs(Q(o.area[c]) - target), Q(o.area_error[c]))
                        self.assertEqual(o.area_error[c].hex(), base.area_error[c].hex())
                        self.assertEqual(getattr(o, c + "_error").tobytes(), getattr(base, c + "_error").tobytes())
                        for i, (lo, hi) in enumerate(zip(EDGES, EDGES[1:])):
                            fraction = loss_cdf(n, 10 - lo) - loss_cdf(n, 10 - hi)
                            self.assertLessEqual(abs(Q(getattr(o, c)[i]) - target * fraction),
                                                 Q(getattr(o, c + "_error")[i]))

    def test_reference_unrepresentable_shift(self):
        def kernel(t, side):
            v = np.zeros((11, len(t)))
            v[[0, 9, 10]] = 2.**500
            v[8] = 2.**-600
            return v, np.zeros_like(v)

        with self.assertRaises(x.MultipleLossConvergenceError) as caught:
            refs.integrate_orders_reference(kernel, (1., 2.), model=refs.GEOMETRIC, features={},
                                            weight_length_A=1., multiplier="external",
                                            multiplier_A=2.**-500, max_order=2)
        e = caught.exception
        self.assertEqual((e.reason, e.order, e.stage), ("nonfinite_output", 2, "order_refinement"))
        self.assertIn("resources", e.diagnostics)
        self.assertIsInstance(e.__cause__, ArithmeticError)
        self.assertIn("panel units", str(e.__cause__))

    def test_scaled_recurrence(self):
        r = spectrum(1e-196, "external", 1e200, n=4)
        for o in r.orders[1:]:
            target = Q(r.orders[0].area["total"]) * Q(r.order_area_ratio["value"])**(o.order - 1)
            self.assertNotEqual(o.area["total"], 0.)
            self.assertLessEqual(abs(Q(o.area["total"]) - target), Q(o.area_error["total"]))

    def test_geometric_reference(self):
        def kernel(t, side):
            grid, indices = np.unique(t, return_inverse=True)
            result = x.effective_cross_section_depth_averaged(
                material(1e-196), 1000., grid, weight_length_A=20., epsilon_momentum="k_total",
            )
            return (np.stack([getattr(result, c)[indices] for c in lp.COLUMNS]),
                    np.stack([result.component_errors[c][indices] for c in lp.COLUMNS]))

        result = refs.integrate_orders_reference(
            kernel, (2., 3.), model=refs.GEOMETRIC, features={}, weight_length_A=20.,
            multiplier="inverse_window_area", max_order=2,
        )
        first, second = result.orders
        for c in ("total", "no_hole"):
            self.assertNotEqual(second.area[c], 0.)
            self.assertLessEqual(abs(Q(second.area[c]) - Q(first.area[c])**2), Q(second.area_error[c]))

    def test_balance_guard(self):
        higher = orders.higher_order
        for identity, column in (("area_product", "term_13a"), ("region_sum", "hole")):
            def corrupt(*args, **kwargs):
                o = higher(*args, **kwargs)
                if identity == "area_product":
                    o.area[column] = 0.
                else:
                    getattr(o, column)[0] = 0.
                return o

            with self.subTest(identity=identity), patch.object(orders, "higher_order", corrupt):
                with self.assertRaises(x.MultipleLossConvergenceError) as caught:
                    spectrum(1e-96, "inverse_window_area", None)
                e = caught.exception
                self.assertEqual((e.reason, e.stage, e.order), ("order_balance_violated", "order_balance", 2))
                self.assertEqual((e.identity, e.column), (identity, column))
                self.assertGreater(abs(e.residual), e.bound)
                self.assertEqual(e.residual, e.diagnostics["balance"][2][identity][column])

    def test_balance_guard_boundary(self):
        base = box_chain(0)
        first, second = base.orders[:2]
        c = "term_13a"
        w, r = Q(first.area[c]), Q(base.order_area_ratio["value"])
        dw, dr = Q(first.area_error[c]), Q(base.order_area_ratio["error"])
        # At order two the independent first-area and ratio intervals have
        # four product corners. The fixture's multiplier is exactly one.
        products = [a * b for a in (w-dw, w+dw) for b in (r-dr, r+dr)]
        area_bound = (max(abs(v - w*r) for v in products) + Q(second.area_error[c])
                      + Q(ulp(second.area[c])) / 2)
        # The delta primary has exactly unit mass. Include both outside regions
        # and all four bins, including those that keep their original values.
        values = [second.area["hole"], *second.hole]
        errors = [second.area_error["hole"], *second.hole_error]
        for outside in second.outside.values():
            values.append(outside["hole"])
            errors.append(outside["hole_error"])
        region_bound = sum(Q(e) + Q(ulp(v)) / 2 for v, e in zip(values, errors))
        higher = orders.higher_order

        for identity, column, bound in (("area_product", c, area_bound), ("region_sum", "hole", region_bound)):
            for fraction in (Q(9, 10), Q(11, 10)):
                def perturb(*args, **kwargs):
                    o = higher(*args, **kwargs)
                    if o.order == 2:
                        if identity == "area_product":
                            o.area[column] = float(Q(o.area[column]) + fraction * bound)
                        else:
                            o.hole[2] = float(Q(o.hole[2]) + fraction * bound)
                    return o

                with self.subTest(identity=identity, fraction=fraction), patch.object(orders, "higher_order", perturb):
                    if fraction < 1:
                        residual = box_chain(0).diagnostics["balance"][2][identity][column]
                    else:
                        with self.assertRaises(x.MultipleLossConvergenceError) as raised:
                            box_chain(0)
                        e = raised.exception
                        self.assertEqual((e.reason, e.stage, e.order, e.identity, e.column),
                                         ("order_balance_violated", "order_balance", 2, identity, column))
                        self.assertAlmostEqual(float(Q(e.bound) / bound), 1., delta=1e-5)
                        residual = e.residual
                    self.assertAlmostEqual(float(Q(residual) / bound), float(fraction), delta=1e-5)

    def test_operand_and_product_scale_thresholds(self):
        def poly(power):
            v = np.full((11, 17), 2.**power)
            p = lp.Panel.from_lobatto(1., 2., v, 0*v)
            p.coefficients = np.zeros_like(v)
            p.coefficients[:, 0] = v[:, 0]
            return Polynomials([p], np.zeros((1, 3, 11)), slice(None))

        # Unbalanced sides can have an ordinary product. Conversely, the
        # product of two in-range sides can cross either threshold.
        for a, b, shift in ((-600, 100, True), (100, -600, True), (-300, -300, True),
                            (500, 500, True), (-256, -256, False), (480, 480, False)):
            with self.subTest(left=a, right=b):
                left, right, exponent = convolution_units(poly(a), poly(b))
                self.assertEqual(exponent != 0, shift)
                pa, pb = Q(left.amplitude.max()), Q(right.amplitude.max())
                for peak in (pa, pb, pa * pb):
                    self.assertLessEqual(Q(2)**-512, peak)
                    self.assertLessEqual(peak, Q(2)**960)

    def test_underflow_error_in_mixed_columns(self):
        # Two exact rectangles after a common change of units. The small
        # product vanishes at all 17 nodes, but the overlap width makes the
        # integral representable in the scaled units.
        width = 2.**100
        v = np.zeros((11, 17))
        v[0], v[1] = 2.**-520, 2.**-1065
        p = lp.Panel.from_lobatto(width, 2*width, v, 0*v)
        p.coefficients = np.zeros_like(v)
        p.coefficients[:, 0] = v[:, 0]  # exact constant polynomials supplied to this layer
        env = np.zeros((1, 3, 11))
        poly = Polynomials([p], env, slice(None))
        left, right, exponent = convolution_units(poly, poly)
        self.assertGreater(exponent, 0)
        values, _, _, error = _quadrature(left, right, [3*width], lambda points: 10000)
        exact = Q(2)**(-2030 + exponent)
        self.assertEqual(values[1, 0], 0.)
        self.assertLessEqual(abs(Q(values[1, 0]) - exact), Q(error[1, 0]))
        self.assertEqual(error[3, 0], 0.)

    def test_layer_c_returns_explicit_panel_units(self):
        v = np.full((11, 17), 2.**-700)
        p = lp.Panel.from_lobatto(2., 3., v, 0*v)
        result = orders.convolve_panels([p], (2., 3.), model=x.MULTIPLE_LOSS_MODEL_ID,
                                        max_order=2, features={})
        scaled = result[2]
        self.assertIsInstance(scaled, ScaledPanels)
        at_peak = scaled.panels[0]
        value = Q(at_peak.values[0, -1]) / Q(2)**scaled.exponent
        self.assertGreater(value, 0)
        self.assertLessEqual(abs(value - Q(2)**-1400), Q(at_peak.errors[0, -1]) / Q(2)**scaled.exponent)

    def test_integrator_panel_map_and_injection_units(self):
        def kernel(t, side):
            values = np.zeros((11, len(t)))
            values[[0, 8, 10]] = 2.**-700
            return values, np.zeros_like(values)

        kw = dict(features={}, weight_length_A=1., model=x.MULTIPLE_LOSS_MODEL_ID,
                  multiplier="external", multiplier_A=2.**700, max_order=2)
        result, panels = orders.integrate_orders(kernel, (2., 3.), **kw)
        self.assertIsInstance(panels[1], list)
        self.assertIsInstance(panels[2], ScaledPanels)
        self.assertEqual(panels[2].exponent, result.orders[1].mesh["panel_scale_exponent"])

        def inject(order, role, bounds, nodes, values, errors):
            self.fail("called an unmultiplied hook with unrepresentable data")

        with self.assertRaises(x.MultipleLossConvergenceError) as caught:
            orders.integrate_orders(kernel, (2., 3.), **kw, order_inject=inject)
        self.assertEqual((caught.exception.reason, caught.exception.order), ("nonfinite_output", 2))

