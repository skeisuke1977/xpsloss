"""Quadrature on intersections of two Chebyshev panels (M4b design 6.1)."""

from bisect import bisect_left, bisect_right
from copy import copy
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import count, islice, pairwise
import math

import numpy as np
from numpy.polynomial import chebyshev as cheb
from numpy.polynomial.legendre import leggauss

from ._fold import _up
from ._loss_panels import CC, Panel, _nodes
from ._order_types import MultipleLossConvergenceError
from ._single_loss_types import EPS

GAUSS, WEIGHT = leggauss(17)
TINY = np.finfo(float).tiny


@dataclass
class ScaledPanels:
    """Every value and error in panels equals its unmultiplied value times 2**exponent."""

    panels: list
    exponent: int


def exact_shift(values, shift):
    """A change of panel units must preserve every input bit of significance."""
    with np.errstate(over="raise", under="ignore"):
        scaled = np.ldexp(values, shift)
        if shift < 0 and np.any((values != 0) & (abs(scaled) < np.finfo(float).tiny)):
            if np.any(np.ldexp(scaled, -shift) != values):
                raise ArithmeticError("panel units cannot represent the requested values exactly")
    return scaled


def mandatory_knots(features, window, order, limit):
    a, b = map(Q, window)
    atoms = {a, b}
    for key in ("jumps_eV", "kinks_eV"):
        atoms.update(Q(x) for x in features.get(key, ()) if a < x < b)
    sums = {Q(0)}
    for _ in range(order):
        new = set()
        for x in sums:
            new.update(x + y for y in atoms)
            if len(new) > limit + 1:
                raise MultipleLossConvergenceError(
                    "order_budget_not_met", order=order, stage="order_refinement", panel_limit=limit
                )
        sums = new
    edges = list(map(float, sorted(sums)))
    for pair in pairwise(edges):
        if not _nodes(*pair)[2]:
            raise MultipleLossConvergenceError(
                "order_mesh_unresolved", order=order, stage="order_refinement", panel_eV=pair
            )
    return edges


def edges_of(panels):
    return [panels[0].left_eV, *(p.right_eV for p in panels)]


def area_terms(panel, *, area=None):
    width = panel.right_eV - panel.left_eV
    weights = CC * (width / 2)
    terms = (
        panel.interpolation
        + width * panel.verification
        + panel.errors @ weights
        + 12 * EPS * (abs(panel.values) @ weights)
    )
    if area is not None:
        # A positive pointwise enclosure can disappear in the CC dot/width.
        # Reconstruct only the affected column, in the same units as the panel.
        small = _tiny_product(panel.values, weights, panel.values * weights).any(axis=1)
        small |= _tiny_product(panel.errors, weights, panel.errors * weights).any(axis=1)
        small |= _tiny_product(width, panel.verification, width * panel.verification)
        if small.any():
            exact_weights = [Q(width) * Q(v) / 2 for v in CC]
            for j in np.flatnonzero(small):
                weighted = [Q(y) * w for y, w in zip(panel.values[j], exact_weights)]
                error = (Q(panel.interpolation[j]) + Q(width) * Q(panel.verification[j])
                         + sum(Q(e) * w for e, w in zip(panel.errors[j], exact_weights))
                         + 12 * Q(EPS) * sum(map(abs, weighted)) + abs(Q(area[j]) - sum(weighted)))
                terms[j] = max(terms[j], _up(error))
    return terms


def first_envelopes(panels):
    e = np.array([np.maximum(p.errors.max(axis=1), p.epsilon) + p.rho + p.coeff_diff for p in panels])
    return np.stack((e, np.zeros_like(e), np.zeros_like(e)), axis=1)


def affine_abs_mean(left, right):
    """Exact mean of the absolute value of the line between two endpoints."""
    a, b = abs(left), abs(right)
    result = (a + b) * 0.5
    crossing = (left < 0) != (right < 0)
    # Two triangles separated at the affine zero.
    return result - np.where(crossing, np.minimum(a, b) * (np.maximum(a, b) / np.where(a + b, a + b, 1)), 0.0)


class Polynomials:
    def __init__(self, panels, envelopes, columns, exponent=0):
        self.exponent = exponent
        self.edges = edges_of(panels)
        self.ratios = [x.as_integer_ratio() for x in self.edges]
        self.coeff = np.stack([p.coefficients[columns] for p in panels])
        self.envelope = envelopes[:, :, columns]
        self.remainder = np.sum(abs(self.coeff[:, :, 2:]), axis=2)
        self.amplitude = np.sum(abs(self.coeff), axis=2)
        self.slope = abs(self.coeff) @ (np.arange(17) ** 2)
        self.sign_known = abs(self.coeff[:, :, 0]) >= abs(self.coeff[:, :, 1]) + self.remainder

    def shifted(self, shift):
        result = copy(self)
        result.exponent += shift
        for field in ("coeff", "envelope", "remainder", "amplitude", "slope"):
            setattr(result, field, exact_shift(getattr(self, field), shift))
        return result

    def abs_mean(self, indices, center, half, signed):
        coeff = self.coeff[indices]
        v = coeff[:, :, 0] + coeff[:, :, 1] * center[:, None]
        delta = coeff[:, :, 1] * half[:, None]
        upper = affine_abs_mean(v - delta, v + delta) + self.remainder[indices]
        # If the polynomial has one sign, its signed Gauss mean suffices.
        mean = np.where(self.sign_known[indices], abs(signed), upper)
        return mean + 64 * EPS * self.amplitude[indices]

    def norms(self):
        mean = np.einsum("pck,k->pc", self.coeff, np.array([0.0 if k % 2 else 1 / (1 - k * k) for k in range(17)]))
        n = len(self.coeff)
        absolute = self.abs_mean(np.arange(n), np.zeros(n), np.ones(n), mean)
        widths = [Q(b) - Q(a) for a, b in pairwise(self.edges)]
        return [sum(Q(v) * w for v, w in zip(column, widths)) for column in absolute.T]


def convolution_units(left, right):
    """Select one common unit for all columns of an order, including its envelopes."""
    peaks = [max(p.amplitude.max(), p.envelope.max()) for p in (left, right)]
    peak_product = Q(peaks[0]) * Q(peaks[1])
    # A large operand can hide a tiny partner, and two moderate operands can
    # have a tiny product. Check both peaks and their exact product, leaving
    # upper headroom for slopes and error products. Peaks use the coefficient
    # L1 sums and envelopes. Individual nodes and areas can be much smaller.
    if peak_product and not all(2.**-512 <= v <= 2.**960 for v in (*peaks, peak_product)):
        left, right = (p.shifted(-math.frexp(peak)[1]) for p, peak in zip((left, right), peaks))
    return left, right, left.exponent + right.exponent


def integer_edges(ratios, denominator):
    return [a * (denominator // b) for a, b in ratios]


def intersections(left, right, nodes):
    """Intersect in integer units of a common dyadic denominator, including tiny slivers."""
    ratios = [x.as_integer_ratio() for x in nodes]
    den = max(b for _, b in (*ratios, *left.ratios, *right.ratios))
    a, b = integer_edges(left.ratios, den), integer_edges(right.ratios, den)
    for k, s in enumerate(integer_edges(ratios, den)):
        t = max(b[0], s - a[-1])
        end = min(b[-1], s - a[0])
        i, j = bisect_left(a, s - t) - 1, bisect_right(b, t) - 1
        while t < end:
            stop = min(s - a[i], b[j + 1], end)
            width = stop - t
            da, db = a[i + 1] - a[i], b[j + 1] - b[j]
            # Normalized centers and half-widths rounded after exact subtraction.
            yield (
                k,
                i,
                j,
                width / den,
                (2 * s - t - stop - a[i] - a[i + 1]) / da,
                width / da,
                (t + stop - b[j] - b[j + 1]) / db,
                width / db,
            )
            t = stop
            if t == s - a[i]:
                i -= 1
            if t == b[j + 1]:
                j += 1


def _tiny_product(a, b, product):
    return (a != 0) & (b != 0) & (abs(product) < TINY)


def _subnormal_errors(cells, mask, width, lv, rv, al, ar, el, er, la, ra, ls, rs):
    """Enclose the actual gradual-underflow loss before summing positive-width cells.

    Re-evaluate the affected Gauss sum and positive error products as rationals.
    The difference from the stored cell value includes product, dot and width
    rounding, even when every stored product is zero. Round the bound outward.
    """
    weights = tuple(Q(w) / 2 for w in WEIGHT)
    for i, c in zip(*np.nonzero(mask)):
        j = 0 if rv.shape[1] == 1 else c
        w = Q(width[i])
        center = sum(Q(a) * Q(b) * g for a, b, g in zip(lv[i, c], rv[i, j], weights))
        ei, ep, ec = map(Q, el[i, :, c])
        inherited = (Q(al[i, c]) + ei + ep + ec) * Q(er[i, j]) + ei * Q(ar[i, j])
        propagated = (ep + ec) * Q(ar[i, j])
        a, b = Q(la[i, c]), Q(ra[i, j])
        rounding = Q(EPS) * (128 * a * b + 4 * (Q(ls[i, c]) * b + a * Q(rs[i, j])))
        # A 17-term polynomial dot has at most 33 roundings. If an operand
        # itself is subnormal, cover their absolute errors in the product too.
        u = Q(math.ulp(0.0)) / 2
        da = 33 * u if 0 < a < TINY else 0
        db = 33 * u if 0 < b < TINY else 0
        rounding += da * (b + db + Q(er[i, j])) + db * (a + ei + ep + ec)
        cells[1][i, c] = max(cells[1][i, c], _up(w * inherited))
        cells[2][i, c] = max(cells[2][i, c], _up(w * propagated))
        local = w * rounding + abs(w * center - Q(cells[0][i, c]))
        cells[3][i, c] = max(cells[3][i, c], _up(local))


def _quadrature(left, right, nodes, charge):
    cells = intersections(left, right, nodes)
    out = np.zeros((4, len(nodes), left.coeff.shape[1]))
    # Batch independent 17-point rules. Every positive intersection is charged.
    while batch := list(islice(cells, min(256, charge(0) // 17 + 1))):
        k, i, j, width, x, hx, y, hy = map(np.asarray, zip(*batch))
        u = cheb.chebvander(x[:, None] - hx[:, None] * GAUSS, 16)
        v = cheb.chebvander(y[:, None] + hy[:, None] * GAUSS, 16)
        lv = left.coeff[i] @ u.transpose(0, 2, 1)
        rv = right.coeff[j] @ v.transpose(0, 2, 1)
        product = lv * rv
        mean = (product @ WEIGHT) * 0.5
        al = left.abs_mean(i, x, hx, (lv @ WEIGHT) * 0.5)
        ar = right.abs_mean(j, y, hy, (rv @ WEIGHT) * 0.5)
        el, er = left.envelope[i], right.envelope[j, 0]
        uncertain_left = al + el.sum(axis=1)
        right_error, left_error = uncertain_left * er, el[:, 0] * ar
        inh = right_error + left_error
        previous = el[:, 1] + el[:, 2]
        prop = previous * ar
        # Coordinate, polynomial evaluation and quadrature roundoff, including
        # signed cancellation in an individual convolution.
        rounding = EPS * (
            128 * left.amplitude[i] * right.amplitude[j]
            + 4 * (left.slope[i] * right.amplitude[j] + left.amplitude[i] * right.slope[j])
        )
        terms = (mean, inh, prop, rounding)
        widths = width[:, None]
        cellsums = [widths * term for term in terms]
        small = _tiny_product(lv, rv, product).any(axis=2)
        # A normal node product can underflow under a small Gauss weight.
        small |= ((product != 0) & (abs(product) < TINY / WEIGHT)).any(axis=2)
        small |= _tiny_product(uncertain_left, er, right_error)
        small |= _tiny_product(el[:, 0], ar, left_error)
        small |= _tiny_product(previous, ar, prop)
        la, ra = left.amplitude[i], right.amplitude[j]
        small |= _tiny_product(la, ra, rounding)
        small |= ((la > 0) & (la < TINY) & ((ra != 0) | (er != 0)))
        small |= ((ra > 0) & (ra < TINY) & (uncertain_left != 0))
        for term, cell in zip(terms, cellsums):
            small |= _tiny_product(widths, term, cell)
        if small.any():
            _subnormal_errors(cellsums, small, width, lv, rv, al, ar, el, er,
                              la, ra, left.slope[i], right.slope[j])
        for result, cell in zip(out, cellsums):
            np.add.at(result, k, cell)
        charge(17 * len(batch))
    return out.transpose(0, 2, 1)


def build_panel(left, right, bounds, order, charge, inject, transform=None):
    nodes, check, separated = _nodes(*bounds)
    if not separated:
        raise MultipleLossConvergenceError(
            "order_mesh_unresolved", order=order, stage="order_refinement", panel_eV=bounds
        )
    result = _quadrature(left, right, np.concatenate((nodes, check)), charge)
    if transform is not None:
        transform(result, order)
    inter, ver = result[:, :, :17], result[:, :, 17:]
    if inject is not None:
        exponent = left.exponent + right.exponent
        for block, role, positions in ((inter, "interpolation", nodes), (ver, "verification", check)):
            values, errors = block[0], block[3]
            if exponent:
                values, errors = exact_shift(values, -exponent), exact_shift(errors, -exponent)
            values, errors = inject(order, role, bounds, positions, values, errors)
            if exponent:
                values, errors = exact_shift(values, exponent), exact_shift(errors, exponent)
            block[0], block[3] = values, errors
    p = Panel.from_lobatto(*bounds, inter[0], inter[3])
    p.check(ver[0], ver[3])
    env = result[1:].max(axis=2)
    env[2] += p.rho + p.coeff_diff
    return p, env, dict(zip(("inherited", "propagated", "local"), inter[1:]))


def _negative_at_extremum(panel, values, x, value):
    """Certify the sign against interpolation at the actual binary64 sample sites."""
    a, b = Q(panel.left_eV), Q(panel.right_eV)
    t = (a + b + Q(x) * (b - a)) / 2
    nodes = list(map(Q, _nodes(panel.left_eV, panel.right_eV)[0]))
    if t in nodes:
        return values[nodes.index(t)] < 0
    # The exact Lagrange interpolant accounts jointly for the rounded node
    # coordinates, the coefficient transform and evaluation at this candidate.
    weights = [math.prod((t - v) / (u - v) for v in nodes if v != u) for u in nodes]
    interpolated = sum(w * Q(y) for w, y in zip(weights, values))
    nodal_roundoff = Q(math.ulp(max(abs(values)))) / 2 * sum(map(abs, weights))
    bound = abs(Q(value) - interpolated) + nodal_roundoff
    return Q(value) + bound < 0


def minimum(panel, column):
    values = panel.values[column]
    if np.all(values == values[0]):
        return float(values[0]), bool(values[0] < 0)
    coeff = panel.coefficients[column]
    roots = cheb.chebroots(cheb.chebder(coeff))
    x = roots.real[(abs(roots.imag) < 64 * EPS) & (abs(roots.real) < 1)]
    interior = cheb.chebval(x, coeff)
    raw = min(float(values[0]), float(values[-1]), *interior.tolist())
    negative = bool(values.min() < 0) or any(
        _negative_at_extremum(panel, values, u, y) for u, y in zip(x, interior) if y < 0
    )
    return raw, negative


def tau_grid(a):
    upper = 40 / Q(a)
    points = []
    for i in count():
        try:
            tau = 10 ** (-3 + i / 20)
        except OverflowError:
            break
        if Q(tau) > upper:
            break
        points.append(tau)
    return np.array(points)
