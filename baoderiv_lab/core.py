"""Exact toy model of BAO redshift-derivative (slope) measurements.

Inspired only by the abstract of arXiv:2612.40422.  All quantities that can
be exact are ``fractions.Fraction``; floats appear only where a square root
or a Gaussian tail is unavoidable.
"""
from fractions import Fraction
from math import comb, sqrt

F = Fraction


# --- flatness ratio R = D_M' / D_H ---------------------------------------
def curvature_product(ratio: Fraction) -> Fraction:
    """Omega_k * x^2 implied by R, x = H0*D_M/c.

    With D_M = f_K(chi), dD_M/dchi = sqrt(1 + Omega_k x^2), and
    dchi/dz = D_H, so R = D_M'/D_H = sqrt(1 + Omega_k x^2) exactly.
    Flatness is R = 1; the ratio constrains only the product Omega_k x^2.
    """
    return ratio * ratio - 1


def omega_k(ratio: Fraction, x: Fraction) -> Fraction:
    """Omega_k implied by R at dimensionless distance x (degenerate in x)."""
    return curvature_product(ratio) / (x * x)


def pull(value: Fraction, sigma: Fraction, reference: Fraction = F(1)) -> Fraction:
    """(value - reference) / sigma, exact."""
    return (value - reference) / sigma


def ratio_from_curvature(omega_k_value: float, x: float) -> float:
    return sqrt(1.0 + omega_k_value * x * x)


# --- slope inside a bin vs secant between bins ---------------------------
def secant_bias_cubic(c: Fraction, width: Fraction) -> Fraction:
    """Secant slope minus centre derivative for D(z) with cubic coeff c.

    D = a z + b z^2 + c z^3: the secant over [z-h/2, z+h/2] exceeds
    D'(z) by exactly c h^2 / 4.  A pure quadratic has zero bias: the
    secant *is* the centre derivative.  In-bin slopes avoid the h^2 term
    only insofar as they measure the local derivative, not a secant.
    """
    return c * width * width / 4


def slope_at_offset(slope: Fraction, second: Fraction, offset: Fraction) -> Fraction:
    """D'(z+delta) to first order: evaluating a slope at z_star instead of
    z_eff biases it by D'' * delta exactly (linear model)."""
    return slope + second * offset


def taylor_extrapolation_error(second: Fraction, delta: Fraction) -> Fraction:
    """Error of D(z+delta) ~ D(z) + D'(z) delta when D'' is constant:
    exactly (1/2) D'' delta^2.  A slope is local information; using it
    far from its bin reintroduces the parametric assumption it avoided."""
    return second * delta * delta / 2


# --- first-moment estimator with selection weights -----------------------
def weighted_mean_shift(gamma: Fraction, variance: Fraction) -> Fraction:
    """Shift of the weighted mean redshift when pair weights tilt linearly.

    Pairs spread over a bin with variance Var(z); weights w = 1 + gamma
    (z - z0) move the effective centre by gamma * Var(z) exactly (to the
    order the tilt is linear).  A peak that drifts with slope s' is then
    read at the shifted centre: apparent position bias = s' * shift.
    """
    return gamma * variance


def moment_position_bias(slope: Fraction, gamma: Fraction, variance: Fraction) -> Fraction:
    return slope * weighted_mean_shift(gamma, variance)


def uniform_bin_variance(width: Fraction) -> Fraction:
    """Var(z) for pairs uniform over a bin of the given width: h^2/12."""
    return width * width / 12


# --- derived distances ----------------------------------------------------
def dv_log_derivative(z: Fraction, dm: Fraction, dm_slope: Fraction,
                      dh: Fraction, dh_slope: Fraction) -> Fraction:
    """D_V'/D_V for D_V = (z D_M^2 D_H)^(1/3), exact:
    1/(3z) + 2 D_M'/(3 D_M) + D_H'/(3 D_H).  The 1/(3z) term is pure
    geometry -- D_V grows with z even if both distances froze."""
    return F(1) / (3 * z) + 2 * dm_slope / (3 * dm) + dh_slope / (3 * dh)


def ap_log_derivative(dm: Fraction, dm_slope: Fraction,
                      dh: Fraction, dh_slope: Fraction) -> Fraction:
    """F_AP'/F_AP for F_AP = D_M/D_H: D_M'/D_M - D_H'/D_H, exact."""
    return dm_slope / dm - dh_slope / dh


# --- information gain -----------------------------------------------------
def area_factor(inverse_area_gain: Fraction) -> Fraction:
    """Contour area multiplier when inverse area grows by the given factor:
    +50% inverse area -> area x 2/3."""
    return 1 / (1 + inverse_area_gain)


def determinant_factor(inverse_area_gain: Fraction, dims: int = 2) -> Fraction:
    """Fisher determinant multiplier: area ~ det^-1/2 in 2-D, so inverse
    area x3/2 means det x9/4.  In d dims, det x (1+gain)^2 still, since
    the quoted area is a 2-D contour."""
    return (1 + inverse_area_gain) ** 2


def isotropic_sigma_factor(inverse_area_gain: Fraction) -> float:
    """Per-axis sigma multiplier if the gain is shared isotropically."""
    return sqrt(float(area_factor(inverse_area_gain)))


# --- correlated slope pairs ----------------------------------------------
def sum_variance_factor(rho: Fraction) -> Fraction:
    """Var(a+b) / sigma^2 for equal sigmas and correlation rho: 2(1+rho)."""
    return 2 * (1 + rho)


def diff_variance_factor(rho: Fraction) -> Fraction:
    """Var(a-b) / sigma^2: 2(1-rho).  Anticorrelated slopes pin the sum
    (the volume-like combination) and loosen the difference."""
    return 2 * (1 - rho)


def det_factor_rho(rho: Fraction) -> Fraction:
    """Covariance determinant factor 1 - rho^2 (vs independent)."""
    return 1 - rho * rho


# --- many slopes: chi2 and pulls -----------------------------------------
def reduced_chi2(chi2: Fraction, dof: int) -> Fraction:
    return chi2 / dof


def expected_beyond(n: int, tail: float) -> float:
    """Expected count of |pull| beyond a threshold among n slopes."""
    return n * tail


def prob_at_least_k_beyond(n: int, k: int, tail: float) -> float:
    """Binomial P(at least k of n beyond threshold), independent pulls."""
    return sum(comb(n, i) * tail ** i * (1 - tail) ** (n - i)
               for i in range(k, n + 1))


# --- slope precision -------------------------------------------------------
def slope_snr(frac_error: Fraction) -> Fraction:
    """Signal-to-noise of a slope measured to a fractional error: 1/frac."""
    return 1 / frac_error


def combine_frac_errors(frac_errors) -> float:
    """Inverse-variance combined fractional error (float, sqrt at end)."""
    return 1.0 / sqrt(sum(1.0 / float(e) ** 2 for e in frac_errors))


def census_curvature(xs, ratios):
    """Grid of implied Omega_k over (x, R); count cells with |Omega_k|<=1/10."""
    cells = [(x, r, omega_k(r, x)) for x in xs for r in ratios]
    near_flat = sum(1 for _, _, ok in cells if abs(ok) <= F(1, 10))
    return cells, near_flat
