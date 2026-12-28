"""Print the 10 benchmark tables. Run: python3 benchmarks/run_benchmarks.py"""
import sys
from fractions import Fraction as F
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from baoderiv_lab import core as c  # noqa: E402


def main():
    print("== 1. Headline ratio R = D_M'/D_H = 1.17 +- 0.13 ==")
    r, s = F(117, 100), F(13, 100)
    print(f"pull from flat (R=1): {c.pull(r, s)} = {float(c.pull(r, s)):.3f} sigma")
    print(f"Omega_k x^2 = R^2-1 = {c.curvature_product(r)} "
          f"= {float(c.curvature_product(r)):.4f}, sigma~2R*s = {float(2*r*s):.4f}")

    print("\n== 2. Same R, different x: curvature degeneracy ==")
    for x in [F(1, 4), F(1, 2), F(3, 4), F(1), F(3, 2)]:
        ok = c.omega_k(r, x)
        print(f"x={float(x):.2f}  Omega_k={ok} = {float(ok):.3f}")
    cells, near = c.census_curvature(
        [F(i, 4) for i in range(1, 9)],
        [F(104, 100), F(117, 100), F(130, 100)])
    print(f"census 8x3: |Omega_k|<=0.1 in {near}/{len(cells)} cells")

    print("\n== 3. Secant vs in-bin slope (cubic bias c h^2/4) ==")
    for h in [F(1, 10), F(1, 5), F(2, 5), F(4, 5)]:
        b = c.secant_bias_cubic(F(1), h)
        print(f"h={float(h):.1f}  bias={b} = {float(b):.4f} (c=1); quadratic bias=0")

    print("\n== 4. Slope evaluated at z_star vs z_eff (offset bias D''*delta) ==")
    for d in [F(1, 100), F(1, 20), F(1, 10)]:
        print(f"delta={float(d):.2f}  bias={c.slope_at_offset(F(0), F(-2), d)} "
              f"(D''=-2)")

    print("\n== 5. First moment with tilted pair weights ==")
    for h in [F(1, 5), F(2, 5)]:
        var = c.uniform_bin_variance(h)
        for gamma in [F(1), F(2)]:
            shift = c.weighted_mean_shift(gamma, var)
            print(f"h={float(h):.1f} gamma={gamma} Var={var} shift={shift} "
                  f"= {float(shift):.5f}")

    print("\n== 6. D_V and F_AP log-derivatives (toy numbers) ==")
    z, dm, dms, dh, dhs = F(1, 2), F(13), F(20), F(22), F(-8)
    dv = c.dv_log_derivative(z, dm, dms, dh, dhs)
    ap = c.ap_log_derivative(dm, dms, dh, dhs)
    print(f"D_V'/D_V = {dv} = {float(dv):.4f} (geometry term 1/(3z)={float(F(1)/(3*z)):.4f})")
    print(f"F_AP'/F_AP = {ap} = {float(ap):.4f}")

    print("\n== 7. Inverse contour area +50% ==")
    g = F(1, 2)
    print(f"area x {c.area_factor(g)}, Fisher det x {c.determinant_factor(g)}, "
          f"isotropic sigma x {c.isotropic_sigma_factor(g):.4f}, "
          f"one-axis-only sigma x {c.area_factor(g)}")

    print("\n== 8. Slope anticorrelation rho in [-0.50, -0.43] ==")
    for rho in [F(-1, 2), F(-43, 100), F(0)]:
        print(f"rho={float(rho):.2f} Var(sum)/s^2={c.sum_variance_factor(rho)} "
              f"Var(diff)/s^2={c.diff_variance_factor(rho)} "
              f"det factor={c.det_factor_rho(rho)}")

    print("\n== 9. Ten slopes: chi2=14.1, pulls 2.1 and 2.2 ==")
    print(f"reduced chi2 = {c.reduced_chi2(F(141, 10), 10)}")
    tail2 = 0.0455  # P(|N(0,1)| > 2)
    print(f"expected #|pull|>2 among 10: {c.expected_beyond(10, tail2):.3f}; "
          f"P(>=2) = {c.prob_at_least_k_beyond(10, 2, tail2):.3f}")

    print("\n== 10. Slope fractional errors 8%-27%, ELG 53% ==")
    for e in [F(8, 100), F(27, 100), F(53, 100)]:
        print(f"frac err {float(e):.0%}  SNR = {c.slope_snr(e)} "
              f"= {float(c.slope_snr(e)):.2f}")
    five = [F(8, 100), F(12, 100), F(18, 100), F(22, 100), F(27, 100)]
    print(f"5 slopes 8..27% combined frac err = {c.combine_frac_errors(five):.4f}; "
          f"adding 53% ELG: {c.combine_frac_errors(five + [F(53, 100)]):.4f}")


if __name__ == "__main__":
    main()
