"""
Kerr equatorial timelike geodesics (Boyer-Lindquist coordinates)
Units: G = c = M = 1.  Spin a in [0, 1).  Proper time tau.

What this script does
  1. Computes the ISCO radius vs spin (prograde and retrograde) and checks the
     known limits: a=0 -> 6M, a=1 prograde -> 1M, a=1 retrograde -> 9M.
  2. Validates the circular-orbit E, L formulas against the radial potential
     (R = 0 and R' = 0 must hold for a circular orbit).
  3. Integrates geodesics: a perturbed circular orbit (precessing rosette)
     and a plunge from the ISCO, and plots them with frame dragging omega(r).

Run:  python kerr_geodesics.py
Needs: numpy, scipy, matplotlib
"""
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt


# ---------------------------------------------------------------- basics ----
def horizon(a):
    """Outer event horizon r+ = 1 + sqrt(1 - a^2)."""
    return 1.0 + np.sqrt(1.0 - a**2)


def isco(a, prograde=True):
    """Kerr ISCO radius (Bardeen, Press & Teukolsky 1972)."""
    z1 = 1 + (1 - a**2) ** (1 / 3) * ((1 + a) ** (1 / 3) + (1 - a) ** (1 / 3))
    z2 = np.sqrt(3 * a**2 + z1**2)
    sign = 1.0 if prograde else -1.0
    return 3 + z2 - sign * np.sqrt((3 - z1) * (3 + z1 + 2 * z2))


def circular_EL(r, a, prograde=True):
    """Specific energy E and angular momentum L of a circular equatorial orbit."""
    s = 1.0 if prograde else -1.0
    denom = r**0.75 * np.sqrt(r**1.5 - 3 * np.sqrt(r) + 2 * s * a)
    E = (r**1.5 - 2 * np.sqrt(r) + s * a) / denom
    L = s * (r**2 - 2 * s * a * np.sqrt(r) + a**2) / denom
    return E, L


def R_pot(r, E, L, a):
    """Radial function: (dr/dtau)^2 = R / r^4 on the equator."""
    delta = r**2 - 2 * r + a**2
    return (E * (r**2 + a**2) - a * L) ** 2 - delta * (r**2 + (L - a * E) ** 2)


def dR_dr(r, E, L, a):
    delta = r**2 - 2 * r + a**2
    P = E * (r**2 + a**2) - a * L
    return 4 * r * E * P - (2 * r - 2) * (r**2 + (L - a * E) ** 2) - 2 * r * delta


def omega_frame(r, a):
    """Frame-dragging angular velocity on the equator: omega = 2 a r / A."""
    A = (r**2 + a**2) ** 2 - a**2 * (r**2 - 2 * r + a**2)
    return 2 * a * r / A


# ------------------------------------------------------------ integration ---
def geodesic_rhs(tau, y, E, L, a):
    """State y = [t, r, phi, pr] with pr = dr/dtau."""
    t, r, phi, pr = y
    delta = r**2 - 2 * r + a**2
    P = E * (r**2 + a**2) - a * L
    dt = (-a * (a * E - L) + (r**2 + a**2) / delta * P) / r**2
    dphi = (-(a * E - L) + a / delta * P) / r**2
    # r'' from (r')^2 = R/r^4  ->  r'' = R'/(2 r^4) - 2 R / r^5
    R = R_pot(r, E, L, a)
    dpr = dR_dr(r, E, L, a) / (2 * r**4) - 2 * R / r**5
    return [dt, pr, dphi, dpr]


def integrate_orbit(a, E, L, r0, pr0, tau_max, n=6000):
    rh = horizon(a)

    def hit_horizon(tau, y, *args):
        return y[1] - (rh + 0.02)

    hit_horizon.terminal = True
    hit_horizon.direction = -1

    sol = solve_ivp(
        geodesic_rhs, (0, tau_max), [0.0, r0, 0.0, pr0], args=(E, L, a),
        events=hit_horizon, rtol=1e-10, atol=1e-12,
        dense_output=True, method="DOP853",
    )
    # Resample finely up to where the orbit ends (tau_max or horizon crossing)
    tau_end = sol.t_events[0][0] if len(sol.t_events[0]) else tau_max
    tau_grid = np.linspace(0, tau_end, n)
    t, r, phi, pr = sol.sol(tau_grid)
    sol.t = tau_grid
    return t, r, phi, pr, sol.t


# --------------------------------------------------------------- checks -----
def run_checks():
    print("ISCO checks (G=c=M=1)")
    print(f"  a=0.0  prograde : {isco(0.0):.6f}  (expected 6)")
    print(f"  a=0.999 prograde: {isco(0.999):.6f}  (-> 1 as a -> 1)")
    print(f"  a=0.999 retro   : {isco(0.999, False):.6f}  (-> 9 as a -> 1)")

    print("Circular-orbit validation: R and R' should be ~0")
    for a, pro, r in [(0.0, True, 10.0), (0.9, True, 8.0), (0.9, False, 12.0)]:
        E, L = circular_EL(r, a, pro)
        print(f"  a={a}, {'pro' if pro else 'retro'}, r={r}: "
              f"R={R_pot(r, E, L, a):.2e}, R'={dR_dr(r, E, L, a):.2e}")

    a = 0.9
    r_isco = isco(a)
    E, L = circular_EL(r_isco, a)
    print(f"ISCO a={a}: r={r_isco:.4f}, E={E:.4f}  "
          f"(radiative efficiency {100*(1-E):.1f}%)")


# --------------------------------------------------------------- plotting ---
def make_plots(a=0.9):
    fig, ax = plt.subplots(2, 2, figsize=(11, 10))

    # (1) ISCO vs spin
    spins = np.linspace(0, 0.999, 400)
    ax[0, 0].plot(spins, [isco(s, True) for s in spins], label="prograde")
    ax[0, 0].plot(spins, [isco(s, False) for s in spins], label="retrograde")
    ax[0, 0].plot(spins, horizon(spins), "k--", label="horizon $r_+$")
    ax[0, 0].set(xlabel="spin a/M", ylabel="r / M", title="ISCO radius vs spin")
    ax[0, 0].legend()
    ax[0, 0].grid(alpha=0.3)

    # (2) Precessing orbit: circular orbit with a small radial kick
    r_c = 10.0
    E, L = circular_EL(r_c, a)
    _, r, phi, _, tau = integrate_orbit(a, E, L, r_c, pr0=0.04, tau_max=2500)
    ax[0, 1].plot(r * np.cos(phi), r * np.sin(phi), lw=0.6)
    th = np.linspace(0, 2 * np.pi, 200)
    ax[0, 1].fill(horizon(a) * np.cos(th), horizon(a) * np.sin(th), "k")
    ax[0, 1].set(title=f"Perturbed orbit (a={a}): periapsis precession",
                 xlabel="x / M", ylabel="y / M", aspect="equal")

    # (3) Plunge from the ISCO
    r_i = isco(a)
    E, L = circular_EL(r_i, a)
    _, r, phi, _, tau = integrate_orbit(a, E, L, r_i, pr0=-0.01, tau_max=3000)
    ax[1, 0].plot(r * np.cos(phi), r * np.sin(phi), lw=1)
    ax[1, 0].fill(horizon(a) * np.cos(th), horizon(a) * np.sin(th), "k")
    ax[1, 0].plot(r_i * np.cos(th), r_i * np.sin(th), "r:", lw=0.8, label="ISCO")
    ax[1, 0].set(title="Plunge from the ISCO", xlabel="x / M",
                 ylabel="y / M", aspect="equal")
    ax[1, 0].legend()

    # (4) Frame dragging
    rr = np.linspace(horizon(a) + 0.01, 15, 400)
    for s in (0.5, 0.9, 0.99):
        ax[1, 1].plot(rr, omega_frame(rr, s), label=f"a={s}")
    ax[1, 1].set(xlabel="r / M", ylabel=r"$\omega$ (frame dragging)",
                 title="Frame-dragging angular velocity")
    ax[1, 1].legend()
    ax[1, 1].grid(alpha=0.3)

    plt.tight_layout()
    plt.savefig("kerr_geodesics.png", dpi=150)
    print("Saved kerr_geodesics.png")


if __name__ == "__main__":
    run_checks()
    make_plots(a=0.9)
