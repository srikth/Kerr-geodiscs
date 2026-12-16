# Kerr Geodesics: ISCO, Orbits and Frame Dragging

A small Python project that computes timelike geodesics in the equatorial plane of a Kerr (spinning) black hole, in Boyer-Lindquist coordinates. It calculates the innermost stable circular orbit (ISCO) as a function of spin, integrates orbits numerically, and visualises frame dragging.

Units are G = c = M = 1, so lengths are in units of M. The spin parameter is a/M, with 0 ≤ a < 1.

![Kerr geodesics](kerr_geodesics.png)

## What it does

1. **ISCO radius vs spin** for prograde and retrograde orbits, using the closed-form expression of Bardeen, Press & Teukolsky (1972).
2. **Circular-orbit energy and angular momentum** (specific E and L) at any radius above the ISCO.
3. **Numerical geodesic integration** with an adaptive Dormand-Prince 8th-order solver (`DOP853`), which stops when the orbit reaches the horizon.
4. **Two demonstrations:**
   - a circular orbit given a small radial kick, producing a precessing rosette orbit;
   - a plunge starting at the ISCO.
5. **Frame-dragging angular velocity** ω(r) for several spins.

## Physics

For equatorial motion (θ = π/2) the radial equation is

```
(dr/dτ)² = R(r) / r⁴
R(r) = [E(r² + a²) − aL]² − Δ [r² + (L − aE)²],   Δ = r² − 2r + a²
```

and the angular and time equations are

```
dφ/dτ = [ −(aE − L) + (a/Δ)·P ] / r²
dt/dτ = [ −a(aE − L) + ((r² + a²)/Δ)·P ] / r²,    P = E(r² + a²) − aL
```

The code integrates r as a second-order equation, r'' = R'/(2r⁴) − 2R/r⁵, which avoids sign problems at turning points.

The frame-dragging angular velocity on the equator is ω = 2ar / A, with A = (r² + a²)² − a²Δ.

The horizon is at r₊ = 1 + √(1 − a²).

## Validation

`run_checks()` verifies the code against known results:

| Check | Result | Expected |
|---|---|---|
| ISCO, a = 0 | 6.000000 | 6 (Schwarzschild) |
| ISCO, a = 0.999, prograde | 1.1818 | → 1 as a → 1 |
| ISCO, a = 0.999, retrograde | 8.9972 | → 9 as a → 1 |
| R and R′ for circular orbits | ~10⁻¹² | 0 |
| Radiative efficiency, a = 0.9 | 15.6% | standard value for a = 0.9 |

Circular orbits are tested at a = 0 and a = 0.9, prograde and retrograde, by confirming that both the radial potential R and its derivative vanish at the orbit radius.

## Installation and usage

```bash
git clone https://github.com/<your-username>/kerr-geodesics.git
cd kerr-geodesics
pip install numpy scipy matplotlib
python kerr_geodesics.py
```

This prints the validation checks and saves `kerr_geodesics.png`.

To use the functions in your own code:

```python
from kerr_geodesics import isco, circular_EL, integrate_orbit

a = 0.9
r_isco = isco(a, prograde=True)
E, L = circular_EL(r_isco, a)
t, r, phi, pr, tau = integrate_orbit(a, E, L, r0=r_isco, pr0=-0.01, tau_max=3000)
```

## Project structure

```
kerr_geodesics.py    # all functions, validation checks and plots
kerr_geodesics.png   # example output
README.md
```

## Limitations

- Motion is restricted to the **equatorial plane**. Off-plane orbits would need the Carter constant.
- Only **timelike** geodesics (massive particles) are implemented, and the particle's own gravity is ignored.
- Integration is in Boyer-Lindquist coordinates, which are singular at the horizon, so orbits are stopped just outside it.
- The orbits are not checked against an independent code. The validation above tests the internal consistency of the formulas and well-known limits.

## Planned extensions

- Null geodesics and ray-traced **black-hole shadow** images
- The Penrose process and energy extraction
- Non-equatorial orbits with the Carter constant
- Comparison of precession rates with the Schwarzschild and post-Newtonian limits

## References

- J. M. Bardeen, W. H. Press, S. A. Teukolsky, *Rotating Black Holes: Locally Nonrotating Frames, Energy Extraction, and Scalar Synchrotron Radiation*, ApJ 178, 347 (1972).
- B. Carter, *Global Structure of the Kerr Family of Gravitational Fields*, Phys. Rev. 174, 1559 (1968).
- S. Chandrasekhar, *The Mathematical Theory of Black Holes* (Oxford University Press, 1983).

## License

MIT
