# Kerr Geodesics and Orbital Dynamics

## Overview
A computational astrophysics project exploring the motion of massive particles around rotating Kerr black holes.

The project numerically investigates relativistic orbital dynamics in Boyer–Lindquist coordinates, examining the influence of black hole spin on stable circular orbits, orbital precession, and plunging trajectories.

## Objectives
- Calculate the Innermost Stable Circular Orbit (ISCO).
- Compare prograde and retrograde orbital configurations.
- Compute specific energy and angular momentum of circular orbits.
- Numerically integrate equatorial timelike geodesics.
- Investigate periapsis precession.
- Simulate plunging trajectories from near the ISCO.
- Estimate accretion radiative efficiency.

## Mathematical Framework

The outer event horizon:

r₊ = 1 + √(1 - a²)

The Kerr ISCO is calculated using the analytical expression developed by Bardeen, Press and Teukolsky (1972).

The radial geodesic potential is:

R(r) = [E(r²+a²)-aL]²
       - Δ[r²+(L-aE)²]

where:
- E = Specific energy.
- L = Specific angular momentum.
- a = Black hole spin parameter.
- Δ = r² - 2r + a².

The radial motion satisfies:

(dr/dτ)² = R(r)/r⁴

The numerical integration uses the SciPy ODE solver.

## Tools and Technologies
- Python
- NumPy
- SciPy
- Matplotlib
- `solve_ivp`
- Numerical Integration
- General Relativity
- Relativistic Orbital Mechanics

## Results
The simulations investigate:
- ISCO variation with black hole spin.
- Prograde and retrograde orbital differences.
- Periapsis precession.
- Plunging trajectories.
- Frame-dragging angular velocity.
- Spin-dependent accretion efficiency.

## Execution

```bash
pip install numpy scipy matplotlib
python kerr_geodesics.py
```

## Future Work
- Inclined Kerr geodesics.
- Null geodesic integration.
- Relativistic accretion disk modelling.
- Orbital stability analysis.
- Comparison with analytical geodesic solutions.
