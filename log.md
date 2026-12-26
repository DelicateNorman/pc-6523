# Work log for PC-6523

26 December 2026, UTC. Approximate times.

- 13:05–13:07. Checked the live problem and supplementary multilayer dual. Chose a pair with equal imaginary parts of inverse susceptibility. Orthogonality then allows an absorption certificate in the sum current. At half-wave thickness the incident field is an eigenfunction of the radiative part, making the global certificate explicit.
- 13:07–13:09. Evaluated the local imaginary residual and the variation of the dual multiplier along its dyadic averages. Derived the strict gap and matched its leading coefficient with feasible trial currents, keeping both orders of the local projector and the adjoint propagator.
- 13:09–13:12. Solved for the continuum multiplier and current jointly in a small ball. A complex total-current amplitude creates a real incident term. Accounting for that term uses cancellation of the imaginary part of the leading stationary equation. A weighted material split then realizes the needed real coefficient on every finite partition.
- 13:12–13:13. Checked the scalar constants by rational arithmetic and compared the finite dual and amplitude formulas by direct matrix solves. Evaluated the continuum contraction on multiple grids in both conventions. Checked the material split and stationary residuals and separately integrated the variance constants.

- 13:25–13:29. A second Codex agent proposed projecting only the real multiplier update at each finite level. Checked the projected fixed point and derived strict successive reductions using the residual variation inside each cell. The independent check sharpened the derivative bound using the complementary integration intervals. A smaller iteration radius allowed the threshold on A to be lowered to 3/4.
- 13:29–13:31. Integrated the projected iteration and quantitative two-sided bounds. Recomputed the constants with rational arithmetic and cross-checked midpoint results with an independent Legendre collocation implementation. Tested altered constants. At γ = 128 the two scaled total reductions agree within 4 × 10⁻⁹.

Finite-level trial currents are feasible for the relaxation. The material assignments in these tests do not claim to realize Maxwell solutions of the corresponding physical layout.
