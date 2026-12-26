# Verification notes

## Which claims need mathematical review?

The main dependencies are the uniform upper bound over arbitrary intervals and the realization of each fixed weight in Sections 2–9 of [the note](proof.pdf). The appendix concerns a smaller term and can be checked separately. No software here verifies an infinite-dimensional upper bound. We found no proof of the proposed ceiling or counterexample.

* **Signs and multiplicities.** The time variable is reflected. The integral of the rightward current in that coordinate contributes its negative to the increase on the left. Windows are reflected and reordered as a set. The trace of the reduced density is two for the pair. A Slater determinant saturates the variational principle by approximation even when variational levels belong to continuous spectrum. No spin degeneracy is allowed.
* **Cuts and tails.** There are 2M cuts but only 2M−1 finite runs. The two half-lines enter the remainder estimate. The squared mass of the run weight is (2M−1)/(2M). Cutting the Dirichlet form reduces the resolvent, increasing the fractional energy bound. The projected energy has one half of the leading full sign energy by the odd kernel estimate. Using the full energy for the projected output would change the coefficient.
* **Two levels.** The same weight bounds both levels for every schedule. If the highest singular level is separated and simple, delete that channel on the right and on the left. The square of the remainder is the corresponding two-sided compression of the original square. Ties need no deletion. In the lower construction the two energy vectors and their two rapidly varying outputs are asymptotically orthogonal by polarization and weak convergence. The error after orthogonalization is small on the scale of the leading term.
* **Limits.** Block counts can be rounded for each fixed finite family of positive blocks, with the last count adjusted to give M. Zero blocks require no windows. Step approximation follows the limit at fixed weights. In the upper direction a different schedule is allowed at every M. The angular perturbation has quadratic gain 1/(3√2)−1/5, strictly positive since 25 > 18. Uniform angular spacing refers to the coordinate 2 arctan t.
* **Scalar refinement.** The compactness argument first removes translations, dilations and constant phase. Only total absolute errors of the run masses tend to zero. No uniform relative accuracy for individual runs is required. The shift argument acts on a compact interval before density is used. At the matching grid the corner singularities of the periodic comparison are integrable in two variables.

## Current checks

The independent formulas in Section 11 and [controls.py](controls.py) give 0.3640566637738767… for the rightward current integrated from −1 to 1 in the half-Gaussian. The polar calculation and the direct field calculation agree within 10⁻⁴² at 192 bits.

For [pair.py](pair.py) use the normalized half-Gaussian h(p) = (8/π)^(1/4) exp(−p²) and the orbital (4p²−1)h(p)/√2. Under |h|² the second and fourth moments are 1/4 and 3/16, giving orthonormality. In Section 7 the two circle functions are 1 and z/√2. The derivative factors relative to the ground derivative are 1 and (1+2z)/√2 by direct Gaussian integration. Thus the total current uses the ground complex product multiplied by 2+1/(2z) before taking the real part.

Independently put p = R cos φ, q = R sin φ in the double momentum integral with current factor (p+q)/(2π). Summing orbitals multiplies the Gaussian integrand by

$$
3/2-2R^2+8R^4\cos^2\phi\sin^2\phi.
$$

Time integration from zero to t gives sin(cR²)/(R² cos 2φ) with c = t cos 2φ. At a zero denominator take the continuous limit. After the radial Jacobian and current factor cancel R² in that denominator, integrate the three powers against the Gaussian. With u = (1−ic)^(−1/2), the radial integrals before taking imaginary parts are √π/2 times u, u³/2 and 3u⁵/4. The code factors out Im(u)/c using its nonsingular expression. At 184 bits the two calculations agree within 10⁻⁴⁰ separately on [−7,−3], [−1,1] and [2,5]. Their sum is 1.14750762756804496… . These positive currents check normalization. The orbitals were not chosen to maximize backflow.

## Finite comparisons

[The exact checker](witness.py) uses coefficient convolution, rational Gram matrices and a strict comparison with 1709/1000. Section 10 proves density for the three polynomials by shifting a trigonometric approximation to the square root of a weight. Clearing denominators preserves the score.

[The independent implementation](cross.py) integrates by roots of unity, builds Hilbert weights by recurrence, orthogonalizes, then takes the two eigenvalues. The largest possible Fourier difference in the sample products is 320. The 353 samples at 246 bits therefore give an independent enclosure without quadrature truncation. Additional 401-point runs at 260 bits compare the exact thresholds at spacing 10⁻¹⁸ on four inputs. They include complex nonorthogonal modes and the small example. Swapping the pair, shifting the weight polynomial by a monomial and complex rescaling preserve the sample bracket. We test an exact tie in the comparator and eight invalid inputs including dependent vectors, zero weight, floating-point coefficients and a Boolean.

[The unconstrained complex starts](probe.py) use 32 seeds each at dimensions 20, 36 and 64, with 125 updates. The highest observed value was about 1.70886464499. The [even and odd search](design.py) with 80 coefficients and 500 updates gave the archived data after rounding. The finite searches give no global optimality guarantee. The graphic shows quantiles of the trial density rotated by π/2, with 18 illustrative windows.

## Source check

The five originals in Section G were compared for geometry, observable, particle number and the number of intervals. Fewster and Kirk-Karakaya study repeated windows with one particle. The two-particle ring current, a probability involving at least one particle, and Gladden's one-window additive fermion problem each differ from the shared many-window problem. The related one-window and experimental questions located in Physics Commons also have other targets. This search cannot exclude unpublished or missed prior work.
