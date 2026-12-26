# Verification notes

## Analytical scope and boundary checks

The radius and spacing are fixed as the array grows. Neither far-field pair law is substituted for the no-slip equations in the definition of the exact optimum. The exact-sphere results use the no-slip subspace of the fluid energy space. The projection identity requires every interior velocity to be a constant axial vector. Testing just an axial mean on each sphere would give the unprojected RPY matrix.

The prediction proof uses the special diagonal value one. It checks the ratio across both sites adjacent to that diagonal as well as at the first lattice point. The zero-sum subspaces become dense by spreading compensating force over many sites. In the decoupling argument a weight at index i beyond the array must be truncated even when the force at that site vanishes. The norm bound in Section 8 controls this tail. This clarification was added on internal review, as was the factor 1−3d in the elementary lower test for the RPY operator. The revised elementary estimate remains strictly separated from zero.

The end localization statement is constructive. It concerns linearized forces of near-optimal strokes. It does not assert localization of the complete displacements or uniqueness of an optimizer. For fixed length the whole mobility matrix is inverted. The proof takes the amplitude limit before increasing the number of spheres.

## Computational cross-checks

The certified brackets use a basis of consecutive particle-force differences and a real symmetric elimination test. In the independent calculation the variables are instead changes of arm lengths. For the matrix of cumulative displacements B the translation connection is −(1ᵀ M⁻¹ B)/(1ᵀ M⁻¹1). At each arm coordinate, a complex step differentiates this connection, with the spatial ordering frozen to the reference order. The complex extension uses ordinary transpose and signed differences of positions. The independent generalized eigenvalues lie inside all twelve certified brackets.

The sampled cycles at six and twelve spheres solve for the instantaneous translation and all forces on each of 128 time slices. At amplitude scales 0.05, 0.025 and 0.0125 the ratio errors decrease by more than 3.9 per halving, consistently with symmetry under a half-period shift. The predictor equation also reproduces the direct 1001-sphere towing profiles to within 10⁻¹¹. These are floating-point diagnostics. A separate internal check used a different zero-sum basis and pair-by-pair summation with Cholesky whitening to recover all twelve brackets.

For the sphere solution the symbolic calculation uses axial and cylindrical components of the field. It checks the Stokes equation, zero divergence, boundary value, constant traction, axial Laplacian and second derivative. The numerical programs give no asymptotic remainder estimates for the no-slip propulsion problem.
