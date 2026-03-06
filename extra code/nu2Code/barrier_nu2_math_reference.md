## Mathematical Reference: Barrier Model Extension to ν = 2

### The SPDE–Matérn connection

The Matérn SPDE in d = 2 dimensions is

    (κ² − Δ)^(α/2) · τ u(s) = W(s)

where α = ν + d/2. The smoothness parameter ν controls field differentiability:
ν = 1 gives mean-square continuous fields (default in INLA), ν = 2 gives once
mean-square differentiable fields (smoother).

| ν | α | Operator applied | Precision structure |
|---|---|------------------|---------------------|
| 1 | 2 | L¹ (one application via C⁻¹) | Q = τ² L C⁻¹ L |
| 2 | 3 | L applied 3 times | Q = τ² L C⁻¹ L C⁻¹ L |

where L = κ² C + G is the FEM-discretised operator, C is the lumped mass
matrix, and G is the stiffness matrix.


### Barrier extension

For the barrier model (Bakka et al. 2019), κ varies piecewise by region:

    L = κ_d² C_d + κ_b² C_b + G

where C_d and C_b are mass matrix contributions from domain and barrier
triangles respectively. The stiffness matrix G is not split because the
Laplacian (∇·∇) does not depend on κ.


### Parameter–hyperparameter mappings

For ν = 2, d = 2:

    κ = √(8ν) / range = 4 / range

    σ² = Γ(ν) / [Γ(α) · (4π)^(d/2) · κ^(2ν) · τ²]
       = Γ(2) / [Γ(3) · 4π · κ⁴ · τ²]
       = 1 / (8π κ⁴ τ²)

    ⟹  τ² = 1 / (8π κ⁴ σ²)

Compare with ν = 1:

    κ = √8 / range
    τ² = 1 / (4π κ² σ²)


### What changes in the code

1. **FEM matrices**: Same C_d, C_b, G — no change needed.

2. **Precision matrix construction**: One additional operator application:
   - ν = 1:  Q = τ² · L · C⁻¹ · L
   - ν = 2:  Q = τ² · L · C⁻¹ · L · C⁻¹ · L   ← extra (· C⁻¹ · L)

3. **κ from range**: Uses √(8·2) = 4 instead of √8 ≈ 2.83.

4. **τ from (κ, σ)**: Different normalisation constant (8π κ⁴ vs 4π κ²).

5. **Sparsity**: Q is denser — third-order mesh neighbours become non-zero
   (vs second-order for ν = 1).

6. **Model object**: Cannot use `barrierModel.define()` (hardcoded for α = 2).
   Use `inla.rgeneric.define()` instead, implementing the Q(θ) function
   with the α = 3 structure.


### Practical notes

- The `rgeneric` interface runs R code inside INLA's optimiser, so it is
  slower than the `cgeneric` C implementation used by `barrierModel.define()`.
  For production use, a `cgeneric` version would be preferable.

- The denser Q means higher memory use and slower solves. For very fine meshes,
  consider whether ν = 2 is necessary or whether ν = 1 with a finer mesh
  achieves adequate smoothness.

- The PC prior structure (exponential on range and σ) remains the same
  functional form; only the κ–τ–range–σ mappings change inside the Q builder.

- The `range_fraction` for the barrier (ratio of barrier range to domain range)
  may need to be smaller for ν = 2, since the smoother field means correlations
  decay more slowly and the barrier needs to kill them more aggressively.
