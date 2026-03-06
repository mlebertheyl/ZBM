## Mathematical Reference: Multi-Barrier Extension (ν = 1 and ν = 2)

### Per-barrier range fractions

When barriers have different physical properties (e.g., land vs ice vs rock),
each barrier region k gets its own range parameter:

    ranges = (range_d, range_b1, range_b2, ...)

where range_bk = fraction_k × range_d. The FEM operator becomes:

    L = κ_d² C_d  +  κ_b1² C_b1  +  κ_b2² C_b2  +  G

where C_d, C_b1, C_b2 are lumped mass matrices built from triangles in the
domain, barrier 1, and barrier 2 respectively. Each κ_bk = √(8ν) / range_bk.

The stiffness matrix G is NOT split — it comes from the gradient operator ∇
which does not depend on κ.


### Precision matrix structure

| ν | α | Q expression                     |
|---|---|----------------------------------|
| 1 | 2 | Q = τ² · L · C⁻¹ · L            |
| 2 | 3 | Q = τ² · L · C⁻¹ · L · C⁻¹ · L |

where C = C_d + C_b1 + C_b2 (full lumped mass, used for the inverse).

The τ normalisation depends only on the domain κ_d:

    ν = 1:  τ² = 1 / (4π κ_d² σ²)
    ν = 2:  τ² = 1 / (8π κ_d⁴ σ²)


### What INLA's built-in functions support

| Function               | Multiple barriers | ν = 2 |
|------------------------|:-----------------:|:-----:|
| mesh2fem.barrier()     | ✓ (list input)    | n/a   |
| inla.barrier.q()       | ✓                 | ✗     |
| barrierModel.define()  | ✓                 | ✗     |

For ν = 2 with multiple barriers, we use `inla.rgeneric.define()` with a
custom Q(θ) function that builds the α = 3 precision matrix.


### Implementation notes

- `triBarrier_1and2` must be a **list** of integer vectors (one per barrier),
  not a single concatenated vector. This is what `mesh2fem.barrier()` expects,
  and what we use to build separate C_bk matrices.

- The sanity check `build_barrier_Q_nu1()` vs `inla.barrier.q()` validates
  that our manual FEM splitting matches INLA's internal implementation.

- For ν = 2, the Q matrix has wider bandwidth (third-order neighbours).
  With fine meshes, memory usage increases noticeably.

- The `range.fraction` in `barrierModel.define()` accepts a vector
  (one fraction per barrier). In our rgeneric, these are passed as separate
  `range_fraction_1`, `range_fraction_2` environment variables.

- `rgeneric` is single-threaded; use `num.threads = "1:1"` to avoid INLA
  spawning parallel threads that compete with the R callback.
