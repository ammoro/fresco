# Extending the Log-Derivative Method to Transfer Reactions in FRESCO 3.5

## 1. The Current Situation

The coupled equations FRESCO solves have the general form:

$$\left[\frac{d^2}{dr^2} - \frac{L_c(L_c+1)}{r^2} + k_c^2 - U_c(r)\right]\psi_c(r) = \sum_{c'} V_{cc'}(r)\,\psi_{c'}(r) + S_c(r)$$

where:
- **local CC couplings** $V_{cc'}(r)$ are handled simultaneously within each integrator call
- **non-local source terms** $S_c(r) = \int K_{cc'}(r,r')\,\psi_{c'}(r')\,dr'$ arise from finite-range transfers

The current routing in `frxx1.f` reflects these regimes:

| Condition | Routine called | Weakness |
|-----------|----------------|----------|
| `ccsolver=1`, `ITER=0`, `.not.WOUT` | `ERWIN_LOGDER` | Homogeneous CC only |
| `ccsolver=2`, `ITER>=1`, `WOUT=F`, no R-matrix terms | Log-derivative homogeneous and driven passes | Experimental; numerical validation remains incomplete |
| `FALLOC` = `WOUT .or. ITER>0 .or. IEX<NCH` | `ERWIN` (Numerov + source) | Unstable in classically forbidden regions |
| else | `ERWINCC` (Numerov, pure CC) | — |

> [!IMPORTANT]
> The instability in iterative Numerov is **not** an iteration-scheme problem — it is a **radial propagation** problem: Numerov loses linear independence of solution vectors exponentially fast inside Coulomb/centrifugal barriers, so sub-barrier and CDCC calculations with transfers fail even at the first iteration's inner solution.

### Current implementation status

`ccsolver=2` now allows `ITER>=1` with `WOUT=F` and no R-matrix basis/search terms. The initial pass uses homogeneous log-derivative propagation; subsequent passes propagate the inhomogeneous source. When another source pass is needed, the solver reconstructs the total radial `PSI`, including the driven contribution, by back-substitution through stored step factors and affine source offsets.

The implementation has completed bounds-checked runs of the supplied CRC case restricted to `J <= 1` for `ITER=1`, `ITER=2`, and `ITER=3` (the calculation exercised `J=0`). It has not yet been numerically cross-checked against legacy `ERWIN`; the legacy solver loses accuracy on this sub-barrier case, and the full `J <= 100` case has not completed. Treat `ccsolver=2` as experimental: `WOUT=T` and R-matrix terms remain unsupported.

---

## 2. Remaining Limitations

The current transfer route still excludes:

1. **External wavefunction output** (`WOUT=.true.`), including FRESCO's normal persistence and selection of final-iteration wavefunctions.
2. **R-matrix basis/search terms**, which use a separate solver path and are rejected by the current guard.
3. **Numerical qualification** against an independent stable reference, plus the full-J regression run.

---

## 3. Driven Propagation and Wavefunction Reconstruction

The homogeneous log-derivative matrix `Z` is propagated as before. In driven mode, `ERWIN_LOGDER_CORE` also advances an affine source offset:

$$\mathbf{a}_{n+1} = (\mathbf{I}+\mathbf{Z}_n)^{-1}\mathbf{a}_n
    + \frac{w_n}{3}\mathbf{d}_n,$$

where $\mathbf{d}_n$ is the source vector after the radial-step scaling and Simpson correction. Matching includes the accumulated offset in the boundary condition.

When `WREQ` is true, each inward-propagation record stores the LU factors for $\mathbf{I}+\mathbf{Z}_n$ and the corresponding affine offset. The backward pass then applies

$$\boldsymbol{\psi}_n = (\mathbf{I}+\mathbf{Z}_n)^{-1}
    \left(\boldsymbol{\psi}_{n+1}-\mathbf{a}_n\right),$$

so the returned `PSI` includes the driven contribution, not just the homogeneous solution. The initial pass uses `ERWIN_LOGDER_WF`; later passes use `ERWIN_LOGDER_DRIVEN`. `WREQ` remains controlled by the existing outer iteration loop, so reconstruction is done when another `SOURCE` pass needs the wavefunction.

### Key References
- **B. R. Johnson**, J. Comput. Phys. **13**, 445 (1973) — log-derivative for homogeneous CC
- **D. E. Manolopoulos**, J. Chem. Phys. **85**, 6425 (1986) — improved propagator (already in `ERWIN_LOGDER`)
- **C. Leforestier et al.**, J. Comput. Phys. **94**, 59 (1991) — inhomogeneous extensions for reactive scattering
- **B. R. Johnson**, J. Chem. Phys. **79**, 1906 (1983) — the "variable-phase" extension that covers non-local potentials

---

## 4. Iteration Routing and Current Scope

FRESCO's existing loop performs an initial homogeneous solve followed by `ITER` source passes (`NSOL=ITER+1`). `ccsolver=2` uses that loop unchanged: `SOURCE` forms the next `SRC` from the reconstructed `PSI`, then the driven log-derivative solve consumes it.

The current guard allows `ITER>=1` only when `WOUT=F` and there are no R-matrix basis/search terms. External wavefunction output and R-matrix integration are separate follow-up work; neither is implied by support for multiple source passes.

---

## 5. Stability Gain vs Complexity

| Scenario | Iterative Numerov | Iterative Log-Deriv |
|----------|-------------------|---------------------|
| DWBA (1 source pass) | Unstable if sub-barrier | Expected to improve; experimental |
| CCBA (`ITER` = 2–5) | Often diverges | Expected to improve; needs numerical validation |
| CDCC + transfer | Fails (14+ digit loss) | Not yet qualified |
| Implementation effort | — | Medium (~300 lines) |
| Performance vs Numerov | — | Same order (LU reused) |

> [!TIP]
> Bounds-checked CRC runs restricted to `J <= 1` completed for `ITER=2` and `ITER=3`, exercising one and two intermediate driven-wavefunction reconstructions. The equivalent legacy Numerov run failed its accuracy check on this sub-barrier case, so an independent numerical cross-check is still needed.

> [!NOTE]
> For the R-matrix alternative: it is slow because the basis must be large enough to span the entire inner region. The log-derivative method has **linear cost in the number of radial steps**, the same as Numerov, with no basis-size overhead. It is therefore the natural upgrade for sub-barrier and CDCC+transfer problems.

---

## 6. What Doesn't Change

- The `SOURCE` subroutine (`frxx3.f:1354`) — it computes `INHOMG` from `PSI` and transfer form factors; it is integrator-agnostic.
- Numerov's internal `RENO` stabilization is not used by the log-derivative core; outer source-renormalization logic remains unchanged.
- The Padé/Wynn acceleration of the S-matrix sequence across iterations — unchanged.
- The asymptotic matching routines (`COULFG`, `CRCWFN`) — unchanged.

---

## 7. Current `ccsolver` Values

| `ccsolver` | Method |
|------------|--------|
| 0 | FRESCO default (Numerov `ERWIN`/`ERWINCC`) |
| 1 | Log-derivative, CC only — **implemented** |
| 2 | Experimental log-derivative transfer solver; `ITER>=1`, `WOUT=F`, no R-matrix terms |

Using `ccsolver=2` rather than extending `ccsolver=1` keeps the simpler homogeneous solver intact and makes the user intent explicit.
