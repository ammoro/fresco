# Extending the Log-Derivative Method to Transfer Reactions in FRESCO 3.5

## 1. The Current Situation

The coupled equations FRESCO solves have the general form:

$$\left[\frac{d^2}{dr^2} - \frac{L_c(L_c+1)}{r^2} + k_c^2 - U_c(r)\right]\psi_c(r) = \sum_{c'} V_{cc'}(r)\,\psi_{c'}(r) + S_c(r)$$

where:
- **local CC couplings** $V_{cc'}(r)$ are handled simultaneously within each integrator call
- **non-local source terms** $S_c(r) = \int K_{cc'}(r,r')\,\psi_{c'}(r')\,dr'$ arise from finite-range transfers

The current routing in `frxx1.f` reflects three distinct regimes:

| Condition | Routine called | Weakness |
|-----------|----------------|----------|
| `ccsolver=1`, `ITER=0`, `.not.WOUT` | `ERWIN_LOGDER` | **No transfer support yet** |
| `FALLOC` = `WOUT .or. ITER>0 .or. IEX<NCH` | `ERWIN` (Numerov + source) | Unstable in classically forbidden regions |
| else | `ERWINCC` (Numerov, pure CC) | — |

> [!IMPORTANT]
> The instability in iterative Numerov is **not** an iteration-scheme problem — it is a **radial propagation** problem: Numerov loses linear independence of solution vectors exponentially fast inside Coulomb/centrifugal barriers, so sub-barrier and CDCC calculations with transfers fail even at the first iteration's inner solution.

---

## 2. What Needs Extending

For transfer reactions, `ERWIN_LOGDER` must handle:

1. **An inhomogeneous source vector** $\mathbf{s}(r)$ (the array `SRC`/`INHOMG` in the code) alongside the homogeneous log-derivative propagation.
2. **Wave-function storage** (`PSI` array, `WOUT=.true.`): the converged wave functions must be written to disk so `SOURCE` can fold them with the transfer kernels in subsequent iterations.
3. **The iterative loop** (`ITER>0`): re-enter `ERWIN_LOGDER` each iteration with the updated source terms from `SOURCE`.

---

## 3. The Extension: Inhomogeneous Log-Derivative Propagation

### Theory

For the inhomogeneous system $(\mathbf{T} + \mathbf{U})\boldsymbol{\psi} = \mathbf{s}$, the log-derivative matrix $\mathbf{Z}$ satisfies (Johnson 1973, eq. 15):

$$\mathbf{Z}' = \mathbf{W}(r) - \mathbf{Z}^2, \qquad \mathbf{Z}(r) \equiv \boldsymbol{\psi}'(r)\,\boldsymbol{\psi}^{-1}(r)$$

where $\mathbf{W}(r) = -k^2\mathbf{I} + \mathbf{U}(r) + L(L+1)/r^2\mathbf{I}$ is the potential matrix. This applies to the **homogeneous** solutions only. For the inhomogeneous **particular solution** $\boldsymbol{\xi}(r)$ satisfying the same equation with source $\mathbf{s}(r)$:

$$\boldsymbol{\xi}'(r) = \mathbf{Z}(r)\,\boldsymbol{\xi}(r) + \boldsymbol{\sigma}(r), \qquad \boldsymbol{\sigma}(r) \equiv \boldsymbol{\psi}(r)^{-1}\int_{r_0}^r \tilde{\boldsymbol{\psi}}(r')\,\mathbf{s}(r')\,dr'$$

In practice (Manolopoulos propagator, same sector-wise approach used in `ERWIN_LOGDER`), the **particular solution vector** $\mathbf{p}(r) \equiv \boldsymbol{\xi}(r)$ is propagated alongside $\mathbf{Z}$ according to:

$$\mathbf{p}_{n+1} = (\mathbf{I} - h\mathbf{Z}_{n+1})^{-1}\left[(\mathbf{I} + h\mathbf{Z}_n)\,\mathbf{p}_n + h\,\mathbf{s}_n\right]$$

(the same LU factorization used to advance $\mathbf{Z}$ recycles for $\mathbf{p}$ at no extra cost). At the matching radius $R_m$:

$$\mathbf{S} = (\mathbf{Z} - \mathbf{O}'\mathbf{O}^{-1})^{-1}(\mathbf{Z} - \mathbf{I}'\mathbf{I}^{-1}) + (\text{particular correction})$$

### Key References
- **B. R. Johnson**, J. Comput. Phys. **13**, 445 (1973) — log-derivative for homogeneous CC
- **D. E. Manolopoulos**, J. Chem. Phys. **85**, 6425 (1986) — improved propagator (already in `ERWIN_LOGDER`)
- **C. Leforestier et al.**, J. Comput. Phys. **94**, 59 (1991) — inhomogeneous extensions for reactive scattering
- **B. R. Johnson**, J. Chem. Phys. **79**, 1906 (1983) — the "variable-phase" extension that covers non-local potentials

---

## 4. Implementation Plan in FRESCO

### Step 1 — Extend `ERWIN_LOGDER` signature

Add the same arguments that `ERWIN` has but `ERWIN_LOGDER` currently lacks:

```fortran
SUBROUTINE ERWIN_LOGDER(W, ECM, COEF, IEX, FORMF, NF, FORMFR,
$   INHOMG,                        ! ← source vector S_c(r)   [new]
$   CH, EL, SMAT, L, JVAL, CORESP, LL1, NEQS,
$   NICH, N, H, M, MD, SCL, RENORM,
$   REPEAT, WREQ, BLOCKD,          ! ← WREQ, BLOCKD            [new]
$   AL, RE, IC, SHOW, SHSMAT, SMATEL,
$   CUTOFF, SKIP, FED,             ! ← SKIP, FED               [new]
$   PTYPE, FIM, FIMD, LOCFIL,
$   CFMAT, CGMAT, FCWFN, FJSWTCH, CRCRAT,
$   CUTVAL, CLIST, NCLIST, NFLIST)
```

Add internal working arrays:
```fortran
COMPLEX*16 P(NEQS)      ! particular solution vector at current step
COMPLEX*16 RHS(NEQS)    ! right-hand side for the LU solve
COMPLEX*16 W(MAXN,NICH) ! wave functions to be stored (for WOUT)
```

### Step 2 — Propagate the particular solution

Inside the main radial loop (after computing $\mathbf{Z}_{n+1}$ from the LU solve), add:

```fortran
! Advance particular solution p alongside Z:
!   RHS = (I + h*Z_old)*p_old + h*s_n
RHS = P + h * (MATMUL(Z_old, P) + INHOMG_step)
! Solve (I - h*Z_new)*p_new = RHS  (re-use existing LU of I+Z)
CALL ZGETRS('N', NEQS, 1, LU_mat, NEQS, IPIV, RHS, NEQS, INFO)
P = RHS
```

### Step 3 — Matching with particular solution

At $r = R_\text{match}$, the physical solution is $\boldsymbol{\psi} = \boldsymbol{\psi}_\text{hom} + \boldsymbol{\xi}$. The S-matrix matching becomes:

$$(\mathbf{Z} - \mathbf{O}'\mathbf{O}^{-1})\,\mathbf{A}_S = (\mathbf{Z} - \mathbf{I}'\mathbf{I}^{-1}) + (\mathbf{Z}\,\mathbf{p} - \mathbf{p}')$$

where the last term is the correction from the particular solution. This is a small modification to the existing matching block in `ERWIN_LOGDER`.

### Step 4 — Wave function reconstruction (`WOUT` branch)

When `WREQ=.true.` (wave functions needed for next iteration's source terms), reconstruct $\psi_c(r_i)$ on the outward pass by back-substitution through the stored $\mathbf{Z}$ matrices — the standard "back-integration" technique. Write to `PSI(I,C)` and to disk (unit 18) exactly as `ERWIN` does.

### Step 5 — Update routing in `frxx1.f`

Relax the guard condition to allow `ITER>0` and `WOUT` with `ccsolver=1`:

```fortran
! frxx1.f, replace current guard:
      if(ccsolver.eq.1.and.ITER.eq.0.and..not.WOUT) then
! with:
      if(ccsolver.eq.1) then
```

And update the call to match the new signature (adding `PSI`, `INHOMG`/`SRC`, `WREQ`, `SKIP`, etc.).

---

## 5. Stability Gain vs Complexity

| Scenario | Iterative Numerov | Iterative Log-Deriv |
|----------|-------------------|---------------------|
| DWBA (1 iteration) | Unstable if sub-barrier | **Stable** |
| CCBA (`ITER` = 2–5) | Often diverges | **Stable** |
| CDCC + transfer | Fails (14+ digit loss) | **Stable** |
| Implementation effort | — | Medium (~300 lines) |
| Performance vs Numerov | — | Same order (LU reused) |

> [!TIP]
> The cheapest first step is **DWBA only** (`ITER=1`): the particular solution $\mathbf{p}$ is integrated from zero (no iteration needed), so Step 4 (wave function reconstruction) is not required, and the full extension reduces to Steps 1–3. This covers the most common use case where Numerov is unstable.

> [!NOTE]
> For the R-matrix alternative: it is slow because the basis must be large enough to span the entire inner region. The log-derivative method has **linear cost in the number of radial steps**, the same as Numerov, with no basis-size overhead. It is therefore the natural upgrade for sub-barrier and CDCC+transfer problems.

---

## 6. What Doesn't Change

- The `SOURCE` subroutine (`frxx3.f:1354`) — it computes `INHOMG` from `PSI` and transfer form factors; it is integrator-agnostic.
- The `RENO` stabilization calls — not needed with log-derivative (stability is built in).
- The Padé/Wynn acceleration of the S-matrix sequence across iterations — unchanged.
- The asymptotic matching routines (`COULFG`, `CRCWFN`) — unchanged.

---

## 7. Suggested `ccsolver` Values (forward-looking)

| `ccsolver` | Method |
|------------|--------|
| 0 | FRESCO default (Numerov `ERWIN`/`ERWINCC`) |
| 1 | Log-derivative, CC only — **implemented** |
| 2 | Log-derivative + particular solution (DWBA/CCBA/CDCC+transfer) — **proposed** |

Using `ccsolver=2` rather than extending `ccsolver=1` keeps the simpler homogeneous solver intact and makes the user intent explicit.
