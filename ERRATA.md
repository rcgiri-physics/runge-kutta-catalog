# Errata

## Errors in published sources

- **Tsitouras 5(4)**, preprint of Tsitouras (2011), Comput. Math. Appl. 62:770-775, Table 1 (archived copy of 2012). The error weight b̂₇ is printed as +1/66. With +1/66 the error weights do not sum to 0 and b − b̂ fails order 1; with −1/66, b − b̂ has order 4 (residuals below 1.5e-15). Every library copy uses −1/66, so the libraries are right. Stepanov (2022, arXiv:2108.12590, caption of Table 4) notes the same. The journal version was not checked.
- **PEP(4,2,5)**, Barrios de León, Ketcheson and Ranocha, arXiv:2407.15365v2, Appendix A, eq. (31). The nodes are printed as c = (0, 1/10, 19/20, 37/63), but the row sums of the printed A are (0, 1/10, 37/63, 19/20), and b·c = 1/2 holds only with the row sums. The third and fourth nodes are swapped in the paper; Irksome copied it (see below).

## Library defects confirmed by the maintainers

| Library | Table | Defect | Effect | Report |
|---|---|---|---|---|
| OrdinaryDiffEq.jl (and the same table in DiffEqDevTools.jl) | Feagin12 | node c₂ = 2, should be 0.2 (Feagin's file) | order 1 on problems where f depends on t | [#5001](https://github.com/SciML/OrdinaryDiffEq.jl/issues/5001), fixed in [PR #5002](https://github.com/SciML/OrdinaryDiffEq.jl/pull/5002) |
| Irksome | PEPRK(4, 2, 5) | c₃ and c₄ swapped, as in the paper | time-dependent forcing sampled at the wrong times | [#293](https://github.com/firedrakeproject/Irksome/issues/293); already fixed on main |
| NodePy | SS3 (Sharp-Smart 3(2)) | the weights b and b̂ swapped: b has order 2, b̂ order 3 | the step advances with the second-order weights | [#105](https://github.com/ketch/nodepy/issues/105), confirmed by the maintainer |
| RungeKutta.jl | TableauRK42 | a₄₃ = 1, should be 2 | order 1 instead of 4 | [#54](https://github.com/JuliaGNI/RungeKutta.jl/issues/54), fixed in [PR #56](https://github.com/JuliaGNI/RungeKutta.jl/pull/56) |
| OrdinaryDiffEq.jl | CKLLSRK95_4C (low-storage) | A7 = 118394748311/9144450320350, a dropped digit: Kennedy, Carpenter and Lewis (1999), Table 1, give 1183947748311/9144450320350 | order 1 instead of 5 | [#5004](https://github.com/SciML/OrdinaryDiffEq.jl/issues/5004), fixed in [PR #5012](https://github.com/SciML/OrdinaryDiffEq.jl/pull/5012) |
| OrdinaryDiffEq.jl | CKLLSRK54_3C (low-storage) | node C4 = 0.98964, but the row sum is 0.84550 | f evaluated at the wrong time in stage 5: order 4 for autonomous problems, order 1 for time-dependent ones | [#5004](https://github.com/SciML/OrdinaryDiffEq.jl/issues/5004), fixed in [PR #5012](https://github.com/SciML/OrdinaryDiffEq.jl/pull/5012) |
| PETSc | GRK4T, SHAMP4, VELDD4, 4L (Rosenbrock) | `TSRosWRegisterRos4` is called with a2 = `PETSC_CURRENT` (−2), which is never replaced, so α₂₁ = −2 | the second stage is at t − 2h; still order 4, but not the published methods | [#2003](https://gitlab.com/petsc/petsc/-/issues/2003), fixed in [MR !9905](https://gitlab.com/petsc/petsc/-/merge_requests/9905) |
| marco | cashKarp | b₃ = 250/521, should be 250/621; b̂₄ = 13535/55296, should be 13525/55296 (Cash and Karp 1990) | the weights sum to 1.077, so the method does not converge (order 0) | [#194](https://github.com/marco-compiler/marco/issues/194), fixed in [PR #195](https://github.com/marco-compiler/marco/pull/195) |

Earlier, [qmat #23](https://github.com/Parallel-in-Time/qmat/issues/23) (order labels one too high) and [#25](https://github.com/Parallel-in-Time/qmat/issues/25) (RK21 weights) were confirmed and fixed. Neither shows as a failing table here: #23 was fixed before the version read, and #25 is about agreement with the cited paper, not the order.

Other defects found in this census have been reported to their libraries and are waiting for a reply. They are not listed, and their tables are not in `data/`, until the maintainers confirm them; 21 Butcher table rows in 7 libraries, and 1 low-storage table, are held back for this reason.

## Failures that are not defects

A table can fail a check on purpose. These are in the data with their labels:

| Table | Why it fails a check | Label |
|---|---|---|
| Lobatto IIIB (DiffEqDevTools.jl, Trilinos Tempus), Radau IA 1 stage (Trilinos Tempus) | the stage times c differ from the row sums of A by construction (Hairer and Wanner II, IV.5); the order holds | by design |
| Irksome RadauIIA(1), BackwardEuler, GaussLegendre(1) | one stage, so the embedded weights computed by the library are zero and the embedded order is 0 | by design |
| rklib rks5 and rk8_10 | Shanks's approximate formulas: fewer stages than the order needs, so the conditions hold only approximately (Shanks 1966) | approximate order by design |
| OrdinaryDiffEq.jl Anas5 | order 5 only when the parameter w matches the problem's frequency; order 4 otherwise, as the documentation says | by design |
| OrdinaryDiffEq.jl SIR54 | order 5 only for quadratic right-hand sides (the trees with f‴ are not satisfied), as designed | by design |
| Irksome GaussLegendre(5) | an A-stability false alarm from round-off in physverify 0.8.0, fixed in 0.9.0 | tool false alarm |
| OrdinaryDiffEq.jl ORK256 and SHLDDRK64 (low-storage) | coefficients printed to 5 to 8 digits, so the order conditions hold only to about 5e-7 and 2e-7 | truncated |
| DiffEqDevTools.jl LobattoIIID2 | the stage times c = (0, 1) differ from the row sums of A, (1, 0); the order holds, and whether this layout matches the source is open | question (source layout) |
