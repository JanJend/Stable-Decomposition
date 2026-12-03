# Hand-checked pruning examples

This folder contains four input presentations and hand-computed presentations
of their prunings. The expected outputs are `test1_pru1.scc` through
`test4_pru1.scc`. Comparisons are up to module isomorphism, since presentations
can differ by a change of basis.

[Plots.pdf](Plots.pdf) shows the Hilbert functions of the inputs `M_i` and their
prunings `P_i`. Blue circles mark generator degrees and red squares mark relation
degrees; a label `×k` records multiplicity k.

`test4.scc` is a version of an example from
[*Stabilizing decomposition of multiparameter persistence modules*](https://arxiv.org/abs/2305.15550).

The historical `_pru1` suffix records the iteration shift, which is
`2 * epsilon` in the current API. Run these examples with `epsilon = 0.5`;
their final translation is `(-0.5, -0.5)`.

`test1_pru1.scc` presents the zero module.

The regression in `tests/pruning_solutions_test.cpp` computes all four prunings
and compares them with these solutions using the exact isomorphism test.
