# Test presentations

`test1.scc` through `test9.scc`, `pruning_bug_ex.scc`, the torus examples and
`two_circles.scc` are small inputs for regression checks and manual comparisons.
`tests_with_solutions/` contains the hand-checked input/output pairs used by
`pruning_solutions_test`, including their diagrams and explanation. Expected
outputs in that directory are fixtures and must be retained.

Generated pruning outputs, resolutions, decomposition files and Hilbert images
outside `tests_with_solutions/` are not fixtures; they are ignored by Git.
CTest writes its temporary outputs under the build directory.
