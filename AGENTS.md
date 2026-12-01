# Pruning writeup maintenance

Maintain `explanations/benchmark_optimizations.tex` and its compiled PDF whenever
pruning optimizations, options, defaults, budgets, or their implementation change.
This is the user's standing requirement, including changes in the sibling
Persistence-Algebra library that affect pruning.

- Give every optimization or independent policy its own numbered section and
  table-of-contents entry, including disabled, automatic, and unconditional steps.
  An inventory-table row alone is insufficient. Keep related numeric tuning
  parameters in the section for their policy.
- State the current default and whether the step actually runs, its CLI/build
  controls, algorithm, costs, interactions, implementation locations, and why it
  preserves the result (or a reference to the relevant proof).
- Keep the current-default overview and shared `composition_current_defaults.tex`
  synchronized with `PruningOptions`, `CompositionGeneratorOptions`, CLI precedence,
  and the actual loop conditions. Distinguish an enabled flag from a zero budget.
- Keep historical benchmark settings and measurements labeled as historical;
  never relabel them as measurements of newer defaults.
- Rebuild every affected PDF with `latexmk -pdf -interaction=nonstopmode -halt-on-error`
  from `explanations/`. Check unresolved references and layout warnings, render
  affected pages, and inspect the PDF before delivery.
- Update README pointers when the writeup's organization or build workflow changes.
