# Pruning writeup maintenance

Maintain `explanations/benchmark_optimizations.tex` and its compiled PDF whenever
pruning optimizations, options, defaults, budgets, or their implementation change.
This is the user's standing requirement, including changes in the sibling
Persistence-Algebra library that affect pruning.

- Follow the publication review requested on 3 December 2026: organize the PDF
  around substantive algorithms and explain their correctness alongside them.
  Consolidate supporting techniques with the algorithms they serve. Do not give
  trivial storage, logging, switch-precedence or process-management details their
  own sections; CLI reference and experiment operations belong in the READMEs.
  This replaces the earlier requirement for a separate section per policy.
- Explain each substantive algorithm's purpose, current default and whether it
  actually runs, costs, important interactions, and why it preserves the result.
  Keep the controls needed to understand those algorithms in the PDF, without
  duplicating the full command-line reference. Keep the implementation map in
  the README and point readers there from the guide.
- Keep the current-default overview and shared `composition_current_defaults.tex`
  synchronized with `PruningOptions`, `CompositionGeneratorOptions`, CLI precedence,
  and the actual loop conditions. Distinguish an enabled flag from a zero budget.
- Keep historical benchmark settings and measurements labeled as historical;
  never relabel them as measurements of newer defaults.
- Rebuild every affected PDF with `latexmk -pdf -interaction=nonstopmode -halt-on-error`
  from `explanations/`. Check unresolved references and layout warnings, render
  affected pages, and inspect the PDF before delivery.
- Update README pointers when the writeup's organization or build workflow changes.
