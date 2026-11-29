# Architecture principles

- Do not define functions inside other functions (no nested function definitions).
- Add docstrings to all Python functions, document the type of input and output
  variables, their meaning, anticipated dimensions. For more complex functions, 
  add explanation of the underlying algorithms and, when appropriate, Latex-style
  equations behind the opertion of these functions. Add usage examples.
- Before adding new functions, make sure the available implementations can be used
  or adopted to the new workflow/algorithms. If the interface of existing functions
  can be extended to enable their usage in the new context, do it, but keep their
  interface backward-compatible. If the backward-compatibility can not be satisfied
  with such an extension, you can create new functions.
- Keep tests structurally aligned with source modules and examples consistently
  organized. Update documentation and references when moving implementations.

