# VAJointSurv development

## Optimize native derivatives

- When a profile shows many CFAAD operations in a hot loop, consider a custom
  block operation. Compute the value and analytic partial derivatives in
  `double`. Record one tape node per output. Follow the type dispatch in
  `src/cfaad/AADVectorFuncs.h` and the operations in `src/cfaad/AADVector.h`.
- Keep a `double` path for objective-only evaluations. Use the current worker's
  tape and scratch memory for the differentiation path.
- Compare values and gradients with the existing implementation at fixed
  parameters. Benchmark the full fit and check convergence.
