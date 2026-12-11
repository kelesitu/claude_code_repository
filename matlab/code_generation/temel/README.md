# Language Fundamentals – code generation tests

Test functions for MATLAB Coder, one per topic:

| File | Topic |
|---|---|
| `kg_matris.m` | Matrices and Arrays (creating, size, reshaping, sorting, indexing, deletion/growth) |
| `kg_veri.m` | Data Types (numeric conversion/saturation, integer arithmetic, limits, class, bitwise, typecast, char, logical, complex, struct, cell, function handle) |
| `kg_islec.m` | Operators and Elementary Operations (arithmetic, implicit expansion/bsxfun, rounding/mod, sum/prod/diff, relational, logical, set operations) |
| `kg_dongu.m` | Loops and Conditional Statements (for/while/break/continue, if, switch, return, local functions, recursion) |

`kg_girdiler.m` holds the input sets. Inputs are variable size, so the
generated C code covers the general (dynamic memory, emxArray) paths.

## Run (MATLAB + MATLAB Coder, R2019b or later)

```matlab
cd matlab/code_generation/temel
kg_uret
```

Produces `out/kg_temel_paket.zip`. It contains the `.c/.h` files of each
function, `kg_temel_ref.mat` (MATLAB results) and, if a function fails code
generation, `kg_hatalar.txt`. Upload the zip to `matlab/code_generation/temel/out/`.
