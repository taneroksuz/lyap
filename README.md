# LYAP

MATLAB solvers for standard and generalized Lyapunov equations, including block
variants of Hammarling's method.

## Solvers

`A`, `E` and `X` are `n x n`. The equation solved differs between functions, so
check the transposes before switching from one solver to another.

### Standard equation (`src/standard`)

| Function | Equation | Method |
| --- | --- | --- |
| `X = lyapBSsolve(A,B)` | `A*X + X*A' + B = 0` | Bartels-Stewart |
| `X = lyap2solve(A,B)` | `A*X + X*A' + B = 0` | 2-solve (Zhou and Sorensen), real Schur form |
| `X = lyapBHsolve(A,B,k)` | `A'*X + X*A + B'*B = 0` | Block Hammarling (Kressner) |

### Generalized equation (`src/generalized`)

| Function | Equation | Method |
| --- | --- | --- |
| `X = gen_lyapBSsolve(A,B,E)` | `A'*X*E + E'*X*A + B = 0` | Bartels-Stewart |
| `X = gen_lyap1solve(A,B,E)` | `A'*X*E + E'*X*A + B = 0` | 1-solve |
| `X = gen_lyap2solve(A,B,E)` | `A'*X*E + E'*X*A + B = 0` | 2-solve |
| `X = gen_lyap2solve_real(A,B,E)` | `A'*X*E + E'*X*A + B = 0` | 2-solve, real arithmetic |
| `X = gen_lyapBHsolve(A,B,E,k)` | `A'*X*E + E'*X*A + B'*B = 0` | Block Hammarling |
| `X = gen_lyapBHsolve_real(A,B,E,k)` | `A'*X*E + E'*X*A + B'*B = 0` | Block Hammarling, real arithmetic |

### Arguments

- `A`, `E`: real matrices. The block Hammarling solvers need a stable problem:
  all eigenvalues of `A`, or of the pair `(A,E)`, must have negative real parts.
- `B`: a symmetric `n x n` matrix, except for the block Hammarling solvers,
  which take the `m x n` factor `B` (`m <= n`) of the constant term `B'*B`.
- `k`: block size of the block Hammarling solvers. The test scripts use `100`.

## Usage

The solvers use only built-in MATLAB functions. From the repository root:

```matlab
addpath('src/standard', 'src/generalized');

n = 40;
A = randn(n);
E = randn(n) + n*eye(n);
A = A - (max(real(eig(A,E))) + 0.5)*E;   % make the pair (A,E) stable
B = randn(2,n);

X = gen_lyapBHsolve_real(A,B,E,5);
residual = norm(A'*X*E + E'*X*A + B'*B, 'fro')
```

Solvers based on a complex decomposition can return `X` with a rounding-level
imaginary part. Use `real(X)` if a real matrix is required.

## Tests

| Script | Covers |
| --- | --- |
| `test/test.m` | Standard solvers |
| `test/test_gen.m` | Generalized solvers |

```matlab
run('test/test.m')
run('test/test_gen.m')
```

Each script solves one random problem with `n = 2000` using every solver in its
group and MATLAB's `lyap` for comparison. The residuals (`r*`) and run times
(`t*`) are stored in the workspace, and the MATLAB profiler opens at the end.
The scripts need the Control System Toolbox for `lyap`. Reduce `n` at the top of
a script for a quicker run.

## Known limitation

The block Hammarling solvers can return `NaN` when `B` has few rows and `n` is
large: entries of the factor underflow and `qr` then returns `NaN`. This affects
`test/test.m` with its default settings (`m = 1`, `n = 2000`). Check the result
with `any(isnan(X(:)))`; a Bartels-Stewart or 2-solve solver can be used instead.

## License

See [LICENSE](LICENSE).
