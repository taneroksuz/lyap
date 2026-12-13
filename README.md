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

- All matrices must be full. Convert sparse matrices with `full` first.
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

## Benchmarks

Run times in seconds **without** the initial `schur` or `qz` decomposition. The
marks show which decomposition was excluded, and the last rows of each table
list its run time.

- Random dense problems of size `n` with `B = eye(m,n)`, block size `k = 100`.
- Median of three runs, MATLAB R2026b, Windows 11, AMD Ryzen 9 5950X (16 cores).
- `m` is the number of rows of `B`. Solvers marked `any` take the `n x n` matrix
  `B'*B`, so their run time does not depend on `m`.

### Standard equation

| Solver | `m` | `n = 250` | `n = 500` | `n = 1000` | `n = 2000` |
| --- | --- | ---: | ---: | ---: | ---: |
| `lyapBHsolve` † | 1 | 0.02 | 0.06 | 0.20 | 0.84 |
| `lyapBHsolve` † | 10 | 0.04 | 0.17 | 0.67 | 2.74 |
| `lyapBHsolve` † | 100 | 0.12 | 0.39 | 1.48 | 5.80 |
| `lyap2solve` ‡ | any | 0.04 | 0.48 | 2.43 | 19.6 |
| `lyapBSsolve` † | any | 0.05 | 0.78 | 6.76 | 58.8 |
| *Complex `schur` †, excluded above* | any | *0.04* | *0.12* | *0.50* | *2.77* |
| *Real `schur` ‡, excluded above* | any | *0.03* | *0.11* | *0.37* | *2.34* |

† complex `schur` excluded, ‡ real `schur` excluded.

### Generalized equation

| Solver | `m` | `n = 250` | `n = 500` | `n = 1000` | `n = 2000` |
| --- | --- | ---: | ---: | ---: | ---: |
| `gen_lyapBHsolve` † | 1 | 0.04 | 0.17 | 0.90 | 4.06 |
| `gen_lyapBHsolve` † | 10 | 0.07 | 0.30 | 1.93 | 14.6 |
| `gen_lyapBHsolve` † | 100 | 0.13 | 0.50 | 2.63 | 17.4 |
| `gen_lyapBHsolve_real` ‡ | 1 | 0.04 | 0.11 | 0.36 | 1.32 |
| `gen_lyapBHsolve_real` ‡ | 10 | 0.06 | 0.25 | 1.29 | 4.26 |
| `gen_lyapBHsolve_real` ‡ | 100 | 0.11 | 0.41 | 1.71 | 7.59 |
| `gen_lyap1solve` † | any | 0.24 | 3.03 | 57.5 | – |
| `gen_lyap2solve` ‡ | any | 0.46 | 6.88 | 72.3 | – |
| `gen_lyap2solve_real` ‡ | any | 0.30 | 3.14 | 44.3 | – |
| `gen_lyapBSsolve` † | any | 0.25 | 6.04 | 48.7 | – |
| *Complex `qz` †, excluded above* | any | *0.14* | *0.79* | *5.78* | *67.8* |
| *Real `qz` ‡, excluded above* | any | *0.07* | *0.37* | *2.62* | *39.3* |

† complex `qz` excluded, ‡ real `qz` excluded. – not measured because of the long
run time. `gen_lyap2solve` also calls `qz` for `2 x 2` blocks inside its main
loop; that time is included.

## License

See [LICENSE](LICENSE).
