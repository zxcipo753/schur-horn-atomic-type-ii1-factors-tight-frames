# Exact multivariable Schur–Horn theorems for atomic laws in type II₁ factors and two-component tight frames

Peiwei Wu and Qian Peng

December 28, 2026 · Preprint · Version 1.0.0

Qian Peng is the corresponding author and can be reached at [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au).

## Guide to the results

- Theorem 2 characterizes exact joint diagonals of a fixed unitary orbit in any type II₁ factor and any masa. The bounded commuting self-adjoint tuple has a finite or countably atomic joint law. Its target may have diffuse law. For commuting projections the prescribed joint masses include the traces of intersections.
- Theorems 1 and 3 give a sufficient transport condition and an exact scalar criterion. Section I.6 explains why the two laws alone can be insufficient. The multivariable classification for general diffuse joint spectral measures remains open.
- Theorems 4–6 treat three noncollinear spectral values on a finite-dimensional or separable Hilbert space. The finite-section criterion may require one sequence of cutoffs to work for every length. The obstruction in Section IV holds even for strictly interior rows that pass every separate real affine test.
- Section V(c) applies the triangle criteria to tight frames with two prescribed component norms and optional excess. For fixed vectors, V(a) assumes the remainder has a finite-dimensional fractional spectral subspace. Its dimension counts multiplicities. V(b) treats trace-class remainders.
- Theorem 8 gives a compactness criterion for bounded operators on separable space. Section VI.2 treats atomic laws with semifinite trace.

## Build the manuscript

Run these commands in the directory containing `main.tex`. The bibliography is included in the source. Tectonic may download TeX resources on the first run.

```sh
build_dir="$(mktemp -d)"
tectonic --keep-logs --outdir "$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
```

## Run the finite checks

The verifier uses only the Python 3 standard library. It was tested with Python 3.9.6. Keep assertions enabled.

```sh
OMP_NUM_THREADS=1 python3 -IB -W error verify.py
```

The script checks the Fourier right inverse, the trace recursion and contraction bounds, covariance tilts, joint masses for two commuting projections, scalar edge conditions, frame examples, finite-section estimates, the quantitative obstruction and escaping prefixes. It compares the edge criterion against direct finite majorization for 15,876 pairs of multisets. Success ends with `PASS all exact finite diagnostics`.

The calculations use integers and rational numbers. The existence arguments in diffuse factors and the infinite limiting arguments are proved in the manuscript. The script checks only finite instances and identities.

## Citation

Wu, Peiwei, and Qian Peng (2026). *Exact multivariable Schur–Horn theorems for atomic laws in type II₁ factors and two-component tight frames*. Preprint, version 1.0.0.

`CITATION.cff` supplies the preferred citation. `.zenodo.json` contains deposit metadata for the preprint.
