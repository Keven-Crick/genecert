# `genecert`: Exact Zero-False-Negative $k$-mer Jaccard and Containment Screening via Query-Weighted OR-Folded Bit-Planes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25445597.svg)](https://doi.org/10.5281/zenodo.25445597)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)

**Author:** Keven Crick (`kevencrick@icloud.com`, ORCID: [0009-0005-1705-5205](https://orcid.org/0009-0005-1705-5205))  
**Version:** `1.0.0` (December 20, 2026) · **Zenodo DOI:** [`10.5281/zenodo.25445597`](https://doi.org/10.5281/zenodo.25445597) (Concept DOI: [`10.5281/zenodo.25445596`](https://doi.org/10.5281/zenodo.25445596))  
**Paper:** [`paper/main.pdf`](paper/main.pdf)  
**Scope & Honest Crossover:** Standalone ISO C++20 exact zero-false-negative $k$-mer Jaccard/containment screening library (`src/genecert.hpp`), falsifier (`src/genecert_smoke.cpp`), and hash-disjoint standalone verifier (`src/genecert_verify.cpp`). Verified byte-identically on `x86_64` and `aarch64` (digest `522e578a…`): `0` false negatives/positives across `112` queries $\times$ `5` exact engines, `5/5` planted mutants caught under `-O3` and `ASan+UBSan` (including a mutant proving that naive unweighted OR-folding `popcount(fold(Q) & fold(B)) >= |Q ∩ B|` is mathematically false and drops true hits). Touches `28.8x` / `8.4x` / `7.2x` fewer bytes than an exact inverted-list engine on dense synthetic workloads, **but touches `8.05x` more bytes on sparse queries (`|Q| = 64..160`)**. **Synthetic `splitmix64` data only; real genome benchmarks are deferred. Priority is unassessed.**

---

## Prior Art

Related genomic and fingerprint screening systems: Mash (`doi:10.1186/s13059-016-0997-x`), COBS (`doi:10.1007/978-3-030-32686-9_21`), Swamidass–Baldi (`doi:10.1021/ci600358f`), sourmash, Raptor/HIBF, `ExactTanimoto` (`doi:10.5281/zenodo.25377407`), and `CertMaxSim` (`doi:10.5281/zenodo.25386425`).

## Reproducing Locally

```bash
sha256sum --strict -c SHA256SUMS
python3 repro/verify_all.py
```
