# msentity-similarity

![Logo](https://raw.githubusercontent.com/MotohiroOGAWA/msentity-similarity/main/media/similarity-icon.png)

[![PyPI](https://img.shields.io/pypi/v/msentity-similarity)](https://pypi.org/project/msentity-similarity/)
[![Python](https://img.shields.io/pypi/pyversions/msentity-similarity)](https://pypi.org/project/msentity-similarity/)
[![License](https://img.shields.io/badge/license-MIT-blue.svg)](https://github.com/MotohiroOGAWA/msentity-similarity/blob/main/LICENSE)

A Python library for high-performance mass spectrum similarity calculation and spectral library search, powered by C++ and built on [msentity](https://github.com/MotohiroOGAWA/msentity).

## Features

- Multiple spectral similarity metrics.
- Pairwise and all-pairs similarity calculations.
- Spectral library search with configurable thresholds.
- Spectrum matching by metadata keys.
- Configurable m/z tolerance in Da and ppm.
- Multithreaded native C++ computation.
- Peak intensity coverage calculation.
- Storage of similarity results in the MSSIM file format.
- Integration with Apache Arrow and pandas.

## Similarity metrics

| Metric | Method |
|---|---|
| Cosine similarity | `cosine` |
| Reverse cosine similarity | `reverse_cosine` |
| Modified cosine similarity | `modified_cosine` |
| BONANZA | BONANZA |
| Weighted spectral entropy similarity | `entropy` |
| Unweighted spectral entropy similarity | `unweighted_entropy` |

## Installation

```bash
pip install msentity-similarity
```

The compatible version of msentity is installed automatically.

For Apache Arrow and pandas integration:

```bash
pip install "msentity-similarity[arrow]"
```

## Quick start

```python
import msentity as ms
import msentity_similarity as mss

# Load spectral datasets
query = ms.load("query.msp")
reference = ms.load("reference.msp")

# Perform spectral library search
hits = mss.library_search(
    query,
    reference,
    threshold=0.7,
)

# Access similarity scores
scores = hits["cosine"]

# Save similarity results
hits.save("hits.mssim")
```

## Multiple similarity metrics

```python
scores = mss.similarity_by_key(
    experimental,
    predicted,
    methods=[
        "cosine",
        "reverse_cosine",
        "entropy",
        "unweighted_entropy",
    ],
    **mss.parse_mz_tolerance("10ppm"),
)
```

## Requirements

- Python 3.10 or later
- NumPy
- msentity
- Linux x86-64 or Windows x86-64 for prebuilt wheels

## Documentation

- [GitHub repository](https://github.com/MotohiroOGAWA/msentity-similarity)
- [Installation guide](https://github.com/MotohiroOGAWA/msentity-similarity/blob/main/docs/install.md)
- [Similarity calculation methods](https://github.com/MotohiroOGAWA/msentity-similarity/blob/main/docs/similarity.md)
- [Python API](https://github.com/MotohiroOGAWA/msentity-similarity/blob/main/docs/bindings.md)
- [MSSIM file format](https://github.com/MotohiroOGAWA/msentity-similarity/blob/main/docs/format/mssim.md)

## License

MIT License.