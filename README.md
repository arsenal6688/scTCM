# scTCM

scTCM is a Python toolkit for scoring the activity of traditional Chinese medicine ingredients, herbs, and formulas at single-cell resolution.

## Project structure

```text
scTCM/
├── sctcm/
│   ├── ChEMBL/          # ChEMBL database parsing
│   ├── d2c/             # drug2cell-based analysis
│   ├── d4c/             # core scoring algorithms and entry points
│   ├── data/            # bundled reference data
│   ├── pl/              # plotting
│   ├── sc/              # single-cell processing and annotation
│   ├── scripts/         # command-line scripts
│   ├── tcm/             # TCM target conversion
│   ├── tests/           # unit tests
│   ├── utils/           # utility functions
│   └── validation/      # validation panels and scoring
├── docs/
│   ├── output_format/   # output format descriptions
│   └── templates/       # input file templates
├── pyproject.toml
├── requirements.txt
└── setup.py
```

## Installation

```bash
git clone https://github.com/<your-account>/scTCM.git
cd scTCM
pip install -r requirements.txt
pip install -e .
```

## Dependencies

Core dependencies (Python 3.8+):

- numpy
- pandas
- scipy
- anndata
- scanpy

Optional dependencies for specific modules:

- drug2cell (`sctcm.d2c`)
- omicverse (`sctcm.sc`)
- matplotlib, seaborn (plotting and validation)
