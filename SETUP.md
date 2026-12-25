# Setup for the Paper 8 companion

Use this checkout to inspect the bundled Python code. The [published paper](https://admissibilityphysics.com/papers/paper-8/) may be newer. The [APF Engine](https://github.com/Ethan-Brooke/APF-Engine) and [The Quantum Chain V1.9](https://admissibilityphysics.com/quantum-chain/#proof) are separate projects.

## Installation

Use an isolated Python environment for this repository. The bundled package metadata specifies Python 3.8 or later. Install the dependencies declared in [pyproject.toml](pyproject.toml) from the repository root.

```bash
git clone https://github.com/Ethan-Brooke/APF-Paper-8-Admissibility-Capacity-Ledger.git
cd APF-Paper-8-Admissibility-Capacity-Ledger
python -m pip install -e .
python -c "import apf; print(apf.__file__)"
```

Confirm that the printed path points into this checkout. Several APF repositories use the same package name.

## Inspect the local checks

Read [the runner](run_checks.py) and [the registry](apf/bank.py) first. From the repository root you can inspect the available names and ask the runner for its options.

```bash
python -c "from apf.bank import REGISTRY; print(sorted(REGISTRY))"
python run_checks.py --help
```

Record the commit, command, inputs and actual output when reporting a computation. The totals in older full-engine examples do not describe this checkout. Graph animation only displays the order of dependencies.

## Manuscript and troubleshooting

The bundled source is [Paper_8_Admissibility_Capacity_Ledger_v2.9.tex](Paper_8_Admissibility_Capacity_Ledger_v2.9.tex). For the edition to cite, see [the citation guide](ai_context/CITING.md). If Python cannot find `apf`, check the active environment and run the installation from the directory containing `pyproject.toml`.

[Earlier setup notes for historical comparison](https://github.com/Ethan-Brooke/APF-Paper-8-Admissibility-Capacity-Ledger/blob/a4d1e777febb09f2df5ced57fda9866f53e3e2db/SETUP.md)
