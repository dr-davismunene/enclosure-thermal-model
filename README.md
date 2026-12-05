# Enclosure Thermal Model

[![tests](https://github.com/dr-davismunene/enclosure-thermal-model/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/enclosure-thermal-model/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863374.svg)](https://doi.org/10.5281/zenodo.24863374)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Lint: ruff](https://img.shields.io/badge/lint-ruff-informational)

A finite-volume model of steady heat conduction in an enclosure cross-section with an internal heat source and convective (Robin) cooling on each face. It compares cooling options by peak temperature, checks its own energy balance, and compares predictions with sensor readings by bias and RMSE.

**Origin.** This extends the finite-difference heat-conduction methods of my BSc final-year project at Kenyatta University (2013–2017) to two dimensions, internal heat sources and convective boundaries. It was written in 2026 as an engineering example; it is a model, and the sensor comparison in the tests uses synthetic readings.

![Enclosure temperature field and peak temperature against cooling](docs/enclosure_demo.png)

## What it does

- `Enclosure`: geometry, conductivity, a heat-transfer coefficient and ambient temperature for each face, and a rectangular heat source.
- `solve_steady`: cell-centred finite-volume solution of k∇²T + q = 0 with convective faces (a zero coefficient makes a face insulated), returning the temperature field, the peak, and the heat lost through each face.
- `compare_to_sensors`: interpolates the model at sensor positions and reports bias and RMSE.

## What the tests check

| Test | Expectation |
|---|---|
| Series resistance | Heat flux through a slab equals ΔT / (1/h₁ + L/k + 1/h₂) to machine precision |
| Heat source | Matches the analytic parabolic profile; error falls fourfold per grid halving (second order) |
| Energy balance | Heat lost through the faces equals heat generated to 10⁻⁹ |
| Cooling trend | Higher heat-transfer coefficients give lower peak temperatures, all above ambient |
| Sensor comparison | Recovers a known 0.5 °C offset |
| Input checks | A source region with no cells is rejected |

## Installation

```bash
git clone https://github.com/dr-davismunene/enclosure-thermal-model.git
cd enclosure-thermal-model
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
from enclosure import Enclosure, solve_steady

amb = {s: 30.0 for s in ("left", "right", "bottom", "top")}
enc = Enclosure(0.30, 0.20, 2.0, {s: 8.0 for s in amb}, amb,
                source_power=200.0, source_box=(0.08, 0.16, 0.04, 0.08))
result = solve_steady(enc)
print(result["T_max"], result["losses"])
```

## Project structure

```
enclosure-thermal-model/
├── src/enclosure/model.py   finite-volume solver and sensor comparison
├── tests/                   analytic, convergence and energy-balance tests
├── examples/demo.py         regenerates docs/enclosure_demo.png
└── .github/workflows/       lint and tests on every push
```

## Scope and limitations

- Two-dimensional and steady: heat flow along the depth and start-up transients are not modelled.
- Convection is represented by fixed heat-transfer coefficients; air flow inside the enclosure (CFD) and radiation are not computed. Choose h from correlations or measurements.
- Uniform conductivity; multi-material walls need a conductivity field and harmonic-mean face conductances.
- The 85 °C line in the figure is an example limit, not a property of any specific component.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
