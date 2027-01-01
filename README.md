# STEL-ATM

**Stellar Atmosphere Engine**, part of the STEL kit.

STEL-ATM is a standalone Python engine for calculating the physical structure and emergent radiation of stellar atmospheres. STEL-EVO evolves the stellar interior; STEL-ATM describes the outer layers and the spectrum a model star emits. Simularity is the virtual observatory that can apply instruments to engine outputs. Neither STEL-EVO nor Simularity is a runtime dependency of this engine.

## Current status

Initial project scaffold. No scientific solver, observational validation, or released package is claimed yet.

M1 establishes a one-dimensional, plane-parallel, static, grey LTE reference atmosphere with constant gravity and absorption opacity and prescribed ideal-gas mean molecular weight. It includes explicitly approximate Eddington temperature structure, exact manufactured formal-transfer solutions, limb intensity and surface flux verification. Frequency-dependent opacities, realistic line spectra, convection, spherical extension, scattering, NLTE and atmospheric dynamics are later research, not current capabilities.

See the [M1 reference specification](docs/m1-reference.md), [milestones](https://github.com/AllHailSeizure/stel-atm/milestones), and [project wiki](https://github.com/AllHailSeizure/stel-atm/wiki).

## Development

Python 3.11+:

```sh
python scripts/prepare_package.py
python -m pip install -e ".[dev]"
python -m pytest
python scripts/repo_hygiene.py
```

The code lives in `src/stel_atm/`; installed-package tests are under `tests/`. Use the scientific verification, review, CI and milestone workflow in [CONTRIBUTING.md](CONTRIBUTING.md). No generated data or expensive production runs committed to Git. Release only after explicit authorization.

[MIT license](LICENSE.md)
