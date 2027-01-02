# STEL-ATM

**Stellar Atmosphere Engine**, part of the STEL kit.

STEL-ATM is a standalone Python engine for calculating stellar atmosphere
structure and emergent radiation. STEL-EVO evolves the interior; STEL-ATM
models the outer layers. The longer-term aim is to exchange physical boundary
and spectral data with STEL-EVO and the Simularity virtual observatory, but
neither is a runtime dependency and the coupling is not implemented yet.

## Current status

[M1](https://github.com/AllHailSeizure/stel-atm/milestone/1) is complete. The
engine implements a one-dimensional, plane-parallel, static grey LTE
reference atmosphere with constant gravity, true absorption opacity and
prescribed ideal-gas mean molecular weight.

- Hydrostatic pressure, temperature, density and relative geometric depth.
- Signed formal absorption transfer, limb intensity and emergent bolometric
  flux with explicit finite-bottom boundary conditions.
- Portable JSON configuration and profile output with explicit cgs units,
  matching-depth rows, source fingerprints and numerical replay verification.

The manufactured reference suite verifies analytic structure, transfer and
flux, including an independent nonlinear transfer holdout. The prescribed
Eddington temperature law is approximate: this is not exact radiative
equilibrium or a validation against real stellar spectra. Frequency-dependent
opacities, realistic spectral lines, convection, spherical extension,
scattering, NLTE and atmospheric dynamics are future research. No package
release has been published yet.

## Quickstart

With Python 3.11+ in an activated virtual environment, clone the repository,
then run from its root:

```sh
python -m pip install .
mkdir ../stel-atm-example
python -c "import shutil; shutil.copyfile('scripts/reference_cases/grey-config-example.json', '../stel-atm-example/grey-config-example.json')"
cd ../stel-atm-example
stel-atm solve --config grey-config-example.json --output atmosphere.json
stel-atm verify --profile atmosphere.json
```

Use a new working directory and output filename; the solver will not overwrite
an existing profile. The example is a manufactured 5772 K grey atmosphere,
not a calibrated solar atmosphere. The verifier checks the output against
the same model and code fingerprint, not observations.

See the [M1 reference specification](docs/m1-reference.md),
[portable atmosphere format](docs/portable-atmosphere.md),
[example configuration](scripts/reference_cases/grey-config-example.json),
[milestones](https://github.com/AllHailSeizure/stel-atm/milestones), and
[project wiki](https://github.com/AllHailSeizure/stel-atm/wiki).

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
