# Portable grey atmosphere v1

STEL-ATM M1 is a standalone, **prescribed** static LTE grey reference with
constant gravity, opacity and mean molecular weight. It is not a real
stellar atmosphere, complete stellar coupling, line spectrum, or exact
radiative equilibrium. No STEL-EVO, GRITE or Simularity dependency.

From the installed package, using the example configuration (copy it to a
working directory outside the checkout):

```sh
stel-atm solve --config grey-config-example.json --output atmosphere.json
stel-atm verify --profile atmosphere.json
```

`python -m stel_atm` accepts the same commands. Existing output files are not
overwritten. JSON duplicate keys, nonfinite values, missing or unknown fields,
unknown schema/model/units, and inconsistent or unordered grids are rejected.
The exact example lives in `scripts/reference_cases/grey-config-example.json`.
All settings are explicit; in particular there is no automatic matching depth
or guessed bottom boundary. The optical depth increases inward from zero;
matching depths must be exact nodes and the bottom is the final node.

The required config fields are schema, model, units, tau, matching_tau,
teff_K, gravity_cm_s2, opacity_cm2_g, mean_molecular_weight,
top_pressure_dyn_cm2, geometry_subdivisions (even Simpson count per log-pressure
interval), manufactured_only (boolean), and radiation. Radiation requires
angular_nodes (1–256), bottom_condition (vacuum, constant or continuation),
and bottom_intensity_erg_s_cm2_sr (nonnegative cgs number for constant,
otherwise null). Continuation explicitly supplies the analytical affine
outgoing intensity at the finite bottom; vacuum is zero illumination from
below, not a claim of a physical vacuum stellar surface. There is no incoming
intensity from above. The gravity and gas pressure assumptions and Gamma<=.01
applicability gate are identical to M1.2. Manufactured-only opt-out is labeled.

The output contains arrays in the original grid order (column g/cm², tau,
T in K, gas P in dyn/cm², rho in g/cm³, inward depth in cm), matching rows
with the same units, gravity and constant molecular-weight composition proxy,
configuration, bolometric outgoing flux and mean intensity, surface J-B
diagnostic, and provenance. Config and payload SHA-256 hashes use ASCII JSON
with sorted keys, no insignificant spaces and nonfinite numbers forbidden;
the latter excludes its own hash. Source fingerprints hash the four solver
module texts in UTF-8 with LF newlines. They detect mismatches, not authorship.
The verifier recomputes the reference from the complete configuration,
requires exact metadata and numerical identity within 1e-10 relative
(exact zero). Verification is for the same model and code fingerprint;
a different solver version or missing provenance is not silently accepted.
The stored prescribed flux and actual emergent flux need not agree for a
truncated slab with a non-continuation bottom. Output is bolometric, not
per-frequency radiation.

See [M1 reference](m1-reference.md) for independent controls, frozen
constants, reference sources, finite-bottom corrections, and limits. The
example uses the 5772 K manufactured case and all three frozen matching
depths. The MESA 26.4.1 Eddington T(tau) formula is a same-approximation
comparison only; M1 does not claim equivalence to MESA's more general
atmosphere pressure/opacity treatment or a realistic stellar structure.
