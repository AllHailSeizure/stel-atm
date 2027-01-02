# M2: engine-independent manufactured surface boundary (v1)

This contract exchanges an already accepted interior *endpoint* and a
prescribed plane-parallel atmosphere at one matching surface. It does not
solve the interior, iterate stellar structure, or qualify a real star or
spectrum. The existing [M1 grey reference](m1-reference.md) and
[portable profile](portable-atmosphere.md) are unchanged. Every required
numerical threshold remains. Only named gas-only ideal-gas, constant grey
true-absorption, static LTE assumptions are eligible. No sibling dependency.

Frozen before any M2 implementation:
[surface-boundary-m2.json](../scripts/reference_cases/surface-boundary-m2.json)
contains the exact field sets, units, identities, values, acceptance
thresholds and reference cases. The independent
[reference driver](../scripts/verify_surface_boundary_reference.py) imports
no production engine. It generates request fixtures from prescribed values
and independently calculates point, thickness, mass and radiation controls.

## Request schema

`stel-surface-request-v1` is strict JSON: no unknown/missing keys, duplicate
keys, nonfinite or overflowed numbers, bool/string coercion, aliases, hidden
defaults, or silent unit conversion. Field sets and literal unit strings
are in the manifest. All quantities use cgs, and optical depths are
dimensionless. Numbers must have finite representable values; positive
quantities and ordered arrays must satisfy their domain. All coordinates
are identity fields, never compared fuzzily. Canonical checksums use sorted
ASCII JSON, no insignificant spaces, finite values only, SHA-256. The
request hash excludes its own `request_sha256` member; the response hash
excludes its own `response_sha256`. Checksums detect changed content, not
trusted authorship or producer correctness.

- `schema`, `model`, `units`: exact identities from the manifest.
- `endpoint`: mass_g, radius_cm, luminosity_erg_s, gas_pressure_dyn_cm2,
  temperature_K, density_g_cm3 and matching_tau. These are the already
  accepted interior endpoint; mass, radius, luminosity, gas pressure,
  temperature, density, and matching tau must all be positive. Radius is
  the **matching radius**, not a guessed photospheric or top radius. No
  other g/Teff input form in v1; derive those from M/R/L below.
- `eos`: exactly the declared `ideal_gas_constant_mean_molecular_weight`
  and `gas_only` pressure kind, constants_id and constants_cgs.
  The accepted constant set `stel-grey-cgs-2022-v1` incorporates exactly
  the existing M1 constants (k_B, m_u, c, sigma_SB) plus G=6.67430e-8.
  Require exact declared constant identity and values. No total pressure,
  photon/degeneracy/ionization physics, or EOS fallback.
- `composition`: tagged `constant_mu_proxy` with positive numerical
  mean_molecular_weight and null mass_fractions, or `mass_fractions_xyz`
  with exactly nonnegative X, Y, Z summing to one within 1e-12 absolute,
  and explicitly declared mu satisfying 1/mu=2X+3Y/4+Z/2 within 1e-10.
  This formula is the existing simplified fully ionized EVO proxy only.
  It does not assert ionization at the actual temperature. A proxy is not
  an isotope inventory; never relabel either composition as the other.
- `opacity`: `atmosphere_kind` = `constant_grey_true_absorption`,
  `interface_kind` = `grey_true_absorption`, positive opacity_cm2_g,
  and an explicit nonempty interior_law identifier. Constancy applies to
  the atmosphere, not the entire star. A numerically equal Rosseland
  or scattering transport coefficient alone does not establish declared
  true-absorption interface equivalence. Reject unqualified transport,
  even if its local scalar equals the atmosphere value; require the
  producer's declared matched reference law and source evidence before
  claiming actual compatibility.
- `atmosphere`: strictly increasing finite tau array starting at 0 and
  ending at the exact `endpoint.matching_tau` (same last and only matching
  node in the M1 config, so no duplicated interior below the boundary).
  Explicit positive top_pressure_dyn_cm2; even integer geometry_subdivisions
  in M1 domain and angular_nodes in M1 domain. For M2 require the actual
  declared geometry/angular convergence gates, using the frozen nested runs
  on reference cases; no claim of arbitrary mesh accuracy. Explicit
  bottom_condition=`continuation` with null bottom intensity; top_incoming
  exactly zero; manufactured_only=False (no M1 high-Gamma bypass for
  M2 compatibility). The producer can itself be a manufactured fixture;
  that provenance does not grant a physics-domain exception.
- `provenance`: exact nonempty engine, version, case_id, source_kind,
  source_sha256 (64 lowercase hexadecimal characters), and scope.
  Allowed scopes `manufactured_reference` and
  `accepted_manufactured_interior_endpoint`. A source kind is either
  `reference_recipe_sha256` for independently generated prescribed inputs,
  or `source_manifest_sha256` of sorted canonical mapping of source
  paths to normalized LF UTF-8 SHA-256 digests for the producing
  installed code. Version may be an exact Git commit. Unknown source kind
  rejects. Source metadata does not prove author identity; an independent
  actual producer replay remains required for a cross-engine claim.

The example requests are generated by `positive_requests()` in the
reference driver, with canonical seal and fully specified values, and can
be written locally by a consumer without importing the future production
boundary module. The frozen actual EVO source endpoint is encoded by
`negative_requests()["evo_n5_actual"]` as a deliberately incompatible
request candidate. Its finite positive P_top=10 is a hypothetical atmosphere
input, **not** an output from EVO.

## Physical identities and applicability

At the common reference surface (subscript m; all positive):

```text
g = G M_m / R_m^2
F_ref = L_m / (4 pi R_m^2)
T_eff = (F_ref / sigma_SB)^(1/4)
m_col = tau_m / kappa
T_m = T_eff [3/4 (tau_m + 2/3)]^(1/4)
P_m = P_top + g m_col
rho_m = P_m mu m_u / (k_B T_m)
P_top_implied = P_m - g m_col
Gamma = kappa F_ref / (c g)
```

Require P_top_implied strictly positive as well as the explicitly supplied
positive P_top. Compare pressure at the matching state (not a subtraction
of two nearly equal large terms relative to tiny inferred top pressure).
The same gas pressure, temperature and density must independently satisfy
the declared EOS. Never substitute total pressure or subtract an unstated
radiation contribution. Compare `P_m,T_m,rho_m` to the actual returned
M1 matching row, with relative error <=1e-10 (normalization
max(abs(reference),1e-30), exact zero for zero-valued identity fields).
For strictly positive matching P/T/rho and endpoint EOS density, the same
1e-10 point tolerance also applies to the unfloored dimensionless relative
difference. This prevents the reporting floor from disguising inconsistent
positive values below 1e-30; the frozen reported residuals are unchanged.
Gamma must be <=.01; manufactured high-Gamma M1 controls may still run
through M1 alone but cannot pass the M2 request.

Depth d is positive inward from the finite top and follows
dd/dtau=1/(kappa rho). For bookkeeping only,

```text
r(tau) = R_m + d(tau_m) - d(tau)
r_top = R_m + d(tau_m)
M_atm_upper = 4 pi r_top^2 tau_m / kappa
```

The upper mass uses the maximum possible layer area under that radial
bookkeeping; it is not spherical structure integration. No addition of
atmosphere mass to R_m/M_m or adjustment to gravity is made. M2 applicability
requires d_m/R_m <=.01 AND M_atm_upper/M_m <=1e-6; these are **new M2 model
bounds**, not claimed astronomical accuracy or changed M1 gates. Reject
grossly thick or heavy layers even if the local algebra matches. The
unchanged geometric relative depth/refinement gate is 1e-5 at every
nonzero frozen depth; depth at zero exactly zero. Use 64/128/256/512 nested
log-pressure subdivisions. At a matching depth smaller than 100, truncate
the original profile at that exact node.

The outgoing bolometric flux is computed, not assumed from the prescribed
temperature. Require |F_emergent/F_ref - 1| <=1e-8, and
L_from_emergent=4 pi R_m^2 F_emergent with the same gate. The reference area
is always R_m; r_top is never substituted into that luminosity equation.
The continuation bottom and zero top incident are explicit in M2. Finite
vacuum/constant lower boundaries remain valid M1 examples but need not
match L; a finite truncated slab is not automatically an atmosphere
carrying the intended flux. Use the original M1 finite angular levels
32/64/128/256. Eddington remains a prescribed approximation; retain the
surface J-B diagnostic, not an exact-equilibrium claim.

### Exact constants identity, not broader tolerance

ATM M1 m_u=1.66053906892e-24 g; old EVO m_u=1.66053906660e-24 g.
At equal P,T,mu,k_B the predicted raw density ratio is
rho_ATM/rho_EVO=m_u_ATM/m_u_EVO=1.0000000013971366. This is larger than the
1e-10 point gate. The exact known `stel-evo-cgs-legacy-v1` control
must independently compute each state's own EOS, report raw density
ratio and expected ratio, and normalized residual
abs(raw/predicted-1)<=1e-10. Report this as a **rejected constants mismatch**,
not a compatible result. Other constant mismatches reject without
inventing an offset correction. Do not mutate either state, multiply a
production density by an adjustment, change the composition proxy, or
relax M1 or M2 point thresholds. Actual acceptance requires identical
declared constants and density identity.

## Response schema

`stel-surface-response-v1` contains the exact sealed original request,
`grey_profile` as the unmodified `stel-atm-grey-profile-v1` generated
from its exact corresponding M1 configuration, and `matching` as an
exact copy of its sole final-node matching row (same field names and
units as M1, pressure explicitly gas-only). Verify both embedded hashes,
M1 numerical replay/source identity, and response hash. Recompute expected
M1 configuration from the request and reject a profile that is internally
valid but generated for another endpoint or grid. The response has a
separate exact `units` map for the diagnostics; request and embedded
profile retain their own unit maps.

The diagnostics field set is frozen in the manifest. Report derived
g, Teff, reference and computed F and L, implied top pressure, relative
thickness/mass and Gamma, expected own-EOS endpoint density, the matching
density ratio, expected constants ratio (=1 for accepted requests),
and normalized ratio residual. Relative residuals are independently
recomputed for g/Teff, actual matching pressure/T/rho, endpoint EOS
density, computed bolometric flux and same-area luminosity. Point gates
use max(abs(reference),1e-30); F/L gates use the reference positive flux
or luminosity and 1e-8. Exact matching row/coordinates, schema/model/units
and pressure type are not fuzzy. Unsuccessful compatibility checks
produce explicit rejection diagnostics, no accepted response. For the
single frozen legacy constants pair, show the distinct raw/normalized
ratio as a diagnostic without emitting a matched response.

Response provenance records package/version/reference, a mapping of
the boundary implementation source filenames to normalized LF UTF-8
SHA-256 digests, and exact scope, pressure_kind, depth_convention,
radius_convention, opacity_kind, constants_id from the manifest. Validate
these against the known implementation and request; preserve the original
M1 module fingerprints unchanged. A rehashed but modified profile, matching
row, constants, units or source identity is rejected.

## Frozen controls and independent reference

The four positives are the three 5772 K M1 matching depths (2/3,10,100)
and an independent tau=10 composition identity variant with X=.7154754098360656,
Y=.2645245901639344, Z=.02 (mu=.61). The reference radius is 6.957e10 cm;
M/L derived from g and Teff; none is a real solar model. Direct Decimal
60-digit endpoints are compared to precomputed anchors; geometry is
independent raw tau-space GL8 panels cross-checked against transformed
pressure integration. Independent radiation compares exact finite affine
expression including lower boundary with direct ray optical-distance
quadrature and independent angular quadrature. No production recurrence.

Eight frozen physical negative requests include:
- inconsistent P_match giving negative implied top pressure at otherwise
  low Gamma; independently high Gamma with positive implied top.
- thick/light and thin/heavy atmospheres that isolate the two M2
  applicability bounds.
- exact legacy constants pair, whose normalized EOS ratio is correct but
  raw density identity fails.
- finite vacuum and explicit constant lower illumination, whose actual
  outgoing flux mismatches L; both remain M1 numerical controls.
- actual existing EVO n=5 tau=10 grey boundary (pinned source and replay
  measurements in the manifest). It has kappa P/g~64/9, so no positive
  P_top can match its given state; Gamma~.02496 exceeds .01 independently.
  Its positive interior pressure/T and its original grey-temperature
  verification are not an atmosphere-qualification assertion. Its
  unqualified transport opacity and legacy constants are additional
  incompatibilities. Do not alter tau or parameters to force acceptance.

The manifest also freezes the malformed input/metadata, physical mismatch,
and rehashed tampering tests to implement at later stages; only the numerical
reference controls run here. Verify every later gate with an actual installed
package; include actual displaced-data rejection and separate source
identities. Run `python scripts/verify_surface_boundary_reference.py`
for reproducible compact output. No generated atmosphere arrays committed.

Pin sources: [M1 constants and reference](https://github.com/AllHailSeizure/stel-atm/tree/98c092ffbe5f7f343011ea5e513cebf34dbdd7a9);
[EVO gas-only model, existing reference and boundary](https://github.com/AllHailSeizure/stel-evo/tree/97e40d9b7c6e420503cea007494d5c980248e1e6)
(`src/stel_evo/microphysics.py`, `structure.py`, `transport.py`,
`scripts/verify_structure.py:grey_profile`; actual exact normalized source
hashes in manifest). [MESA 26.4.1 T(tau)](https://docs.mesastar.org/en/26.4.1/atm/t-tau.html)
same grey approximation only; [NIST CODATA](https://physics.nist.gov/cuu/Constants/index.html)
constant conventions. No MESA run, no genuine matching EOS evolution yet.

M2.1 is reference-only. M2.5 requires an actual independently accepted
manufactured producer endpoint with compatible EOS/constants/assumptions
before claiming STEL-EVO compatibility, in addition to standalone installed
wheel and source archive exchange tests. Keep cross-engine claim open if
blocked; no physical spectra, real stellar coupling or package release.
## Installed standalone CLI (surface v1)

The versioned commands preserve the M1 `solve --config ... --output ...`
and `verify --profile ...` workflow unchanged. Use a working directory
outside either source checkout and an environment with only the installed
STEL-ATM distribution. For an independent manufactured example, copy
[surface-request-example.json](../scripts/reference_cases/surface-request-example.json)
from the source archive to that directory. It is the sealed tau=10 request
from the frozen reference driver's `positive_requests()[1]`, not a result
from STEL-EVO. The request explicitly includes the cgs endpoint, optical
depth grid, gas-pressure semantics, EOS/constants and opacity identities,
composition, boundary settings and producer provenance described above.

```sh
stel-atm solve-surface-v1 --request surface-request-example.json --output surface-response.json
stel-atm verify-surface-v1 --request surface-request-example.json --response surface-response.json
```

`python -m stel_atm` accepts the same versioned commands. The consumer must
retain the original request separately and supply it when verifying; the
embedded request is not a substitute for an independently retained input.
Successful verification prints `Verified manufactured matching-surface
response (v1)`. A rejected request or response exits with status 2 and a
diagnostic on stderr; an incompatible or malformed request does not create
an output. The output path is exclusively created after numerical and
identity verification, never overwritten, including when it names the input
request. No hidden defaults or automatic unit conversions, no requirement to
install the producing engine. Preserve the request and response together
for reproducibility. Source fingerprints and canonical hashes detect changed
content and model identity, not author authenticity.

Inspect the ordinary JSON response for the explicit sealed request,
unchanged M1 `grey_profile`, exact final `matching` row, diagnostics,
units (including dimensionless tau and cgs pressure, temperature and
density), provenance, and `response_sha256`. The diagnostics report
independently verified matching state and actual emergent **bolometric**
flux at the common matching-radius reference area; they are not a spectrum.
All applicability limits still apply. The original actual EVO n=5
negative case remains incompatible; the separate
[STEL-EVO producer qualification](https://github.com/AllHailSeizure/stel-evo/issues/104)
must establish an accepted compatible manufactured interior endpoint with
identical declared constants and assumptions before asserting any genuine
cross-engine match. Standalone CLI qualification alone does not close that
scientific acceptance condition.

The distribution smoke runs both the installed console and the installed
module outside the checkout in an environment without STEL-EVO. It regenerates
the independent positive request, checks it is byte-identical to the example,
solves and verifies through the CLI, and records the request/response file
and canonical SHA-256s. The Wheels workflow builds and installs the wheel and
sdist in separate environments and compares those compact identities on each
platform; full installed tests also exercise independently prescribed positive
and negative cases and malformed/displaced requests and responses. No large
run, new model, observation, or release is implied.
