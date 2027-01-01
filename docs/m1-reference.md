# M1 — static grey atmosphere reference

## Scientific question and exclusions

Can we compute a reproducible, numerically verified stellar atmosphere and outgoing radiation from declared surface gravity, effective temperature, composition proxy and opacity assumptions? M1 is a reference problem, NOT a realistic spectrum or self-consistent exact grey radiative-equilibrium atmosphere. Use plane-parallel, static, LTE, grey true absorption only; constant downward gravity and constant positive mass absorption opacity. Neglect radiative acceleration, turbulence, convection, winds, scattering, non-LTE, lines, rotation, spherical extension, magnetic fields and ionization physics; use prescribed positive mean molecular weight. Inputs use cgs: T K, g cm/s², kappa cm²/g, pressure dyn/cm², column mass g/cm², intensity erg/s/cm²/sr (bolometric) and frequency intensity per Hz. No silent conversion or extrapolation.

## Frozen reference conventions

Column mass m increases inward from m=0 at the top of the modeled atmosphere; tau=kappa*m dimensionless, mu=cos(theta)>0 denotes outward propagation; z increases outward. For finite positive external pressure P_top, P=P_top+g*m, rho=P*mu_mol*m_u/(k_B*T). A relative geometric depth may be recovered by integrating dm/rho; do not treat the idealized finite top as a physical vacuum surface. Flux F=σ_SB*T_eff^4. Eddington closure gives T^4=(3/4)*T_eff^4*(tau+2/3), source B=σ_SB*T^4/π. This is a **prescribed approximation**, not the exact Hopf temperature law. For the formal solution, no incoming intensity at the top unless specifically testing a manufactured illuminated slab; finite bottom has explicit outgoing boundary I_b(mu). For inward intensity use the upper boundary consistently. Reject mu=0, invalid opacity/temperature/pressure, nonmonotone grids, nonfinite values and unsupported boundaries; stable near optically thin and thick limits.

For uniform or affine source S(t)=a+b*t, the analytic emergent outward intensity at the top of a finite slab of depth D is
I(0,mu) = I_b*exp(-D/mu) + a*(1-exp(-D/mu)) + b*[mu*(1-exp(-D/mu))-D*exp(-D/mu)].
For a semi-infinite affine source I(0,mu)=a+b*mu; the limbdarkened Eddington reference is (3F/4π)*(mu+2/3). Disk flux F=2π∫_0^1 mu*I(0,mu)dmu=σ_SB*T_eff^4 for that idealized affine source. Exact finite slab bottom contribution must be retained; no diffusion-boundary substitution without documenting it. Exact formal transfer of the Eddington approximate source must not be called self-consistent radiative equilibrium: J can differ from B near the top. Report that diagnostic honestly. Thermal spectral Planck tests, if implemented, are only numerical integration controls, not a stellar spectrum or nongrey atmosphere.

## Predeclared numerical tests

- Frozen static cases (T_eff K, g cgs, kappa cm²/g, mu_mol, P_top dyn/cm²): (4500, 1e4, .1, 1.3, 10), (5772, 2.74e4, .34, .61, 10), (10000, 1e5, .2, .6, 100). Sample tau=[0,1e-6,1e-3,0.1,2/3,1,10,100]. These are synthetic parameter combinations, not actual star atmosphere models. Compute Γ=kappa*F/(c*g) and report; for claimed negligible acceleration require Γ<=0.01 or reject physical applicability while allowing explicitly manufactured numerical controls. Relative pressure/tau/T/rho analytic residual <=1e-10 (absolute floor 1e-30 for positive scale); integrate geometric depth independently on nested meshes and demonstrate <=1e-5 relative convergence or explicit invalidity.
- Frozen slab depth D=[1e-8,1e-3,0.1,1,10,100], mu=[.01,.1,.25,.5,.9,1], uniform S=1 and affine S=1+.2*t, bottom intensities 0, .7, S(D), plus incoming-boundary manufactured cases. Compare direct analytic evaluation using stable expm1/series and independent adaptive quadrature to numerical transfer, including inward directions. Relative error <=1e-8 on exact affine cells (normalize by max(1e-14, abs(reference))), absolute at zero <=1e-14; no negative intensity. Test repeated uniform slab subdivision and near-grazing rays.
- Smooth nonlinear manufactured source S=1+.2*t+.05*t² on finite D=1, plus one sharply varying positive source with explicit independent quad; refine 16/32/64/128 optical-depth cells and report convergence/order, final relative <=1e-4 across specified angles; do not tune grids to a single case. Hold out a separate smooth positive source and finite bottom for independent test after implementation. Freeze exact additional cases and tolerance in issue 1.1 before inspecting solver outputs.
- Eddington semi-infinite linear B: compare analytic emergent limb intensity and angular flux to independent Gauss-Legendre integration and direct analytic expression, relative <=1e-8. Check the finite-bottom analytic correction separately, use at least three angular resolutions, report near-surface J-B departure rather than asserting exact equilibrium. Constant isotropic intensity control has flux πI; scaling T_eff by 2 multiplies bolometric flux by 16. No comparison of observational wavelengths or actual stellar atmosphere accuracy here.
- Installed-package API/CLI outputs finite ordered profiles, declared units, configuration and model/provenance metadata. Independent reproducibility across wheel/sdist, strict invalid/mismatched metadata tests, no coupling to either sibling engine. A handoff profile provides T/P/rho/tau, g and composition assumptions at a declared matching depth; it is not a claim of full structure coupling. Add an independent MESA Eddington T(tau) comparison if genuinely matched; distinguish same-formula parity from independent physical validation. Exact MESA boundary/opacity/radiation-pressure conventions must be recorded before comparisons.

## Milestone completion

All five numbered issues pass installed-package tests, independent analytic/direct integration and resolution controls; actual measured errors/reproducible command and source versions recorded on issues. Required current-head Codex review and CI green. No claim of observational validation; no publication authorization implied. Keep reference small, CPU-bounded and offline in CI. No long run or generated arrays stored in Git.

## Sources

- Eddington grey boundary approximation and atmosphere pressure conventions: [MESA 26.4.1, T(tau) Atmospheres](https://docs.mesastar.org/en/26.4.1/atm/t-tau.html).
- Distinguish exact grey atmosphere/Hopf function from Eddington approximation: E. Hopf, *Remarks on the Schwarzschild-Milne Model of the Outer Layers of a Star*, MNRAS 90 (1930), [original article](https://academic.oup.com/mnras/article-pdf/90/3/287/3809124/mnras90-0287.pdf).
- Later real spectral validation sources to investigate, not implemented/frozen M1 inputs: [MESA atmosphere controls](https://docs.mesastar.org/en/26.4.1/reference/controls.html) (PHOENIX/Castelli–Kurucz tables and opacity options).

### M1.1 frozen case matrix (before any solver implementation)

Machine-readable inputs: [grey-m1.json](../scripts/reference_cases/grey-m1.json).
The constants are fixed in cgs to the listed digits (2022 CODATA atomic mass
unit, exact SI k_B and c converted to cgs, and rounded Stefan-Boltzmann
constant); do not change them between reference and production. The matrix
specifies both signed propagation directions at fractional depths
0, 1/8, 1/2, 7/8, 1, with every independent combination of upper and lower
boundary choices. The bottom and top "local_source" choices mean S(D) and
S(0), respectively. Additional near-grazing |mu|=1e-4 is a limit control.

For a finite slab at depth t and v=|mu|>0, the direct integral is
I_out(t,v)=I_b exp[-(D-t)/v]+integral from t to D of S(s) exp[-(s-t)/v] ds/v;
I_in(t,-v)=I_top exp[-t/v]+integral from 0 to t of S(s) exp[-(t-s)/v] ds/v.
These explicit orientations avoid an implicit sign flip. Affine analytic
values use a shifted origin at t; the independent quadrature evaluates
the supplied continuous source directly, not the production cell integrator.

The nonlinear source functions, both boundary values, angles and 16/32/64/128
uniform meshes are frozen in the manifest. Use all five fractional depths
and both directions. Keep the third source and its extra angles out of
implementation tuning; evaluate it only after the implementation is frozen.
Record observed convergence/order regardless of whether the gate passes.
Use abs(error)/max(abs(reference),1e-14) for nonzero references; exact zero
has the explicit absolute 1e-14 gate. No absolute tolerance may be substituted
for the nonlinear relative gate.

For hydrostatics, set positive geometric depth d measured inward from tau=0:
d=-(z-z_top), d(0)=0, with z still increasing outward. Independently integrate
d(depth)/d(tau)=1/(kappa*rho). The frozen nested subdivisions on each
interval are uniform in x=log(P/P_top). Compare every nonzero requested
depth to direct reference and the previous nested solution (each <=1e-5);
depth at zero must be exactly zero. This prevents a huge deep reference
from hiding errors in the shallow layers. Report Gamma=kappa*F/(c*g)
and distinguish numerical-only controls outside Gamma<=0.01. The manifest
contains a high-acceleration manufactured negative applicability case; invalid
scalar, grid, direction, source, boundary and metadata cases must raise rather
than silently repair or replace inputs. Quoted NaN/Infinity tokens mean actual
nonfinite floats for API tests (strict JSON must reject them).

For angular integration use 8/16/32 point Gauss-Legendre angular quadrature
(or equivalent independently refined rules with those total node counts).
For each finite depth, explicit bottom options are zero, 0.7 F/pi, and
the exact continuation a+b(D+mu), with a=F/(2*pi), b=3F/(4*pi).
For finite slabs use 32/64/128/256 nodes (the angular boundary layer is not
polynomial). The final angular resolution must meet the declared relative gate; report
all refinements. The semi-infinite surface reference has no irradiation,
I_in=0 and J(0)=0.5 integral_0^1 I_out dmu=7F/(16*pi), so the *prescribed*
Eddington B(0)=F/(2*pi) gives (J-B)/B=-1/8. This is a known residual, not
an equilibrium accuracy target. Hopf uses a different flux normalization
in his original paper; here F is the actual physical flux.

For the independent reference, integrate in ray optical distance u,
rather than a production recurrence. Composite eight-point Gauss-Legendre
panels of widths <=1 and <=0.5 are compared; the positive exponential
tail beyond u=64 contributes at most max(S)*exp(-64) for these bounded
sources. For nonlinear sources additionally cap each panel in source depth
at 0.05 and 0.025 respectively. The original unit-width quadrature was
insufficient for the localized transition (4.56e-4 reference disagreement);
only the *reference integration precision* was tightened before any solver
existed. No production gate was changed. Verify agreement <=1e-10 relative on nonzero finite references;
never omit the attenuated incident boundary term. The reference script
reports compact diagnostics, not generated field arrays. The scripts and
manifest are staged for the isolated installed-package tests, keeping
references independent of the future package implementation.

Reference specification only; no solver or realistic spectrum is yet
qualified. Sources: [MESA 26.4.1 T(tau)](https://docs.mesastar.org/en/26.4.1/atm/t-tau.html),
[Hopf (1930)](https://academic.oup.com/mnras/article-pdf/90/3/287/3809124/mnras90-0287.pdf),
[NIST 2022 CODATA](https://physics.nist.gov/cuu/Constants/index.html).

For the finite flux reference, compare direct continuous-source quadrature
over angle (64 composite eight-node panels) to the analytic semi-infinite
flux plus the independently integrated finite boundary correction (128
panels). Reference-only precision was increased once from 32/64, whose
agreement was 1.47e-10, to 64/128 before any solver existed. The frozen
production angular meshes and tolerance remain unchanged.

Reproduce the independent checks with
`python scripts/verify_grey_reference.py`. This prints 24 static, 2520 signed
affine and 200 nonlinear reference controls, nine matching-depth values,
12 finite-flux values and residuals without importing a solver.
