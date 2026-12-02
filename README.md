# UMAT: Coupled UV Degradation and Mechanical Damage in Composites

An Abaqus/Standard user material subroutine (UMAT) for fibre-reinforced polymer composites exposed to ultraviolet (UV) radiation. UV exposure degrades the material through its thickness, and the degraded material is then loaded mechanically until damage initiates and grows.

- **Language:** Fortran 77 (fixed form)
- **Solver:** Abaqus/Standard, 3-D solid elements (NTENS = 6)
- **Units:** any consistent system (SI or N-mm-s)

---

## 1. What the model does

For each integration point the subroutine performs these steps:

1. **UV field.** Computes the depth `z` of the point below the exposed surface, the UV dose at that depth, and a photo-oxidation damage `DUV`.
2. **Property knock-down.** Reduces moduli, strengths and fracture energies according to `DUV`.
3. **Stiffness.** Builds the orthotropic stiffness matrix from the degraded constants.
4. **Plasticity (optional).** Applies a Hill/von Mises plastic return map on the undamaged (effective) stress.
5. **Damage initiation.** Evaluates the Hashin (1980) 3-D criteria for fibre tension and matrix tension.
6. **Damage evolution.** Uses energy-based linear softening, regularised by the element characteristic length (crack band).
7. **Viscous regularisation (optional).** Applies Duvaut-Lions smoothing of the damage variables.
8. **Stress and tangent.** Computes the damaged stress and the consistent Jacobian.
9. **Energies.** Updates elastic strain energy, plastic dissipation and damage dissipation.

### 1.1 UV degradation

Depth of the integration point (along direction `IDIR`):

- One-sided exposure (`NSIDE = 1`): `z = |x - zsurf|`
- Two-sided exposure (`NSIDE = 2`): `z = hhalf - |x - zmid|` (distance to the nearest face)

Dose and photo-oxidation damage:

```
H_s  = (1 - R) * I0 * t                 surface dose
H(z) = H_s * exp(-z / delta)            dose at depth z (Beer-Lambert type)
DUV  = 1 - exp(-H(z) / Hc)              photo-oxidation damage, 0..1
```

`t` is the exposure time `TEXP` when `AGEFL = 0` (pre-aged specimen). It is the total analysis time when `AGEFL = 1` (ageing during the analysis).

Each property P is reduced by its knock-down coefficient `k_P` (clamped to 0..1):

```
P_degraded = P_0 * max(1 - k_P * DUV, floor)
```

The floor is 1e-3 for moduli and strengths and 1e-2 for fracture energies.

### 1.2 Damage initiation (Hashin 1980, tensile modes)

Stress components use the Abaqus order (11, 22, 33, 12, 13, 23).

Fibre tension (σ11 > 0):

```
F1 = (σ11/XT)^2 + (σ12^2 + σ13^2)/SL^2
```

Matrix tension (σ22 + σ33 > 0):

```
F2 = ((σ22+σ33)/YT)^2 + (σ23^2 - σ22*σ33)/ST^2 + (σ12^2 + σ13^2)/SL^2
```

Damage starts in a mode when its index exceeds 1. Compressive modes are not modelled.

### 1.3 Damage evolution

The model uses linear softening in equivalent displacement, regularised with the element characteristic length `L = CELENT`:

```
δ0 = X0 * L / E          δf = 2 * Gf / X0          r = sqrt(F)
d  = δf (r - 1) / ( r (δf - δ0) )
```

Damage is irreversible and capped at 0.999. If `δf <= δ0` (snap-back), the element is too large for the fracture energy: a warning is written and `δf` is set to 1.001 δ0.

Shear damage is derived from the two modes:

```
d6 = 1 - (1 - d1)(1 - d2)
```

Damaged stiffness: d1 scales the fibre-direction terms, d2 the transverse terms, and d6 the 12 and 13 shear terms.

### 1.4 Plasticity (optional)

Plasticity is active only when `SY0 > 0`. The yield function is Hill (1948) with isotropic Ludwik hardening:

```
R(p) = SY0 + K * p^n
```

The return map is a cutting-plane algorithm (Ortiz and Simo 1986). When all six yield ratios are 1, the model reduces to von Mises plasticity.

---

## 2. Using the subroutine in Abaqus

Input file:

```
*MATERIAL, NAME=UV_COMPOSITE
*USER MATERIAL, CONSTANTS=47
 <47 values, 8 per line, in the order of Section 3>
*DEPVAR
 42
...
*STEP, NLGEOM=NO, UNSYMM=YES
```

`UNSYMM=YES` is required because the consistent tangent is unsymmetric. Material orientations are needed so that direction 1 is the fibre direction (use `*ORIENTATION`).

Run:

```
abaqus job=myjob user=src/umat_uv_hashin.for
```

On Linux, the file may need the extension `.f`.

### Compile-time switches (top of the file)

| Switch   | Value | Meaning |
|----------|-------|---------|
| `KTANG`  | 1     | Consistent tangent (needs `UNSYMM=YES`) |
|          | 0     | Secant tangent |
| `KCACH0` | 1     | When `AGEFL = 0`, compute the UV field once per point and reuse it |
|          | 0     | Recompute every call |
| `KPCUT`  | 1     | Request a smaller time step if damage jumps by more than 0.2 in one increment |
|          | 0     | Off |

---

## 3. Material properties (PROPS)

Units are given in N-mm-s. For SI, see the conversion table in Section 5.

| #  | Symbol | Description | Unit (N-mm-s) |
|----|--------|-------------|---------------|
| 1  | E1     | Longitudinal Young's modulus | MPa |
| 2  | E2     | Transverse Young's modulus | MPa |
| 3  | E3     | Through-thickness Young's modulus | MPa |
| 4  | ν12    | Poisson's ratio 12 | – |
| 5  | ν13    | Poisson's ratio 13 | – |
| 6  | ν23    | Poisson's ratio 23 | – |
| 7  | G12    | Shear modulus 12 | MPa |
| 8  | G13    | Shear modulus 13 | MPa |
| 9  | G23    | Shear modulus 23 | MPa |
| 10 | XT     | Longitudinal tensile strength | MPa |
| 11 | YT     | Transverse tensile strength | MPa |
| 12 | SL     | Longitudinal (in-plane) shear strength | MPa |
| 13 | I0     | UV irradiance at the surface | N/(mm·s) (= mW/mm²) |
| 14 | R      | Surface reflectance (0..1) | – |
| 15 | TEXP   | Exposure time (used when AGEFL = 0) | s |
| 16 | δ      | UV penetration depth | mm |
| 17 | Hc     | Critical (characteristic) dose | N/mm (= mJ/mm²) |
| 18 | k_E1   | Knock-down coefficient for E1 | – |
| 19 | k_E2   | Knock-down coefficient for E2 and E3 | – |
| 20 | k_G12  | Knock-down coefficient for G12 and G13 | – |
| 21 | k_G23  | Knock-down coefficient for G23 | – |
| 22 | k_XT   | Knock-down coefficient for XT | – |
| 23 | k_YT   | Knock-down coefficient for YT | – |
| 24 | k_SL   | Knock-down coefficient for SL | – |
| 25 | AGEFL  | 0 = pre-aged (fixed UV field), 1 = ageing during the analysis | – |
| 26 | NSIDE  | 1 = exposed on one face, 2 = exposed on both faces | – |
| 27 | IDIR   | Global coordinate direction of the thickness (1, 2 or 3) | – |
| 28 | zsurf  | Coordinate of the exposed surface (NSIDE = 1) | mm |
| 29 | zmid   | Coordinate of the mid-plane (NSIDE = 2) | mm |
| 30 | hhalf  | Half-thickness (NSIDE = 2) | mm |
| 31 | Gf1    | Fracture energy, fibre tension | N/mm |
| 32 | Gf2    | Fracture energy, matrix tension | N/mm |
| 33 | –      | Not used (set to 0) | – |
| 34 | η      | Viscosity for damage regularisation (0 = off) | s |
| 35 | SY0    | Initial yield stress (≤ 0 turns plasticity off) | MPa |
| 36 | K      | Hardening coefficient | MPa |
| 37 | n      | Hardening exponent | – |
| 38 | R11    | Hill yield ratio 11 (≤ 0 means 1) | – |
| 39 | R22    | Hill yield ratio 22 | – |
| 40 | R33    | Hill yield ratio 33 | – |
| 41 | R12    | Hill yield ratio 12 | – |
| 42 | R13    | Hill yield ratio 13 | – |
| 43 | R23    | Hill yield ratio 23 | – |
| 44 | k_Gf1  | Knock-down coefficient for Gf1 | – |
| 45 | k_Gf2  | Knock-down coefficient for Gf2 | – |
| 46 | ST     | Transverse shear strength (23) | MPa |
| 47 | k_ST   | Knock-down coefficient for ST | – |

Notes:

- All knock-down coefficients are clamped to the range 0 to 1. A value of 0 means the property is not affected by UV.
- PROPS 28 is used only when NSIDE = 1. PROPS 29 and 30 are used only when NSIDE = 2.
- PROPS 36 to 43 are used only when SY0 > 0.

---

## 4. State variables (SDV)

Set `*DEPVAR` to 42. All SDVs start at zero.

| SDV | Name   | Description |
|-----|--------|-------------|
| 1   | DUV    | Photo-oxidation (UV) damage, 0..1 |
| 2   | Hs     | UV dose at the surface |
| 3   | Hz     | UV dose at the depth of this point |
| 4   | z      | Depth below the exposed surface |
| 5   | E1d    | Degraded E1 |
| 6   | E2d    | Degraded E2 |
| 7   | G12d   | Degraded G12 |
| 8   | XTd    | Degraded XT |
| 9   | YTd    | Degraded YT |
| 10  | SLd    | Degraded SL |
| 11  | G23d   | Degraded G23 |
| 12  | STd    | Degraded ST |
| 13  | d1     | Fibre tension damage (before viscous regularisation) |
| 14  | d2     | Matrix tension damage (before viscous regularisation) |
| 15  | d6     | Shear damage, 1-(1-d1)(1-d2) |
| 16  | dv1    | Fibre damage used in the stress (after regularisation) |
| 17  | dv2    | Matrix damage used in the stress |
| 18  | dv6    | Shear damage used in the stress |
| 19  | Fmax   | Largest Hashin index, max(F1, F2) |
| 20  | εp11   | Plastic strain 11 |
| 21  | εp22   | Plastic strain 22 |
| 22  | εp33   | Plastic strain 33 |
| 23  | γp12   | Plastic shear strain 12 (engineering) |
| 24  | γp13   | Plastic shear strain 13 |
| 25  | γp23   | Plastic shear strain 23 |
| 26  | p      | Equivalent plastic strain |
| 27  | Wp     | Plastic work per unit volume |
| 28  | Gf1d   | Degraded Gf1 |
| 29  | Gf2d   | Degraded Gf2 |
| 30  | Wd     | Damage dissipation per unit volume (cumulative) |
| 31  | DIAG   | Diagnostic flags (sum of the bits below) |
| 32  | C11    | Cached stiffness term C11 |
| 33  | C22    | Cached C22 |
| 34  | C33    | Cached C33 |
| 35  | C12    | Cached C12 |
| 36  | C13    | Cached C13 |
| 37  | C23    | Cached C23 |
| 38  | C44    | Cached shear stiffness 12 (= G12d) |
| 39  | C55    | Cached shear stiffness 13 (= G13d) |
| 40  | C66    | Cached shear stiffness 23 (= G23d) |
| 41  | CACHE  | 1 once SDV 1-12, 28-29 and 32-40 have been computed |
| 42  | NITER  | Return-map iterations in this call (0 if plasticity is off) |

**SDV 31: diagnostic flags.** Each warning is written to the `.msg` file only once.

| Bit value | Meaning |
|-----------|---------|
| 1 | Poisson ratios were scaled down to keep the stiffness positive definite |
| 2 | Snap-back: element too large for the fracture energy; refine the mesh |
| 4 | Plastic return map did not converge |
| 8 | Unit check failed; a property group is probably in the wrong units |

Example: SDV31 = 10 means bits 2 and 8 (snap-back and unit check).

**Plotting tips.** Contour SDV1 to see the UV damage profile through the thickness. SDV16 and SDV17 show the mechanical damage that actually acts on the stress.

---

## 5. Units

The code has no built-in units. Every property must be in the same system.

| Quantity | PROPS | SI → N-mm-s factor |
|----------|-------|--------------------|
| Moduli, strengths, SY0, K | 1-12, 35, 36, 46 | × 1e-6 (Pa → MPa) |
| Lengths δ, zsurf, zmid, hhalf | 16, 28-30 | × 1e3 (m → mm) |
| Irradiance I0 | 13 | × 1e-3 (W/m² → N/(mm·s)) |
| Dose Hc, fracture energy Gf | 17, 31, 32 | × 1e-3 (J/m² → N/mm) |
| Time, Poisson's ratios, coefficients | others | unchanged |

Per-area quantities (I0, Hc, Gf) are multiplied by 1e-3, not 1e-6. This is the most common conversion error.

On the first call at each point, the subroutine checks four dimensionless ratios (`UNITCK`). If one is outside a physical range, it writes a warning and sets bit 8 of SDV31.

---

## 6. Code structure

| Routine  | Purpose |
|----------|---------|
| `UMAT`   | Main routine: UV field, degraded properties, damage, stress, Jacobian, energies, state update |
| `ORTHO9` | Orthotropic stiffness (9 non-zero terms) with Poisson scale-back |
| `PLAS9`  | Hill plasticity, cutting-plane return mapping |
| `DAMEV`  | Damage evolution law and its derivative |
| `CPROJ`  | Multiplies a vector by the elastoplastic stiffness |
| `RNK1`   | Rank-one update of the Jacobian |
| `UNITCK` | Unit-consistency check |

---

## 7. Limitations

- 3-D solid elements only (NTENS = 6). Plane stress and shell elements are not supported.
- Only tensile damage modes are modelled. Fibre and matrix compression are not.
- The UV field is one-dimensional (through the thickness) and assumes a flat surface normal to a global axis.
- Results depend on the mesh in the softening regime, as in any local damage model. Crack-band regularisation reduces this but needs reasonably uniform elements.

---

## 8. References

- Hashin, Z. (1980). Failure criteria for unidirectional fiber composites. *Journal of Applied Mechanics*, 47(2), 329–334.
- Hill, R. (1948). A theory of the yielding and plastic flow of anisotropic metals. *Proceedings of the Royal Society A*, 193, 281–297.
- Bažant, Z. P., & Oh, B. H. (1983). Crack band theory for fracture of concrete. *Matériaux et Construction*, 16, 155–177.
- Lapczyk, I., & Hurtado, J. A. (2007). Progressive damage modeling in fiber-reinforced materials. *Composites Part A*, 38(11), 2333–2341.
- Ortiz, M., & Simo, J. C. (1986). An analysis of a new class of integration algorithms for elastoplastic constitutive relations. *International Journal for Numerical Methods in Engineering*, 23(3), 353–366.

---

## 9. How to cite

If you use this code, please cite:

> Roy R. Moghanlou (2026). *UMAT for coupled UV degradation and mechanical damage in fibre-reinforced composites* (Version 2.3) [Computer software]. https://github.com/[your-username]/umat-uv-composite-damage

## 10. License

MIT License. See [LICENSE](LICENSE).

## 11. Contact

Roy R. Moghanlou, Louisiana State University, mrouhi1@lsu.edu
