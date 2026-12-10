# Plane-wave fluence in a finite slab

![Figure 1 from the course report](figure-1.png)

The report figure above marks the fitting intervals. The MATLAB script below reproduces the underlying curves and exports a simpler plot. [Download the plotted values](fluence_overlay.csv).

The solid curves are the original five-batch Monte Carlo (MC) means. The dashed curves predict total fluence with the ordinary first-order angular-moment diffusion approximation (P₁). Both use the same incident irradiance E₀ and the same depth bins. E₀ sets the diffusion amplitude independently of the MC results.

## Reproduce the comparison

In MATLAB, open this folder and run `plot_fluence_overlay`. The script reads `archive/case_31.mat` and `archive/case_32.mat`, checks the diffusion solution, and writes `fluence_overlay.csv` and `fluence_overlay.png`. The CSV gives the bin-center depth in mm, the two dimensionless layer means and the batch standard error of the MC fluence mean. An optional output-folder argument saves a new copy elsewhere.

The archived cases contain five independent batches of one million packets per case. Their saved `curves` are already normalized by incident irradiance. The original wrapper averaged the power-normalized NFR field laterally and multiplied by the illuminated area. The plot uses each row's arithmetic mean. The transport parameters are g = 0.90 and μₛ′ = 1 mm⁻¹ in a uniform slab with matched open faces and periodic sides. The baseline nominal wavelength is 800 nm. The adopted μₐ values are 0.01 and 1 mm⁻¹, giving r = 100 and 1.

## Diffusion calculation

Let B(z) = exp[−(μₐ + μₛ)z] be the unscattered component per unit incident irradiance, with B(0) = 1. Let φ be the dimensionless scattered fluence and J the diffuse current divided by E₀, positive toward the back face. Using μₜᵣ = μₐ + μₛ′, the first two angular moments give

```text
dJ/dz = μₛ B − μₐ φ
dφ/dz = 3g μₛ B − 3μₜᵣ J
Φtotal/E₀ = B + φ
```

At matched faces the inward diffuse partial current vanishes. This gives φ(0) + 2J(0) = 0 at the entrance and φ(L) − 2J(L) = 0 at the rear face. The slab thicknesses from the MC archives are 50.9093 mm and 5.7660 mm. The homogeneous diffusion decay length is δD = 1/√(3μₐμₜᵣ). The script solves for the two homogeneous amplitudes using these face conditions and integrates the total fluence over each layer. The ordinary P₁ closure retains the physical μₛ in B and the first angular moment of the collimated scattering source. [Akdemir, Lagendijk & Vos (2022), Appendix A, Eqs. A5 and A10–A11](https://doi.org/10.1103/PhysRevA.105.033517) · [Haskell et al. (1994), partial-current boundary conditions](https://doi.org/10.1364/JOSAA.11.002727)

## What the profiles show

| r | Depth (mm) | MC Φ/E₀ | P₁ Φ/E₀ | Local difference relative to MC |
|---|---:|---:|---:|---:|
| 100 | 1.02972 | 3.69923 | 3.75221 | +1.43% |
| 1 | 1.01631 | 0.30046 | 0.25066 | −16.57% |

The local differences use 100(P₁/MC − 1) at one layer. The baseline penetration-depth errors, −0.33% and −13.28%, instead compare δD with an interior log-slope estimate from MC. Near the entrance at r = 1, P₁ overpredicts the fluence peak and predicts a negative outward diffuse reflectance (−0.04186). The negative reflectance is an unphysical consequence of the angular approximation at this absorption and anisotropy. The plotted total fluence stays positive. [Akdemir et al. (2022)](https://doi.org/10.1103/PhysRevA.105.033517)

The analytical solution is checked against a separate `bvp4c` solution of the two coupled moment equations. Boundary residuals and integrated energy balance (R + T + A = 1) are also checked. These tests verify the numerical implementation; physical accuracy is evaluated against MC.

## Input provenance

The two bundled MAT files are byte-for-byte copies of the project baseline archive used by the presentation.

| Archived input | SHA-256 |
|---|---|
| [case_31.mat](archive/case_31.mat) | `9e71ba5a61e930d3a15bdd3f510c4bb75a51271c03a53baf95ee88a072d53670` |
| [case_32.mat](archive/case_32.mat) | `c4f2de69ebd3bf9ce40f0b1ad78bb6111ef52c83dfb098ad01f4cec26ffee243` |
