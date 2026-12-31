# Sucrose pore-collapse codes

Abaqus/Explicit user material subroutine (VUMAT) used for the simulations in

> S. Neogi et al., *Experiments and simulations of cylindrical pore collapse in sucrose under dynamic shock loading* (submitted to the Journal of the Mechanics and Physics of Solids).

| File | Description |
|---|---|
| `vumat_sucrose_cel_band.f` | VUMAT for sucrose with an embedded sub-grid shear band (fixed-form Fortran) |
| `user_sub.f` | Earlier VUHARD subroutine, not used for the results in the paper |

## Model

The subroutine implements the thermoviscoplastic model of Malhotra et al. (2022), *J. Mech. Phys. Solids* 159, 104624, with two additions described in the paper.

- Logarithmic equation of state with a Mie-Grüneisen thermal pressure and a Debye-type specific heat.
- Johnson-Cook viscoplasticity with a pressure-dependent (Simon-Glatzel) melt temperature, integrated with a backward-Euler radial return.
- A melt viscosity of Vogel-Fulcher-Tammann form whose divergence temperature depends on pressure. Below melt the solid strength softens toward the viscous stress of the melt (`meltFlag = 1`).
- An embedded shear band of physical width `w`. Once an element localizes, plastic flow and plastic heating are carried by a band occupying the fraction `w/h` of the element, with heat conducted from the band to the rest of the element. The band state is stored in volume-weighted state variables so that it survives Eulerian advection.

Equation tags in the source comments, such as (D.3), refer to the appendices of Malhotra et al. (2022). The header of the source file lists all material constants and state variables.

## Code structure

| Subroutine | Purpose |
|---|---|
| `vumat` | Abaqus interface, loop over integration points, energies |
| `sucrose` | Constitutive update at one integration point |
| `pressure_fun` | Equation of state |
| `cv_fun` | Specific heat |
| `melt_fun` | Melt temperature |
| `viscosity_fun` | Viscosity of the melt |
| `plasticInc` | Backward-Euler solution for the plastic strain increment |
| `residual_fun` | Residual and derivative used by `plasticInc` |

The suffix `_t` denotes the start of the increment and `_tau` denotes the end of the increment.

## Units

The code contains no unit-dependent constants, so any consistent set of units can be used. The simulations in the paper used mm, GPa and µs, with mass in mg, density in g/cm³, energy in J and temperature in K. In these units viscosity is in GPa·µs (1 GPa·µs = 10³ Pa·s), strain rate in 1/µs and conductivity in 10⁹ W/(m·K).

## Material definition used in the paper (mm, GPa, µs)

```
*MATERIAL, NAME=SUCROSE
*DENSITY
 1.5805,
*DEPVAR
 18,
*USER MATERIAL, CONSTANTS=43
** G, K0, K0p, Gamma0, rho0, theta0, a1, a2
 8.58, 14.3, 3.75, 1.09, 1.5805, 298, -0.000105517, 2.473e-06
** a3, c0, c1, c2, c3, A, B, n
 -6.067e-10, 7.095e+09, 22300000, 4180, 305, 0.5, 0.5, 0.1
** C, eps0_dot, m, thetaM0, P_ref, P_i, d, theta_ref
 0.01, 1e-06, 0.45, 459, 0, 0.3, 3.25, 298
** epsL_dot, beta, thermFlag, theta_ini, mu_const, P_cut, JFlag, w
 10000, 0.9, 1, 298, 0, 0, 1, 0.001
** k_cond, eps_on, epsOn_dot, mu_inf, B_v, thetaV0, P_v, d_v
 4.86e-10, 0.15, 0.001, 1e-06, 2201, 276, 2.3, 3
** alpha_v, mu_max, meltFlag
 0, 1000, 1
```

In SI units the band and melt-viscosity parameters are w = 1 µm, k = 0.486 W/(m·K), onset plastic strain 0.15, onset strain rate 10³ /s, μ∞ = 10⁻³ Pa·s, B_v = 2201 K, θ_v0 = 276 K, P_v = 2.3 GPa, d_v = 3 and μ_max = 10⁶ Pa·s. Setting `w = 0` turns the band model off.

## Running

The paper's simulations used Abaqus/Explicit with the coupled Eulerian-Lagrangian (CEL) formulation and EC3D8R elements. Compile in double precision:

```
abaqus job=<job> input=<deck>.inp user=vumat_sucrose_cel_band.f double=both cpus=<N>
```

On Windows, rename the file to `vumat_sucrose_cel_band.for`.

## Citation

If you use this code, please cite the paper above and Malhotra et al. (2022).
