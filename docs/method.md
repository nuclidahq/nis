# Method and limits

## The equations

NIS solves the Bateman equations. For each nuclide $i$, the number of atoms $N_i$ changes with time:

$$
\frac{dN_i}{dt} = \sum_{j \neq i} \left( b_{j \to i}\,\lambda_j + r_{j \to i} \right) N_j
                - \left( \lambda_i + r_i \right) N_i
$$

- $\lambda_j$ is the decay constant of nuclide $j$, and $b_{j \to i}$ is the fraction of its decays that makes $i$.
- $r_{j \to i}$ is the rate of the reactions of $j$ that make $i$, and $r_i$ is the rate of all the reactions of $i$ (1/s).

In matrix form, for a step of length $t$ with a constant flux:

$$
\mathbf{N}(t) = e^{\mathbf{A} t}\, \mathbf{N}(0),
\qquad
\mathbf{A} = \left( \mathbf{D} + s\,\mathbf{R} \right)^{\mathsf{T}}
$$

$\mathbf{D}$ is `decay_mat` and $\mathbf{R}$ is `reaction_mat`. In these matrices, the row is the parent and the
column is the daughter. The scale $s$ comes from the flux of the step $\phi$ (n/m²/s) and the total of the spectrum
$\Phi$ (n/cm²/s):

$$
s = \frac{10^{-4}\,\phi}{\Phi}
$$

$s$ is 0 for cooling, and 1 for a step with no flux.

## The solver

NIS uses **CRAM48**, the Chebyshev rational approximation of order 48, in the incomplete partial fraction form. The
coefficients are those of [M. Pusa, *Nuclear Science and Engineering* 182 (2016) 297](https://doi.org/10.13182/NSE15-26).

- One step can be very long or very short. You do not need small steps for the accuracy. Use more steps only to get
  results at more times, or to change the flux.
- NIS solves only for the nuclides that can get atoms from the nuclides at the start. All the others stay at 0.

The tests compare CRAM48 with a matrix exponential of 60 digits.

## The reaction rates

The rate of a reaction for one atom is the sum over the energy groups:

$$
r = \sum_g \phi_g\,\sigma_g \times 10^{-24}
$$

$\sigma_g$ is the cross section in barns, and $\phi_g$ is the flux of the group in n/cm²/s. If the groups of the
spectrum are different from the groups of the cross section, NIS divides the flux of a group in proportion to lethargy.
A group that starts at 0 eV has no lethargy width, so NIS divides it in proportion to energy.

(the-reactions)=
## The reactions

NIS uses these reactions. The numbers are the ENDF MT numbers. Each charged particle in the name is a product too, for
example (n,α) makes He-4.

| MT | Reaction | MT | Reaction | MT | Reaction |
|---|---|---|---|---|---|
| 16 | (n,2n) | 35 | (n,nd2α) | 107 | (n,α) |
| 17 | (n,3n) | 37 | (n,4n) | 108 | (n,2α) |
| 18 | fission | 41 | (n,2np) | 111 | (n,2p) |
| 22 | (n,nα) | 42 | (n,3np) | 112 | (n,pα) |
| 23 | (n,n3α) | 44 | (n,n2p) | 113 | (n,t2α) |
| 24 | (n,2nα) | 45 | (n,npα) | 114 | (n,d2α) |
| 25 | (n,3nα) | 102 | (n,γ) | 115 | (n,pd) |
| 28 | (n,np) | 103 | (n,p) | 116 | (n,pt) |
| 29 | (n,n2α) | 104 | (n,d) | 117 | (n,dα) |
| 32 | (n,nd) | 105 | (n,t) | | |
| 33 | (n,nt) | 106 | (n,³He) | | |
| 34 | (n,n³He) | | | | |

Three cases are special:

- **Inelastic scattering (MT 4)** is used only for the production of isomers, because the nuclide does not change.
- **Inelastic levels that break up (MT 51 to 91).** A level of a light nuclide can break up into particles, for example
  Li-7 + n → n + t + α. NIS adds this level to the reaction with the same products, here (n,nt).
- **(n,anything) (MT 5)** is used if the data gives the production of each product (MF=10).

NIS does not use the other reactions. Elastic scattering does not change the nuclide, and the sums (for example MT 1)
would count a reaction two times.

### Isomers

If the library has data for the states of the product (MF=10), NIS uses it to divide the total rate of the reaction
between the states. The total rate does not change. If there is no data, all the product is in the ground state. If NIS
does not follow an isomer, its atoms go to the ground state.

## Limits

- **Only neutrons.** There are no reactions of protons, photons or other particles.
- **The flux does not change in a step.** NIS does not calculate the neutron transport. You give the flux and the
  spectrum.
- **No self-shielding.** The cross sections are for infinite dilution. In a thick sample, or for a strong resonance,
  the true rate can be lower.
- **One temperature.** The cross sections of the NIS data release are at 293.6 K.
- **Isomers depend on the library.** For example, JEFF-4.0 does not divide Co-59 (n,2n) between Co-58 and Co-58m, so
  NIS makes only Co-58.
- **Gas production can be too low** if the library gives a reaction only in MT 5. The NIS data then has the heavy product,
  but not the light particles. For example, the production of He-4 from Fe-56 at 14 MeV is much too low with JEFF-4.0.
- **No uncertainties.** NIS does not use the uncertainties of the nuclear data.

[Benchmarks](benchmarks.md) compares NIS with measurements.
