# DMFT Study of Bad-Metal Behavior in Organic Material

ref: arXiv:2601.09420

In this repo, we compute resistivity curves as a function of temperature of the organic 
material κ-\[(BEDT-STF)_x (BEDT-TTF)_\{1−x\}\]_2 Cu_2 (CN)_3 with DMFT+NRG. 
We solve the DMFT self-concistency loop with the density of states (DOS) corresponding to a 
triangular lattice with anisotropic coupling t'=0.83t in the b direction 
(10.1103/physrevlett.103.067004).

Qualitatively, the resistivity curves on the triangular lattice are the same compred to the
simpler Bethe lattice. Quantitavely, the intercation parameter and temperature range need 
to be adjusted for the triangular DOS, since metal insulator transition moves. Moreover, 
two van Hove singularities drastically change the shape of the spectral functions.

The repo contains julia code using AutoBZ.jl, that is purely to double check the analytic 
form of the DOS and transport function. The DMFT self-concistency loop and NRG impurity 
solver is implemented in Matlab using MuNRG. The plots are also generated using Matlab.


