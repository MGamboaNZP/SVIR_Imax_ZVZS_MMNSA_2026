# SVIR_Imax_ZVZS_MMNSA_2026

MATLAB scripts for computing peak infection size distribution ($I_{max}$) and joint final size mass functions ($Z^S$, $Z^V$) in a stochastic SVIR model, based on Gamboa Pérez, M. (2026). Stochastic analysis of epidemic size and peak infection in an SVIR model with imperfect vaccine and external source of infection. *Mathematical Modelling and Numerical Simulation with Applications*.

## Overview

This repository hosts the official computational routines developed within an absorbing, continuous-time, three-dimensional Markov chain framework mimicking a Susceptible-Vaccinated-Infected-Recovered (SVIR) layout with an imperfect vaccine ($h$) and an external source of infection ($\xi$).

## File Descriptions

1. `ZENODO_max_svir.m`: Computes the exact probability distribution, expected value, and variance of the peak infection size ($I_{max}$). It incorporates a memory-optimized `matfile` structure to handle high-dimensional matrices safely on any computer hardware.
2. `ZENODO_Total_size_svir.m`: Computes the joint probability mass function of the final epidemic size partitioned by source compartment (Susceptible $Z^S$ and Vaccinated $Z^V$), alongside their corresponding marginal distributions.

## Requirements & Usage

- **Software:** MATLAB (R2018a or newer recommended).

### Example: Running the Peak Infection Distribution
```matlab
% Define parameters
N = 30; v0 = 10; s0 = 19; i0 = 1;
beta = 1.2; gamma = 0.4; xi = 0.02; h = 0.3;

% Execute the routine
[Distribution, Expectation, Variance] = ZENODO_max_svir(N, v0, s0, i0, beta, gamma, xi, h);
