# Diphtheria Transmission Dynamics and the Impact of Vaccination

This repository contains the **R implementation** of the numerical simulations from my 2024 undergraduate B.Sc. Mathematics thesis at Adekunle Ajasin University:  
*Diphtheria Transmission Dynamics and the Impact of Vaccination: Modelling, Analysis and Simulations.*

## Model Overview
The deterministic SVEIR model partitions the population into five compartments:
- `S`: Susceptible individuals
- `V`: Vaccinated individuals
- `E`: Exposed individuals
- `I`: Infectious individuals
- `R`: Recovered individuals

The force of infection is given by `f = beta * I / N`, where `N = S + V + E + I + R`.

## Parameter Values
| Parameter | Value | Description |
|---|---:|---|
| `Lambda` | 0.42 | Recruitment rate (individuals/day) |
| `beta` | 0.75 | Transmission rate |
| `rho` | 0.002 | Waning vaccination rate |
| `epsilon` | 0.01 | Baseline vaccination rate |
| `sigma` | 0.30 | Progression rate from exposed to infectious |
| `delta` | 0.015 | Disease-induced mortality rate |
| `theta` | 0.12 | Recovery rate |
| `tau` | 0.85 | Vaccine efficacy |
| `mu` | 0.000042 | Natural mortality rate |

**Initial conditions:** `S(0) = 6650`, `V(0) = 3000`, `E(0) = 200`, `I(0) = 100`, and `R(0) = 50` ($N(0) = 10,000$).  
**Simulation horizon:** Days `0` to `100`, evaluating vaccination rates $\epsilon \in \{0.01, 0.05, 0.10, 0.15, 0.20\}$.

## Requirements
R with the following packages:
- `deSolve`
- `ggplot2`
- `reshape2`

## Running the Simulation
1. Open `diphtheria_sveir_model.R` in RStudio.
2. Set your working directory to the repository folder.
3. Run the script to generate the numerical output tables (`.csv`) and population/vaccination scenario plots (`.png`).

## Author
**Mujeeb Olawale Asifat**  
B.Sc. (Hons.) Mathematics, Adekunle Ajasin University
