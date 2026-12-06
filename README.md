# SINDy-MHE for a Hydraulically Actuated Four-Bar Mechanism

## Overview

This repository contains the implementation and research results for applying a combined Sparse Identification of Nonlinear Dynamics (SINDy) and Moving Horizon Estimation (MHE) framework to a hydraulically actuated four-bar mechanism.

The project investigates data-driven nonlinear system identification and online state and parameter estimation for a complex hydromechanical system.

The objective is to identify an interpretable mathematical model from simulated time-series data using SINDy and subsequently employ MHE for online estimation under noisy and partially observable conditions.

<p align="center">
  <img src="figures/Four_Bar.png" width="700">
</p>

<p align="center">
  <em>Figure 1. Hydraulically Actuated Four Bar Mechanism.</em>
</p>

<p align="center">
  <img src="figures/Hydraulic_circuit.png" width="700">
</p>

<p align="center">
  <em>Figure 2. Hydraulic Circuit Used</em>
</p>

## Objectives

- Develop a nonlinear dynamical model of a hydraulically actuated four-bar mechanism.
- Generate simulation data under different operating conditions.
- Identify governing system dynamics using SINDy.
- Implement MHE for online state and parameter estimation.
- Evaluate estimation performance under measurement noise and model uncertainty.
- Investigate the generalization capability of the identified model across different operating conditions.

## System Description

The investigated system consists of a hydraulically actuated four-bar mechanism with coupled mechanical and hydraulic dynamics.

The system involves:
- Multibody mechanical dynamics.
- Hydraulic pressure dynamics.
- Actuator and valve dynamics.
- Nonlinear coupling between mechanical and hydraulic subsystems.

The model captures the interaction between hydraulic actuation and the motion of the four-bar mechanism.

## Methodology

### 1. Nonlinear System Simulation

The hydraulic four-bar mechanism is simulated to generate time-series data under different operating conditions and input trajectories.

### 2. Sparse Identification of Nonlinear Dynamics (SINDy)

SINDy is used to identify a sparse and interpretable representation of the nonlinear system dynamics from simulated data.

<p align="center">
  <img src="figures/SINDy_result.png" width="700">
</p>

<p align="center">
  <em>Figure 2. SINDy Result</em>
</p>

### 3. Moving Horizon Estimation (MHE)

An optimization-based MHE framework is implemented to estimate system states and unknown parameters using measurement data and the identified model.

<p align="center">
  <img src="figures/MHE_result.png" width="700">
</p>

<p align="center">
  <em>Figure 2. MHE Result</em>
</p>

### 4. Performance Evaluation

The framework is evaluated by comparing estimated and reference trajectories and analysing its performance under different operating conditions and measurement uncertainties.

## Tools and Technologies

- MATLAB
- Python
- CasADi
- IPOPT
- Numerical simulation
- Nonlinear system identification
- Moving Horizon Estimation
- Multibody dynamics
- Numerical optimization

## Key Research Areas

- Nonlinear dynamical systems
- Hydraulic actuation systems
- Data-driven system identification
- Online state and parameter estimation
- Optimization-based estimation
- Model generalization and uncertainty


## Academic Work

This project is based on my MSc thesis:

[Sparse Identification and Parameter Estimation of Nonlinear Dynamical Systems using SINDy-MHE Framework](https://urn.fi/URN:NBN:fi-fe2026052151725)

## MATLAB Code

Run the *four_bar_final_code.m*
