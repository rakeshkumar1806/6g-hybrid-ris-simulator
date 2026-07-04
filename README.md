# 6G Sub-THz Hybrid RIS City Simulator

This repository contains the source code for the **6G Sub-THz Hybrid RIS City Simulator** — a highly advanced, system-level simulation environment bridging physical layer (PHY) electromagnetic modeling with network layer (MAC/TCP) performance evaluation.

Built on top of **ns-3**, this simulator evaluates the performance of a novel dual-tier Reconfigurable Intelligent Surface (RIS) architecture operating at 140 GHz (Sub-THz).

## 🏆 Key Architectural Innovations

### 1. The "Rakesh Architecture" (Dual-Tier RIS)
To combat severe path loss and Inter-Cell Interference (ICI) at 140 GHz, this simulator introduces a dual-ring RIS deployment strategy:
- **Inner Ring (Passive, Outward-Facing):** Standard passive RIS elements placed close to the base station to extend baseline coverage.
- **Outer Ring (Active AI, Inward-Facing):** AI-driven RIS elements placed near the cell edge facing inward. This creates an electromagnetic "containment zone," catching signals before they bleed into neighboring cells and drastically boosting cell-edge throughput.

### 2. Elite-Level Physics Engine
Unlike standard network simulators that use generic log-distance path loss, this project implements rigorous thermodynamics and electromagnetics:
- **Atmospheric Absorption (ITU-R P.676-12):** Mathematical models for Oxygen ($O_2$) and Water Vapor ($H_2O$) attenuation based on temperature, pressure, and humidity.
- **Rain Attenuation (ITU-R P.838-3):** Explicit modeling of rain fade at 140 GHz.
- **Saleh-Valenzuela (SV) & Jakes Fading:** Multi-path clustering and Doppler shifts based on real-time user mobility.
- **Hardware Impairments:** Explicit modeling of ADC/DAC quantization noise (6-bit ADC constraint), phase noise, and IQ imbalance.

### 3. Predictive AI Mobility Tracking
Because Sub-THz pencil beams suffer from severe misalignment during the 250ms feedback delay (`STALE = 0.250s`), this simulator implements an **Extended Kalman Filter (EKF)**. The EKF predicts future user positions, and a **Contextual Thompson Sampling (MAB)** algorithm optimizes continuous beam selection.

## 📊 Performance Results
Below are the results of the automated radius sweep, comparing the 6G Hybrid RIS architecture against 4G, 5G, and published passive RIS baselines.

![Performance Comparison](output/comparison_all_systems.png)

*(Note: If the image above does not load, please ensure `comparison_all_systems.png` is placed in the `output/` directory)*

## 🚀 Running the Simulation

### Requirements
- **ns-3** (ns-3-dev) installed in `~/ns-3-dev`.
- Python 3 with `numpy` and `matplotlib`.

### Execution
To run a full radius sweep and generate the performance plots:
```bash
python3 scripts/run_sweep.py
```
To run a single instance of the C++ simulation directly:
```bash
./ns3 run "scratch/ris-city --radius=150 --users=60 --time=30 --fast=0 --ris_elements=4096"
```

## 📂 Repository Structure
- `src/ris-city.cc` - The core ns-3 C++ simulation script.
- `scripts/run_sweep.py` - Python automation script for parameter sweeps and plotting.
- `output/` - Generated plots and CSV data.
