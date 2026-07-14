# Zak-OTFS Delay-Doppler Channel Simulation (MATLAB)

A collection of MATLAB simulations exploring Zak-OTFS (Orthogonal Time Frequency Space) modulation in the delay-Doppler (DD) domain — comparing it against classical TDM/FDM waveforms, quantifying the impact of fractional (non-integer) delay-Doppler channel taps, and visualizing energy leakage across the DD grid.

## Overview

OTFS modulates data directly in the delay-Doppler domain rather than the time-frequency domain, which can make it more robust to high-mobility, doubly-dispersive channels. This project implements the core DD-domain signal processing building blocks from scratch (twisted convolution, effective channel matrix construction, MMSE equalization) and uses them to study three questions:

1. How does Zak-OTFS's BER performance compare to TDM and FDM under the same multipath channel?
2. How much does BER degrade when channel delay/Doppler taps are fractional (i.e., don't land exactly on a DD grid bin) rather than integer?
3. How does signal energy from a fractional-tap path "bleed" into neighboring delay/Doppler bins, and how does that leakage depend on the fractional offset?

## Repository Structure

```
OTFSvFDMvTDM.m         # BER comparison: Zak-OTFS vs TDM vs FDM over a multipath DD channel
IDDvFDD.m               # BER comparison: Integer-tap vs Fractional-tap delay-Doppler channels
FDelayDopplermodel.m    # Energy-bleed analysis for fractional delay and Doppler offsets
```

### `OTFSvFDMvTDM.m`
Simulates a 6-path multipath delay-Doppler channel and compares end-to-end QPSK BER performance across three schemes — TDM, FDM, and Zak-OTFS (15 kHz subcarrier spacing) — using MMSE equalization at each stage (time domain, frequency domain, and delay-Doppler domain respectively). Includes explicit construction of the DFT-based time/frequency transform matrices and the delay-Doppler-domain twisted convolution used to model the channel.

### `IDDvFDD.m`
Compares BER performance when a single-path channel has **integer** delay-Doppler taps versus **fractional** taps (offset by 0.5 bins in both delay and Doppler). Builds the fractional channel using sinc (delay) and Dirichlet-kernel (Doppler) spreading, constructs the full effective channel matrix, and applies MMSE equalization to recover QPSK symbols, reporting the SNR-dependent BER penalty incurred by fractional taps.

### `FDelayDopplermodel.m`
A standalone analysis (and visualization) of how a single fractional-delay, fractional-Doppler path spreads its energy across neighboring DD grid bins. Computes per-bin energy percentages using sinc² (delay) and squared Dirichlet kernel (Doppler) spreading, ranks the top-energy bins in the combined 2D grid, and plots how "nearest-bin" energy capture varies with fractional offset — including 2D heatmap and 3D surface visualizations.

## Key Concepts Demonstrated

- Zak-OTFS delay-Doppler domain signal modeling and twisted convolution
- Effective channel matrix construction for DD-domain equalization
- MMSE equalization and QPSK modulation/demodulation
- Fractional vs. integer delay-Doppler tap modeling (sinc and Dirichlet-kernel spreading)
- BER performance analysis across SNR for competing modulation schemes (OTFS, TDM, FDM)
- Energy leakage / spreading analysis in the delay-Doppler grid

## Requirements

- MATLAB (no additional toolboxes required beyond base MATLAB; uses `dftmtx`, `sinc`, standard linear algebra)

## Usage

Each script is self-contained — open and run directly in MATLAB:

```matlab
OTFSvFDMvTDM       % BER: OTFS vs TDM vs FDM
IDDvFDD            % BER: Integer vs Fractional DD taps
FDelayDopplermodel % Energy-bleed visualization for fractional taps
```

Each script prints progress/results to the console and generates plots (BER curves or energy-spread visualizations) at the end of the run.
