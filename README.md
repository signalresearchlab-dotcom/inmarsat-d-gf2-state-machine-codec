# Inmarsat-D / D+ (1537.996 MHz) GF(2) State-Machine Codec & Reed-Solomon RS(31,15) Engine

An industrial-grade Python implementation for Inmarsat-D / D+ L-Band geostationary satellite frames featuring a minimal-weight GF(2) affine tail generator (0/480 bit errors across all six 160-bit frames), GF(2^5) Reed-Solomon RS(31,15) Galois-field primitives, automated unit tests, and diagnostic diagrams.

## Visual Summary & Verification Plots

### 1. GF(2) Generator Matrix & Tap-Coupling Heatmap
![GF(2) Generator Heatmap](results/01_gf2_generator_heatmap.png)

### 2. Two-Phase State-Machine Mode Latch & Error Verification
![State Machine Mode Latch](results/02_state_machine_mode_latch.png)

### 3. Per-Symbol Bit Diffusion & Hamming Profile
![Bit Diffusion Profile](results/03_bit_diffusion_hamming_profile.png)

## Key Engineering Specifications
* **Deterministic Affine Tail Closure:** Reconstructs all 80 tail bits (bits 80..159) from the 80-bit header (bits 0..79) via minimal-weight taps [5, 8, 11, 12, 48] with 0/80 bit errors across every verified frame window.
* **Two-Phase State Machine:** Captures the slot-106 transition from Active Traffic (b[5]=0, b[10]=1) to Locked Beacon Phase (b[5]=1, b[10]=0).
* **Reed-Solomon RS(31,15):** GF(2^5) Galois-field arithmetic using primitive polynomial x^5 + x^2 + 1 (0x25).

## Quickstart & Verification
Run `python3 scripts/inmarsat_d_codec.py` to generate the verification report and plots, and `python3 -m unittest discover -s tests -v` to run the test suite.

---

## Author & License

- **Author:** Shahnawaz Khurram — Principal RF & DSP Engineer
- **Organization:** [Signal Research Lab](https://github.com/signalresearchlab-dotcom)
- **License:** MIT License (`Copyright (c) 2026 Shahnawaz Khurram — Signal Research Lab`)

## Consulting, Custom R&D & Collaboration

![Signal Research Lab — Consulting & Collaboration](https://raw.githubusercontent.com/signalresearchlab-dotcom/inmarsat-d-gf2-state-machine-codec/main/SIGNAL_RESEARCH_LAB_SERVICES.png)
