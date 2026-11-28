# Simulate MIMO-OFDM system

The objective of this project is to simulate a **MIMO-OFDM system** over a **multipath fading channel** (including Doppler effect and multipath fading based on 5G channel parameters), using **ZF (Zero-Forcing)** and **MMSE (Minimum Mean Square Error)** equalizers.
## 5G NR OFDM Simulation Parameters

| Parameter | Symbol | Formula | Value |
| :--- | :--- | :--- | :--- |
| Subcarrier spacing | Δf | - | 30 kHz |
| Bandwidth | B | — | 20 MHz |
| FFT size | N_FFT | Power of 2 | 1024 |
| Sampling interval | T_a | 1 / (N_FFT × Δf) | 32.55 ns |
| Guard interval length | T_G | ~6.67% × T_u | 2.34 µs |
| Guard interval length in samples | G | T_G / T_s | 72 |
| Total OFDM symbol duration | T_s | T_u + T_G | 35.67 µs |

## How to use this repo

[Tài liệu bàn giao OFDM](OFDM_HANDOFF.md)

### 1. Clone repo:

```bash
git clone https://github.com/Phuc12012005/mimo-ofdm-simulation.git
```

### 2. Create and activate virtual env

### 3. Install dependencies:

```bash
pip install -r requirements.txt
```

