# Simulate MIMO-OFDM system

The objective of this project is to simulate a **MIMO-OFDM system** over a **multipath fading channel** (including Doppler effect and multipath fading based on 5G channel parameters), using **ZF (Zero-Forcing)** and **MMSE (Minimum Mean Square Error)** equalizers.
## 5G NR OFDM Simulation Parameters (μ = 1)

| Parameter | Symbol | Formula | Value |
| :--- | :--- | :--- | :--- |
| Numerology | μ | — | 1 |
| Subcarrier spacing | Δf | 2^μ × 15 kHz | 30 kHz |
| Bandwidth | B | — | 20 MHz |
| FFT size | N_FFT | Power of 2 | 1024 |
| Sampling interval | T_s | 1 / (N_FFT × Δf) | 32.55 ns |
| Guard interval length | T_G | ~6.67% × T_u | 2.34 µs |
| Guard interval length in samples | G | T_G / T_s | 72 |
| Total OFDM symbol duration | T_sym | T_u + T_G | 35.67 µs |

## How to use this repo

### 1. Clone repo:

```bash
git clone 
```

### 2. Create and activate virtual env

Windows (CMD):

```bash
venv\Scripts\activate.bat
```
Windows (PowerShell):

```bash
venv\Scripts\Activate.ps1
```
### 3. Install dependencies:

```bash
pip install -r requirements.txt
```

