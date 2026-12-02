"""Reproducible sample-level MIMO-OFDM link simulation. See README.txt."""
from __future__ import annotations

import argparse
import csv
import json
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np

from profiles import PROFILES


@dataclass
class Config:
    nt: int = 2
    nr: int = 2
    nfft: int = 128
    cp: int = 32
    guard: int = 8
    qam: int = 4
    spacing_hz: float = 30000.0
    carrier_hz: float = 3.5e9
    delay_spread_ns: float = 100.0
    data_symbols: int = 8
    sinusoids: int = 32
    frames: int = 30
    seed: int = 2026
    csi: str = "perfect"


def validate_config(c: Config) -> None:
    """Reject configurations that cannot support the requested link."""
    for name in ("nt", "nr", "nfft", "data_symbols", "sinusoids", "frames"):
        if getattr(c, name) < 1:
            raise ValueError(f"{name} must be positive")
    if c.nr < c.nt:
        raise ValueError("ZF spatial multiplexing requires nr >= nt")
    if not 0 <= c.cp <= c.nfft or not 0 <= c.guard < c.nfft // 2 - 1:
        raise ValueError("Require 0 <= cp <= nfft and a guard leaving active tones")
    if c.qam not in (4, 16, 64, 256):
        raise ValueError("qam must be 4, 16, 64, or 256")
    if not all(np.isfinite(v) for v in (c.spacing_hz, c.carrier_hz, c.delay_spread_ns)):
        raise ValueError("Physical parameters must be finite")
    if c.spacing_hz <= 0 or c.carrier_hz <= 0 or c.delay_spread_ns < 0:
        raise ValueError("Frequencies must be positive; delay spread nonnegative")
    if c.csi not in ("perfect", "pilot"):
        raise ValueError("csi must be perfect or pilot")


def active_subcarriers(c: Config) -> np.ndarray:
    """Return FFT-order occupied bins, excluding DC and edge guards."""
    signed = np.arange(-(c.nfft // 2) + c.guard, (c.nfft + 1) // 2 - c.guard)
    return signed[signed != 0] % c.nfft


def qam_constellation(order: int) -> tuple[np.ndarray, np.ndarray]:
    """Return unit-energy square QAM points and their Gray-coded bit labels."""
    if order not in (4, 16, 64, 256):
        raise ValueError("Unsupported square QAM order")
    side = int(np.sqrt(order))
    width = int(np.log2(side))
    points, labels = [], []
    for i in range(side):
        for q in range(side):
            gray_i, gray_q = i ^ (i >> 1), q ^ (q >> 1)
            label = (gray_i << width) | gray_q
            points.append(complex(2 * i - side + 1, 2 * q - side + 1))
            labels.append([(label >> b) & 1 for b in range(2 * width - 1, -1, -1)])
    return np.asarray(points) / np.sqrt(2 * (order - 1) / 3), np.asarray(labels, dtype=np.uint8)


def qam_modulate(bits: np.ndarray, order: int) -> np.ndarray:
    """Map a final axis of log2(order) bits to Gray-labeled QAM points."""
    points, labels = qam_constellation(order)
    width = labels.shape[1]
    weights = 1 << np.arange(width - 1, -1, -1)
    if bits.shape[-1] != width or np.any((bits != 0) & (bits != 1)):
        raise ValueError("Invalid bit labels")
    lookup = np.empty(order, dtype=complex)
    lookup[labels @ weights] = points
    return lookup[bits @ weights]


def qam_demodulate(symbols: np.ndarray, order: int) -> np.ndarray:
    """Slice symbols to nearest unit-energy QAM points and return bits."""
    points, labels = qam_constellation(order)
    indices = np.argmin(np.abs(symbols[..., None] - points) ** 2, axis=-1)
    return labels[indices]


def ofdm_modulate(grid: np.ndarray, cp: int) -> np.ndarray:
    """Unitary IFFT and CP insertion; grid shape is (symbols, FFT bins, nt)."""
    useful = np.fft.ifft(grid, axis=1, norm="ortho")
    blocks = np.concatenate((useful[:, -cp:, :], useful), axis=1) if cp else useful
    return blocks.reshape(-1, grid.shape[-1])


def ofdm_demodulate(samples: np.ndarray, nfft: int, cp: int) -> np.ndarray:
    """Split a waveform into blocks, discard CP, and take unitary FFTs."""
    blocks = samples.reshape(-1, nfft + cp, samples.shape[-1])
    return np.fft.fft(blocks[:, cp:, :], axis=1, norm="ortho")


def delay_filters(profile: str, c: Config) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Scale TDL delays and build causal, energy-normalized fractional-delay FIRs."""
    delays, powers_db = PROFILES[profile]
    delays = np.asarray(delays) * c.delay_spread_ns * 1e-9
    powers = 10 ** (np.asarray(powers_db) / 10)
    powers /= powers.sum()
    samples = delays * c.nfft * c.spacing_hz
    # Nine-tap Hann-windowed sinc, shifted by four samples for causality.
    half = 4
    length = int(np.floor(samples.max())) + 2 * half + 1
    filters = np.zeros((len(delays), length))
    offsets = np.arange(-half, half + 1)
    for l, delay in enumerate(samples):
        base = int(np.floor(delay))
        frac = delay - base
        kernel = np.sinc(offsets - frac) * np.hanning(2 * half + 1)
        kernel /= np.linalg.norm(kernel)
        filters[l, base:base + len(kernel)] = kernel
    return delays, powers, filters


def jakes_fading(count: int, nr: int, nt: int, fd: float, fs: float,
                 waves: int, rng: np.random.Generator, los: bool = False) -> np.ndarray:
    """Generate unit-power Gaussian finite-Jakes fading, or a specular LOS wave."""
    t = np.arange(count) / fs
    if los:
        # Rank-one LOS array response with independent random antenna phases.
        phase = rng.uniform(0, 2 * np.pi, (nr, 1)) + rng.uniform(0, 2 * np.pi, (1, nt))
        return np.exp(1j * (2 * np.pi * .7 * fd * t[:, None, None] + phase))
    angles = 2 * np.pi * (np.arange(waves) + rng.uniform()) / waves
    frequencies = fd * np.cos(angles)
    amplitudes = (rng.standard_normal((waves, nr * nt)) +
                  1j * rng.standard_normal((waves, nr * nt))) / np.sqrt(2 * waves)
    oscillators = np.exp(2j * np.pi * t[:, None] * frequencies)
    return (oscillators @ amplitudes).reshape(count, nr, nt)


def apply_channel(tx: np.ndarray, profile: str, speed_kmh: float, c: Config,
                  rng: np.random.Generator) -> tuple[np.ndarray, np.ndarray]:
    """Filter the continuous frame through time-varying MIMO taps; retain exact diagonal CSI."""
    _, powers, filters = delay_filters(profile, c)
    memory = filters.shape[1] - 1
    if c.cp < memory:
        raise ValueError(f"CP {c.cp} is shorter than FIR memory {memory}; increase --cp")
    fs = c.nfft * c.spacing_hz
    fd = speed_kmh / 3.6 * c.carrier_hz / 299792458.0
    count = len(tx)
    blocks = count // (c.nfft + c.cp)
    rx = np.zeros((count, c.nr), dtype=complex)
    diagonal = np.zeros((blocks, c.nfft, c.nr, c.nt), dtype=complex)
    for l, (power, kernel) in enumerate(zip(powers, filters)):
        fading = np.sqrt(power) * jakes_fading(
            count, c.nr, c.nt, fd, fs, c.sinusoids, rng,
            los=(profile in ("D", "E") and l == 0))
        delayed = np.stack([np.convolve(tx[:, s], kernel)[:count] for s in range(c.nt)], axis=-1)
        rx += np.einsum("nrt,nt->nr", fading, delayed)
        mean = fading.reshape(blocks, c.nfft + c.cp, c.nr, c.nt)[:, c.cp:].mean(axis=1)
        folded = np.zeros(c.nfft)
        np.add.at(folded, np.arange(len(kernel)) % c.nfft, kernel)
        response = np.fft.fft(folded)
        diagonal += mean[:, None] * response[None, :, None, None]
    return rx, diagonal


def add_awgn(signal: np.ndarray, variance: float, rng: np.random.Generator) -> np.ndarray:
    """Add circular complex Gaussian noise with E[|w|^2] = variance."""
    noise = rng.standard_normal(signal.shape) + 1j * rng.standard_normal(signal.shape)
    return signal + np.sqrt(variance / 2) * noise


def estimate_channel(pilot_rx: np.ndarray, nt: int, energy: float) -> np.ndarray:
    """LS channel estimate from nt sequential, single-antenna OFDM pilot symbols."""
    return np.stack([pilot_rx[t] / np.sqrt(energy) for t in range(nt)], axis=-1)


def equalize(received: np.ndarray, channel: np.ndarray, noise_variance: float,
             energy: float, method: str) -> tuple[np.ndarray, np.ndarray]:
    """Apply per-tone ZF/MMSE; return raw estimates and gain-corrected decisions."""
    if method == "ZF":
        weights = np.linalg.pinv(channel, rcond=1e-12)
    elif method == "MMSE":
        hermitian = channel.conj().swapaxes(-1, -2)
        gram = hermitian @ channel
        weights = np.linalg.solve(gram + (noise_variance / energy) * np.eye(channel.shape[-1]), hermitian)
    else:
        raise ValueError("method must be ZF or MMSE")
    raw = np.einsum("...tr,...r->...t", weights, received)
    gain = np.diagonal(weights @ channel, axis1=-2, axis2=-1)
    corrected = np.divide(raw, gain, out=np.zeros_like(raw), where=np.abs(gain) > 1e-12)
    return raw, corrected


def simulate_point(c: Config, profile: str, speed: float, snr_db: float) -> list[dict]:
    """Run paired ZF/MMSE Monte Carlo trials at one channel/speed/SNR point."""
    validate_config(c)
    if profile not in PROFILES or not np.isfinite(speed) or speed < 0 or not np.isfinite(snr_db):
        raise ValueError("Unknown profile or invalid speed/SNR")
    # Reset per point: common data, channel, and normalized noise across SNRs/speeds.
    data_rng, channel_rng, noise_rng = [np.random.default_rng(s) for s in np.random.SeedSequence(c.seed).spawn(3)]
    active = active_subcarriers(c)
    width = int(np.log2(c.qam))
    energy = 1 / c.nt  # Fixed total transmit energy per occupied subcarrier.
    variance = energy * 10 ** (-snr_db / 10)
    pilots = c.nt if c.csi == "pilot" else 0
    stats = {m: dict(bit_errors=0, symbol_errors=0, squared_error=0.0) for m in ("ZF", "MMSE")}
    for _ in range(c.frames):
        bits = data_rng.integers(0, 2, (c.data_symbols, len(active), c.nt, width), dtype=np.uint8)
        symbols = np.sqrt(energy) * qam_modulate(bits, c.qam)
        grid = np.zeros((pilots + c.data_symbols, c.nfft, c.nt), dtype=complex)
        grid[pilots:, active, :] = symbols
        for t in range(pilots):
            grid[t, active, t] = np.sqrt(energy)
        tx = ofdm_modulate(grid, c.cp)
        clean, true_channel = apply_channel(tx, profile, speed, c, channel_rng)
        received = ofdm_demodulate(add_awgn(clean, variance, noise_rng), c.nfft, c.cp)
        if pilots:
            estimate = estimate_channel(received[:pilots, active], c.nt, energy)
            channel = np.broadcast_to(estimate, (c.data_symbols,) + estimate.shape)
        else:
            channel = true_channel[:, active]
        for method in stats:
            raw, decisions = equalize(received[pilots:, active], channel, variance, energy, method)
            recovered = qam_demodulate(decisions / np.sqrt(energy), c.qam)
            stats[method]["bit_errors"] += int(np.count_nonzero(recovered != bits))
            stats[method]["symbol_errors"] += int(np.count_nonzero(np.any(recovered != bits, axis=-1)))
            stats[method]["squared_error"] += float(np.sum(np.abs(raw - symbols) ** 2))
    total_symbols = c.frames * c.data_symbols * len(active) * c.nt
    rows = []
    for method, values in stats.items():
        rows.append(dict(profile=profile, speed_kmh=speed, snr_db=snr_db, csi=c.csi,
                         equalizer=method, bit_errors=values["bit_errors"],
                         total_bits=total_symbols * width, symbol_errors=values["symbol_errors"],
                         total_symbols=total_symbols, ber=values["bit_errors"] / (total_symbols * width),
                         ser=values["symbol_errors"] / total_symbols,
                         mse=values["squared_error"] / total_symbols))
    return rows


def save_results(rows: list[dict], c: Config, output: Path, settings: dict) -> None:
    """Write raw error counts, metrics, settings, and BER/SER/MSE plots."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    output.mkdir(parents=True, exist_ok=True)
    with (output / "results.csv").open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    metadata = dict(config=asdict(c), sweep=settings, numpy_version=np.__version__,
                    snr_definition="Per-stream Es/N0; Es=1/nt; unitary FFT; total occupied-tone energy=1",
                    zero_error_note="Zero observed errors is not proof of zero BER; plot uses 0.5/total_bits floor",
                    uncertainty_note="Bits within fading frames are correlated; counts are provided, no binomial confidence claim")
    (output / "config.json").write_text(json.dumps(metadata, indent=2), encoding="utf-8")
    for metric in ("ber", "ser", "mse"):
        fig, ax = plt.subplots(figsize=(9, 5.5))
        groups = sorted({(r["profile"], r["speed_kmh"], r["equalizer"]) for r in rows})
        for profile, speed, method in groups:
            selected = sorted((r for r in rows if (r["profile"], r["speed_kmh"], r["equalizer"]) ==
                               (profile, speed, method)), key=lambda r: r["snr_db"])
            denominator = "total_bits" if metric == "ber" else "total_symbols"
            y = [max(r[metric], .5 / r[denominator]) if metric != "mse" else max(r[metric], 1e-16) for r in selected]
            ax.semilogy([r["snr_db"] for r in selected], y, "o-" if method == "MMSE" else "s--",
                        label=f"TDL-{profile}, {speed:g} km/h, {method}")
        ax.set(xlabel="Per-stream Es/N0 (dB)", ylabel=metric.upper(),
               title=f"{c.nt} x {c.nr} MIMO-OFDM, {c.qam}-QAM, {c.csi} CSI")
        ax.grid(True, which="both", alpha=.3)
        ax.legend(fontsize=8)
        if metric != "mse":
            fig.text(.5, .015, "Zero-error points shown at 0.5 / trial count; see CSV for exact values.", ha="center", fontsize=8)
        fig.tight_layout(rect=(0, .035, 1, 1))
        fig.savefig(output / f"{metric}_vs_snr.png", dpi=160)
        plt.close(fig)


def parse_args() -> argparse.Namespace:
    """Read simulation configuration and sweep values from the command line."""
    parser = argparse.ArgumentParser(description=__doc__)
    defaults = Config()
    for name in ("nt", "nr", "nfft", "cp", "guard", "qam", "data_symbols", "sinusoids", "frames", "seed"):
        parser.add_argument("--" + name.replace("_", "-"), type=int, default=getattr(defaults, name))
    for name in ("spacing_hz", "carrier_hz", "delay_spread_ns"):
        parser.add_argument("--" + name.replace("_", "-"), type=float, default=getattr(defaults, name))
    parser.add_argument("--csi", choices=["perfect", "pilot"], default="perfect")
    parser.add_argument("--profiles", choices=list(PROFILES), nargs="+", default=["A"])
    parser.add_argument("--speeds", type=float, nargs="+", default=[0, 30, 60, 90, 120])
    parser.add_argument("--snr-db", type=float, nargs="+", default=[-5, 0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60])
    parser.add_argument("--output", type=Path, default=Path(__file__).resolve().parent / "results")
    return parser.parse_args()


def main() -> None:
    """Execute all requested channel/speed/SNR combinations and save results."""
    args = parse_args()
    c = Config(**{name: getattr(args, name) for name in Config.__dataclass_fields__})
    validate_config(c)
    rows = []
    for profile in args.profiles:
        for speed in args.speeds:
            for snr in args.snr_db:
                result = simulate_point(c, profile, speed, snr)
                rows.extend(result)
                print(f"{profile} | {speed:g} km/h | {snr:g} dB | " +
                      " | ".join(f"{r['equalizer']} BER={r['ber']:.5g}" for r in result), flush=True)
    save_results(rows, c, args.output, dict(profiles=args.profiles, speeds=args.speeds, snr_db=args.snr_db))
    print(f"Saved results to {args.output.resolve()}")


if __name__ == "__main__":
    main()
