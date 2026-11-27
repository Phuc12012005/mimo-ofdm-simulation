import numpy as np
import commpy as cpy

def OFDM_modulator (data_tx, N_FFT, G):
    num_of_subcarriers = len(data_tx)
    x = np.concatenate([data_tx, np.zeros(N_FFT-num_of_subcarriers, dtype=complex)])
    a = np.fft.ifft(x, n=N_FFT)
    y = np.concatenate([a[N_FFT-G:N_FFT], a])
    return y
def OFDM_demodulator(y, N_FFT, G, num_of_subcarriers):
    y_remove_guard_interval = y[G:G+N_FFT]
    Y = np.fft.fft(y_remove_guard_interval, n=N_FFT)
    data_rx = Y[:num_of_subcarriers]
    return data_rx

def main():
    N_FFT = 1024
    G = 72
    T_s = 32.55*10^(-9)
    num_of_ofdm_sym = 100
    source_length = num_of_ofdm_sym*N_FFT

    bits = np.random.randint(2, size=source_length)
    qam16 = cpy.QAMModem(16)
    source_symbols = qam16.modulate(bits)

    



if __name__ == "__main__":
    main()