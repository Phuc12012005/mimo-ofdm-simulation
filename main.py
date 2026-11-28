import numpy as np
import commpy as cpy

def OFDM_modulator (data_tx, N_FFT, G):
    num_of_subcarriers = len(data_tx)
    # Điền 0 vào các bin FFT không mang ký hiệu QAM.
    x = np.concatenate([data_tx, np.zeros(N_FFT-num_of_subcarriers, dtype=complex)])
    # Đổi sang miền thời gian rồi chép G mẫu cuối lên đầu làm tiền tố lặp (CP).
    a = np.fft.ifft(x, n=N_FFT)
    y = np.concatenate([a[N_FFT-G:N_FFT], a])
    return y
def OFDM_demodulator(y, N_FFT, G, num_of_subcarriers):
    # Bỏ G mẫu CP rồi dùng FFT để trở lại miền tần số.
    y_remove_guard_interval = y[G:G+N_FFT]
    Y = np.fft.fft(y_remove_guard_interval, n=N_FFT)
    # Lấy lại các bin chứa ký hiệu QAM theo cách bộ phát đã xếp dữ liệu.
    data_rx = Y[:num_of_subcarriers]
    return data_rx

def main():
    # Tham số OFDM: kích thước FFT, độ dài CP (mẫu) và chu kỳ lấy mẫu (giây).
    N_FFT = 1024
    G = 72
    T_a = 32.55*10**(-9)
    num_of_ofdm_sym = 100
    # Mỗi khối OFDM dùng N_FFT bin, mỗi bin mang một ký hiệu 16-QAM gồm 4 bit.
    # 100 khối cần 409.600 bit, tương ứng 102.400 ký hiệu QAM.
    source_length = num_of_ofdm_sym*N_FFT*4

    bits = np.random.randint(2, size=source_length)
    # Ánh xạ mỗi nhóm 4 bit thành một ký hiệu phức 16-QAM.
    qam16 = cpy.QAMModem(16)
    source_symbols = qam16.modulate(bits)

    # Mỗi hàng chứa các ký hiệu QAM của một khối OFDM.
    tx_qam_blocks = source_symbols.reshape(num_of_ofdm_sym, N_FFT)

    # Phát từng khối bằng IFFT và thêm CP.
    tx_blocks = []
    for i in range(num_of_ofdm_sym):
        tx_block = OFDM_modulator(tx_qam_blocks[i], N_FFT, G)
        tx_blocks.append(tx_block)

    # Đầu thu nhận trực tiếp từng khối đã phát, bỏ CP rồi thực hiện FFT.
    rx_qam_blocks = []
    for i in range(num_of_ofdm_sym):
        rx_qam_block = OFDM_demodulator(tx_blocks[i], N_FFT, G, N_FFT)
        rx_qam_blocks.append(rx_qam_block)

    rx_symbols = np.concatenate(rx_qam_blocks)

    # Tính SER bằng cách chọn điểm 16-QAM gần nhất.
    constellation = qam16.constellation
    symbol_errors = 0
    for i in range(len(source_symbols)):
        distances = np.abs(constellation - rx_symbols[i])
        detected_symbol = constellation[np.argmin(distances)]
        if detected_symbol != source_symbols[i]:
            symbol_errors += 1

    ser = symbol_errors / len(source_symbols)
    print(f"SER theo chòm sao = {ser:.6g} ({symbol_errors}/{len(source_symbols)} ký hiệu sai)")

if __name__ == "__main__":
    main()
