# Bàn giao mô phỏng OFDM để tích hợp MIMO-OFDM

Mốc bàn giao của Phúc là commit `6db19f669c588429d1ae2674b0dc70185ef6a3ab` trên nhánh `main`. Chương trình trong [main.py](main.py) kiểm tra chuỗi phát và thu OFDM một luồng bằng cách đưa từng khối phát thẳng vào đầu thu.

## Cài đặt và kiểm tra nối trực tiếp

Chạy từ PowerShell với Python 3.15.0, phiên bản dùng để kiểm tra trong workspace. Nếu đã clone repo, bắt đầu bằng lệnh tạo môi trường ảo trong thư mục repo.

```powershell
git clone --branch main https://github.com/Phuc12012005/mimo-ofdm-simulation.git
cd mimo-ofdm-simulation
python -m venv venv
.\venv\Scripts\python.exe -m pip install -r requirements.txt
.\venv\Scripts\python.exe main.py
```

Danh sách phiên bản nằm trong [requirements.txt](requirements.txt). `main.py` dùng trực tiếp NumPy và `scikit-commpy` (import dưới tên `commpy`).

Kết quả đúng của bài kiểm tra nối trực tiếp là dòng sau, kể cả khi `bits` được tạo ngẫu nhiên ở mỗi lần chạy.

```text
SER theo chòm sao = 0 (0/102400 ký hiệu sai)
```

Kết quả này xác nhận cặp IFFT/FFT và cách xử lý CP, bin dữ liệu và quyết định chòm sao trong phép thử không có kênh hay nhiễu. Khi tích hợp, SER phải được đo từ ký hiệu khôi phục sau kênh và cân bằng. Giá trị khi đó phụ thuộc vào mô hình kênh, mức nhiễu và bộ cân bằng.

## Luồng xử lý trong `main.py`

1. `bits` chứa 409.600 bit ngẫu nhiên. `qam16 = cpy.QAMModem(16)` ánh xạ mỗi nhóm 4 bit thành một ký hiệu phức, tạo `source_symbols` với 102.400 phần tử.
2. `source_symbols.reshape(num_of_ofdm_sym, N_FFT)` tạo `tx_qam_blocks` có kích thước `(100, 1024)`. Hàng `i` là dữ liệu của khối OFDM thứ `i`.
3. `OFDM_modulator` xếp dữ liệu vào các bin FFT, thực hiện IFFT và thêm CP. Mỗi `tx_block` có 1.096 mẫu phức và được thêm vào danh sách `tx_blocks` theo thứ tự phát.
4. Vòng thu gọi `OFDM_demodulator` trên từng khối. Hàm bỏ 72 mẫu CP, thực hiện FFT 1.024 điểm và trả `rx_qam_block` chứa 1.024 bin dữ liệu. Danh sách `rx_qam_blocks` giữ thứ tự khối, sau đó `np.concatenate(rx_qam_blocks)` tạo `rx_symbols` dài 102.400 phần tử.
5. Với từng `rx_symbols[i]`, chương trình tìm điểm gần nhất trong `qam16.constellation` bằng `np.abs` và `np.argmin`. `symbol_errors` đếm số `detected_symbol` khác `source_symbols[i]`. `ser = symbol_errors / len(source_symbols)` là tỷ lệ lỗi ký hiệu.

## Giao diện OFDM và cách xếp bin

| Hàm | Tham số và kích thước | Giá trị trả về |
| --- | --- | --- |
| `OFDM_modulator(data_tx, N_FFT, G)` | `data_tx` là dãy một chiều gồm `K = len(data_tx)` ký hiệu QAM phức, với `K <= N_FFT`. `N_FFT` là số điểm IFFT. `G` là số mẫu CP. | `y` là mảng một chiều dài `N_FFT + G`. |
| `OFDM_demodulator(y, N_FFT, G, num_of_subcarriers)` | `y` là một khối mẫu phức miền thời gian có CP, dài `N_FFT + G` tại giao diện thu. `N_FFT` và `G` dùng cùng giá trị với đầu phát. `num_of_subcarriers` là số bin dữ liệu cần lấy lại, bằng `K` ở đầu phát. | `data_rx` là mảng một chiều dài `num_of_subcarriers`, chứa các bin dữ liệu sau FFT. |

Đầu phát gán dữ liệu vào các bin chỉ số `0` đến `K-1` của `x`, rồi điền 0 vào các bin `K` đến `N_FFT-1`. Code dùng trực tiếp thứ tự bin của NumPy, bắt đầu tại bin 0 (DC). Trong `main()`, `K = N_FFT = 1024` nên cả 1.024 bin mang dữ liệu. Sau IFFT, `a` dài `N_FFT` và `y` ghép `a[N_FFT-G:N_FFT]` trước `a`. Đầu thu lấy `y[G:G+N_FFT]`, tính `Y` bằng FFT và trả `Y[:num_of_subcarriers]` theo đúng cách xếp bin ở đầu phát.

`G = 72` và `T_a = 32.55e-9` giây. `T_a` được khai báo trong `main()` và chưa tham gia phép tính OFDM. Đây là chu kỳ lấy mẫu để đối chiếu khi xây dựng mô hình kênh.

## Ghép mô hình kênh giữa phát và thu

Đặt mô hình kênh sau vòng tạo `tx_blocks` và trước vòng tạo `rx_qam_blocks`. `tx_blocks[i]` hiện chứa `tx_block` của khối `i`, gồm 1.096 mẫu phức đã có CP. Vòng thu hiện gọi `OFDM_demodulator(tx_blocks[i], N_FFT, G, N_FFT)`.

Khi ghép kênh, đối số đầu tiên của `OFDM_demodulator` phải là khối **mẫu thu miền thời gian sau kênh**, vẫn có CP và đã căn biên khối cho phép cắt `y[G:G+N_FFT]`. Có thể lưu các khối này bằng tên mới `rx_blocks`, rồi thay `tx_blocks[i]` tại lời gọi bằng `rx_blocks[i]` cho trường hợp một anten thu. Với nhiều anten thu, lấy lát cắt của khối `i` trên từng anten thu. Nếu mô hình kênh xử lý cả chuỗi mẫu, cần ghép các khối theo thứ tự phát và xác định lại biên khối trên chuỗi thu trước khi gọi hàm.

## Ghép ZF hoặc MMSE và mở rộng mảng cho nhiều anten

Điểm ghép nằm trong vòng thu, sau khi `OFDM_demodulator` trả các bin dữ liệu và trước khi ghép các khối thành `rx_symbols` để quyết định điểm 16-QAM. Với nhiều anten, thực hiện bỏ CP và FFT trên từng anten thu, gom các giá trị cùng bin thành một vector quan sát rồi dùng thông tin kênh ước lượng theo bin để khôi phục các luồng phát. Với mô hình mỗi bin có một ma trận kênh, hàng của ma trận ứng với anten thu và cột ứng với anten phát. MMSE còn cần thông tin mức nhiễu theo quy ước của mô hình.

| Dữ liệu hiện tại | Trục cần bổ sung khi tích hợp |
| --- | --- |
| `tx_qam_blocks` có dạng `(khối, bin)` | Thêm trục luồng phát và xác định ánh xạ luồng sang anten phát. |
| `tx_blocks` là danh sách theo khối, mỗi phần tử có dạng `(mẫu,)` | Tổ chức theo `(khối, anten phát, mẫu)` và tổ chức khối sau kênh theo `(khối, anten thu, mẫu)`. |
| `rx_qam_blocks` là danh sách theo khối, mỗi phần tử có dạng `(bin,)` | Trước cân bằng, tổ chức theo `(khối, anten thu, bin)`. Sau cân bằng, tổ chức theo `(khối, luồng phát, bin)` để quyết định chòm sao. |

Các thứ tự trục trên là quy ước đề xuất để nhóm thống nhất khi tích hợp. Khi tính SER, đối chiếu ký hiệu khôi phục với ký hiệu phát theo đúng khối, luồng và bin trước khi đếm lỗi.

## Phân công theo biên bản

| Thành viên | Phần việc | Hạn |
| --- | --- | --- |
| Phúc | OFDM | 29/11/2026 |
| Bình | Mô hình kênh MIMO và mô hình tín hiệu, gồm phần ghép với OFDM | 30/11/2026 |
| Thủy | Hiệu ứng Doppler và mô hình kênh TDL-A | 30/11/2026 |
| Trâm | Cân bằng kênh bằng ZF và MMSE | 01/12/2026 |

Hạn chung của nhóm là 02/12/2026.
