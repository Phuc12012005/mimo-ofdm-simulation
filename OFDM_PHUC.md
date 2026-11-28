# Mô phỏng chuỗi phát thu OFDM với điều chế 16 QAM

Chương trình tạo dữ liệu bit, ánh xạ thành ký hiệu 16-QAM, phát theo từng khối OFDM và khôi phục các ký hiệu sau khi thu. Đầu thu nhận trực tiếp các khối từ đầu phát. Tỷ lệ lỗi ký hiệu (SER) kiểm tra khả năng khôi phục dữ liệu của chuỗi xử lý này.

![Sinh bit, ánh xạ 16-QAM, chia khối, phát OFDM, chuyển trực tiếp sang đầu thu OFDM rồi tính SER.](assets/ofdm/luong-xu-ly.png)

*Hình 1. Luồng xử lý trong main()*

### Tham số và kích thước dữ liệu

| Đại lượng | Giá trị | Vai trò trong chương trình |
| --- | --- | --- |
| Kích thước FFT / IFFT | 1.024 | Số mẫu hữu ích mỗi khối |
| Tiền tố lặp CP | 72 mẫu | Số mẫu chèn và loại bỏ |
| Khoảng cách sóng mang con | 30 kHz | Thông số thiết kế trong README |
| Chu kỳ lấy mẫu Tₐ | 32,55 ns | Khai báo trong main() |
| Số khối OFDM | 100 | Kích thước lô mô phỏng |
| Số mẫu phát mỗi khối | 1.096 | 1.024 mẫu hữu ích và 72 mẫu CP |

Với Δf = 30 kHz, chu kỳ lấy mẫu theo cấu hình là 1/(1.024 × Δf) ≈ 32,55 ns. Phần hữu ích dài khoảng 33,33 µs, CP dài khoảng 2,34 µs và tổng thời gian mỗi khối khoảng 35,68 µs. Các phép biến đổi trong main.py dùng kích thước khối và độ dài CP theo mẫu.

## Xử lý một khối OFDM

![Xếp ký hiệu vào bin FFT, thực hiện IFFT, chèn CP, chuyển khối sang đầu thu, bỏ CP, thực hiện FFT và lấy lại các bin dữ liệu.](assets/ofdm/phat-thu-ofdm.png)

*Hình 2. Các bước điều chế và giải điều chế OFDM*

### Tạo dữ liệu và điều chế ở đầu phát

Trong main() (dòng 20–42), NumPy sinh 100 × 1.024 × 4 = 409.600 bit. CommPy dùng QAMModem(16) để ánh xạ mỗi nhóm 4 bit thành một ký hiệu phức. Sau phép reshape, mỗi hàng của tx_qam_blocks chứa 1.024 ký hiệu và được xử lý độc lập.

OFDM_modulator() (dòng 4–11) đặt ký hiệu vào đầu vector FFT và điền 0 vào các bin còn trống. Lần chạy hiện tại nạp đủ 1.024 ký hiệu vào mỗi khối. IFFT tạo 1.024 mẫu phức trong miền thời gian. Chương trình ghép 72 mẫu cuối của đoạn này lên trước toàn bộ đoạn để tạo khối phát dài 1.096 mẫu.

### Bỏ tiền tố lặp và khôi phục ký hiệu ở đầu thu

Trong vòng lặp thu (dòng 44–50), main() đưa từng phần tử tx_blocks[i] thẳng vào OFDM_demodulator() (dòng 12–18). Lát cắt y[G:G+N_FFT] lấy 1.024 mẫu hữu ích ngay sau CP. FFT khôi phục vector miền tần số, sau đó hàm trả về các bin đầu tương ứng với vị trí đã nạp dữ liệu.

np.concatenate ghép 100 khối thu theo thứ tự phát thành một vector 102.400 ký hiệu. Thứ tự này cho phép so sánh từng ký hiệu thu với ký hiệu phát ở cùng vị trí.

## Quyết định ký hiệu và tính tỷ lệ lỗi

![Tính khoảng cách đến 16 điểm chòm sao, chọn điểm gần nhất và tăng bộ đếm khi điểm được chọn khác ký hiệu phát.](assets/ofdm/tinh-ser.png)

*Hình 3. Quyết định và kiểm tra một ký hiệu thu*

Với mỗi ký hiệu thu r, chương trình tính khoảng cách |c − r| đến từng điểm c trong qam16.constellation. np.argmin chọn chỉ số của điểm gần nhất. Bước quyết định này đưa giá trị sau FFT về đúng một điểm chòm sao trước khi so sánh, nhờ đó sai lệch làm tròn rất nhỏ của phép tính số không làm thay đổi quyết định nếu điểm thu vẫn gần điểm phát nhất.

Nếu điểm được chọn khác source_symbols[i], chương trình tăng symbol_errors thêm một. Sau khi duyệt mọi vị trí, SER bằng symbol_errors chia cho tổng số ký hiệu phát. Đoạn mã tương ứng nằm ở dòng 52–62.

### Kết quả kiểm tra

| Đại lượng | Kết quả | Cách xác định |
| --- | --- | --- |
| Số ký hiệu phát | 102.400 | 100 khối × 1.024 ký hiệu |
| Số ký hiệu quyết định sai | 0 | So sánh từng vị trí với dữ liệu phát |
| SER | 0 | 0 / 102.400 |

Kết quả thu được khi chạy python main.py trong môi trường ảo của dự án. Giá trị SER = 0 cho thấy toàn bộ 102.400 ký hiệu được khôi phục đúng trong lần kiểm tra nối trực tiếp đầu phát với đầu thu.

### Tệp đối chiếu

main.py chứa các hàm phát, thu và phép tính SER. README.md cung cấp các thông số OFDM dùng để đối chiếu kích thước FFT, chu kỳ lấy mẫu và độ dài tiền tố lặp.
