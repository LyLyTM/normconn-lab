# normconn-lab

Bài toán Nordhaus–Gaddum cho **độ liên thông đại số chuẩn hoá** λ₂(G) — trị riêng nhỏ thứ hai của Laplacian chuẩn hoá `L = I − D^(−1/2) A D^(−1/2)` (quy ước Chung: đỉnh cô lập cho hàng 0, nên λ₂ = 0 khi và chỉ khi G không liên thông). Câu hỏi: `max{λ₂(G), λ₂(Ḡ)}` và `λ₂(G) + λ₂(Ḡ)` nhỏ nhất có thể là bao nhiêu, đồ thị cực trị trông thế nào, và điều gì đổi khi bắt cả G lẫn Ḡ liên thông?

Lấy cảm hứng từ bài báo *Nordhaus-Gaddum-type problems for the normalized algebraic connectivity: optimal bounds and extremal graphs* (Shaowei Sun, Ziao Zhang, Kinkar Chandra Das, arXiv:2612.39064, nộp 23/12/2026). Lab này **chỉ đọc abstract** của bài báo: khẳng định của tác giả (cực tiểu của max với n ≥ 488, cùng cận dưới cho tổng, cận mạnh hơn khi cả hai phía liên thông) chưa được tái lập ở đây. Toàn bộ số liệu dưới đây là census/mô phỏng độc lập quy mô nhỏ, kiểm chứng được bằng code trong repo.

## Cách làm

- Đồ thị biểu diễn bằng bitmask kề; census mọi đồ thị có nhãn n ≤ 6 (32.768 đồ thị tại n = 6).
- λ₂ float bằng thuật toán Jacobi đối xứng tự cài (thư viện chuẩn thuần).
- **Chứng nhận exact**: trên các đỉnh không cô lập, L tương tự `I − D⁻¹A` hữu tỉ, nên đa thức đặc trưng của L có hệ số hữu tỉ — tính exact bằng Faddeev–LeVerrier trên `Fraction`, cô lập λ₂ bằng Sturm/bisection hữu tỉ, so sánh hai giá trị λ₂ exact (kể cả trường hợp bằng nhau qua gcd đa thức).
- Họ cấu trúc, đồ thị ngẫu nhiên, annealing cho phía cả-hai-liên-thông, hằng số Cheeger exact bằng liệt kê tập con.

## Phát hiện chính

- **Cực trị census là đồ thị không liên thông**: min của `max{λ₂, λ₂(Ḡ)}` tại n = 3..6 là 1, 1/2, 1/2, 0,426485. Tại n = 5, 6 đồ thị cực trị là **K_{a,b} cộng một đỉnh cô lập** (và phần bù của nó): K_{2,2}+cô lập tại n = 5, K_{2,3}+cô lập tại n = 6, đúng 30 và 120 đồ thị có nhãn. Khoảng cách tới giá trị phân biệt tiếp theo ≥ 0,04 và phép so exact với á quân cho dấu −1 mọi n — cực trị không phải nhiễu float. Min của tổng bằng đúng min của max tại n = 5, 6 (một phía bằng 0), khớp định tính với khẳng định abstract rằng cùng một cận dưới áp cho cả tổng.
- **Họ K_{a,b} + đỉnh cô lập có công thức đóng**: phần bù là join của K₁ với K_a ∪ K_b; λ₂ của nó là nghiệm nhỏ của `x² − (1 + 1/a + 1/b)x + (1/a + 1/b + 1/(ab) − 2/(a+b)) = 0`. Cân bằng a ≈ b tối ưu trong họ: a = b = m cho λ₂ = 1/m = 2/(n−1) exact (n lẻ), và n·max giảm dần về 2 (2,56 tại n = 6 → 2,02 tại n = 100). Biến thể K_{a,b} + c đỉnh cô lập, K_{a,b} + K_c, ba phần + cô lập đều không thắng bản cân bằng tại n = 13, 21. Mọi họ cổ điển khác thua xa: tại n = 40, path/cycle/barbell/matched-split đều có max ≈ 0,95–0,97, ngẫu nhiên p = 0,5 trung bình 0,728 và **tăng** theo n, trong khi K_{19,20}+cô lập là 0,0513.
- **Bắt cả hai phía liên thông đắt hơn hẳn ở quy mô nhỏ**: minmax cả-hai-liên-thông census n = 4, 5, 6 là 0,500000 / 0,565741 / 0,479482 so với 0,500000 / 0,500000 / 0,426485 không ràng buộc; tỉ lệ đồ thị cả hai phía liên thông chỉ 0,1875 → 0,4219 → 0,6299 theo n. Annealing (heuristic, chỉ là cận trên) tìm được 0,371333 tại n = 8 với cặp cân bằng hoàn hảo (0,371333, 0,371333), dãy bậc [3,3,3,3,4,4,4,4].
- **Đẳng thức đồ thị chính quy**: G k-chính quy thì `λ₂(Ḡ) = (n − k·λ_max(G))/(n − 1 − k)` — độ khó của phần bù do λ_max của G quyết định, không phải λ₂. Kiểm chứng 160 đồ thị chính quy liên thông census n ≤ 6, sai số tối đa 1,07e-14. Hệ quả: đồ thị hai phía chính quy (λ_max = 2) có phần bù λ₂ = (n − 2k)/(n − 1 − k), ví dụ Q₃ cho 0,5, Petersen cho 5/6.
- **Cheeger**: census n = 6 (26.704 đồ thị liên thông) không vi phạm `h²/2 ≤ λ₂ ≤ 2h`; hơn nữa λ₂/(h²/2) ≥ 2,0000 mọi đồ thị (tức λ₂ ≥ h² trong census này, mạnh gấp đôi cận Chung phía dưới), trung vị 5,9861; λ₂/(2h) chạm đúng 1,0000 ở cực đại, trung vị 0,6742.
- **Hồ sơ theo số cạnh** (n = 6): minmax theo m cạnh đối xứng m ↔ 15 − m và tối ưu tại m = 6 hoặc 9 (0,426485), không phải tại mật độ một nửa m = 7, 8 (0,467213) — cực trị lệch về phía thưa vì một phía được phép đứt.
- **Tương quan mạnh**: corr(λ₂(G), λ₂(Ḡ)) = −0,8025 tại n = 6; chỉ 3,70% đồ thị có max < 0,5 và 0% có max < 0,4.
- **Ablation**: (i) giá trị Fiedler không chuẩn hoá có minmax census 0,585786 / 0,697224 / 0,763932 tại n = 4, 5, 6 và **tăng** theo n, cực trị cả hai phía liên thông — chuẩn hoá là thứ tạo ra cực trị không liên thông cỡ 2/n; (ii) đổi quy ước đỉnh cô lập (đường chéo 1 thay vì 0) làm λ₂ đổi ở 5.034/32.768 đồ thị n = 6 và minmax nhảy đúng về giá trị cả-hai-liên-thông 0,479482 — mẹo đỉnh cô lập sống nhờ quy ước Chung; (iii) 72 đồ thị tự bù (đẳng cấu với phần bù) có nhãn n = 5 có max trong [0,565741, 0,690983], C₅ ở đầu trên.

## Chạy

```bash
python3 -m unittest discover -s tests   # 19 test
python3 -m benchmarks.bench            # 10 bảng, ~70 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài.

## English summary

Small-scale exact study of Nordhaus–Gaddum problems for the normalized algebraic connectivity λ₂, inspired by arXiv:2612.39064 (abstract only; the authors' n ≥ 488 results are not reproduced). Labeled census up to n = 6 with float Jacobi spectra plus exact rational characteristic polynomials and Sturm isolation for certification. The census extremal graphs for min max{λ₂(G), λ₂(Ḡ)} are K_{a,b} plus an isolated vertex (and complements), with a closed-form quotient quadratic giving λ₂ = 1/m for a = b = m, i.e. max ~ 2/n; requiring both G and complement connected raises the small-n optimum substantially. Also verified: the regular-graph identity λ₂(Ḡ) = (n − k·λ_max(G))/(n − 1 − k), Cheeger bounds with λ₂ ≥ h² throughout the n = 6 census, strong negative correlation (−0.80) between λ₂(G) and λ₂(Ḡ), and ablations showing the isolated-vertex trick depends on Chung's convention and on normalization itself.
