# Đối chứng âm đã đăng ký cho E2 (giao thức mục 6-7), luật ghi TRƯỚC khi chạy, 28/12/2026
Giao thức: phân bố tỉ số độ rộng qua các cách đọc (combination) cộng sai số làm tròn; giữ ngưỡng 0,80 nếu dưới 5% giá trị nằm dưới 0,80; nếu không thì hạ xuống bách phân vị 5 và ghi là sai lệch.
Giao thức không nói chi tiết, nên cố định:
1. Bài: 16 bài dùng cho E2 (tái lập ở M1, CI công bố có độ rộng > 0).
2. Cách đọc: các combination của tools/m1_anycomb_i139.py KHÔNG đổi đại lượng đích (loại target, cont, quant, reported) và KHÔNG đổi trọng số (bài làm đúng thiết kế thì dùng đúng trọng số). Mọi lần chạy dùng trọng số đúng + thiết kế, như chế độ (i).
3. Tỉ số R = W_c / [W_1 x sqrt(N_1/N_c)]; W_1 là combination đầu, W_c là cách đọc c với hai cận cộng nhiễu đều trong nửa đơn vị chữ số cuối mà bài công bố (1.000 lượt, hạt giống 20261228). Combination đầu cũng tính (chỉ nhiễu làm tròn).
4. Mỗi bài trọng số 1, chia đều cho cách đọc của nó. Phân tích nhạy: mỗi combination trọng số bằng nhau.
5. Báo kết quả dù theo hướng nào. Nếu ngưỡng hạ, tính lại E2 với ngưỡng mới; E2 vẫn coi là chưa kết luận vì các lý do khác đã nêu.
