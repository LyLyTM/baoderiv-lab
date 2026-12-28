# baoderiv-lab

Mô hình đồ chơi **exact bằng phân số** (`fractions.Fraction`, thư viện
chuẩn thuần) về **đo đạo hàm theo redshift của khoảng cách vũ trụ bằng
BAO**: độ dốc ngang `D_M'` và độ dốc xuyên tâm `D_H'` đo ngay trong bin,
tỉ số kiểm tra độ phẳng `D_M'/D_H`, và thông tin mà độ dốc cộng thêm
ngoài khoảng cách.

Lấy cảm hứng **chỉ từ abstract** của arXiv:2612.40422 — *Measuring the
redshift derivatives of cosmic distances using baryon acoustic
oscillations* (Gong-Bo Zhao, nộp 24/12/2026): theo dõi đỉnh BAO bằng
moment redshift bậc nhất của số đếm cặp, đo độc lập độ dốc ngang và
xuyên tâm trong bin mà không giả định dạng tham số cho lịch sử giãn nở,
kiểm chứng trên mock light-cone. Mười độ dốc DESI DR1 khớp Planck ΛCDM;
`D_M'/D_H = 1,17 ± 0,13` nhất quán với vũ trụ phẳng; thêm độ dốc làm
tăng 50% nghịch đảo diện tích contour 95% BAO-only trong `(w0, wa)`
với prior rộng.

> Lab này **không** tái lập dữ liệu, mock hay số đo của bài báo. Nó hình
> thức hoá các cơ chế xung quanh bằng số exact để kiểm chứng.

## Mô hình

`D_M` là khoảng cách comoving ngang, `D_H = c/H(z)`, `D_V = (z D_M² D_H)^{1/3}`,
`F_AP = D_M/D_H`. Với `D_M = f_K(χ)` và `dχ/dz = D_H`:
`D_M'/D_H = sqrt(1 + Ω_k x²)` với `x = H0 D_M/c` — phẳng khi tỉ số bằng 1.
Độ dốc trong bin đối chiếu secant giữa hai bin; moment bậc nhất với
trọng số cặp nghiêng tuyến tính; tương quan âm giữa hai độ dốc; Fisher
cho contour hai chiều.

## Phát hiện chính (benchmark 10 bảng, 24 test)

1. **Headline chỉ lệch 1,31σ khỏi phẳng:** `(1,17−1)/0,13 = 17/13 ≈ 1,308`.
   Nhưng tỉ số chỉ khoá tích `Ω_k x² = R²−1 = 3689/10000 = 0,3689`
   (σ ≈ 2Rσ_R = 0,3042): cùng một R, `x = 0,25/0,5/0,75/1/1,5` hàm ý
   `Ω_k = 5,90/1,48/0,66/0,37/0,16`. Census lưới x×R (8×3, R trong
   ±1σ): chỉ **6/24 ô** có `|Ω_k| ≤ 0,1` — "nhất quán với phẳng" là
   phát biểu về sai số, không phải về giá trị trung tâm.
2. **Secant không phải độ dốc trong bin:** với `D(z)` có hệ số bậc ba
   `c`, secant trên bin rộng `h` lệch khỏi đạo hàm tại tâm đúng
   `c·h²/4` (h = 0,1→0,8: 1/400→4/25 khi c = 1); bậc hai thuần thì
   lệch 0 — secant *là* đạo hàm tâm. Đo trong bin tránh số hạng h²,
   nhưng đánh giá độ dốc tại `z*` thay vì `z_eff` lại lệch `D''·δ`
   (δ = 0,05, D'' = −2: lệch −1/10).
3. **Moment bậc nhất nhạy với trọng số cặp:** trọng số nghiêng
   `w = 1 + γ(z−z0)` dịch tâm hiệu dụng đúng `γ·Var(z)`; bin đều
   `Var = h²/12`. Bin h = 0,4, γ = 2: dịch 2/75 ≈ 0,0267 redshift —
   đỉnh trôi theo độ dốc bị đọc tại tâm đã dịch, lệch vị trí
   `s'·2/75`. Chọn lọc/selection nghiêng trong bin giả dạng thành
   độ dốc.
4. **Độ dốc là thông tin cục bộ:** ngoại suy `D(z+δ) ≈ D(z) + D'δ` sai
   đúng `½D''δ²` khi D'' hằng. Không giả định lịch sử giãn nở nghĩa
   là không được mang độ dốc đi xa khỏi bin của nó miễn phí.
5. **`D_V` tự lớn theo hình học:** `D_V'/D_V = 1/(3z) + 2D_M'/(3D_M) +
   D_H'/(3D_H)` exact; hai khoảng cách đóng băng vẫn còn số hạng
   `1/(3z)` (z = 1/2: 2/3). Số đồ chơi: `D_V'/D_V = 674/429 ≈ 1,571`,
   `F_AP'/F_AP = 272/143 ≈ 1,902`.
6. **"+50% nghịch đảo diện tích" là det ×9/4:** diện tích contour còn
   2/3; chia đều hai trục thì σ mỗi trục ×√(2/3) ≈ 0,816, dồn một trục
   thì trục đó ×2/3 và trục kia không đổi. Con số diện tích không nói
   thông tin nằm ở hướng nào — với prior rộng, hướng được cứu có thể
   là hướng prior chứ không phải hướng dữ liệu.
7. **Tương quan âm khoá tổng, thả hiệu:** ρ = −1/2 (đầu dải bài báo
   −0,50…−0,43): `Var(tổng) = σ²` (một nửa so với độc lập) nhưng
   `Var(hiệu) = 3σ²`; hệ số định thức `1−ρ² = 3/4`. Hai độ dốc chống
   tương quan đo tổ hợp kiểu thể tích tốt hơn hẳn tổ hợp kiểu hình dạng.
8. **Mười độ dốc, hai pull ~2σ là chuyện thường:** χ² = 14,1/10 dof
   (reduced 141/100). Kỳ vọng số |pull| > 2 trong 10 độ dốc là 0,455;
   P(≥2) ≈ 0,073 — hai pull 2,1σ và 2,2σ không tự nó là bằng chứng
   lệch mô hình.
9. **Độ chính xác độ dốc trải rộng:** sai số tương đối 8–27% là
   SNR 12,5–3,70; ELG redshift cao 53% chỉ SNR 100/53 ≈ 1,89. Năm độ
   dốc 8–27% gộp nghịch phương sai cho 5,86%; thêm ELG 53% chỉ xuống
   5,83% — mẫu yếu nhất gần như không đóng góp vào tổ hợp, giá trị của
   nó nằm ở đòn bẩy redshift chứ không ở trọng số thống kê.

## Chạy

```bash
python3 -m unittest discover -s tests   # 24 test
python3 benchmarks/run_benchmarks.py    # 10 bảng
```

## English summary

Exact-`Fraction` toy model of BAO redshift-derivative measurements,
inspired only by the abstract of arXiv:2612.40422 (Gong-Bo Zhao,
2026-12-24): in-bin transverse/radial distance slopes, the flatness
ratio `D_M'/D_H = 1.17 ± 0.13` (a 17/13 ≈ 1.31σ pull constraining only
the product `Ω_k x² = 0.3689`), secant-vs-slope bias `c h²/4`,
first-moment weight-tilt shifts `γ·Var(z)`, the `1/(3z)` geometry term
in `D_V'/D_V`, +50% inverse contour area as Fisher determinant ×9/4,
anticorrelated slopes pinning the sum at half the independent variance,
and why two ~2σ pulls among ten slopes (P ≈ 0.073) are unremarkable.
Standard library only; 24 tests, 10 benchmark tables.
