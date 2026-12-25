# signedwheel-lab

Critical group của bánh xe chia nhỏ hai lần có dấu (signed
2-subdivided wheel), census exact ở quy mô nhỏ: mọi signing chuẩn hoá
theo switching với n = 3..8 nan hoa, signing ngẫu nhiên đầy đủ tới
n = 10, dạng đóng Fibonacci/Lucas kiểm chứng tới n = 14, ablation
theo độ dài chia nhỏ, theo lựa chọn sink, và Laplacian đầy đủ.

**English summary.** Exact census of the critical group of signed
2-subdivided wheels, self-formalised from the abstract of
Inagaki--Sun (arXiv:2612.40297). With the hub as sink, the group
depends only on the product of the rim-edge signs: all 2^n canonical
sector signings (n <= 8) and 40 random full signings per n <= 10 give
exactly two groups, one per rim-sign product, although the n sector
cycle products themselves vary freely. The Smith invariant factors
have a closed form: (n-2) copies of 3, then a final pair
(3*Lucas(n), 3*Lucas(n)) when the rim product equals (-1)^(n+1), else
(3*Fib(n), 5*Fib(n)) scaled by 3 — so for negative rim product the
pair is equal for even n and has ratio 5 for odd n under the lab's
conventions (the abstract states ratio six; reconciling the
convention needs the full text). Subdividing each edge sub times
instead scales every nontrivial factor by (sub+1) and leaves the
Fibonacci/Lucas pair untouched, for sub = 0..5. The hub sink is
load-bearing: in the canonical negative signing it is the unique
sink giving the rim-product group (13 other groups appear over the
remaining sinks at n = 5), while the unsigned wheel gives one group
for every sink. The full signed Laplacian is singular iff the signing
is balanced (all sector products +), which is strictly finer than the
rim product. Pure standard library; 17 unit tests; benchmark of 10
tables in about 12 seconds.

## Nguồn và phạm vi

- Bài báo: Ryota Inagaki, Haochen Sun, *Critical Groups of Signed
  2-Subdivided Wheels*, arXiv:2612.40297 (nộp 24/12/2026),
  https://arxiv.org/abs/2612.40297
- Chỉ đọc abstract. Abstract khẳng định (của tác giả, chưa tái lập
  chứng minh): critical group với hub làm sink chỉ phụ thuộc tích
  dấu các cạnh vành; rút gọn nguyên về trình bày hai sinh, Smith
  normal form qua hai dãy thỏa đẳng thức kiểu Pell; tích vành âm thì
  hai invariant factor bằng nhau khi số nan hoa chẵn, tỉ số sáu khi
  lẻ; tích vành dương khôi phục phân loại của Raza.
- Lab tự hình thức hoá quy ước sau và mọi số liệu đều theo quy ước
  này: bánh xe hub + vành n đỉnh, mỗi cạnh (nan hoa và vành) chia
  nhỏ `sub` lần (bài báo là `sub = 2`, mỗi đoạn là đường dài 3), mọi
  cạnh mang dấu ±1; signed Laplacian `L[i][i] = deg(i)`,
  `L[i][j] = -sign(cạnh i-j)`; reduced Laplacian xoá hàng/cột hub;
  critical group là cokernel, mô tả bằng Smith invariant factors.
- Điểm chưa khớp: dưới quy ước trên, cặp invariant factor cuối ở
  trường hợp tỉ số có tỉ số **5** (không phải sáu như abstract), còn
  trường hợp bằng nhau khớp (tích vành âm, n chẵn). Quy ước trình
  bày hai sinh / dãy Pell của bài báo cần toàn văn để đối chiếu; lab
  không khẳng định bài báo sai.

## Cách tính exact

Không dùng thư viện ngoài. Smith invariant factors tính bằng:
định thức Bareiss không phân số, rồi với mỗi nguyên tố `p | det`,
số mũ p-adic của các invariant factor bằng khử pivot theo valuation
trên vành địa phương Z_(p), thực hiện modulo `p^v_p(det)`. Phương
pháp được kiểm chứng chéo với determinantal divisors (gcd các định
thức con) và Smith normal form sách giáo khoa trên ma trận ngẫu
nhiên nhỏ trong test.

## Phát hiện chính

1. **Chỉ tích dấu vành quyết định.** Census toàn bộ `2^n` signing
   chuẩn (n = 3..8): mỗi dấu của tích vành cho đúng một nhóm. Signing
   ngẫu nhiên đầy đủ (mọi cạnh có dấu, 40 mẫu mỗi n = 3..10) cũng
   khớp công thức theo tích vành, 0 sai lệch. Tích dấu từng sector
   (chu trình hub–v_i–v_{i+1}) biến thiên tự do: 128 mẫu sector cho
   mỗi tích vành tại n = 8, vẫn một nhóm — mạnh hơn bất biến
   switching thông thường.
2. **Dạng đóng Fibonacci/Lucas.** Invariant factors khác 1 là
   `(n-2)` bản sao của 3, rồi cặp cuối:
   - tích vành `= (-1)^(n+1)`: `(3*L_n, 3*L_n)`, L_n là số Lucas;
   - ngược lại: `(3*F_n, 15*F_n)`, F_n là số Fibonacci.
   Ví dụ n = 6: tích dương `(3,3,3,3,24,120)`, tích âm
   `(3,3,3,3,54,54)`. Cấp nhóm là `3^n * L_n^2` (trường hợp bằng)
   hoặc `3^n * 5 * F_n^2` (trường hợp tỉ số); hai cấp gần nhau vì
   đẳng thức Pell `L_n^2 - 5*F_n^2 = 4*(-1)^n`.
3. **Chia nhỏ chỉ là hệ số tỉ lệ.** Thay `sub = 2` bằng `sub = 0..5`
   (độ dài đoạn `L = sub+1`): invariant factors khác 1 là `(n-2)`
   bản sao của L rồi cặp `(L*L_n, L*L_n)` hoặc `(L*F_n, 5*L*F_n)`.
   Cặp Fibonacci/Lucas không đổi theo độ dài chia nhỏ; cấp nhóm nhân
   `L^n`. Kể cả bánh xe không chia nhỏ (sub = 0) cũng theo cùng công
   thức.
4. **Hub sink chịu lực.** Signing chuẩn tích âm: hub là sink duy
   nhất cho nhóm theo tích vành; các sink còn lại cho 9/13/14 nhóm
   khác nhau tại n = 4/5/6. Ngược lại bánh xe không dấu (mọi dấu +)
   cho cùng một nhóm với mọi sink, như lý thuyết critical group
   không dấu dự đoán.
5. **Sinh tối thiểu và 3-phần.** Đúng n invariant factor lớn hơn 1,
   tất cả chia hết cho 3 (trường hợp sub = 2), corank modulo 3 đúng
   bằng n; ở trường hợp tích vành âm, corank modulo 5 bằng 2 tại n = 5,
   1 tại n = 3, 7, 9 và 0 tại n chẵn.
6. **Laplacian đầy đủ mịn hơn.** Laplacian đầy đủ suy biến iff
   signing cân bằng (mọi tích sector bằng +). Hai sector âm (tích
   vành vẫn +) đã làm Laplacian đầy đủ khả nghịch, trong khi nhóm
   reduced vẫn là nhóm tích vành dương — thông tin sector bị nhóm
   critical "quên" nhưng Laplacian đầy đủ thì không.
7. **Signing đặc biệt.** Mọi dấu âm cho tích vành `(-1)^n` và khớp
   công thức; signing vành luân phiên cũng vậy (n = 3..9).

## Chạy

```bash
python3 -m unittest discover -s tests   # 17 test
python3 -m benchmarks.bench             # 10 bảng census/ablation
```

## Hướng tiếp theo

- Đọc toàn văn đối chiếu quy ước trình bày hai sinh và tỉ số sáu của
  abstract với tỉ số 5 đo được; phân loại Raza cho tích vành dương.
- Chứng minh máy dạng đóng: rút gọn nguyên loại đỉnh chia nhỏ, đưa
  về ma trận 2x2 chứa F_n/L_n.
- Bánh xe chia nhỏ không đều (độ dài đoạn khác nhau theo sector),
  sink không phải hub theo công thức, đồ thị signed subdivision của
  họ khác (fan, theta, complete bipartite).
