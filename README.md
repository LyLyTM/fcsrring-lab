# fcsrring-lab

Census exact cho **binary ring FCSR** (feedback with carry shift
register) với **fan-out <= 2** và **critical-path length <= 1**, cùng
**connection integer** của chúng: cực trị nhỏ nhất/lớn nhất theo số
cell `n`, cấu trúc cấu hình đạt cực trị, động lực trạng thái
(bit + carry) và chu kỳ, và giá của từng ràng buộc phần cứng khi nới
lỏng.

Cảm hứng từ abstract của Zhiqiang Lin, Chunming Tang, Zhihong Deng,
*Extremal Connection Integers of Binary Ring FCSRs* (arXiv:2612.39213,
nộp 23/12/2026, https://arxiv.org/abs/2612.39213). Chỉ đọc abstract:
lab **không** tái lập chứng minh của tác giả. Khẳng định của tác giả
(chưa tái lập ở đây): với `n` cell chính, `|q|` nhỏ nhất bằng `1` khi
`n >= 5`; lớn nhất bằng `5` tại `n = 2`, `1263` tại `n = 7`, và với
`n = 3k, 3k+1, 3k+2` (`k >= 1`) lần lượt là `24^k - (-3)^k`,
`2*24^k - (-3)^k`, `152*24^(k-1) + 31*(-3)^(k-1)`; bit-length lớn
nhất xấp xỉ `1,5283n`; ba họ cấu trúc cực trị từ điều kiện đẳng thức
Hadamard, tối ưu cho `n >= 8` nhờ chặn định thức sắc theo cấu trúc
khối.

## Mô hình của lab

Mô hình tự định nghĩa tường minh trong `fcsrlab/core.py`, và nó khớp
mọi con số trong abstract ở `n <= 7` (xem bảng dưới) — đó là kiểm
chứng chính rằng mô hình trùng với mô hình của tác giả:

- `n` cell xếp vòng; cell `i` luôn nhận đầu ra của cell `i-1 mod n`
  (ring shift `P`).
- Mỗi cell nhận thêm **tối đa một** đầu vào feedback phụ (critical
  path <= 1: bộ cộng của một cell cộng tối đa hai đầu ra thanh ghi
  cộng carry của nó), và mỗi đầu ra cell cấp cho **tối đa một** đầu
  vào phụ ngoài ring shift (fan-out <= 2). Cấu hình là tuple `extra`
  với `extra[i]` là cell phụ của cell `i` hoặc `-1`; các giá trị
  `>= 0` phân biệt và khác `i-1 mod n`.
- Ma trận kề `A = P + B` (`B` là ma trận 0-1 của feedback phụ),
  **connection integer `q = det(I - 2A)`** — tương tự 2-adic của đa
  thức đặc trưng của thanh ghi vòng. Hệ quả tức thì: `q` luôn lẻ.

Động lực trạng thái: cell `i` tạo
`sigma = a[i-1] + a[extra[i]] + carry[i]` (tối đa 3), phát
`sigma mod 2` làm bit mới và giữ `sigma // 2` làm carry mới.
Mọi tính toán exact bằng số nguyên (định thức Bareiss), thư viện
chuẩn thuần, seed cố định.

## Chạy

```bash
python3 -m unittest discover -s tests   # 30 test
python3 -m benchmarks.bench             # 10 bảng số liệu
```

## Phát hiện chính (census exact `n <= 7`, trừ khi ghi khác)

- **Cực trị khớp abstract từng con số**: số cấu hình
  `4, 18, 108, 780, 6600, 63840` tại `n = 2..7` (công thức bao hàm–
  loại trừ cho partial permutation tránh `n` ô ring, kiểm chứng bằng
  liệt kê); `max|q| = 5, 27, 51, 183, 567, 1263` và
  `min|q| = 3, 5, 3, 1, 1, 1`. Công thức đóng của abstract đã đúng
  ngay tại `n = 3, 4, 5, 6`; chỉ `n = 7` vượt công thức
  (`1263 > 1143`), đúng chỗ abstract tách riêng. Số giá trị `q`
  phân biệt chỉ `2, 6, 17, 47, 128, 354` — phổ rất thưa so với số
  cấu hình.
- **Cực đại gần như duy nhất**: số cấu hình đạt `max|q|` là
  `2, 1, 4, 2, 3, 2` tại `n = 2..7`. Trừ `n = 2, 4`, cực đại dùng đủ
  `t = n` feedback phụ và không feedback chéo đường chéo nào; tại
  `n = 4` cực đại dùng `t = 3` (`max` theo `t` tăng tới `t = 3` rồi
  tụt ở `t = 4`: `15, 23, 35, 51, 39`), tại `n = 2` dùng `t = 1`.
  Ngược lại `min|q|` đạt ở `t` trung gian: cấu hình đủ `t = n` có
  `min|q|` là `3, 9, 3, 3, 9, 3`, không bao giờ bằng 1 ở `n <= 7`,
  trong khi `|q| = 1` xuất hiện `20, 60, 378` lần tại `n = 5, 6, 7`.
- **Dấu và modulo**: `q < 0` tại mọi cấu hình `n <= 4`; `q > 0` lần
  đầu xuất hiện tại `n = 5` (10/780) và tăng lên 264/6600 (4,0%) tại
  `n = 6`, 3920/63840 (6,1%) tại `n = 7`. `q mod 4` bị quyết định
  hoàn toàn bởi tính chẵn lẻ của số feedback chéo đường chéo:
  `q ≡ 1 - 2*(#chéo mod 2) (mod 4)`, kiểm chứng toàn census.
  `|q|` nguyên tố ở khoảng một phần ba cấu hình (20035/63840 tại
  `n = 7`); `mean|q|` tại `n = 7` là 172,37, chỉ ~13,6% của cực đại.
- **Hadamard**: hàng của `I - 2A` có chuẩn bình phương 5 (không
  feedback phụ, hoặc feedback chéo) hoặc 9 (feedback phụ ngoài chéo),
  nên `q^2 <= 5^a 9^b`. Tỉ số `max|q|/chặn` là `1,000` tại `n = 3`
  (ba hàng trực giao từng đôi — đẳng thức Hadamard thật),
  `0,845` tại `n = 4` (và `1,000` tại `n = 2`), `0,75` tại `n = 5`, `0,78` tại `n = 6`,
  `0,58` tại `n = 7`; công thức đóng cho tỉ số so `3^n` giảm như
  `(8/9)^(n/3)`, khớp tăng trưởng `24^(1/3) ≈ 2,884` mỗi cell,
  `log2(max)/n -> 1,5283`.
- **Circulant**: cấu hình circulant `extra[i] = i + s` tốt nhất luôn
  có `s = n - 2` (mỗi cell đọc thêm cell cách hai bước ngược), và
  khi `n` lẻ `>= 5` thì `s = (n-1)/2` **hòa** đúng cùng `|q|`.
  Circulant đạt cực đại toàn cục tại `n = 3, 5, 7` nhưng tụt dần:
  tỉ số so công thức đóng là `0,80` tại `n = 8`, `0,65` tại
  `n = 9`, `0,51` tại `n = 12`, `0,45` tại `n = 15` — cấu trúc khối
  của tác giả thắng đối xứng vòng thuần túy từ `n = 8`.
- **Tìm kiếm cục bộ** (hill climbing xác định, seed cố định, từ
  circulant tốt nhất): đạt đúng công thức đóng tại `n = 8` (3555)
  và `n = 9` (13851), nhưng chỉ `23859/27675` tại `n = 10`,
  `65343/87831` tại `n = 11` (không thoát circulant) và
  `258471/331695` tại `n = 12` với 40000 bước — cực trị `n >= 10`
  cần cấu trúc khối, không phải leo dốc ngây thơ.
- **Chu kỳ trạng thái**: mọi độ dài chu trình `> 1` của đồ thị trạng
  thái đầy đủ (`2^(2n)` trạng thái bit+carry) **chia hết**
  `ord_|q|(2)` (cấp nhân của 2 modulo `|q|`), kiểm chứng mọi cấu
  hình `n <= 5`; chu trình dài nhất bằng đúng `ord_|q|(2)` ở
  760/780 cấu hình tại `n = 5`. Nhưng **vô địch chu kỳ không phải vô
  địch `|q|`**: chu trình dài nhất toàn census là `4, 10, 20, 106`
  tại `n = 2..5`, đạt tại `|q| = 5, 11, 25, 107` — nhỏ hơn nhiều
  cực đại `5, 27, 51, 183`, vì `ord` phụ thuộc phân tích của `|q|`
  chứ không độ lớn. Tại `n = 6`, cấu hình `(-1, 5, 4, 1, 2, 3)` có
  `|q| = 179` và chu trình 178 (cộng 8 điểm cố định).
- **Giá của từng ràng buộc** (census nới lỏng, `n = 2..6`): bỏ hẳn
  ring shift (ma trận nhị phân hàng/cột `<= 2` tùy ý) **không đổi**
  `max|q|` tại `n <= 5` (`5, 27, 51, 183`) — ring không tốn gì ở
  quy mô này. Nới fan-out lên 3 (cột phụ `<= 2`) chỉ đổi tại
  `n = 4`: `63` thay `51`. Cho feedback phụ trùng ô ring (ma trận
  chứa số 2, cấp đôi) phá vỡ mọi thứ: `max|q| = 4^n - 1` exact
  (`15, 63, 255, 1023, 4095`) — ràng buộc "không cấp đôi" mới là
  ràng buộc chịu lực.
- **Cấu hình ngẫu nhiên** (300 mẫu, seed cố định): median `|q|`
  tăng như `~1,98^n` (`n = 10, 20, 40`: median 1011, 800129,
  7,78e11) so với cực đại `2,884^n` — cấu hình điển hình nhỏ hơn
  cực trị theo cấp số nhân, và mẫu tốt nhất trong 300 vẫn dưới
  `0,36` của công thức đóng tại `n = 10`, dưới `0,01` tại `n = 20`.
  Mọi cấu hình census `n <= 5` có ít nhất 2 điểm cố định trạng thái;
  transient dài nhất là `3, 5, 6, 8` tại `n = 2..5`.
- **Khai triển minor chính**: `q = sum_S (-2)^|S| det(A[S,S])`; tại
  cấu hình cực đại `n = 3` ba minor `2x2` bằng `-1` và `det(A) = 2`,
  cho `q = 1 - 12 - 16 = -27`. (Bảng 9 của benchmark cho phân bố
  minor của cực đại `n = 3..7`.)

## Giới hạn

Chỉ đọc abstract, không đọc toàn văn: định nghĩa mô hình của lab
được suy ra và kiểm chứng bằng cách khớp mọi cực trị abstract công
bố tại `n <= 7`, nhưng ba họ cấu trúc cực trị và chứng minh tối ưu
`n >= 8` của tác giả không được tái lập; giá trị `n >= 8` ở đây là
công thức của tác giả so với tìm kiếm cục bộ/circulant của lab.
Census đầy đủ tới `n = 7` (63840 cấu hình); động lực trạng thái
census tới `n = 5`, `n = 6` chỉ kiểm chứng cấu hình vô địch chu kỳ.

## English summary

Exact census of binary ring FCSRs with fan-out <= 2 and critical
path <= 1: `n` ring cells, each cell reads its ring predecessor plus
at most one extra feedback, each output feeds at most one extra
input, connection integer `q = det(I - 2A)`. The model reproduces
every extremal value in the abstract of arXiv:2612.39213 for
`n <= 7` (max `|q|` = 5, 27, 51, 183, 567, 1263; min 3, 5, 3, 1, 1,
1). Maxima are near-unique (1–4 configurations), `q` is negative for
all configurations up to `n = 4`, the best circulant shift is
`s = n - 2` (tied by `s = (n-1)/2` for odd `n >= 5`) but falls
behind the block constructions from `n = 8`, every state-cycle
length divides `ord_|q|(2)` yet period champions have much smaller
`|q|` than extremal ones, dropping the ring shift costs nothing for
`n <= 5`, while allowing a double feed gives `max|q| = 4^n - 1`.

## 中文摘要

对 fan-out <= 2、critical path <= 1 的二进制环 FCSR 做精确 census：
`n` 个环单元，每单元读环前驱加至多一个额外反馈，每输出至多供一个
额外输入，connection integer `q = det(I - 2A)`。该模型复现
arXiv:2612.39213 摘要中 `n <= 7` 的全部极值（max `|q|` = 5, 27, 51,
183, 567, 1263；min 3, 5, 3, 1, 1, 1）。极大构型近乎唯一（1–4 个），
`n <= 4` 时 `q` 恒负，最佳 circulant 移位为 `s = n - 2`（`n >= 5`
奇数时 `s = (n-1)/2` 并列）但自 `n = 8` 起落后于块构造；所有状态
周期长度整除 `ord_|q|(2)`，但周期冠军的 `|q|` 远小于极值构型；
去掉环移位在 `n <= 5` 不损失极值，而允许双重馈送给出
`max|q| = 4^n - 1`。

## Giấy phép

MIT — xem `LICENSE`.
