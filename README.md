# Thư viện Toán học C++17 — `hmath`

`hmath` là thư viện toán học và đại số tuyến tính viết bằng **C++17**, gồm hai tệp duy nhất ([`hmath.h`](hmath.h) và [`hmath.cpp`](hmath.cpp)), **không phụ thuộc thư viện ngoài** (chỉ sử dụng 18 header chuẩn của STL). Thư viện hỗ trợ đồng thời container kích thước cố định tại thời điểm biên dịch (`[Tĩnh]`, cấp phát trên stack qua `std::array`) và kích thước động tại thời điểm chạy (`[Động]`, cấp phát trên heap qua `std::vector`), phục vụ các bài toán đại số tuyến tính, giải tích số, nội suy/pha trộn góc–vector, lọc Kalman, hợp nhất hiệp phương sai (Covariance Intersection) và ghép cặp tối ưu (Bertsekas Forward Auction).

Các nhóm chức năng chính:
- **`::Fraction`**: Phân số tại thời điểm biên dịch (`std::ratio` / `frac_wrapper`) và thời điểm chạy (`Fraction`, `eval`, `make`).
- **`::linearAlgebra::Vector` & `::linearAlgebra::Matrix`**: Vector $M$ chiều, ma trận $M \times N$ tĩnh/động, lõi khử Gauss (`Gauss::Det`, `Gauss::Inv`, `Gauss::Solve`) và giao diện phép toán ma trận vuông (`IMatrixOp` / `MatrixOps`).
- **`::linearAlgebra`**: Pha trộn vector/vô hướng/tốc độ, tính góc giữa hai vector ổn định tỷ lệ (công thức nửa góc Kahan) và nội suy góc theo cung ngắn nhất.
- **`::mathEngine`**: Tổng Sigma ($\sum$), tích Pi ($\prod$), log-likelihood rời rạc, chuẩn hóa góc vào $[0, 2\pi)$ và bộ giải hệ tuyến tính $\mathbf{A}\mathbf{x} = \mathbf{b}$.
- **`::calculus`**: Đạo hàm sai phân trung tâm bậc 2 & bậc 4, bước thích nghi, đạo hàm rời rạc, gradient, vi phân bậc nhất, giới hạn số, tích phân Simpson 1/3 hợp thành, `smoothstep`, ngoại suy vận tốc không đổi và tìm giá trị hữu hạn lớn nhất dưới ngưỡng.
- **`::Probability`**: Mô hình Gaussian đa biến (bình phương khoảng cách Mahalanobis, Kalman gain, Covariance Intersection $N$ nguồn, PDF, log-likelihood) và thuật toán đấu giá thuận Bertsekas (`forwardAuction`).
---

## Cấu trúc tệp & Yêu cầu biên dịch

### 1. Macro cấu hình 
- **Macro chế độ tĩnh/động** (`hmath.h` dòng 15–18): Mặc định, nếu không định nghĩa macro nào, cả `VECTOR_HMATH_STATIC` và `VECTOR_HMATH_DYNAMIC` đều được bật.
  - **Cảnh báo quan trọng:** Nếu bạn chỉ định nghĩa `-DVECTOR_HMATH_STATIC` (tắt `VECTOR_HMATH_DYNAMIC`), toàn bộ `IMatrixOp`, `MatrixOps` và **cả lớp `Probability::Gaussian` (kể cả các hàm template tĩnh bên trong)** sẽ bị ẩn khỏi `hmath.h`. Ngoài ra `hmath.cpp` luôn tự động ép `#define VECTOR_HMATH_DYNAMIC` ở đầu tệp. Do đó, hãy giữ cấu hình mặc định (bật cả hai macro) khi biên dịch cùng `hmath.cpp`.

### 2. Lệnh biên dịch mẫu

```bash
# GCC / MinGW (Windows MSYS2 / Linux)
g++ -std=gnu++17 -O2 -Wall -Wextra main.cpp hmath.cpp -o build/app.exe

# GCC chế độ ISO C++17
g++ -std=c++17 -D_USE_MATH_DEFINES -O2 -Wall -Wextra main.cpp hmath.cpp -o build/app.exe

# MSVC (Developer Command Prompt)
cl /std:c++17 /EHsc /O2 /D_USE_MATH_DEFINES main.cpp hmath.cpp /Fe:build\app.exe
```

---

## Bảng tra cứu

### Quy ước ký hiệu trong bảng (khi gọi từ tệp `.cpp` khác sau `#include "hmath.h"`)

- **Phân số:** `q` là đối tượng kiểu `::Fraction::Fraction`.
- **Vector:** `v`, `a`, `b`, `y0`, `y1`, `pos`, `vel`, `state`, `x`, `dx` là đối tượng kiểu `::linearAlgebra::Vector::Vector<M>` (`StaticVector<M>`) cho `[Tĩnh]` hoặc `::linearAlgebra::Vector::Vector<0>` (`vector_m`) cho `[Động]`; `s` là số thực `double`.
- **Ma trận:** `A`, `B`, `H`, `M`, `S`, `P` là đối tượng kiểu `::linearAlgebra::Matrix::Matrix<M, N>` (`StaticMatrix<M, N>`) cho `[Tĩnh]` hoặc `::linearAlgebra::Matrix::Matrix<0, 0>` (`matrix_mxn`) cho `[Động]`; `ops` là đối tượng kiểu `::linearAlgebra::Matrix::MatrixOps` (alias `::linearAlgebra::Matrix::matrix_ops`).
- **Xác suất:** `g` là đối tượng kiểu `::Probability::Gaussian` (alias `::Probability::GaussianPDF`, khởi tạo bằng `::Probability::Gaussian g;` hoặc `::Probability::Gaussian g(ops);`); `nu` là vector đổi mới $\boldsymbol{\nu}$; `S` là ma trận hiệp phương sai $\mathbf{S}$.
- **Giải tích & Tiện ích:** `f`, `p` là hàm / lambda trả về `double`; `os` là luồng `std::ostream` (như `std::cout`).
- **Nhãn chế độ:** `[Tĩnh]` áp dụng cho container cỡ cố định ($M, N > 0$), `[Động]` áp dụng cho container cỡ động (`Vector<0>`, `Matrix<0, 0>`), `[Tĩnh & Động]` hỗ trợ cả hai.
- **Độ phức tạp:** $T_f$, $T_p$ là thời gian của một lần gọi hàm/lambda `f` hoặc `p`; với các thuật toán STL trên dải `[first, last)` hoặc `ilist`, $n$ là số phần tử của dải.

| STT | Vị trí | Cách gọi | Tên công thức | Công thức | Độ phức tạp thời gian |
| :--- | :--- | :--- | :--- | :--- | :--- |
| 1 | `<cmath>` | `std::cos(x)` | Cosin | $\cos(x)$ ($x$ tính bằng radian) | $O(1)$ |
| 2 | `<cmath>` | `std::sin(x)` | Sin | $\sin(x)$ ($x$ tính bằng radian) | $O(1)$ |
| 3 | `<cmath>` | `std::tan(x)` | Tang | $\tan(x) = \frac{\sin x}{\cos x}$ ($x$ tính bằng radian) | $O(1)$ |
| 4 | `<cmath>` | `std::acos(x)` | Arccosin | $\arccos(x) \in [0, \pi]$ với $x \in [-1, 1]$ | $O(1)$ |
| 5 | `<cmath>` | `std::asin(x)` | Arcsin | $\arcsin(x) \in [-\frac{\pi}{2}, \frac{\pi}{2}]$ với $x \in [-1, 1]$ | $O(1)$ |
| 6 | `<cmath>` | `std::atan(x)` | Arctang | $\arctan(x) \in [-\frac{\pi}{2}, \frac{\pi}{2}]$ | $O(1)$ |
| 7 | `<cmath>` | `std::atan2(y, x)` | Arctang 2 tham số | $\operatorname{atan2}(y, x) \in [-\pi, \pi]$ (góc phần tư của $(x, y)$) | $O(1)$ |
| 8 | `<cmath>` | `std::cosh(x)` | Cosin hyperbolic | $\cosh(x) = \frac{e^x + e^{-x}}{2}$ | $O(1)$ |
| 9 | `<cmath>` | `std::sinh(x)` | Sin hyperbolic | $\sinh(x) = \frac{e^x - e^{-x}}{2}$ | $O(1)$ |
| 10 | `<cmath>` | `std::tanh(x)` | Tang hyperbolic | $\tanh(x) = \frac{e^x - e^{-x}}{e^x + e^{-x}} \in [-1, 1]$ | $O(1)$ |
| 11 | `<cmath>` | `std::acosh(x)` | Area cosine hyperbolic | $\operatorname{arcosh}(x) = \ln(x + \sqrt{x^2 - 1})$ với $x \ge 1$ | $O(1)$ |
| 12 | `<cmath>` | `std::asinh(x)` | Area sine hyperbolic | $\operatorname{arsinh}(x) = \ln(x + \sqrt{x^2 + 1})$ | $O(1)$ |
| 13 | `<cmath>` | `std::atanh(x)` | Area tangent hyperbolic | $\operatorname{artanh}(x) = \frac{1}{2}\ln\!\left(\frac{1+x}{1-x}\right)$ với $x \in (-1, 1)$ | $O(1)$ |
| 14 | `<cmath>` | `std::exp(x)` | Hàm mũ cơ số e | $e^x$ | $O(1)$ |
| 15 | `<cmath>` | `std::frexp(x, &exp)` | Tách định trị và số mũ | $x = m \cdot 2^{\mathrm{exp}}$ với $\lvert m\rvert \in [0.5, 1)$ (hoặc $m = 0, \mathrm{exp} = 0$ khi $x = 0$) | $O(1)$ |
| 16 | `<cmath>` | `std::ldexp(x, exp)` | Nhân lũy thừa cơ số 2 | $x \cdot 2^{\mathrm{exp}}$ | $O(1)$ |
| 17 | `<cmath>` | `std::log(x)` | Logarit tự nhiên | $\ln(x) = \log_e(x)$ với $x \gt 0$ | $O(1)$ |
| 18 | `<cmath>` | `std::log10(x)` | Logarit thập phân | $\log_{10}(x)$ với $x \gt 0$ | $O(1)$ |
| 19 | `<cmath>` | `std::modf(x, &intpart)` | Tách phần nguyên và thập phân | $x = \mathrm{intpart} + \mathrm{frac}$, $\mathrm{intpart} = \operatorname{trunc}(x)$, cùng dấu $x$ | $O(1)$ |
| 20 | `<cmath>` | `std::exp2(x)` | Hàm mũ cơ số 2 | $2^x$ | $O(1)$ |
| 21 | `<cmath>` | `std::expm1(x)` | Hàm mũ trừ 1 | $e^x - 1$ (chính xác khi $\lvert x\rvert \ll 1$) | $O(1)$ |
| 22 | `<cmath>` | `std::ilogb(x)` | Logarit nhị phân nguyên | $\lfloor\log_r\lvert x\rvert\rfloor \in \mathbb{Z}$ (cơ số $r = \mathrm{FLT\_RADIX}$; trả `FP_ILOGB0` nếu $x = 0$) | $O(1)$ |
| 23 | `<cmath>` | `std::log1p(x)` | Logarit cộng 1 | $\ln(1 + x)$ với $x \gt -1$ (chính xác khi $\lvert x\rvert \ll 1$) | $O(1)$ |
| 24 | `<cmath>` | `std::log2(x)` | Logarit nhị phân | $\log_2(x)$ với $x \gt 0$ | $O(1)$ |
| 25 | `<cmath>` | `std::logb(x)` | Logarit cơ số thực | $\lfloor\log_r\lvert x\rvert\rfloor$ dạng số thực (cơ số $r = \mathrm{FLT\_RADIX}$) | $O(1)$ |
| 26 | `<cmath>` | `std::scalbn(x, n)` | Nhân lũy thừa cơ số r (int) | $x \cdot r^n$ với $r = \mathrm{FLT\_RADIX}$, $n$ kiểu `int` | $O(1)$ |
| 27 | `<cmath>` | `std::scalbln(x, n)` | Nhân lũy thừa cơ số r (long) | $x \cdot r^n$ với $r = \mathrm{FLT\_RADIX}$, $n$ kiểu `long` | $O(1)$ |
| 28 | `<cmath>` | `std::pow(base, exp)` | Lũy thừa | $\mathrm{base}^{\mathrm{exp}}$ | $O(1)$ |
| 29 | `<cmath>` | `std::sqrt(x)` | Căn bậc hai | $\sqrt{x}$ với $x \ge 0$ | $O(1)$ |
| 30 | `<cmath>` | `std::cbrt(x)` | Căn bậc ba | $\sqrt[3]{x} = \operatorname{sgn}(x)\lvert x\rvert^{1/3}$ | $O(1)$ |
| 31 | `<cmath>` | `std::hypot(x, y)`<br>`std::hypot(x, y, z)` *(C++17)* | Độ dài cạnh huyền / Chuẩn Euclid | $\sqrt{x^2 + y^2}$ hoặc $\sqrt{x^2 + y^2 + z^2}$ (tránh tràn trung gian) | $O(1)$ |
| 32 | `<cmath>` | `std::erf(x)` | Hàm lỗi Gauss | $\operatorname{erf}(x) = \frac{2}{\sqrt{\pi}}\int_0^x e^{-t^2}\,dt$ | $O(1)$ |
| 33 | `<cmath>` | `std::erfc(x)` | Hàm lỗi bù | $\operatorname{erfc}(x) = 1 - \operatorname{erf}(x) = \frac{2}{\sqrt{\pi}}\int_x^\infty e^{-t^2}\,dt$ | $O(1)$ |
| 34 | `<cmath>` | `std::tgamma(x)` | Hàm Gamma | $\Gamma(x) = \int_0^\infty t^{x-1} e^{-t}\,dt$ ($\Gamma(n) = (n-1)!$ với $n \in \mathbb{Z}^+$) | $O(1)$ |
| 35 | `<cmath>` | `std::lgamma(x)` | Hàm Log-Gamma | $\ln\lvert\Gamma(x)\rvert$ | $O(1)$ |
| 36 | `<cmath>` | `std::ceil(x)` | Hàm trần (Ceiling) | $\lceil x\rceil = \min\{k \in \mathbb{Z} : k \ge x\}$ | $O(1)$ |
| 37 | `<cmath>` | `std::floor(x)` | Hàm sàn (Floor) | $\lfloor x\rfloor = \max\{k \in \mathbb{Z} : k \le x\}$ | $O(1)$ |
| 38 | `<cmath>` | `std::fmod(x, y)` | Phần dư phép chia thực | $x - \operatorname{trunc}(x / y)\,y$ (phần dư hướng về $0$, cùng dấu $x$) | $O(1)$ |
| 39 | `<cmath>` | `std::trunc(x)` | Cắt phần thập phân | $\operatorname{trunc}(x) = \operatorname{sgn}(x)\lfloor\lvert x\rvert\rfloor$ (cắt phần thập phân về $0$) | $O(1)$ |
| 40 | `<cmath>` | `std::round(x)` | Làm tròn gần nhất | Làm tròn tới số nguyên gần nhất (nửa đơn vị làm tròn xa $0$) | $O(1)$ |
| 41 | `<cmath>` | `std::lround(x)` | Làm tròn gần nhất (long) | $\operatorname{round}(x)$ ép sang `long` | $O(1)$ |
| 42 | `<cmath>` | `std::llround(x)` | Làm tròn gần nhất (long long) | $\operatorname{round}(x)$ ép sang `long long` | $O(1)$ |
| 43 | `<cmath>` | `std::rint(x)` | Làm tròn theo chế độ IEEE-754 | Làm tròn thành số thực nguyên theo chế độ làm tròn hiện hành (có thể báo `FE_INEXACT`) | $O(1)$ |
| 44 | `<cmath>` | `std::lrint(x)` | Làm tròn IEEE-754 (long) | $\operatorname{rint}(x)$ ép sang `long` | $O(1)$ |
| 45 | `<cmath>` | `std::llrint(x)` | Làm tròn IEEE-754 (long long) | $\operatorname{rint}(x)$ ép sang `long long` | $O(1)$ |
| 46 | `<cmath>` | `std::nearbyint(x)` | Làm tròn không phát ngoại lệ | Làm tròn thành số thực nguyên theo chế độ làm tròn hiện hành (không báo `FE_INEXACT`) | $O(1)$ |
| 47 | `<cmath>` | `std::remainder(x, y)` | Phần dư IEC 60559 | $x - n y$ với $n = \operatorname{round}_{\text{even}}(x / y)$ (chuẩn IEC 60559 / IEEE 754) | $O(1)$ |
| 48 | `<cmath>` | `std::remquo(x, y, &quo)` | Phần dư và thương IEC 60559 | $r = x - n y$ như `remainder`, đồng thời lưu ít nhất 3 bit thấp và dấu của thương $n$ vào `quo` | $O(1)$ |
| 49 | `<cmath>` | `std::copysign(x, y)` | Sao chép dấu | $\operatorname{sgn}(y)\lvert x\rvert$ (ghép độ lớn của $x$ và bit dấu của $y$) | $O(1)$ |
| 50 | `<cmath>` | `std::nan(tagp)` | | Tạo giá trị $\mathrm{NaN}$ tĩnh (*quiet NaN*) theo chuỗi `tagp` | $O(\lvert\mathrm{tagp}\rvert)$ ($O(1)$ khi `tagp` rỗng/ngắn) |
| 51 | `<cmath>` | `std::nextafter(from, to)` | | Số thực biểu diễn được kế tiếp sau `from` theo hướng về `to` | $O(1)$ |
| 52 | `<cmath>` | `std::nexttoward(from, to)` | | Số thực biểu diễn được kế tiếp sau `from` theo hướng về `to` (`long double`) | $O(1)$ |
| 53 | `<cmath>` | `std::fdim(x, y)` | Hiệu dương | $\max(x - y,\, 0)$ | $O(1)$ |
| 54 | `<cmath>` | `std::fmax(x, y)` | Giá trị lớn nhất | $\max(x, y)$ (nếu một đối số là $\mathrm{NaN}$, trả đối số còn lại) | $O(1)$ |
| 55 | `<cmath>` | `std::fmin(x, y)` | Giá trị nhỏ nhất | $\min(x, y)$ (nếu một đối số là $\mathrm{NaN}$, trả đối số còn lại) | $O(1)$ |
| 56 | `<cmath>` | `std::fabs(x)` | Giá trị tuyệt đối thực | $\lvert x\rvert$ (trị tuyệt đối số thực) | $O(1)$ |
| 57 | `<cmath>` | `std::abs(x)` | Giá trị tuyệt đối | $\lvert x\rvert$ (quá tải cho số thực trong `<cmath>` và số nguyên trong `<cstdlib>`) | $O(1)$ |
| 58 | `<cmath>` | `std::fma(x, y, z)` | Nhân–cộng gộp (FMA) | $x \cdot y + z$ (tính gộp một lần làm tròn theo chuẩn IEEE 754) | $O(1)$ |
| 59 | `<cmath>` | `std::fpclassify(x)` | | Phân loại $x$ thành `FP_INFINITE`, `FP_NAN`, `FP_NORMAL`, `FP_SUBNORMAL` hoặc `FP_ZERO` | $O(1)$ |
| 60 | `<cmath>` | `std::isfinite(x)` | | $\operatorname{isfinite}(x) \iff \neg\operatorname{isinf}(x) \land \neg\operatorname{isnan}(x)$ | $O(1)$ |
| 61 | `<cmath>` | `std::isinf(x)` | | `true` nếu $x = \pm\infty$, ngược lại `false` | $O(1)$ |
| 62 | `<cmath>` | `std::isnan(x)` | | `true` nếu $x$ là $\mathrm{NaN}$, ngược lại `false` | $O(1)$ |
| 63 | `<cmath>` | `std::isnormal(x)` | | `true` nếu $x$ là số thực chuẩn tắc ($x \neq 0$, hữu hạn, không dưới chuẩn *subnormal*) | $O(1)$ |
| 64 | `<cmath>` | `std::signbit(x)` | | `true` nếu bit dấu của $x$ bằng $1$ (âm, kể cả `-0.0` và `-NaN`) | $O(1)$ |
| 65 | `<cmath>` | `std::isgreater(x, y)` | | $x \gt y$ không ném `FE_INVALID` khi có $\mathrm{NaN}$ (trả `false` nếu có $\mathrm{NaN}$) | $O(1)$ |
| 66 | `<cmath>` | `std::isgreaterequal(x, y)` | | $x \ge y$ không ném `FE_INVALID` khi có $\mathrm{NaN}$ | $O(1)$ |
| 67 | `<cmath>` | `std::isless(x, y)` | | $x \lt y$ không ném `FE_INVALID` khi có $\mathrm{NaN}$ | $O(1)$ |
| 68 | `<cmath>` | `std::islessequal(x, y)` | | $x \le y$ không ném `FE_INVALID` khi có $\mathrm{NaN}$ | $O(1)$ |
| 69 | `<cmath>` | `std::islessgreater(x, y)` | | $(x \lt y) \lor (x \gt y)$ không ném `FE_INVALID` khi có $\mathrm{NaN}$ (trả `false` nếu có $\mathrm{NaN}$) | $O(1)$ |
| 70 | `<cmath>` | `std::isunordered(x, y)` | | `true` nếu $\operatorname{isnan}(x) \lor \operatorname{isnan}(y)$, ngược lại `false` | $O(1)$ |
| 71 | `<cmath>` | `math_errhandling` *(macro)* | | Mặt nạ bit chỉ cơ chế báo lỗi toán học (`MATH_ERRNO`, `MATH_ERREXCEPT`) | $O(1)$ |
| 72 | `<cmath>` | `INFINITY` *(macro)* | | Hằng số $+\infty$ kiểu `float` | $O(1)$ |
| 73 | `<cmath>` | `NAN` *(macro)* | | Hằng số $\mathrm{NaN}$ tĩnh (*quiet NaN*) kiểu `float` | $O(1)$ |
| 74 | `<cmath>` | `HUGE_VAL` *(macro)* | | Giá trị dương tràn / $+\infty$ kiểu `double` | $O(1)$ |
| 75 | `<cmath>` | `HUGE_VALF` *(macro)* | | Giá trị dương tràn / $+\infty$ kiểu `float` | $O(1)$ |
| 76 | `<cmath>` | `HUGE_VALL` *(macro)* | | Giá trị dương tràn / $+\infty$ kiểu `long double` | $O(1)$ |
| 77 | `<algorithm>` | `std::min(a, b)`<br>`std::min(a, b, comp)`<br>`std::min(ilist, comp)` | Cực tiểu | $\min(a, b)$ hoặc $\min_{x \in \mathrm{ilist}} x$ (trả phần tử nhỏ nhất đầu tiên nếu bằng nhau) | $O(1)$ (2 phần tử)<br>$O(n)$ (`ilist` cỡ $n$, $n - 1$ phép so sánh) |
| 78 | `<algorithm>` | `std::max(a, b)`<br>`std::max(a, b, comp)`<br>`std::max(ilist, comp)` | Cực đại | $\max(a, b)$ hoặc $\max_{x \in \mathrm{ilist}} x$ (trả phần tử lớn nhất đầu tiên nếu bằng nhau) | $O(1)$ (2 phần tử)<br>$O(n)$ (`ilist` cỡ $n$, $n - 1$ phép so sánh) |
| 79 | `<algorithm>` | `std::minmax(a, b)`<br>`std::minmax(a, b, comp)`<br>`std::minmax(ilist, comp)` | Cực tiểu và cực đại | $(\min S,\, \max S)$ dạng `std::pair` (với `ilist`: nhỏ nhất đầu tiên, lớn nhất cuối cùng) | $O(1)$ (2 phần tử, 1 phép so sánh)<br>$O(n)$ (`ilist` cỡ $n$, $\le \frac{3}{2}n$ phép so sánh) |
| 80 | `<algorithm>` | `std::min_element(first, last)`<br>`std::min_element(first, last, comp)` | Phần tử nhỏ nhất | Iterator tới $\arg\min_{x \in [\mathrm{first}, \mathrm{last})} x$ (phần tử nhỏ nhất đầu tiên) | $O(n)$ ($\max(n - 1,\, 0)$ phép so sánh) |
| 81 | `<algorithm>` | `std::max_element(first, last)`<br>`std::max_element(first, last, comp)` | Phần tử lớn nhất | Iterator tới $\arg\max_{x \in [\mathrm{first}, \mathrm{last})} x$ (phần tử lớn nhất đầu tiên) | $O(n)$ ($\max(n - 1,\, 0)$ phép so sánh) |
| 82 | `<algorithm>` | `std::minmax_element(first, last)`<br>`std::minmax_element(first, last, comp)` | Cặp phần tử nhỏ nhất và lớn nhất | Cặp iterator $(\mathrm{it}_{\min},\, \mathrm{it}_{\max})$ trên $[\mathrm{first}, \mathrm{last})$ ($\min$ đầu tiên, $\max$ cuối cùng) | $O(n)$ ($\le \max(\lfloor\frac{3}{2}(n - 1)\rfloor,\, 0)$ phép so sánh) |
| 83 | `<numeric>` | `std::accumulate(first, last, init)`<br>`std::accumulate(first, last, init, op)` | Tổng tích lũy (Fold) | $\mathrm{acc}_0 = \mathrm{init},\; \mathrm{acc}_{i+1} = \mathrm{op}(\mathrm{acc}_i, x_i)$ (mặc định $\mathrm{init} + \sum_{i=0}^{n-1} x_i$) | $O(n)$ ($n$ phép `+` hoặc gọi `op`) |
| 84 | `<numeric>` | `std::adjacent_difference(first, last, d_first)`<br>`std::adjacent_difference(first, last, d_first, op)` | Sai phân kề nhau | $y_0 = x_0$, $y_i = x_i - x_{i-1}$ (hoặc $\mathrm{op}(x_i, x_{i-1})$) với $1 \le i \lt n$ | $O(n)$ ($\max(n - 1,\, 0)$ phép `-` hoặc `op`) |
| 85 | `<numeric>` | `std::inner_product(first1, last1, first2, init)`<br>`std::inner_product(first1, last1, first2, init, op1, op2)` | Tích vô hướng (Inner product) | $\mathrm{init} + \sum_{i=0}^{n-1} a_i b_i$ (tổng quát gấp trái bằng `op1` trên kết quả `op2(a_i, b_i)`) | $O(n)$ ($n$ cặp phép tính) |
| 86 | `<numeric>` | `std::partial_sum(first, last, d_first)`<br>`std::partial_sum(first, last, d_first, op)` | Tổng tiền tố (Prefix sum) | $y_k = \sum_{i=0}^{k} x_i$ (hoặc cộng dồn theo `op`) với $0 \le k \lt n$ | $O(n)$ ($\max(n - 1,\, 0)$ phép `+` hoặc `op`) |
| 87 | `<numeric>` | `std::iota(first, last, value)` | Dãy tăng dần liên tiếp | $x_i = \mathrm{value} + i$ (tăng dần qua `++value`) với $0 \le i \lt n$ | $O(n)$ ($n$ phần tử) |
| 88 | `<ratio>` | `std::ratio<Num, Den>` *(mặc định `Den = 1`)* | Phân số tối giản (biên dịch) | Phân số tối giản tại biên dịch $\frac{\mathrm{Num}}{\mathrm{Den}} = \frac{\mathrm{num}}{\mathrm{den}}$ ($\mathrm{Den} \neq 0,\; \mathrm{den} \gt 0,\; \gcd(\lvert\mathrm{num}\rvert, \mathrm{den}) = 1$) | $O(1)$ (biên dịch; runtime $0$) |
| 89 | `<ratio>` | `std::ratio_add<R1, R2>` | Cộng phân số (biên dịch) | $\frac{n_1}{d_1} + \frac{n_2}{d_2} = \frac{n_1 d_2 + n_2 d_1}{d_1 d_2}$ (tối giản tại biên dịch) | $O(1)$ (biên dịch; runtime $0$) |
| 90 | `<ratio>` | `std::ratio_subtract<R1, R2>` | Trừ phân số (biên dịch) | $\frac{n_1}{d_1} - \frac{n_2}{d_2} = \frac{n_1 d_2 - n_2 d_1}{d_1 d_2}$ (tối giản tại biên dịch) | $O(1)$ (biên dịch; runtime $0$) |
| 91 | `<ratio>` | `std::ratio_multiply<R1, R2>` | Nhân phân số (biên dịch) | $\frac{n_1}{d_1} \cdot \frac{n_2}{d_2} = \frac{n_1 n_2}{d_1 d_2}$ (tối giản tại biên dịch) | $O(1)$ (biên dịch; runtime $0$) |
| 92 | `<ratio>` | `std::ratio_divide<R1, R2>` | Chia phân số (biên dịch) | $\frac{n_1}{d_1} \div \frac{n_2}{d_2} = \frac{n_1 d_2}{d_1 n_2}$ với $n_2 \neq 0$ (tối giản tại biên dịch) | $O(1)$ (biên dịch; runtime $0$) |
| 93 | `<ratio>` | `std::ratio_equal<R1, R2>::value`<br>`std::ratio_equal_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} = \frac{n_2}{d_2} \iff (n_1 = n_2 \land d_1 = d_2)$ (dạng tối giản) | $O(1)$ (biên dịch; runtime $0$) |
| 94 | `<ratio>` | `std::ratio_not_equal<R1, R2>::value`<br>`std::ratio_not_equal_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} \neq \frac{n_2}{d_2}$ | $O(1)$ (biên dịch; runtime $0$) |
| 95 | `<ratio>` | `std::ratio_less<R1, R2>::value`<br>`std::ratio_less_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} \lt \frac{n_2}{d_2}$ (so sánh chính xác không tràn) | $O(1)$ (biên dịch; runtime $0$) |
| 96 | `<ratio>` | `std::ratio_less_equal<R1, R2>::value`<br>`std::ratio_less_equal_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} \le \frac{n_2}{d_2}$ | $O(1)$ (biên dịch; runtime $0$) |
| 97 | `<ratio>` | `std::ratio_greater<R1, R2>::value`<br>`std::ratio_greater_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} \gt \frac{n_2}{d_2}$ | $O(1)$ (biên dịch; runtime $0$) |
| 98 | `<ratio>` | `std::ratio_greater_equal<R1, R2>::value`<br>`std::ratio_greater_equal_v<R1, R2>` *(C++17)* | | $\frac{n_1}{d_1} \ge \frac{n_2}{d_2}$ | $O(1)$ (biên dịch; runtime $0$) |
| 99 | `<limits>` | `std::numeric_limits<T>::min()` / `max()` / `lowest()` / `epsilon()` / `infinity()` / `quiet_NaN()` / `digits` / `is_iec559` | | Đặc tính số học của kiểu `T` (cận $[\mathrm{lowest}, \max]$, độ chính xác $\varepsilon_{\mathrm{mach}}$, $\pm\infty$, $\mathrm{NaN}$) | $O(1)$ (`constexpr`) |
| 100 | `<limits>` | `std::float_round_style` *(enum)* | | Kiểu làm tròn số thực: `round_indeterminate` ($-1$), `round_toward_zero` ($0$), `round_to_nearest` ($1$), `round_toward_infinity` ($2$), `round_toward_neg_infinity` ($3$) | $O(1)$ (biên dịch) |
| 101 | `<limits>` | `std::float_denorm_style` *(enum)* | | Hỗ trợ số dưới chuẩn (*subnormal*): `denorm_indeterminate` ($-1$), `denorm_absent` ($0$), `denorm_present` ($1$) | $O(1)$ (biên dịch) |
| 102 | `<functional>` | `std::plus<T>{}(a, b)`<br>`std::plus<>{}(a, b)` *(trong suốt C++14/17)* | Phép cộng | $a + b$ | $O(1)$ (theo phép `+` của `T`) |
| 103 | `<functional>` | `std::minus<T>{}(a, b)`<br>`std::minus<>{}(a, b)` | Phép trừ | $a - b$ | $O(1)$ (theo phép `-` của `T`) |
| 104 | `<functional>` | `std::multiplies<T>{}(a, b)`<br>`std::multiplies<>{}(a, b)` | Phép nhân | $a \cdot b$ | $O(1)$ (theo phép `*` của `T`) |
| 105 | `<functional>` | `std::divides<T>{}(a, b)`<br>`std::divides<>{}(a, b)` | Phép chia | $a / b$ | $O(1)$ (theo phép `/` của `T`) |
| 106 | `<functional>` | `std::modulus<T>{}(a, b)`<br>`std::modulus<>{}(a, b)` | Phép chia lấy dư | $a \bmod b$ (toán tử `%`) | $O(1)$ (theo phép `%` của `T`) |
| 107 | `<functional>` | `std::negate<T>{}(a)`<br>`std::negate<>{}(a)` | Phép đảo dấu | $-a$ | $O(1)$ (theo phép `-` một ngôi của `T`) |
| 108 | `<functional>` | `std::equal_to<T>{}(a, b)`<br>`std::equal_to<>{}(a, b)` | | $a = b$ (toán tử `==`) | $O(1)$ (theo phép `==` của `T`) |
| 109 | `<functional>` | `std::not_equal_to<T>{}(a, b)`<br>`std::not_equal_to<>{}(a, b)` | | $a \neq b$ (toán tử `!=`) | $O(1)$ (theo phép `!=` của `T`) |
| 110 | `<functional>` | `std::greater<T>{}(a, b)`<br>`std::greater<>{}(a, b)` | | $a \gt b$ (toán tử `>`) | $O(1)$ (theo phép `>` của `T`) |
| 111 | `<functional>` | `std::less<T>{}(a, b)`<br>`std::less<>{}(a, b)` | | $a \lt b$ (toán tử `<`) | $O(1)$ (theo phép `<` của `T`) |
| 112 | `<functional>` | `std::greater_equal<T>{}(a, b)`<br>`std::greater_equal<>{}(a, b)` | | $a \ge b$ (toán tử `>=`) | $O(1)$ (theo phép `>=` của `T`) |
| 113 | `<functional>` | `std::less_equal<T>{}(a, b)`<br>`std::less_equal<>{}(a, b)` | | $a \le b$ (toán tử `<=`) | $O(1)$ (theo phép `<=` của `T`) |
| 114 | `<functional>` | `std::logical_and<T>{}(a, b)`<br>`std::logical_and<>{}(a, b)` | AND logic | $a \land b$ (toán tử `&&`) | $O(1)$ (theo phép `&&` của `T`) |
| 115 | `<functional>` | `std::logical_or<T>{}(a, b)`<br>`std::logical_or<>{}(a, b)` | OR logic | $a \lor b$ (hội tuyển logic) | $O(1)$ (theo phép hội tuyển logic của `T`) |
| 116 | `<functional>` | `std::logical_not<T>{}(a)`<br>`std::logical_not<>{}(a)` | NOT logic | $\neg a$ (toán tử `!`) | $O(1)$ (theo phép `!` của `T`) |
| 117 | `<functional>` | `std::bit_and<T>{}(a, b)`<br>`std::bit_and<>{}(a, b)` | AND theo bit | $a \mathbin{\&} b$ (phép AND theo bit, toán tử `&`) | $O(1)$ (theo phép `&` của `T`) |
| 118 | `<functional>` | `std::bit_or<T>{}(a, b)`<br>`std::bit_or<>{}(a, b)` | OR theo bit | $a \mathbin{\vert} b$ (phép OR theo bit) | $O(1)$ (theo phép OR theo bit của `T`) |
| 119 | `<functional>` | `std::bit_xor<T>{}(a, b)`<br>`std::bit_xor<>{}(a, b)` | XOR theo bit | $a \oplus b$ (phép XOR theo bit, toán tử `^`) | $O(1)$ (theo phép `^` của `T`) |
| 120 | `::Fraction`<br>*(alias: `::fraction`, `::frac`)* | `::Fraction::frac<Num, Den>`<br>*(mặc định `Den = 1`)* | | $\frac{\mathrm{Num}}{\mathrm{Den}},\; \mathrm{Den} \neq 0$ | $O(1)$ |
| 121 | `::Fraction` | `::Fraction::frac_wrapper<Num, Den>::value`<br>`::Fraction::tfrac<Num, Den>::value`<br>`::Fraction::dfrac<Num, Den>::value`<br>`::Fraction::frac_v<Num, Den>`<br>`static_cast<double>(::Fraction::frac_wrapper<Num, Den>{})`<br>`::Fraction::frac_wrapper<Num, Den>{}()` | | $\mathrm{value} = \frac{\mathrm{double}(\mathrm{Num})}{\mathrm{double}(\mathrm{Den})},\; \mathrm{Den} \neq 0$ | $O(1)$ |
| 122 | `::Fraction` | `::Fraction::half::value`, `::Fraction::third::value`, `::Fraction::fourth::value`, `::Fraction::two_thirds::value`, `::Fraction::three_fourths::value`, `::Fraction::four_thirds::value`<br>*(hoặc ép kiểu `double(::Fraction::half{})`)* | | $\frac{1}{2},\; \frac{1}{3},\; \frac{1}{4},\; \frac{2}{3},\; \frac{3}{4},\; \frac{4}{3}$ | $O(1)$ |
| 123 | `::Fraction` | `::Fraction::Fraction q(n, d);` *(mặc định `0/1`, `d = 1.0`, hoặc chuyển từ `frac_wrapper<N, D>`)*<br>`q.val()` hoặc `static_cast<double>(q)` | | $\operatorname{val}(n, d) = \begin{cases} \mathrm{NaN}, & d = 0 \\ n/d, & d \neq 0 \end{cases}$ | $O(1)$ |
| 124 | `::Fraction` | `::Fraction::eval(num, den)` | | $\operatorname{eval}(n, d) = \begin{cases} \mathrm{NaN}, & d = 0 \\ n/d, & d \neq 0 \end{cases}$ | $O(1)$ |
| 125 | `::Fraction` | `::Fraction::make(num, den)` *(mặc định `den = 1.0`)* | | $\operatorname{make}(n, d) = \mathrm{Fraction}(n, d)$ ($\mathrm{NaN}$ khi gọi `val()` nếu $d = 0$) | $O(1)$ |
| 126 | `::linearAlgebra::Vector`<br>*(alias: `::vec`)* | `[Tĩnh]` `::linearAlgebra::Vector::Vector<M> v;` / `StaticVector<M>(val)` / `Vector<M>(arr)` / `Vector<M>({...})` / `::linearAlgebra::Vector::Vector<M>::zero()`<br>`[Động]` `::linearAlgebra::Vector::vector_m v(dim, val);` / `Vector<0>({...})` / `Vector<0>(stdVec)` / `::linearAlgebra::Vector::Vector<0>::zero(dim)` | | $\mathbf{0} = (0, \dots, 0)^\top \in \mathbb{R}^m,\; v_i = \mathrm{val}\; (0 \le i \lt m)$, với $m = M \gt 0$ (tĩnh) hoặc $m \ge 0$ (động) | $O(m)$ |
| 127 | `::linearAlgebra::Vector` | `v[i]`, `v(i)`, `v.at(i)` `[Động, kiểm biên]`<br>`v.size()`, `v.dim()`, `v.empty()`, `v.begin()`/`v.end()`/`v.cbegin()`/`v.cend()`<br>`v.resize(n, val)` `[Động]`<br>`v.print(os)`, `v.toString()`, `os << v` | | $v_i = \mathbf{v}[i] = \mathbf{v}(i),\; \dim(\mathbf{v}) = m$ (`[Động]`: `at`/`[]`/`()` ném `std::out_of_range` nếu $i \ge m$; `resize` ánh xạ $\mathbf{v} \mapsto \mathbb{R}^n$) | $O(1)$ (truy cập/meta)<br>$O(n)$ (`resize`)<br>$O(m)$ (`print`/`toString`/`<<`) |
| 128 | `::linearAlgebra::Vector` | `+v`, `-v` `[Tĩnh & Động]` | Đổi dấu vector | $(\pm\mathbf{v})_i = \pm v_i,\quad 0 \le i \lt m$ | $O(m)$ |
| 129 | `::linearAlgebra::Vector` | `a + b`, `a - b`, `a += b`, `a -= b` `[Tĩnh & Động]` | Cộng / Trừ vector | $(\mathbf{a} \pm \mathbf{b})_i = a_i \pm b_i,\quad 0 \le i \lt m$ | $O(m)$ |
| 130 | `::linearAlgebra::Vector` | `v * s`, `s * v`, `v *= s` `[Tĩnh & Động]` | Nhân vector với vô hướng | $(s\mathbf{v})_i = s\,v_i,\quad 0 \le i \lt m$ | $O(m)$ |
| 131 | `::linearAlgebra::Vector` | `v / s`, `v /= s` `[Tĩnh & Động]` | Chia vector cho vô hướng | $(\mathbf{v}/s)_i = \begin{cases} \mathrm{NaN}, & s = 0 \\ v_i / s, & s \neq 0 \end{cases}$ | $O(m)$ (kể cả $s = 0$) |
| 132 | `::linearAlgebra::Vector` | `::linearAlgebra::Vector::dot(a, b)` hoặc `a.dot(b)` `[Tĩnh & Động]` | Tích vô hướng (Dot product) | $\mathbf{a} \cdot \mathbf{b} = \sum_{i=0}^{m-1} a_i b_i$ | $O(m)$ |
| 133 | `::linearAlgebra::Vector` | `::linearAlgebra::Vector::norm(v)` hoặc `v.norm()` `[Tĩnh & Động]` | Chuẩn Euclid (L2 norm) | $\lVert\mathbf{v}\rVert_2 = \sqrt{\sum_{i=0}^{m-1} v_i^2} = \sqrt{\mathbf{v} \cdot \mathbf{v}}$ | $O(m)$ |
| 134 | `::linearAlgebra::Matrix`<br>*(alias: `::matrix`)* | `::linearAlgebra::Matrix::Gauss::Det(a, n)` | Định thức bằng khử Gauss | $\det(\mathbf{A}) = (-1)^s \prod_{k=0}^{n-1} U_{k,k}$ (trả $0$ nếu $n = 0$ hoặc $\lvert U_{k,k}\rvert \le \tau$ với $\tau = \varepsilon_{\mathrm{mach}}\,n\,\max_{i,j}\lvert A_{i,j}\rvert$) | $O(n^3)$ ($\approx \frac{2}{3}n^3$ FLOPs; sớm nhất $O(n^2)$) |
| 135 | `::linearAlgebra::Matrix` | `::linearAlgebra::Matrix::Gauss::Inv(a, inv, n)` | Nghịch đảo ma trận Gauss–Jordan | $[\mathbf{A}\mid\mathbf{I}_n] \longrightarrow [\mathbf{I}_n\mid\mathbf{A}^{-1}]$ (Gauss–Jordan đổi hàng cục bộ tại chỗ, ngưỡng trụ $\tau = \varepsilon_{\mathrm{mach}}\,n\,\max_{i,j}\lvert A_{i,j}\rvert$) | $O(n^3)$ ($\approx 3n^3$ FLOPs; sớm nhất $O(n^2)$) |
| 136 | `::linearAlgebra::Matrix` | `::linearAlgebra::Matrix::Gauss::Solve(mat, rhs, sol, n)` | Giải hệ tuyến tính bằng khử Gauss | $\mathbf{A}\mathbf{x} = \mathbf{b}$ qua $[\mathbf{A}\mid\mathbf{b}] \to [\mathbf{U}\mid\tilde{\mathbf{b}}]$ và thế ngược $x_i = \frac{\tilde{b}_i - \sum_{j=i+1}^{n-1} U_{i,j} x_j}{U_{i,i}}$ (tại chỗ, ngưỡng trụ $\tau = \varepsilon_{\mathrm{mach}}\,n\,\max_{i,j}\lvert A_{i,j}\rvert$) | $O(n^3)$ ($\approx \frac{2}{3}n^3 + n^2$ FLOPs; sớm nhất $O(n^2)$) |
| 137 | `::linearAlgebra::Matrix` | `[Tĩnh]` `::linearAlgebra::Matrix::Matrix<M, N> A;` / `StaticMatrix<M, N>(val)` / `Matrix<M, N>(arr1D)` / `Matrix<M, N>({{...}})` / `Matrix<M, N>::zero()` / `Matrix<M, M>::identity()` / `Matrix<M, M>::diag(d)`<br>`[Động]` `::linearAlgebra::Matrix::matrix_mxn A(r, c, val);` / `Matrix<0, 0>(dim)` / `Matrix<0, 0>({{...}})` / `Matrix<0, 0>(vals, r, c)` / `Matrix<0, 0>::zero(r, c)` / `Matrix<0, 0>::identity(dim)` / `Matrix<0, 0>::diag(d)` | | `[Tĩnh]` $\mathbf{0}_{M \times N}$; `[Động]` $\mathbf{0}_{r \times c'}$ ($c' = c$ nếu $c \neq 0$, ngược lại $c' = r$)<br>$\mathbf{I}_n: I_{i,j} = \delta_{i,j}$; $\mathbf{D} = \operatorname{diag}(d): D_{i,j} = d_i\,\delta_{i,j}$ | $O(rc)$ (ctor/`zero`; $O(1)$ cho `Matrix<0, 0>()`)<br>$O(n^2)$ (`identity`/`diag`) |
| 138 | `::linearAlgebra::Matrix` | `A(r, c)`, `A.at(r, c)` `[Động, kiểm biên]`<br>`A.rowCount()`, `A.colCount()`, `A.m()`, `A.n()`, `A.isSquare()`, `A.empty()`, `A.begin()`/`A.end()`/`A.cbegin()`/`A.cend()`<br>`A.resize(r, c, val)` `[Động]`<br>`A.print(os)`, `A.toString()`, `os << A` | | $A_{r,c} = \mathrm{data}[r \cdot N + c]$ (lưu theo hàng *row-major*); `isSquare`: $M = N$; `[Động]`: `at`/`()` ném `std::out_of_range` nếu $r \ge \mathrm{rows} \lor c \ge \mathrm{cols}$ | $O(1)$ (truy cập/meta)<br>$O(rc)$ (`resize`/`print`/`toString`/`<<`) |
| 139 | `::linearAlgebra::Matrix` | `+A`, `-A`, `A + B`, `A - B`, `A += B`, `A -= B`, `A * s`, `s * A`, `A *= s`, `A / s`, `A /= s` `[Tĩnh & Động]` | Đại số ma trận – vô hướng | $(\pm\mathbf{A})_{r,c} = \pm A_{r,c}$; $(\mathbf{A} \pm \mathbf{B})_{r,c} = A_{r,c} \pm B_{r,c}$; $(s\mathbf{A})_{r,c} = s A_{r,c}$<br>$(\mathbf{A}/s)_{r,c} = \begin{cases} \mathrm{NaN}, & s = 0 \\ A_{r,c}/s, & s \neq 0 \end{cases}$ | $O(rc)$ (tĩnh $O(MN)$) |
| 140 | `::linearAlgebra::Matrix` | `A * v` `[Tĩnh & Động]` | Nhân ma trận với vector | $y_i = (\mathbf{A}\mathbf{v})_i = \sum_{j=0}^{N-1} A_{i,j}\,v_j,\quad 0 \le i \lt M$ | $\Theta(MN)$ ($\approx 2MN$ FLOPs) |
| 141 | `::linearAlgebra::Matrix` | `A * B` `[Tĩnh & Động]` | Nhân hai ma trận | $C_{i,j} = (\mathbf{A}\mathbf{B})_{i,j} = \sum_{k=0}^{N-1} A_{i,k}\,B_{k,j},\quad 0 \le i \lt M,\; 0 \le j \lt P$ | $\Theta(MNP)$ ($\approx 2MNP$ FLOPs, vòng `i-k-j`) |
| 142 | `::linearAlgebra::Matrix` | `A.transpose()` hoặc `::linearAlgebra::Matrix::transposeH(H)` `[Tĩnh & Động]` | Chuyển vị ma trận | $(\mathbf{A}^\top)_{j,i} = A_{i,j},\quad \mathbf{A} \in \mathbb{R}^{M \times N} \mapsto \mathbf{A}^\top \in \mathbb{R}^{N \times M}$ | $\Theta(MN)$ |
| 143 | `::linearAlgebra::Matrix` | `A.trace()` `[Tĩnh & Động]`<br>`ops.trace(M)` `[Động, kế thừa IMatrixOp]`<br>`::linearAlgebra::Matrix::MatrixOps::trace(S)` `[Tĩnh]` | Vết ma trận (Trace) | $\operatorname{tr}(\mathbf{A}) = \sum_{i=0}^{n-1} A_{i,i}$ (yêu cầu ma trận vuông $M = N$) | $\Theta(n)$ |
| 144 | `::linearAlgebra::Matrix` | `A.determinant()` `[Tĩnh & Động]`<br>`ops.determinant(M)` `[Động, kế thừa IMatrixOp]`<br>`::linearAlgebra::Matrix::MatrixOps::determinant(S)` `[Tĩnh]` | Định thức ma trận | $\det(\mathbf{A}) = \mathrm{Gauss::Det}(\mathbf{A}, n)$ (chạy trên bản sao; trả $0$ nếu suy biến, rỗng hoặc không vuông) | $O(n^3)$ ($\approx \frac{2}{3}n^3$ FLOPs; $O(1)$ nếu rỗng/không vuông) |
| 145 | `::linearAlgebra::Matrix` | `A.inverse()` `[Tĩnh & Động]`<br>`ops.inverse(M)` `[Động, kế thừa IMatrixOp]`<br>`::linearAlgebra::Matrix::MatrixOps::inverse(S)` `[Tĩnh]` | Ma trận nghịch đảo | $\mathbf{A}^{-1}$ thỏa $\mathbf{A}\mathbf{A}^{-1} = \mathbf{I}_n$ qua `Gauss::Inv` (trả $\mathbf{0}$ nếu suy biến, rỗng hoặc không vuông) | $O(n^3)$ ($\approx 3n^3$ FLOPs) |
| 146 | `::linearAlgebra::Matrix` | `ops.logDet2PiS(S)` `[Động]`<br>`::linearAlgebra::Matrix::MatrixOps::logDet2PiS(S)` `[Tĩnh]` | Log định thức 2πS | $\ln\lvert 2\pi\mathbf{S}\rvert = M\ln(2\pi) + \ln(\tilde{d})$, với $\tilde{d} = \begin{cases} \det(\mathbf{S}), & 0 \lt \det(\mathbf{S}) \lt \infty \\ 10^{-12}, & \text{ngược lại} \end{cases}$ | $O(M^3)$ |
| 147 | `::linearAlgebra`<br>*(alias: `::linalg`)* | `::linearAlgebra::blendVector(a, b, weight)` `[Tĩnh & Động]` | Nội suy tuyến tính vector (Lerp) | $\mathbf{r} = (1 - w)\mathbf{a} + w\mathbf{b}$, với $w = \operatorname{clamp}(\mathrm{weight}, 0, 1)$ nếu hữu hạn, ngược lại $w = 0$ | $O(m)$ |
| 148 | `::linearAlgebra` | `::linearAlgebra::blendVectors(vectors, weights)` `[Tĩnh & Động]` | Trung bình trọng số chuẩn hóa | $\mathbf{r} = \sum_{k \in \mathcal{A}} \alpha_k \mathbf{v}_k,\; \alpha_k = \frac{w_k / w_{\max}}{\sum_{j \in \mathcal{A}} w_j / w_{\max}}$, với $\mathcal{A} = \{k : \operatorname{isfinite}(w_k) \land w_k \gt 0\},\; w_{\max} = \max_{k \in \mathcal{A}} w_k$ | $O(K(m + 1))$ ($O(Km)$ với $m \ge 1$) |
| 149 | `::linearAlgebra` | `::linearAlgebra::blendScalar(a, b, weight)` | Nội suy tuyến tính vô hướng (Lerp) | $r = (1 - w)a + wb,\; w = \operatorname{clamp}(\mathrm{weight}, 0, 1)$ (trả $\mathrm{NaN}$ nếu `weight` hoặc đầu mút đang dùng không hữu hạn) | $O(1)$ |
| 150 | `::linearAlgebra` | `::linearAlgebra::blendSpeed(v1, v2, weight)` | Pha trộn tốc độ không âm | $s = (1 - w)s_1 + w s_2$, với $s_1 = v_1$ nếu $v_1 \ge 0$ hữu hạn (ngược lại $0$), $s_2 = v_2$ nếu $v_2 \ge 0$ hữu hạn (ngược lại $s_1$), $w = \operatorname{clamp}(\mathrm{weight}, 0, 1)$ (nếu hữu hạn, ngược lại $0$) | $O(1)$ |
| 151 | `::linearAlgebra` | `::linearAlgebra::tryAngleBetween(a, b, angleOut, minNorm)`<br>`::linearAlgebra::angleBetween(a, b, minNorm)`<br>*(mặc định `minNorm = 0.0`)* `[Tĩnh & Động]` | Công thức nửa góc Kahan | $\theta = 2\operatorname{atan2}\!\left(\lVert\hat{\mathbf{a}} - \hat{\mathbf{b}}\rVert_2,\; \lVert\hat{\mathbf{a}} + \hat{\mathbf{b}}\rVert_2\right) \in [0, \pi]$ với $\hat{\mathbf{u}} = \frac{\mathbf{u}/\lVert\mathbf{u}\rVert_\infty}{\lVert\mathbf{u}/\lVert\mathbf{u}\rVert_\infty\rVert_2}$ (công thức nửa góc Kahan, tương đương $\arccos\frac{\mathbf{a}\cdot\mathbf{b}}{\lVert\mathbf{a}\rVert_2\lVert\mathbf{b}\rVert_2}$) | $O(m)$ (3 lượt duyệt tuyến tính) |
| 152 | `::linearAlgebra` | `::linearAlgebra::shortestAngleDiff(psi1, psi2)` | Hiệu góc ngắn nhất | $\Delta\psi = \operatorname{atan2}(\sin(\psi_2 - \psi_1),\; \cos(\psi_2 - \psi_1)) \in (-\pi, \pi]$ (ánh xạ $-\pi \mapsto +\pi$; trả $0$ nếu không hữu hạn) | $O(1)$ |
| 153 | `::linearAlgebra` | `::linearAlgebra::lerpAngle(psi1, psi2, weight)` | Nội suy góc theo cung ngắn nhất | $\psi = \operatorname{wrap}_{[0, 2\pi)}\!\left(\psi_1 + w \cdot \Delta\psi(\psi_1, \psi_2)\right) \in [0, 2\pi)$, với $w = \operatorname{clamp}(\mathrm{weight}, 0, 1)$ (nếu hữu hạn, ngược lại $0$) | $O(1)$ |
| 154 | `::mathEngine` | `::mathEngine::MathEngine::sigmaSum(data, f)`<br>`::mathEngine::MathEngine::sigmaSum(data)` | Tổng Sigma | $S = \sum_{x \in \mathrm{data}} f(x)$ và $S = \sum_{x \in \mathrm{data}} x$ | $O(n \cdot T_f)$ (có `f`) / $O(n)$ (trực tiếp) |
| 155 | `::mathEngine` | `::mathEngine::MathEngine::productPi(data, f)`<br>`::mathEngine::MathEngine::productPi(data)` | Tích Pi | $P = \prod_{x \in \mathrm{data}} f(x)$ và $P = \prod_{x \in \mathrm{data}} x$ (trả $1$ nếu `data` rỗng) | $O(n \cdot T_f)$ (có `f`) / $O(n)$ (trực tiếp) |
| 156 | `::mathEngine` | `::mathEngine::MathEngine::logLikelihood(data, p)` | Log-likelihood rời rạc | $\ell = \sum_{x \in \mathrm{data}} \ln\!\left(\max(p(x),\, 10^{-15})\right)$ | $O(n \cdot T_p)$ ($n$ lần gọi `p`) |
| 157 | `::mathEngine` | `::mathEngine::wrapAngle2Pi(psi)`<br>`::mathEngine::MathEngine::wrapAngle2Pi(psi)` | Chuẩn hóa góc vào [0, 2π) | $\operatorname{wrap}_{[0, 2\pi)}(\psi) = \psi - 2\pi\lfloor \psi / (2\pi) \rfloor \in [0, 2\pi)$ (trả $0$ nếu không hữu hạn) | $O(1)$ |
| 158 | `::mathEngine` | `::mathEngine::MathEngine::solve(A, b, x)` `[Động]`<br>`::mathEngine::MathEngine::solve<N>(A, b, x)` `[Tĩnh]` | Giải hệ phương trình tuyến tính | Giải hệ tuyến tính $\mathbf{A}\mathbf{x} = \mathbf{b}$ qua `Gauss::Solve` trên bản sao (trả `false` nếu suy biến hoặc lệch cỡ) | $O(n^3)$ ($\approx \frac{2}{3}n^3 + n^2$ FLOPs) |
| 159 | `::calculus` | `::calculus::derivative(f, x, h, ::calculus::DiffOrder::Central2)`<br>*(mặc định `h = 1.0e-6`, `order = Central2`)* | Sai phân trung tâm bậc 2 | $f'(x) \approx \frac{f(x_+) - f(x_-)}{x_+ - x_-}$ với $x_\pm = \mathrm{fl}(x \pm h)$ (sai phân trung tâm bậc 2, $O(h^2)$) | $O(T_f)$ ($2$ lần gọi `f`) |
| 160 | `::calculus` | `::calculus::derivative(f, x, h, ::calculus::DiffOrder::Central4)` | Sai phân trung tâm bậc 4 | $f'(x) \approx \frac{f(x - 2h) - 8f(x - h) + 8f(x + h) - f(x + 2h)}{12h}$ (sai phân trung tâm bậc 4, $O(h^4)$) | $O(T_f)$ ($4$ lần gọi `f`) |
| 161 | `::calculus` | `::calculus::derivativeAdaptive(f, x, order)`<br>*(mặc định `order = ::calculus::DiffOrder::Central2`)* | Đạo hàm bước thích nghi | Tự chọn bước $h = \varepsilon_{\mathrm{mach}}^{1/3}\max(1, \lvert x\rvert)$ (`Central2`) hoặc $h = \varepsilon_{\mathrm{mach}}^{1/5}\max(1, \lvert x\rvert)$ (`Central4`) | $O(T_f)$ ($2$ lần với `Central2`; $4$ với `Central4`) |
| 162 | `::calculus` | `::calculus::derivative(y1, y0, dt)` *(vô hướng & vector)* `[Tĩnh & Động]` | Sai phân lùi rời rạc | $\frac{dy}{dt} \approx \frac{y_1 - y_0}{\Delta t}$ và $\left(\frac{d\mathbf{y}}{dt}\right)_i \approx \frac{y_{1,i} - y_{0,i}}{\Delta t}$ (trả $\mathrm{NaN}$ nếu $\Delta t \le 0$ hoặc không hữu hạn) | $O(1)$ (vô hướng)<br>$O(m)$ (vector) |
| 163 | `::calculus` | `::calculus::gradient(f, x, h)` *(mặc định `h = 1.0e-6`)* `[Tĩnh & Động]` | Gradient sai phân trung tâm | $(\nabla f(\mathbf{x}))_i \approx \frac{f(\mathbf{x} + (x_+ - x_i)\mathbf{e}_i) - f(\mathbf{x} - (x_i - x_-)\mathbf{e}_i)}{x_+ - x_-}$ với $x_\pm = \mathrm{fl}(x_i \pm h)$ | $O(M \cdot T_f)$ ($2M$ lần gọi `f`) |
| 164 | `::calculus` | `::calculus::differential(f, x, dx, h)` *(vô hướng, mặc định `h = 1.0e-6`)* | Vi phân bậc nhất | $df = f'(x)\,dx$ (tính $f'(x)$ theo `Central2`) | $O(T_f)$ ($2$ lần gọi `f`) |
| 165 | `::calculus` | `::calculus::differential(f, x, dx, h)` *(đa biến, mặc định `h = 1.0e-6`)* `[Tĩnh & Động]` | Vi phân toàn phần | $df = \nabla f(\mathbf{x}) \cdot d\mathbf{x} = \sum_{i=0}^{M-1} \frac{\partial f}{\partial x_i}\,dx_i$ | $O(M \cdot T_f)$ ($2M$ lần gọi `f` + $O(M)$ `dot`) |
| 166 | `::calculus` | `::calculus::limit(f, x0, side, h0, tol, maxSteps)`<br>*(mặc định `side = ::calculus::LimitSide::TwoSided`, `h0 = 1.0e-2`, `tol = 1.0e-9`, `maxSteps = 40`; `LimitSide`: `TwoSided`, `Left`, `Right`)* | Giới hạn số (chia đôi bước) | $L = \lim_{x \to x_0^{\pm}} f(x)$ qua chia đôi bước $h_k = h_0 2^{-k}$ (không gọi $f(x_0)$), kiểm tra $\lvert y_k - y_{k-1}\rvert \le \mathrm{tol}\max(1, \lvert y_k\rvert)$ ($k \ge 3$, 2 bước liên tiếp) và điểm dò $x_0 \pm 0.7 h_k$; hai phía kiểm tra $\lvert R - L\rvert \le 10\,\mathrm{tol}\max(1, \lvert L\rvert, \lvert R\rvert)$ và trả $\frac{1}{2}(L + R)$ | $O(S \cdot T_f)$ với $S = \mathrm{maxSteps}$ ($\le 2S$ lần gọi `f` cho `Left`/`Right`; $\le 4S$ cho `TwoSided`) |
| 167 | `::calculus` | `::calculus::integral(f, a, b, panels)` *(mặc định `panels = 1000`)* | Quy tắc Simpson 1/3 hợp thành | $\int_a^b f(x)\,dx \approx \sigma\frac{h}{3}\!\left[f(a') + f(b') + 4\sum_{i\text{ lẻ}} f(a'+ih) + 2\sum_{i\text{ chẵn}} f(a'+ih)\right]$, $N \ge 2$ chẵn, $\sigma = \operatorname{sgn}(b-a)$, $a' = \min(a, b),\; b' = \max(a, b),\; h = \frac{b'-a'}{N}$ (Simpson 1/3 hợp thành, $O(h^4)$) | $O(N_{\mathrm{eff}} \cdot T_f)$ ($N_{\mathrm{eff}} + 1$ lần gọi `f`, $N_{\mathrm{eff}} \ge 2$ chẵn; $O(1)$ khi $a = b$) |
| 168 | `::calculus` | `::calculus::smoothstep(x, edge0, edge1)` | Nội suy Hermite bậc ba (Smoothstep) | $S(u) = 3u^2 - 2u^3$ với $u = \operatorname{clamp}\!\left(\frac{x - e_0}{e_1 - e_0}, 0, 1\right)$ (tự chia đôi khoảng nếu $e_1 - e_0$ tràn; trả $\mathbf{1}_{x \gt e_0}$ nếu $e_1 \le e_0$) | $O(1)$ |
| 169 | `::calculus` | `::calculus::cvExtrapolate(pos, vel, dt)` `[Tĩnh & Động]` | Ngoại suy vận tốc không đổi | $\mathbf{p}(t + \Delta t) = \mathbf{p}(t) + \mathbf{v}(t)\,\Delta t$ | $O(D)$ |
| 170 | `::calculus` | `::calculus::cvExtrapolate(state, dt)` `[Tĩnh & Động]` | Ngoại suy trạng thái vận tốc không đổi | $\begin{bmatrix}\mathbf{p}(t + \Delta t)\\ \mathbf{v}(t + \Delta t)\end{bmatrix} = \begin{bmatrix}\mathbf{p}(t) + \mathbf{v}(t)\,\Delta t\\ \mathbf{v}(t)\end{bmatrix}$ (yêu cầu kích thước chẵn $N \ge 2$) | $O(N)$ |
| 171 | `::calculus` | `::calculus::maxFinite(first, last, upperCutoff, emptyFallback)`<br>`::calculus::maxFinite(range, upperCutoff, emptyFallback)`<br>`::calculus::maxFinite(range2d, upperCutoff, emptyFallback)`<br>*(mặc định `upperCutoff = +∞`, `emptyFallback = NaN`)* | Giá trị hữu hạn lớn nhất dưới ngưỡng | $\max\{x : \operatorname{isfinite}(x) \land x \lt \mathrm{upperCutoff}\}$ (trả `emptyFallback`, mặc định $\mathrm{NaN}$, nếu không tìm thấy) | $O(n)$ (1D)<br>$O(RC)$ (2D đều; tổng quát $O(\sum_r \lvert\mathrm{row}_r\rvert)$) |
| 172 | `::Probability` | `g.Mahalanobis(nu, S)` `[Tĩnh & Động]` | Bình phương khoảng cách Mahalanobis | $d^2 = \boldsymbol{\nu}^\top \mathbf{S}^{-1} \boldsymbol{\nu}$ (tính bình phương khoảng cách qua giải hệ $\mathbf{S}\mathbf{y} = \boldsymbol{\nu}$ rồi lấy $\boldsymbol{\nu} \cdot \mathbf{y}$; trả $+\infty$ nếu $\mathbf{S}$ suy biến) | $O(m^3)$ ($\approx \frac{2}{3}m^3 + m^2$ FLOPs) |
| 173 | `::Probability` | `::Probability::Gaussian::kalmanGain(P, H, S)` `[Tĩnh & Động]` | Hệ số khuếch đại Kalman (Kalman gain) | $\mathbf{K} = \mathbf{P}\mathbf{H}^\top\mathbf{S}^{-1}$ (trả $\mathbf{0}$ nếu $\mathbf{S}$ suy biến) | $O(M^2 N + M N^2 + N^3)$ |
| 174 | `::Probability` | `::Probability::Gaussian::covarianceIntersection(omegas, xs, Ps)` `[Tĩnh & Động]` | Hợp nhất hiệp phương sai (Covariance Intersection) | $\mathbf{P}_{\mathrm{fused}}^{-1} = \sum_{i=0}^{N-1} \omega_i \mathbf{P}_i^{-1}$<br>$\hat{\mathbf{x}}_{\mathrm{fused}} = \mathbf{P}_{\mathrm{raw}}\sum_{i=0}^{N-1} \omega_i \mathbf{P}_i^{-1}\hat{\mathbf{x}}_i$<br>$\mathbf{P}_{\mathrm{fused}} = \frac{1}{2}(\mathbf{P}_{\mathrm{raw}} + \mathbf{P}_{\mathrm{raw}}^\top)$ với $\mathbf{P}_{\mathrm{raw}} = (\mathbf{P}_{\mathrm{fused}}^{-1})^{-1}$; nếu suy biến quay về $\hat{\mathbf{x}}_{\mathrm{fb}} = \sum_{i=0}^{N-1} \omega_i \hat{\mathbf{x}}_i$, $\mathbf{P}_{\mathrm{fb}} = \sum_{i=0}^{N-1} \omega_i \mathbf{P}_i$ | $O(N m^3)$ ($\approx \frac{11}{3}(N + 1)m^3$ FLOPs; sớm nhất $O(m^3 + N m^2)$) |
| 175 | `::Probability` | `g.compute(nu, S)` `[Tĩnh & Động]` | Mật độ xác suất Gaussian đa biến (PDF) | $p(\boldsymbol{\nu}) = \exp\!\left(-\frac{1}{2}\left(d^2 + m\ln(2\pi) + \ln\det(\mathbf{S})\right)\right)$ (trả $0$ nếu $\det(\mathbf{S}) \le 0$ hoặc không hữu hạn, hoặc $d^2$ không hữu hạn) | $O(m^3)$ ($\approx \frac{4}{3}m^3$ FLOPs: `Det` + `Solve`) |
| 176 | `::Probability` | `g.logLikelihood(nu, S)` `[Tĩnh & Động]` | Log-likelihood Gaussian đa biến | $\ell(\boldsymbol{\nu}) = -\frac{1}{2} d^2 - \frac{1}{2}\operatorname{logDet2PiS}(\mathbf{S})$ (bản động trả $-\infty$ ngay khi $d^2$ không hữu hạn; bản tĩnh không cắt ngắn) | $O(m^3)$ ($\approx \frac{4}{3}m^3$ FLOPs; bản động bỏ qua `Det` nếu `d2` không hữu hạn) |
| 177 | `::Probability` | `::Probability::forwardAuction(costMatrix, config)`<br>*(mặc định `config = ::Probability::AuctionConfig{}`: `costOffset = 10.0`, `epsilonNumerator = 0.05`, `maxIterations = 100`, `costInf = +∞`)* | Thuật toán đấu giá thuận Bertsekas | $C_{\max} = \max\{c_{ij}\text{ hữu hạn} \lt c_\infty\}$, $\mathrm{ceiling} = C_{\max} + \delta$, $\varepsilon = \frac{\varepsilon_{\mathrm{num}}}{N + 1}$<br>$v_{ij} = (\mathrm{ceiling} - c_{ij}) - p_j$, $\mathrm{bid} = v_{i,j^*} - v_{i,j^{(2)}} + \varepsilon$<br>Cực đại hóa $\sum_{i \in \mathrm{dom}(\pi)}\left((C_{\max}+\delta) - c_{i,\pi(i)}\right)$ với mức cơ sở không gán $0$ (tối đa `maxIterations` vòng) | $O(K_{\max} \cdot NM)$ với $K_{\max} = \mathrm{maxIterations}$ (tốt nhất $O(NM)$; không giới hạn vòng: $O(NM^2\frac{C_{\max} - C_{\min} + \delta}{\varepsilon_{\mathrm{num}}})$) |

---

## Ví dụ sử dụng nhanh từ tệp `.cpp`

Tạo tệp `main.cpp` cùng thư mục với `hmath.h` và `hmath.cpp`:

```cpp
#include <iostream>
#include <vector>
#include "hmath.h"

int main() {
    // 1. ::Fraction (và alias ::frac) — phân số biên dịch & runtime
    constexpr double halfVal = ::frac::frac_v<1, 2>;
    double runtimeRatio = ::Fraction::eval(7.0, 2.0);
    std::cout << "1/2 = " << halfVal << ", 7/2 = " << runtimeRatio << "\n";

    // 2. ::vec & ::linalg — tích vô hướng và góc Kahan ổn định tỷ lệ
    ::vec::StaticVector<2> a{3.0, 4.0};
    ::vec::StaticVector<2> b{1.0, 0.0};
    double dotAB = ::vec::dot(a, b);
    double theta = ::linalg::angleBetween(a, b);
    std::cout << "a . b = " << dotAB << ", angle(a, b) = " << theta << " rad\n";

    // 3. ::matrix & ::mathEngine — giải hệ Ax = b (tĩnh)
    ::matrix::StaticMatrix<2, 2> A{{4.0, 1.0}, {1.0, 3.0}};
    ::vec::StaticVector<2> rhs{1.0, 2.0};
    ::vec::StaticVector<2> x;
    if (::mathEngine::MathEngine::solve<2>(A, rhs, x)) {
        std::cout << "Nghiem Ax = b: " << x << "\n";
    }

    // 4. ::calculus — đạo hàm thích nghi bậc 4 & tích phân Simpson 1/3
    auto f = [](double t) { return t * t * t; };
    double df   = ::calculus::derivativeAdaptive(f, 2.0, ::calculus::DiffOrder::Central4);
    double area = ::calculus::integral(f, 0.0, 2.0, 100);
    std::cout << "f'(2) = " << df << ", integral_0^2 x^3 dx = " << area << "\n";

    // 5. ::Probability — Gaussian đa biến (động) & Bertsekas Forward Auction
    ::Probability::Gaussian g;
    ::linearAlgebra::Vector::vector_m nu{0.5, -0.2};
    ::linearAlgebra::Matrix::matrix_mxn S{{2.0, 0.3}, {0.3, 1.5}};
    std::cout << "Mahalanobis d^2 = " << g.Mahalanobis(nu, S)
              << ", logL = " << g.logLikelihood(nu, S) << "\n";

    std::vector<std::vector<double>> cost = {{1.0, 5.0}, {4.0, 2.0}};
    std::vector<int> assign = ::Probability::forwardAuction(cost);
    std::cout << "Auction assignment: [" << assign[0] << ", " << assign[1] << "]\n";
    return 0;
}
```

Biên dịch
```bash
g++ -std=gnu++17 -O2 main.cpp hmath.cpp -o build/demo.exe
```

---

## Các lưu ý số học & Hợp đồng API quan trọng

1. **Hàm `Gauss::*` ghi đè dữ liệu tại chỗ:** `Gauss::Det(a, n)`, `Gauss::Inv(a, inv, n)` và `Gauss::Solve(mat, rhs, sol, n)` trực tiếp biến đổi mảng `a`/`mat`/`rhs` truyền vào (`hmath.cpp:102-216`). Hãy dùng `Matrix::determinant()`, `Matrix::inverse()` hoặc `MathEngine::solve()` nếu cần bảo toàn dữ liệu gốc.
2. **Ngưỡng `MatrixOps::logDet2PiS` khác với mô tả `max` thông thường:** Cả bản tĩnh (`hmath.h:1903`) và bản động (`hmath.cpp:389`) chỉ thay $\det(\mathbf{S})$ bằng $10^{-12}$ khi $\det(\mathbf{S}) \le 0$ hoặc không hữu hạn. Nếu $0 < \det(\mathbf{S}) < 10^{-12}$, giá trị $\det(\mathbf{S})$ vẫn được giữ nguyên (không kẹp lên $10^{-12}$).
3. **Khác biệt xử lý lỗi giữa `[Tĩnh]` và `[Động]`:**
   - **`[Tĩnh]`** ưu tiên `noexcept` và kiểm tra tại biên dịch (`static_assert` khi ma trận không vuông cho `trace`, `determinant`, `inverse`, `identity`, `diag`); `operator[]`/`()` không kiểm biên; `Gaussian::covarianceIntersection` trả `{zero(), zero()}` khi sai cỡ danh sách.
   - **`[Động]`** kiểm tra lúc chạy: `Vector<0>::at`/`[]`/`()` và `Matrix<0,0>::at`/`()` ném `std::out_of_range`; sai kích thước trong phép toán đại số, `blendVector(s)`, `tryAngleBetween`, `gradient`, `cvExtrapolate`, `Mahalanobis`, `kalmanGain`, `covarianceIntersection` hoặc truyền kích thước âm vào constructor đều ném `std::invalid_argument`.
4. **Hành vi đặc thù của `Matrix<0, 0>::resize` và `Matrix<0, 0>::zero`:**
   - `Matrix<0, 0>::resize(r, c, val)` gọi `data.assign(r * c, val)` (`hmath.cpp:239`), **ghi đè toàn bộ phần tử hiện có** thành `val` (khác với `Vector<0>::resize` giữ lại dữ liệu cũ).
   - `Matrix<0, 0>::zero(r, 0)` tạo ma trận **vuông $r \times r$**, không phải ma trận $r \times 0$ (`hmath.cpp:365`: `c ? c : r`).
5. **Chia cho `0` trả `NaN`, không ném ngoại lệ:** `Fraction::val()`, `Fraction::eval()`, `Vector::operator/` (`/=` ) và `Matrix::operator/` (`/=`) trả `std::numeric_limits<double>::quiet_NaN()` khi mẫu hoặc vô hướng bằng `0.0`.
6. **Chú ý cho `Vector::norm()`:** Được tính bằng `std::sqrt(dot(*this))` không co giãn tỷ lệ, có thể tràn trên (`overflow`) với thành phần cỡ $> 10^{154}$ hoặc tràn dưới (`underflow`) với thành phần cỡ $< 10^{-154}$ (ngược lại, `tryAngleBetween`/`angleBetween` đã chuẩn hóa theo $\|\cdot\|_\infty$ nên an toàn tỷ lệ).
7. **Điều kiện hội tụ tối thiểu của `calculus::limit`:** Vòng lặp kiểm tra điều kiện ổn định chỉ kích hoạt từ bước $k \ge 3$ (`hmath.h:2711`: `if (k >= 3 && stableCount >= 2)`). Do đó, hàm yêu cầu `maxSteps >= 4`; nếu truyền `maxSteps <= 3`, hàm luôn trả `NaN` dù giới hạn tồn tại.
8. **Chú ý cho `Probability::Gaussian`:**
   - `Mahalanobis(nu, S)` trả **bình phương** khoảng cách $d^2 = \boldsymbol{\nu}^\top \mathbf{S}^{-1}\boldsymbol{\nu}$ (không lấy căn bậc hai) và chỉ kiểm tra khả nghịch của $\mathbf{S}$, không kiểm tra tính xác định dương (nếu $\mathbf{S}$ bất định, $d^2$ có thể âm).
   - `covarianceIntersection(omegas, xs, Ps)` **không tự kiểm tra** ràng buộc lồi $\omega_i \ge 0$ và $\sum \omega_i = 1$ — người gọi phải đảm bảo trọng số hợp lệ. Vector $\hat{\mathbf{x}}_{\mathrm{fused}}$ được tính từ $\mathbf{P}_{\mathrm{raw}}$ trước bước đối xứng hóa $\mathbf{P}_{\mathrm{fused}} = \frac{1}{2}(\mathbf{P}_{\mathrm{raw}} + \mathbf{P}_{\mathrm{raw}}^\top)$. Ngoài ra, kiểm tra suy biến dựa vào `determinant() == 0.0` (`hmath.h:3112,3120`; `hmath.cpp:477,485`): với ma trận nhiều chiều có định thức **tràn trên (`overflow`)** hoặc **tràn dưới (`underflow`)** khỏi dải `double`, `Gauss::Det` trả `0.0` (`hmath.cpp:127`) nên hàm sẽ tự động chuyển về `fallback()` tổ hợp tuyến tính dù ma trận thực tế vẫn khả nghịch.
   - `logLikelihood(nu, S)` bản động trả $-\infty$ ngay khi $d^2$ không hữu hạn (`hmath.cpp:513`), trong khi bản tĩnh tính trực tiếp `-0.5 * Mahalanobis(nu, S) - 0.5 * m_ops.logDet2PiS(S)` (`hmath.h:3155`).
9. **Chú ý cho `Probability::forwardAuction`:** Dựa trên thuật toán đấu giá thuận Bertsekas với bước tăng giá $\varepsilon = \frac{\varepsilon_{\mathrm{num}}}{N + 1}$. Sai số tối ưu lý thuyết khi hội tụ tự nhiên bị chặn bởi $N\varepsilon$, nhưng vòng lặp dừng cứng tại `config.maxIterations` (mặc định `100`); với bài toán cỡ lớn hoặc $\varepsilon$ nhỏ, cần tăng `maxIterations`. Vì mức cơ sở không gán là `0.0`, thuật toán tối ưu hóa lợi ích ghép cặp bán phần (không bắt buộc ghép đủ tối đa nếu chênh lệch chi phí vượt `costOffset`). Trả vector rỗng `{}` nếu `costMatrix` rỗng/không đều hàng; trả vector toàn `-1` nếu cấu hình không hợp lệ hoặc không có chi phí hữu hạn nào nhỏ hơn `costInf`.
10. **An toàn đa luồng (Thread Safety):** Mọi hàm tự do và phương thức `const` đều không dùng trạng thái toàn cục có thể ghi (an toàn khi nhiều luồng đọc đồng thời trên dữ liệu bất biến). Không an toàn khi ghi đồng thời lên cùng một đối tượng `Vector`, `Matrix` hoặc vùng nhớ truyền vào `Gauss::*` nếu không có cơ chế khóa bên ngoài.
