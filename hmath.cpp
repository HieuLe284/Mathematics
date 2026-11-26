#ifndef VECTOR_HMATH_DYNAMIC
    #define VECTOR_HMATH_DYNAMIC
#endif
#include "hmath.h"

namespace linearAlgebra {

#if defined(VECTOR_HMATH_DYNAMIC)
namespace Vector {

Vector<0>::Vector(std::initializer_list<double> list) : v(list) {}
Vector<0>::Vector(const std::vector<double> &vals) : v(vals) {}
Vector<0>::Vector(std::vector<double> &&vals) noexcept : v(std::move(vals)) {}

double& Vector<0>::at(std::size_t i) {
    if (i >= v.size()) throw std::out_of_range("Vector::at: out of range");
    return v[i];
}

double Vector<0>::at(std::size_t i) const {
    if (i >= v.size()) throw std::out_of_range("Vector::at: out of range");
    return v[i];
}

Vector<0> Vector<0>::operator-() const {
    Vector<0> r(v.size(), 0.0);
    std::transform(v.begin(), v.end(), r.v.begin(), std::negate<>{});
    return r;
}

Vector<0> Vector<0>::operator+(const Vector<0> &o) const {
    if (v.size() != o.v.size()) throw std::invalid_argument("Vector::operator+: dimension mismatch");
    Vector<0> r(v.size(), 0.0);
    std::transform(v.begin(), v.end(), o.v.begin(), r.v.begin(), std::plus<>{});
    return r;
}

Vector<0> Vector<0>::operator-(const Vector<0> &o) const {
    if (v.size() != o.v.size()) throw std::invalid_argument("Vector::operator-: dimension mismatch");
    Vector<0> r(v.size(), 0.0);
    std::transform(v.begin(), v.end(), o.v.begin(), r.v.begin(), std::minus<>{});
    return r;
}

Vector<0> Vector<0>::operator*(double s) const {
    Vector<0> r(v.size(), 0.0);
    std::transform(v.begin(), v.end(), r.v.begin(), [s](double x) { return x * s; });
    return r;
}

Vector<0> Vector<0>::operator/(double s) const {
    if (s == 0.0) return Vector<0>(v.size(), std::numeric_limits<double>::quiet_NaN());
    Vector<0> r(v.size(), 0.0);
    std::transform(v.begin(), v.end(), r.v.begin(), [s](double x) { return x / s; });
    return r;
}

Vector<0>& Vector<0>::operator+=(const Vector<0> &o) {
    if (v.size() != o.v.size()) throw std::invalid_argument("Vector::operator+=: dimension mismatch");
    std::transform(v.begin(), v.end(), o.v.begin(), v.begin(), std::plus<>{});
    return *this;
}

Vector<0>& Vector<0>::operator-=(const Vector<0> &o) {
    if (v.size() != o.v.size()) throw std::invalid_argument("Vector::operator-=: dimension mismatch");
    std::transform(v.begin(), v.end(), o.v.begin(), v.begin(), std::minus<>{});
    return *this;
}

Vector<0>& Vector<0>::operator*=(double s) {
    std::transform(v.begin(), v.end(), v.begin(), [s](double x) { return x * s; });
    return *this;
}

Vector<0>& Vector<0>::operator/=(double s) {
    if (s == 0.0) std::fill(v.begin(), v.end(), std::numeric_limits<double>::quiet_NaN());
    else std::transform(v.begin(), v.end(), v.begin(), [s](double x) { return x / s; });
    return *this;
}

double Vector<0>::dot(const Vector<0> &o) const {
    if (v.size() != o.v.size()) throw std::invalid_argument("Vector::dot: dimension mismatch");
    return std::inner_product(v.begin(), v.end(), o.v.begin(), 0.0);
}

double Vector<0>::norm() const { return std::sqrt(dot(*this)); }

void Vector<0>::print(std::ostream &os) const {
    os << "Vector(" << v.size() << ") [";
    for (std::size_t i = 0; i < v.size(); ++i) os << (i ? ", " : "") << v[i];
    os << "]";
}

std::string Vector<0>::toString() const { std::ostringstream oss; print(oss); return oss.str(); }
Vector<0> Vector<0>::zero(std::size_t dim) { return Vector<0>(dim, 0.0); }

} // namespace Vector
#endif // VECTOR_HMATH_DYNAMIC

namespace Matrix {

double Gauss::Det(double *a, std::size_t n) noexcept {
    if (n == 0) return 0.0;
    double maxAbs = 0.0;
    for (std::size_t i = 0; i < n * n; ++i) {
        if (!std::isfinite(a[i])) return 0.0;
        maxAbs = std::max(maxAbs, std::abs(a[i]));
    }
    if (maxAbs == 0.0) return 0.0;
    const double tol = std::numeric_limits<double>::epsilon() * static_cast<double>(n) * maxAbs;

    double det = 1.0;
    for (std::size_t k = 0; k < n; ++k) {
        std::size_t maxRow = k;
        double maxVal = std::abs(a[k * n + k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double val = std::abs(a[i * n + k]);
            if (val > maxVal) { maxVal = val; maxRow = i; }
        }
        if (!std::isfinite(maxVal) || maxVal <= tol) return 0.0;
        if (maxRow != k) {
            std::swap_ranges(&a[k * n + k], &a[k * n + n], &a[maxRow * n + k]);
            det = -det;
        }
        const double pivot = a[k * n + k];
        det *= pivot;
        if (!std::isfinite(det)) return 0.0;
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = a[i * n + k] / pivot;
            if (!std::isfinite(f)) return 0.0;
            for (std::size_t j = k + 1; j < n; ++j) a[i * n + j] -= f * a[k * n + j];
        }
    }
    return std::isfinite(det) ? det : 0.0;
}

bool Gauss::Inv(double *a, double *inv, std::size_t n) noexcept {
    if (n == 0) return false;
    double maxAbs = 0.0;
    for (std::size_t i = 0; i < n * n; ++i) {
        if (!std::isfinite(a[i])) return false;
        maxAbs = std::max(maxAbs, std::abs(a[i]));
    }
    if (maxAbs == 0.0) return false;
    std::fill_n(inv, n * n, 0.0);
    for (std::size_t i = 0; i < n; ++i) inv[i * n + i] = 1.0;
    const double tol = std::numeric_limits<double>::epsilon() * static_cast<double>(n) * maxAbs;

    for (std::size_t k = 0; k < n; ++k) {
        std::size_t maxRow = k;
        double maxVal = std::abs(a[k * n + k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double val = std::abs(a[i * n + k]);
            if (val > maxVal) { maxVal = val; maxRow = i; }
        }
        if (!std::isfinite(maxVal) || maxVal <= tol) return false;
        if (maxRow != k) {
            std::swap_ranges(&a[k * n + k], &a[k * n + n], &a[maxRow * n + k]);
            std::swap_ranges(&inv[k * n], &inv[(k + 1) * n], &inv[maxRow * n]);
        }
        const double invP = 1.0 / a[k * n + k];
        if (!std::isfinite(invP)) return false;
        for (std::size_t j = k; j < n; ++j) a[k * n + j] *= invP;
        for (std::size_t j = 0; j < n; ++j) inv[k * n + j] *= invP;
        for (std::size_t i = 0; i < n; ++i) {
            if (i == k || a[i * n + k] == 0.0) continue;
            const double f = a[i * n + k];
            a[i * n + k] = 0.0;
            for (std::size_t j = k + 1; j < n; ++j) a[i * n + j] -= f * a[k * n + j];
            for (std::size_t j = 0; j < n; ++j) inv[i * n + j] -= f * inv[k * n + j];
        }
    }
    return std::all_of(inv, inv + n * n, [](double x) { return std::isfinite(x); });
}

bool Gauss::Solve(double *mat, double *rhs, double *sol, std::size_t n) noexcept {
    if (n == 0) return false;
    double maxAbs = 0.0;
    for (std::size_t i = 0; i < n * n; ++i) {
        if (!std::isfinite(mat[i])) return false;
        maxAbs = std::max(maxAbs, std::abs(mat[i]));
    }
    if (!std::all_of(rhs, rhs + n, [](double x) { return std::isfinite(x); }) || maxAbs == 0.0) return false;
    const double tol = std::numeric_limits<double>::epsilon() * static_cast<double>(n) * maxAbs;

    for (std::size_t k = 0; k < n; ++k) {
        std::size_t maxRow = k;
        double maxVal = std::abs(mat[k * n + k]);
        for (std::size_t i = k + 1; i < n; ++i) {
            const double val = std::abs(mat[i * n + k]);
            if (val > maxVal) { maxVal = val; maxRow = i; }
        }
        if (!std::isfinite(maxVal) || maxVal <= tol) return false;
        if (maxRow != k) {
            std::swap_ranges(&mat[k * n + k], &mat[k * n + n], &mat[maxRow * n + k]);
            std::swap(rhs[k], rhs[maxRow]);
        }
        const double pivot = mat[k * n + k];
        for (std::size_t i = k + 1; i < n; ++i) {
            const double f = mat[i * n + k] / pivot;
            if (!std::isfinite(f)) return false;
            for (std::size_t j = k + 1; j < n; ++j) mat[i * n + j] -= f * mat[k * n + j];
            rhs[i] -= f * rhs[k];
        }
    }

    for (std::size_t row = n; row-- > 0;) {
        double sum = rhs[row];
        for (std::size_t j = row + 1; j < n; ++j) sum -= mat[row * n + j] * sol[j];
        const double diagVal = mat[row * n + row];
        if (!std::isfinite(diagVal) || std::abs(diagVal) <= tol) return false;
        sol[row] = sum / diagVal;
        if (!std::isfinite(sol[row])) return false;
    }
    return true;
}

#if defined(VECTOR_HMATH_DYNAMIC)
Matrix<0, 0>::Matrix(std::initializer_list<std::initializer_list<double>> list) {
    rows = list.size();
    if (rows == 0) return;
    cols = list.begin()->size();
    data.reserve(rows * cols);
    for (const auto &rowList : list) {
        if (rowList.size() != cols) throw std::invalid_argument("Matrix: inconsistent column count");
        data.insert(data.end(), rowList.begin(), rowList.end());
    }
}

Matrix<0, 0>::Matrix(std::initializer_list<double> list, std::size_t r, std::size_t c)
    : rows(r), cols(c), data(list) { data.resize(r * c, 0.0); }

Matrix<0, 0>::Matrix(const std::vector<double> &vals, std::size_t r, std::size_t c)
    : rows(r), cols(c), data(vals) { data.resize(r * c, 0.0); }

void Matrix<0, 0>::resize(std::size_t r, std::size_t c, double val) {
    rows = r;
    cols = c;
    data.assign(r * c, val);
}

double& Matrix<0, 0>::at(std::size_t r, std::size_t c) {
    if (r >= rows || c >= cols) throw std::out_of_range("Matrix::at: out of range");
    return data[r * cols + c];
}

double Matrix<0, 0>::at(std::size_t r, std::size_t c) const {
    if (r >= rows || c >= cols) throw std::out_of_range("Matrix::at: out of range");
    return data[r * cols + c];
}

Matrix<0, 0> Matrix<0, 0>::operator-() const {
    Matrix<0, 0> r(rows, cols, 0.0);
    std::transform(data.begin(), data.end(), r.data.begin(), std::negate<>{});
    return r;
}

Matrix<0, 0> Matrix<0, 0>::operator+(const Matrix<0, 0> &o) const {
    if (rows != o.rows || cols != o.cols) throw std::invalid_argument("Matrix::operator+: dimension mismatch");
    Matrix<0, 0> r(rows, cols, 0.0);
    std::transform(data.begin(), data.end(), o.data.begin(), r.data.begin(), std::plus<>{});
    return r;
}

Matrix<0, 0> Matrix<0, 0>::operator-(const Matrix<0, 0> &o) const {
    if (rows != o.rows || cols != o.cols) throw std::invalid_argument("Matrix::operator-: dimension mismatch");
    Matrix<0, 0> r(rows, cols, 0.0);
    std::transform(data.begin(), data.end(), o.data.begin(), r.data.begin(), std::minus<>{});
    return r;
}

Matrix<0, 0> Matrix<0, 0>::operator*(double s) const {
    Matrix<0, 0> r(rows, cols, 0.0);
    std::transform(data.begin(), data.end(), r.data.begin(), [s](double x) { return x * s; });
    return r;
}

Matrix<0, 0> Matrix<0, 0>::operator/(double s) const {
    if (s == 0.0) return Matrix<0, 0>(rows, cols, std::numeric_limits<double>::quiet_NaN());
    Matrix<0, 0> r(rows, cols, 0.0);
    std::transform(data.begin(), data.end(), r.data.begin(), [s](double x) { return x / s; });
    return r;
}

::linearAlgebra::Vector::Vector<0> Matrix<0, 0>::operator*(const ::linearAlgebra::Vector::Vector<0> &v) const {
    if (cols != v.size()) throw std::invalid_argument("Matrix::operator*: dimension mismatch");
    ::linearAlgebra::Vector::Vector<0> res(rows, 0.0);
    for (std::size_t i = 0; i < rows; ++i)
        res.v[i] = std::inner_product(data.begin() + i * cols, data.begin() + (i + 1) * cols, v.v.begin(), 0.0);
    return res;
}

Matrix<0, 0> Matrix<0, 0>::operator*(const Matrix<0, 0> &o) const {
    if (cols != o.rows) throw std::invalid_argument("Matrix::operator*: dimension mismatch");
    Matrix<0, 0> res(rows, o.cols, 0.0);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t k = 0; k < cols; ++k) {
            const double aik = data[i * cols + k];
            for (std::size_t j = 0; j < o.cols; ++j) res.data[i * o.cols + j] += aik * o.data[k * o.cols + j];
        }
    return res;
}

Matrix<0, 0>& Matrix<0, 0>::operator+=(const Matrix<0, 0> &o) {
    if (rows != o.rows || cols != o.cols) throw std::invalid_argument("Matrix::operator+=: dimension mismatch");
    std::transform(data.begin(), data.end(), o.data.begin(), data.begin(), std::plus<>{});
    return *this;
}

Matrix<0, 0>& Matrix<0, 0>::operator-=(const Matrix<0, 0> &o) {
    if (rows != o.rows || cols != o.cols) throw std::invalid_argument("Matrix::operator-=: dimension mismatch");
    std::transform(data.begin(), data.end(), o.data.begin(), data.begin(), std::minus<>{});
    return *this;
}

Matrix<0, 0>& Matrix<0, 0>::operator*=(double s) {
    std::transform(data.begin(), data.end(), data.begin(), [s](double x) { return x * s; });
    return *this;
}

Matrix<0, 0>& Matrix<0, 0>::operator/=(double s) {
    if (s == 0.0) std::fill(data.begin(), data.end(), std::numeric_limits<double>::quiet_NaN());
    else std::transform(data.begin(), data.end(), data.begin(), [s](double x) { return x / s; });
    return *this;
}

double Matrix<0, 0>::trace() const {
    if (rows != cols) throw std::invalid_argument("Matrix::trace: matrix must be square");
    double sum = 0.0;
    for (std::size_t i = 0; i < rows; ++i) sum += data[i * cols + i];
    return sum;
}

double Matrix<0, 0>::determinant() const {
    if (rows != cols || rows == 0) return 0.0;
    auto a = data;
    return Gauss::Det(a.data(), rows);
}

Matrix<0, 0> Matrix<0, 0>::transpose() const {
    Matrix<0, 0> res(cols, rows, 0.0);
    for (std::size_t i = 0; i < rows; ++i)
        for (std::size_t j = 0; j < cols; ++j) res.data[j * rows + i] = data[i * cols + j];
    return res;
}

Matrix<0, 0> Matrix<0, 0>::inverse() const {
    if (rows != cols || rows == 0) return zero(rows, cols);
    auto a = data;
    Matrix<0, 0> inv(rows, cols, 0.0);
    return Gauss::Inv(a.data(), inv.data.data(), rows) ? inv : zero(rows, cols);
}

void Matrix<0, 0>::print(std::ostream &os) const {
    os << "Matrix(" << rows << ", " << cols << ") [";
    for (std::size_t r = 0; r < rows; ++r) {
        os << (r ? "; [" : "[");
        for (std::size_t c = 0; c < cols; ++c) os << (c ? ", " : "") << data[r * cols + c];
        os << "]";
    }
    os << "]";
}

std::string Matrix<0, 0>::toString() const { std::ostringstream oss; print(oss); return oss.str(); }
Matrix<0, 0> Matrix<0, 0>::zero(std::size_t r, std::size_t c) { return Matrix<0, 0>(r, c ? c : r, 0.0); }

Matrix<0, 0> Matrix<0, 0>::identity(std::size_t dim) {
    Matrix<0, 0> res(dim, dim, 0.0);
    for (std::size_t i = 0; i < dim; ++i) res.data[i * dim + i] = 1.0;
    return res;
}

Matrix<0, 0> Matrix<0, 0>::diag(const std::vector<double> &d) {
    Matrix<0, 0> res(d.size(), d.size(), 0.0);
    for (std::size_t i = 0; i < d.size(); ++i) res.data[i * d.size() + i] = d[i];
    return res;
}

Matrix<0, 0> Matrix<0, 0>::diag(std::initializer_list<double> d) { return diag(std::vector<double>(d)); }
Matrix<0, 0> Matrix<0, 0>::diag(const ::linearAlgebra::Vector::Vector<0> &d) { return diag(d.v); }

double MatrixOps::trace(const matrix_mxn &M) const { return M.trace(); }
matrix_mxn MatrixOps::inverse(const matrix_mxn &M) const { return M.inverse(); }
double MatrixOps::determinant(const matrix_mxn &M) const { return M.determinant(); }

double MatrixOps::logDet2PiS(const matrix_mxn &S) const {
    if (S.empty() || !S.isSquare()) throw std::invalid_argument("MatrixOps::logDet2PiS: matrix must be square and non-empty");
    double detS = S.determinant();
    if (!std::isfinite(detS) || detS <= 0.0) detS = 1e-12;
    return static_cast<double>(S.rowCount()) * std::log(2 * M_PI) + std::log(detS);
}
#endif // VECTOR_HMATH_DYNAMIC

} // namespace Matrix

} // namespace linearAlgebra

#if defined(VECTOR_HMATH_DYNAMIC)
namespace mathEngine {

bool MathEngine::solve(const ::linearAlgebra::Matrix::matrix_mxn &A,
                       const ::linearAlgebra::Vector::vector_m &b,
                       ::linearAlgebra::Vector::vector_m &x) {
    if (A.empty() || !A.isSquare() || b.size() != A.rowCount()) return false;
    auto mat = A.data;
    auto rhs = b.v;
    ::linearAlgebra::Vector::vector_m sol(A.rowCount(), 0.0);
    if (!::linearAlgebra::Matrix::Gauss::Solve(mat.data(), rhs.data(), sol.v.data(), A.rowCount())) return false;
    x = std::move(sol);
    return true;
}

} // namespace mathEngine
#endif // VECTOR_HMATH_DYNAMIC

namespace Probability {

#if defined(VECTOR_HMATH_DYNAMIC)
Gaussian::Gaussian(const ::linearAlgebra::Matrix::MatrixOps &ops) : m_ops(ops) {}

double Gaussian::Mahalanobis(const ::linearAlgebra::Vector::vector_m &nu,
                             const ::linearAlgebra::Matrix::matrix_mxn &S) const {
    const std::size_t m = nu.size();
    if (m == 0 || S.rowCount() != m || S.colCount() != m)
        throw std::invalid_argument("Gaussian::Mahalanobis: dimension mismatch between nu and S");
    ::linearAlgebra::Vector::vector_m temp;
    return ::mathEngine::MathEngine::solve(S, nu, temp)
               ? nu.dot(temp)
               : std::numeric_limits<double>::infinity();
}

::linearAlgebra::Matrix::matrix_mxn Gaussian::kalmanGain(const ::linearAlgebra::Matrix::matrix_mxn &P,
                                                          const ::linearAlgebra::Matrix::matrix_mxn &H,
                                                          const ::linearAlgebra::Matrix::matrix_mxn &S)
{
    if (P.empty() || !P.isSquare() || H.empty() || S.empty() || !S.isSquare()
        || H.colCount() != P.rowCount() || H.rowCount() != S.rowCount())
        {
            throw std::invalid_argument("Gaussian::kalmanGain:: dimension mismatch");
        }
    return P * H.transpose() * S.inverse();
}

std::pair<::linearAlgebra::Vector::vector_m, ::linearAlgebra::Matrix::matrix_mxn>
Gaussian::covarianceIntersection(const std::vector<double>                                 &omegas,
                                 const std::vector<::linearAlgebra::Vector::vector_m>      &xs,
                                 const std::vector<::linearAlgebra::Matrix::matrix_mxn>    &Ps) {
    const std::size_t n = omegas.size();
    if (n == 0 || xs.size() != n || Ps.size() != n) {
        throw std::invalid_argument("Gaussian::covarianceIntersection: input list size mismatch");
    }
    const std::size_t m = xs[0].size();
    if (m == 0) {
        throw std::invalid_argument("Gaussian::covarianceIntersection: empty state vector");
    }
    for (std::size_t i = 0; i < n; ++i) {
        if (xs[i].size() != m || Ps[i].rowCount() != m || Ps[i].colCount() != m) {
            throw std::invalid_argument("Gaussian::covarianceIntersection: dimension mismatch");
        }
    }

    auto fallback = [&]() {
        ::linearAlgebra::Vector::vector_m x_fb = ::linearAlgebra::Vector::vector_m::zero(m);
        ::linearAlgebra::Matrix::matrix_mxn P_fb = ::linearAlgebra::Matrix::matrix_mxn::zero(m, m);
        for (std::size_t i = 0; i < n; ++i) {
            x_fb += xs[i] * omegas[i];
            P_fb += Ps[i] * omegas[i];
        }
        return std::make_pair(x_fb, P_fb);
    };

    ::linearAlgebra::Matrix::matrix_mxn P_fused_inv = ::linearAlgebra::Matrix::matrix_mxn::zero(m, m);
    ::linearAlgebra::Vector::vector_m info_sum = ::linearAlgebra::Vector::vector_m::zero(m);

    for (std::size_t i = 0; i < n; ++i) {
        ::linearAlgebra::Matrix::matrix_mxn P_i_inv = Ps[i].inverse();
        if (P_i_inv.determinant() == 0.0) {
            return fallback();
        }
        P_fused_inv += P_i_inv * omegas[i];
        info_sum += (P_i_inv * xs[i]) * omegas[i];
    }

    ::linearAlgebra::Matrix::matrix_mxn P_fused = P_fused_inv.inverse();
    if (P_fused.determinant() == 0.0) {
        return fallback();
    }

    ::linearAlgebra::Vector::vector_m x_fused = P_fused * info_sum;
    P_fused = (P_fused + P_fused.transpose()) * 0.5;
    return {x_fused, P_fused};
}

double Gaussian::compute(const ::linearAlgebra::Vector::vector_m &nu,
                         const ::linearAlgebra::Matrix::matrix_mxn &S) const {
    const std::size_t m = nu.size();
    if (m == 0 || S.rowCount() != m || S.colCount() != m)
        throw std::invalid_argument("Gaussian::compute: dimension mismatch between nu and S");
    const double detS = m_ops.determinant(S);
    if (!std::isfinite(detS) || detS <= 0.0) return 0.0;
    const double d2 = Mahalanobis(nu, S);
    if (!std::isfinite(d2)) return 0.0;
    const double logPdf = -0.5 * (d2 + static_cast<double>(m) * std::log(2 * M_PI) + std::log(detS));
    return std::isfinite(logPdf) ? std::exp(logPdf) : 0.0;
}

double Gaussian::logLikelihood(const ::linearAlgebra::Vector::vector_m &nu,
                               const ::linearAlgebra::Matrix::matrix_mxn &S) const {
    const std::size_t m = nu.size();
    if (m == 0 || S.rowCount() != m || S.colCount() != m)
        throw std::invalid_argument("Gaussian::logLikelihood: dimension mismatch between nu and S");
    const double d2 = Mahalanobis(nu, S);
    return std::isfinite(d2) ? (-0.5 * d2 - 0.5 * m_ops.logDet2PiS(S)) : -std::numeric_limits<double>::infinity();
}
#endif // VECTOR_HMATH_DYNAMIC

std::vector<int> forwardAuction(const std::vector<std::vector<double>> &costMatrix,
                                const AuctionConfig &config)
{
    if (costMatrix.empty() || costMatrix[0].empty()) {
        return {};
    }

    const std::size_t N = costMatrix.size();
    const std::size_t M = costMatrix[0].size();
    for (std::size_t i = 0; i < N; ++i) {
        if (costMatrix[i].size() != M) {
            return {};
        }
    }

    if (!std::isfinite(config.costOffset) || config.costOffset <= 0.0 ||
        !std::isfinite(config.epsilonNumerator) || config.epsilonNumerator <= 0.0 ||
        config.maxIterations <= 0 ||
        std::isnan(config.costInf))
    {
        return std::vector<int>(N, -1);
    }

    const double C_max = ::calculus::maxFinite(costMatrix, config.costInf);
    if (!std::isfinite(C_max)) {
        return std::vector<int>(N, -1);
    }

    const double ceiling = C_max + config.costOffset;
    if (!std::isfinite(ceiling)) {
        return std::vector<int>(N, -1);
    }

    std::vector<int> trackAssigned(N, -1);
    std::vector<int> measurementAssigned(M, -1);
    std::vector<double> p(M, 0.0);
    const double epsilon = config.epsilonNumerator / (static_cast<double>(N) + 1.0);

    bool isAllAssigned = false;
    int iteration = 0;

    while (!isAllAssigned && iteration < config.maxIterations)
    {
        isAllAssigned = true;
        ++iteration;

        for (std::size_t i = 0; i < N; ++i)
        {
            if (trackAssigned[i] != -1) {
                continue;
            }

            int bestMeasurementIndex = -1;
            double best_val = 0.0;
            double second_val = 0.0;

            for (std::size_t j = 0; j < M; ++j)
            {
                const double c_ij = costMatrix[i][j];
                if (!std::isfinite(c_ij) || c_ij >= config.costInf) {
                    continue;
                }
                const double v_ij = (ceiling - c_ij) - p[j];
                if (!std::isfinite(v_ij)) {
                    continue;
                }
                if (v_ij > best_val)
                {
                    second_val = best_val;
                    best_val = v_ij;
                    bestMeasurementIndex = static_cast<int>(j);
                }
                else if (v_ij > second_val)
                {
                    second_val = v_ij;
                }
            }

            if (bestMeasurementIndex != -1)
            {
                isAllAssigned = false;
                const double bid = best_val - second_val + epsilon;
                p[static_cast<std::size_t>(bestMeasurementIndex)] += bid;

                const int previousTrackIndex = measurementAssigned[static_cast<std::size_t>(bestMeasurementIndex)];
                if (previousTrackIndex != -1) {
                    trackAssigned[static_cast<std::size_t>(previousTrackIndex)] = -1;
                }
                measurementAssigned[static_cast<std::size_t>(bestMeasurementIndex)] = static_cast<int>(i);
                trackAssigned[i] = bestMeasurementIndex;
            }
        }
    }

    return trackAssigned;
}

} // namespace Probability
