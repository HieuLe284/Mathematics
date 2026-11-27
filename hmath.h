/**
 * @file hmath.h
 * @brief Mathematics and linear algebra library
 * @details Provides 8 global namespaces:
 *          - Namespace linalg: Nested Fraction, Vector & Matrix containers/types and linear system solvers.
 *          - Namespace geometry: Angle wrapping, vector angle geometry, and shortest angular difference.
 *          - Namespace interpolation: Vector, scalar, speed, angle blending, and smoothstep interpolation.
 *          - Namespace calculus: Numerical derivatives, gradients, differentials, limits, and definite integration.
 *          - Namespace series: Sigma summation, product notation, and finite range maximum utilities.
 *          - Namespace probability: Log-likelihood, multivariate Gaussian model, and Mahalanobis distance.
 *          - Namespace estimation: Kalman gain, Covariance Intersection fusion, and constant-velocity extrapolation.
 *          - Namespace optimization: Bertsekas Forward Auction minimum-cost bipartite assignment.
 */

#ifndef HMATH_H
#define HMATH_H

#if !defined(VECTOR_HMATH_STATIC) && !defined(VECTOR_HMATH_DYNAMIC)
    #define VECTOR_HMATH_STATIC
    #define VECTOR_HMATH_DYNAMIC
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numeric>
#include <ostream>
#include <ratio>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

/**
 * @namespace linalg
 * @brief Linear algebra containers, fractions, and linear system solvers
 *  \f$ q = \frac{n}{d}, \; \mathbf{v} \in \mathbb{R}^M, \; \mathbf{A} \in \mathbb{R}^{M \times N}, \; \mathbf{A}\mathbf{x} = \mathbf{b} \f$
 */
namespace linalg
{

/**
 * @namespace linalg::Fraction
 * @brief Namespace defining compile-time and runtime fractions
 *  \f$ q = \frac{n}{d}, \; d \neq 0 \f$
 */
namespace Fraction
{
    /**
     * @typedef frac
     * @brief compile-time fraction alias
     *  \f$ \frac{\mathrm{Num}}{\mathrm{Den}}, \; \mathrm{Den} \neq 0 \f$
     */
    template <std::intmax_t Num, std::intmax_t Den = 1>
    using frac = std::ratio<Num, Den>;

    /**
     * @struct frac_wrapper
     * @brief Compile-time fraction struct
     *  \f$ \mathrm{value} = \frac{\mathrm{Num}}{\mathrm{Den}}, \; \mathrm{Den} \neq 0 \f$
     */
    template <std::intmax_t Num, std::intmax_t Den = 1>
    struct frac_wrapper : public std::ratio<Num, Den> {
        static_assert(Den != 0, "Undefined fraction: denominator cannot be zero!");
        static constexpr double value = static_cast<double>(Num) / static_cast<double>(Den); ///< Floating-point value of the fraction.

        /**
         * @typedef operator double
         * @brief Conversion operator to floating-point `double`:
         *  \f$ x = \frac{\mathrm{Num}}{\mathrm{Den}} \f$
         * @return `double` value of the fraction
         */
        constexpr operator double() const noexcept { return value; }

        /**
         * @typedef operator()()
         * @brief Call operator returning the `double` value of the fraction
         *  \f$ f() = \frac{\mathrm{Num}}{\mathrm{Den}} \f$
         * @return `double` value of the fraction
         */
        constexpr double operator()() const noexcept { return value; }
    };

    /**
     * @typedef tfrac
     * @brief text-style fraction alias for struct `frac_wrapper`
     *  \f$ \frac{\mathrm{Num}}{\mathrm{Den}} \f$
     * @return Num is the numerator
     * @return Dem is the denominator
     */
    template <std::intmax_t Num, std::intmax_t Den = 1>
    using tfrac = frac_wrapper<Num, Den>;

    /**
     * @typedef dfrac
     * @brief Display-style fraction alias for struct `frac_wrapper`
     *  \f$ \frac{\mathrm{Num}}{\mathrm{Den}} \f$
     * @return Num is the numerator
     * @return Dem is the denominator
     */
    template <std::intmax_t Num, std::intmax_t Den = 1>
    using dfrac = frac_wrapper<Num, Den>;

    /**
     * @typedef frac_v
     * @brief Constant for quick access to the `double` value of a compile-time fraction
     *  \f$ \mathrm{frac\_v} = \frac{\mathrm{Num}}{\mathrm{Den}} \f$
     * @return Fraction value
     */
    template <std::intmax_t Num, std::intmax_t Den = 1>
    inline constexpr double frac_v = frac_wrapper<Num, Den>::value;

    using half          = frac_wrapper<1, 2>;  ///< Fraction 1/2.
    using third         = frac_wrapper<1, 3>;  ///< Fraction 1/3.
    using fourth        = frac_wrapper<1, 4>;  ///< Fraction 1/4.
    using two_thirds    = frac_wrapper<2, 3>;  ///< Fraction 2/3.
    using three_fourths = frac_wrapper<3, 4>;  ///< Fraction 3/4.
    using four_thirds   = frac_wrapper<4, 3>;  ///< Fraction 4/3.

    /**
     * @struct Fraction
     * @brief Runtime fraction struct storing numerator and denominator
     *  \f$ q = \frac{\mathrm{num}}{\mathrm{den}} \f$
     */
    struct Fraction {
        double num{0.0}; ///< Numerator.
        double den{1.0}; ///< Denominator.

        /**
         * @typedef Fraction()
         * @brief Default constructor initializing the fraction 0/1
         *  \f$ q = \frac{0}{1} = 0 \f$
         * @return Num = 0.0
         * @return Den = 1.0
         */
        constexpr Fraction() = default;

        /**
         * @typedef Fraction(double, double)
         * @brief Constructs a runtime fraction from numerator `n` and denominator `d`
         *  \f$ q = \frac{n}{d} \f$
         * @return Num = n
         * @return Den = d
         */
        constexpr Fraction(double n, double d = 1.0) : num(n), den(d) {}

        /**
         * @typedef Fraction(const frac_wrapper&)
         * @brief Converting constructor from compile-time fraction to runtime fraction
         *  \f$ q = \frac{N}{D} \f$
         * @return Num = N 
         * @return Den = D
         */
        template <std::intmax_t N, std::intmax_t D>
        constexpr Fraction(const frac_wrapper<N, D>&) : num(static_cast<double>(N)), den(static_cast<double>(D)) {}

        /**
         * @typedef val
         * @brief Computes the floating-point value of the runtime fraction
         *  \f$ \mathrm{val} = \frac{\mathrm{num}}{\mathrm{den}} \; (\mathrm{den} \neq 0), \; \mathrm{NaN} \; (\mathrm{den} = 0) \f$
         * @return NaN if Den == 0 
         */
        constexpr double val() const noexcept {
            return (den == 0.0) ? std::numeric_limits<double>::quiet_NaN() : (num / den);
        }

        /**
         * @typedef operator double
         * @brief Implicit conversion operator from `Fraction` to `double`
         *  \f$ x = \mathrm{val}() = \frac{\mathrm{num}}{\mathrm{den}} \f$
         * @return Num / Den
         * @return NaN if Den == 0 
         */
        constexpr operator double() const noexcept { return val(); }
    };

    /**
     * @typedef eval
     * @brief Directly evaluates a runtime fraction from numerator and denominator
     *  \f$ \mathrm{eval}(\mathrm{num}, \mathrm{den}) = \frac{\mathrm{num}}{\mathrm{den}} \; (\mathrm{den} \neq 0), \; \mathrm{NaN} \; (\mathrm{den} = 0) \f$
     * @return Num / Den
     * @return NaN if Den == 0 
     */
    inline constexpr double eval(double num, double den) noexcept {
        return (den == 0.0) ? std::numeric_limits<double>::quiet_NaN() : (num / den);
    }

    /**
     * @typedef make
     * @brief Quickly creates a runtime `Fraction` from numerator and denominator
     *  \f$ \mathrm{make}(\mathrm{num}, \mathrm{den}) = \frac{\mathrm{num}}{\mathrm{den}} \f$
     * @return Fraction(num, den)
     */
    inline constexpr Fraction make(double num, double den = 1.0) noexcept {
        return Fraction(num, den);
    }
} // namespace Fraction

/**
 * @namespace linalg::Vector
 * @brief Namespace for static vector `Vector<M>` and dynamic vector `Vector<0>`
 *  \f$ \mathbf{v} = (v_0, v_1, \dots, v_{M-1})^\top \in \mathbb{R}^M \f$
 */
namespace Vector
{
    template <std::size_t M = 0>
    struct Vector;

    #if defined(VECTOR_HMATH_STATIC)
    /**
     * @struct Vector<M>
     * @brief Static M-dimensional vector
     *  \f$ \mathbf{v} \in \mathbb{R}^M, \; M > 0 \f$
     */
    template <std::size_t M>
    struct Vector {
        static_assert(M > 0, "Vector dimension M must be > 0!");

        using value_type = double; ///< Element value type.
        std::array<double, M> v{};

        /**
         * @typedef linalg::Vector::Vector<M>::Vector()
         * @brief Create a zero vector
         *  \f$ \mathbf{v} = \mathbf{0} \f$
         * @return v = 0
         */
        constexpr Vector() noexcept = default;

        /**
         * @typedef linalg::Vector::Vector<M>::Vector(double)
         * @brief Create a constant vector filled with val
         *  \f$ v_i = \mathrm{val} \f$
         * @return v[i] = val
         */
        explicit Vector(double val) noexcept { v.fill(val); }

        /**
         * @typedef linalg::Vector::Vector<M>::Vector(const std::array<double, M>&)
         * @brief Copy from std::array
         *  \f$ v_i = a_i \f$
         * @return v = a
         */
        explicit constexpr Vector(const std::array<double, M> &a) noexcept : v(a) {}

        /**
         * @typedef linalg::Vector::Vector<M>::Vector(std::initializer_list<double>)
         * @brief Create a vector from a list
         *  \f$ v_i = \mathrm{list}_i \f$
         * @return v = list
         */
        Vector(std::initializer_list<double> list) noexcept {
            std::copy_n(list.begin(), std::min(list.size(), M), v.begin());
        }

        /**
         * @typedef linalg::Vector::Vector<M>::size
         * @brief Get the dimension M
         *  \f$ \mathrm{size}(\mathbf{v}) = M \f$
         * @return dim = M
         */
        constexpr std::size_t size() const noexcept { return M; }

        /**
         * @typedef linalg::Vector::Vector<M>::dim
         * @brief Get the dimension M
         *  \f$ \dim(\mathbf{v}) = M \f$
         * @return dim = M
         */
        constexpr std::size_t dim() const noexcept { return M; }

        /**
         * @typedef linalg::Vector::Vector<M>::empty
         * @brief Check whether empty
         *  \f$ M > 0 \f$
         * @return false
         */
        constexpr bool empty() const noexcept { return false; }

        /**
         * @typedef linalg::Vector::Vector<M>::begin
         * @brief Iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Iterator to beginning
         */
        constexpr auto begin() noexcept { return v.begin(); }

        /**
         * @typedef linalg::Vector::Vector<M>::end
         * @brief Iterator past the last element
         *  \f$ \mathrm{it}_M \f$
         * @return Iterator to end
         */
        constexpr auto end() noexcept { return v.end(); }

        /**
         * @typedef linalg::Vector::Vector<M>::begin const
         * @brief Const iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        constexpr auto begin() const noexcept { return v.begin(); }

        /**
         * @typedef linalg::Vector::Vector<M>::end const
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_M \f$
         * @return Const iterator to end
         */
        constexpr auto end() const noexcept { return v.end(); }

        /**
         * @typedef linalg::Vector::Vector<M>::cbegin
         * @brief Const iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        constexpr auto cbegin() const noexcept { return v.cbegin(); }

        /**
         * @typedef linalg::Vector::Vector<M>::cend
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_M \f$
         * @return Const iterator to end
         */
        constexpr auto cend() const noexcept { return v.cend(); }

        /**
         * @typedef linalg::Vector::Vector<M>::operator[]
         * @brief Access v[i]
         *  \f$ v_i = \mathbf{v}[i] \f$
         * @return &v[i]
         */
        double& operator[](std::size_t i) noexcept { return v[i]; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator[] const
         * @brief Read v[i]
         *  \f$ v_i = \mathbf{v}[i] \f$
         * @return v[i]
         */
        double operator[](std::size_t i) const noexcept { return v[i]; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator()
         * @brief Access v(i)
         *  \f$ v_i = \mathbf{v}(i) \f$
         * @return &v[i]
         */
        double& operator()(std::size_t i) noexcept { return v[i]; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator() const
         * @brief Read v(i)
         *  \f$ v_i = \mathbf{v}(i) \f$
         * @return v[i]
         */
        double operator()(std::size_t i) const noexcept { return v[i]; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator+()
         * @brief Unary plus of the vector
         *  \f$ \mathbf{r} = +\mathbf{v} \f$
         * @return r = +v
         */
        Vector operator+() const noexcept { return *this; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator-()
         * @brief Negate the vector
         *  \f$ r_i = -v_i \f$
         * @return r = -v
         */
        Vector operator-() const noexcept { Vector r; std::transform(v.begin(), v.end(), r.v.begin(), std::negate<>{}); return r; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator+
         * @brief Add two vectors
         *  \f$ r_i = v_i + o_i \f$
         * @return r = v + o
         */
        Vector operator+(const Vector &o) const noexcept { Vector r; std::transform(v.begin(), v.end(), o.v.begin(), r.v.begin(), std::plus<>{}); return r; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator-
         * @brief Subtract two vectors
         *  \f$ r_i = v_i - o_i \f$
         * @return r = v - o
         */
        Vector operator-(const Vector &o) const noexcept { Vector r; std::transform(v.begin(), v.end(), o.v.begin(), r.v.begin(), std::minus<>{}); return r; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator*
         * @brief Scalar multiplication by s
         *  \f$ r_i = s \cdot v_i \f$
         * @return r = v * s
         */
        Vector operator*(double s) const noexcept { Vector r; std::transform(v.begin(), v.end(), r.v.begin(), [s](double x) { return x * s; }); return r; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator/
         * @brief Scalar division by s
         *  \f$ r_i = \frac{v_i}{s} \f$
         * @return r = v / s
         * @return NaN if s == 0
         */
        Vector operator/(double s) const noexcept {
            Vector r;
            if (s == 0.0) r.v.fill(std::numeric_limits<double>::quiet_NaN());
            else std::transform(v.begin(), v.end(), r.v.begin(), [s](double x) { return x / s; });
            return r;
        }

        /**
         * @typedef linalg::Vector::Vector<M>::operator+=
         * @brief Add-assign vector o
         *  \f$ v_i \leftarrow v_i + o_i \f$
         * @return *this (v += o)
         */
        Vector& operator+=(const Vector &o) noexcept { std::transform(v.begin(), v.end(), o.v.begin(), v.begin(), std::plus<>{}); return *this; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator-=
         * @brief Subtract-assign vector o
         *  \f$ v_i \leftarrow v_i - o_i \f$
         * @return *this (v -= o)
         */
        Vector& operator-=(const Vector &o) noexcept { std::transform(v.begin(), v.end(), o.v.begin(), v.begin(), std::minus<>{}); return *this; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator*=
         * @brief Multiply-assign by scalar s
         *  \f$ v_i \leftarrow v_i \cdot s \f$
         * @return *this (v *= s)
         */
        Vector& operator*=(double s) noexcept { std::transform(v.begin(), v.end(), v.begin(), [s](double x) { return x * s; }); return *this; }

        /**
         * @typedef linalg::Vector::Vector<M>::operator/=
         * @brief Divide-assign by scalar s
         *  \f$ v_i \leftarrow \frac{v_i}{s} \f$
         * @return *this (v /= s, NaN if s == 0)
         */
        Vector& operator/=(double s) noexcept {
            if (s == 0.0) v.fill(std::numeric_limits<double>::quiet_NaN());
            else std::transform(v.begin(), v.end(), v.begin(), [s](double x) { return x / s; });
            return *this;
        }

        /**
         * @typedef linalg::Vector::Vector<M>::dot
         * @brief Dot product of two vectors
         *  \f$ d = \sum_{i=0}^{M-1} v_i o_i \f$
         * @return d = v . o
         */
        double dot(const Vector &o) const noexcept { return std::inner_product(v.begin(), v.end(), o.v.begin(), 0.0); }

        /**
         * @typedef linalg::Vector::Vector<M>::norm
         * @brief Euclidean L2 norm
         *  \f$ \|\mathbf{v}\|_2 = \sqrt{\sum v_i^2} \f$
         * @return n = ||v||_2
         */
        double norm() const noexcept { return std::sqrt(dot(*this)); }

        /**
         * @typedef linalg::Vector::Vector<M>::print
         * @brief Print the vector to a stream
         *  \f$ \mathrm{Vector}\langle M \rangle\,[v_0, \dots] \f$
         * @return void
         */
        void print(std::ostream &os) const {
            os << "Vector<" << M << "> [";
            for (std::size_t i = 0; i < M; ++i) os << (i ? ", " : "") << v[i];
            os << "]";
        }

        /**
         * @typedef linalg::Vector::Vector<M>::toString
         * @brief Convert to string
         *  \f$ s = \mathrm{str}(\mathbf{v}) \f$
         * @return "Vector<M> [...]"
         */
        std::string toString() const { std::ostringstream oss; print(oss); return oss.str(); }

        /**
         * @typedef linalg::Vector::Vector<M>::zero
         * @brief Create a zero vector
         *  \f$ \mathbf{0} \in \mathbb{R}^M \f$
         * @return v = 0
         */
        static constexpr Vector zero() noexcept { return Vector{}; }
    };
    #endif

    # if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @struct Vector<0>
     * @brief Dynamic m-dimensional vector
     *  \f$ \mathbf{v} \in \mathbb{R}^m, \; m \ge 0 \f$
     */
    template <> struct Vector<0> {
        using value_type = double; ///< Element value type.
        std::vector<double> v;

        /**
         * @typedef linalg::Vector::Vector<0>::Vector()
         * @brief Create an empty vector
         *  \f$ \dim(\mathbf{v}) = 0 \f$
         * @return dim = 0
         */
        Vector() = default;

        /**
         * @typedef linalg::Vector::Vector<0>::Vector(Int, double)
         * @brief Create a vector of dim elements, each equal to val
         *  \f$ v_i = \mathrm{val} \f$
         * @return v[i] = val (throw if dim < 0)
         */
        template <typename Int, std::enable_if_t<std::is_integral_v<Int> && !std::is_same_v<Int, bool>, int> = 0>
        explicit Vector(Int dim, double val = 0.0) {
            if constexpr (std::is_signed_v<Int>) {
                if (dim < 0) throw std::invalid_argument("linalg::Vector: Can't adjust below zero");
            }
            v.assign(static_cast<std::size_t>(dim), val);
        }

        /**
         * @typedef linalg::Vector::Vector<0>::Vector(std::initializer_list<double>)
         * @brief Create a vector from a list
         *  \f$ \mathbf{v} = \mathrm{list} \f$
         * @return v = list
         */
        Vector(std::initializer_list<double> list);

        /**
         * @typedef linalg::Vector::Vector<0>::Vector(const std::vector<double>&)
         * @brief Copy from std::vector
         *  \f$ v_i = \mathrm{vals}_i \f$
         * @return v = vals
         */
        explicit Vector(const std::vector<double> &vals);

        /**
         * @typedef linalg::Vector::Vector<0>::Vector(std::vector<double>&&)
         * @brief Move from std::vector
         *  \f$ \mathbf{v} \leftarrow \mathrm{move}(\mathrm{vals}) \f$
         * @return v = vals
         */
        explicit Vector(std::vector<double> &&vals) noexcept;

        /**
         * @typedef linalg::Vector::Vector<0>::size
         * @brief Get the number of elements
         *  \f$ m = |\mathbf{v}| \f$
         * @return size = v.size()
         */
        std::size_t size() const noexcept { return v.size(); }

        /**
         * @typedef linalg::Vector::Vector<0>::dim
         * @brief Get the dimension
         *  \f$ \dim(\mathbf{v}) = |\mathbf{v}| \f$
         * @return dim = v.size()
         */
        std::size_t dim() const noexcept { return v.size(); }

        /**
         * @typedef linalg::Vector::Vector<0>::empty
         * @brief Check whether empty
         *  \f$ |\mathbf{v}| = 0 \f$
         * @return v.empty()
         */
        bool empty() const noexcept { return v.empty(); }

        /**
         * @typedef linalg::Vector::Vector<0>::begin
         * @brief Iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Iterator to beginning
         */
        auto begin() noexcept { return v.begin(); }

        /**
         * @typedef linalg::Vector::Vector<0>::end
         * @brief Iterator past the last element
         *  \f$ \mathrm{it}_m \f$
         * @return Iterator to end
         */
        auto end() noexcept { return v.end(); }

        /**
         * @typedef linalg::Vector::Vector<0>::begin const
         * @brief Const iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        auto begin() const noexcept { return v.begin(); }

        /**
         * @typedef linalg::Vector::Vector<0>::end const
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_m \f$
         * @return Const iterator to end
         */
        auto end() const noexcept { return v.end(); }

        /**
         * @typedef linalg::Vector::Vector<0>::cbegin
         * @brief Const iterator to the first element
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        auto cbegin() const noexcept { return v.cbegin(); }

        /**
         * @typedef linalg::Vector::Vector<0>::cend
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_m \f$
         * @return Const iterator to end
         */
        auto cend() const noexcept { return v.cend(); }

        /**
         * @typedef linalg::Vector::Vector<0>::resize
         * @brief Resize to n
         *  \f$ \mathbf{v} \mapsto \mathbb{R}^n \f$
         * @return void
         */
        void resize(std::size_t n, double val = 0.0) { v.resize(n, val); }

        /**
         * @typedef linalg::Vector::Vector<0>::at
         * @brief Access v[i] (bounds-checked)
         *  \f$ v_i \f$
         * @return &v[i]
         */
        double& at(std::size_t i);

        /**
         * @typedef linalg::Vector::Vector<0>::at const
         * @brief Read v[i] (bounds-checked)
         *  \f$ v_i \f$
         * @return v[i]
         */
        double at(std::size_t i) const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator[]
         * @brief Access v[i]
         *  \f$ v_i = \mathbf{v}.\mathrm{at}(i) \f$
         * @return &v[i]
         */
        double& operator[](std::size_t i) { return at(i); }

        /**
         * @typedef linalg::Vector::Vector<0>::operator[] const
         * @brief Read v[i]
         *  \f$ v_i = \mathbf{v}.\mathrm{at}(i) \f$
         * @return v[i]
         */
        double operator[](std::size_t i) const { return at(i); }

        /**
         * @typedef linalg::Vector::Vector<0>::operator()
         * @brief Access v(i)
         *  \f$ v_i = \mathbf{v}.\mathrm{at}(i) \f$
         * @return &v[i]
         */
        double& operator()(std::size_t i) { return at(i); }

        /**
         * @typedef linalg::Vector::Vector<0>::operator() const
         * @brief Read v(i)
         *  \f$ v_i = \mathbf{v}.\mathrm{at}(i) \f$
         * @return v[i]
         */
        double operator()(std::size_t i) const { return at(i); }

        /**
         * @typedef linalg::Vector::Vector<0>::operator+()
         * @brief Unary plus of the vector
         *  \f$ \mathbf{r} = +\mathbf{v} \f$
         * @return r = +v
         */
        Vector operator+() const { return *this; }

        /**
         * @typedef linalg::Vector::Vector<0>::operator-()
         * @brief Negate the vector
         *  \f$ r_i = -v_i \f$
         * @return r = -v
         */
        Vector operator-() const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator+
         * @brief Add two vectors
         *  \f$ r_i = v_i + o_i \f$
         * @return r = v + o
         */
        Vector operator+(const Vector &o) const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator-
         * @brief Subtract two vectors
         *  \f$ r_i = v_i - o_i \f$
         * @return r = v - o
         */
        Vector operator-(const Vector &o) const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator*
         * @brief Scalar multiplication by s
         *  \f$ r_i = s \cdot v_i \f$
         * @return r = v * s
         */
        Vector operator*(double s) const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator/
         * @brief Scalar division by s
         *  \f$ r_i = \frac{v_i}{s} \f$
         * @return r = v / s
         * @return NaN if s == 0
         */
        Vector operator/(double s) const;

        /**
         * @typedef linalg::Vector::Vector<0>::operator+=
         * @brief Add-assign vector o
         *  \f$ v_i \leftarrow v_i + o_i \f$
         * @return *this (v += o)
         */
        Vector& operator+=(const Vector &o);

        /**
         * @typedef linalg::Vector::Vector<0>::operator-=
         * @brief Subtract-assign vector o
         *  \f$ v_i \leftarrow v_i - o_i \f$
         * @return *this (v -= o)
         */
        Vector& operator-=(const Vector &o);

        /**
         * @typedef linalg::Vector::Vector<0>::operator*=
         * @brief Multiply-assign by scalar s
         *  \f$ v_i \leftarrow v_i \cdot s \f$
         * @return *this (v *= s)
         */
        Vector& operator*=(double s);

        /**
         * @typedef linalg::Vector::Vector<0>::operator/=
         * @brief Divide-assign by scalar s
         *  \f$ v_i \leftarrow \frac{v_i}{s} \f$
         * @return *this (v /= s, NaN if s == 0)
         */
        Vector& operator/=(double s);

        /**
         * @typedef linalg::Vector::Vector<0>::dot
         * @brief Dot product of two vectors
         *  \f$ d = \sum_{i=0}^{m-1} v_i o_i \f$
         * @return d = v . o
         */
        double dot(const Vector &o) const;

        /**
         * @typedef linalg::Vector::Vector<0>::norm
         * @brief Euclidean L2 norm
         *  \f$ \|\mathbf{v}\|_2 = \sqrt{\mathbf{v} \cdot \mathbf{v}} \f$
         * @return n = ||v||_2
         */
        double norm() const;

        /**
         * @typedef linalg::Vector::Vector<0>::print
         * @brief Print the vector to a stream
         *  \f$ \mathrm{Vector}(m)\,[v_0, \dots] \f$
         * @return void
         */
        void print(std::ostream &os) const;

        /**
         * @typedef linalg::Vector::Vector<0>::toString
         * @brief Convert to string
         *  \f$ s = \mathrm{str}(\mathbf{v}) \f$
         * @return "Vector(m) [...]"
         */
        std::string toString() const;

        /**
         * @typedef linalg::Vector::Vector<0>::zero
         * @brief Create a zero vector with dim elements
         *  \f$ \mathbf{0} \in \mathbb{R}^{\mathrm{dim}} \f$
         * @return v = 0 (dim)
         */
        static Vector zero(std::size_t dim = 0);
    };

    template <typename Int, std::enable_if_t<std::is_integral_v<Int> && !std::is_same_v<Int, bool>, int> = 0>
    Vector(Int, double = 0.0) -> Vector<0>;
    Vector(std::initializer_list<double>) -> Vector<0>;
    Vector(const std::vector<double>&) -> Vector<0>;
    Vector(std::vector<double>&&) -> Vector<0>;

    using vector_m = Vector<0>;
    #endif

    #if defined(VECTOR_HMATH_STATIC)
    template <std::size_t M>
    using StaticVector = Vector<M>;
    #endif

    /**
     * @typedef linalg::Vector::operator<<
     * @brief Print the vector to a stream
     *  \f$ \mathrm{os} \leftarrow \mathbf{v} \f$
     * @return os
     */
    template <std::size_t M>
    inline std::ostream& operator<<(std::ostream &os, const Vector<M> &v) { v.print(os); return os; }

    /**
     * @typedef linalg::Vector::operator*(double, const Vector<M>&)
     * @brief Left-multiply vector by s
     *  \f$ \mathbf{r} = s \cdot \mathbf{v} \f$
     * @return r = s * v
     */
    template <std::size_t M>
    inline Vector<M> operator*(double s, const Vector<M> &v) { return v * s; }

    /**
     * @typedef linalg::Vector::dot
     * @brief Dot product of two vectors
     *  \f$ d = \mathbf{a} \cdot \mathbf{b} \f$
     * @return d = a . b
     */
    template <std::size_t M>
    inline double dot(const Vector<M> &a, const Vector<M> &b) { return a.dot(b); }

    /**
     * @typedef linalg::Vector::norm
     * @brief Euclidean norm of the vector
     *  \f$ \|\mathbf{v}\|_2 \f$
     * @return n = ||v||_2
     */
    template <std::size_t M>
    inline double norm(const Vector<M> &v) { return v.norm(); }
} // namespace Vector

/**
 * @namespace linalg::Matrix
 * @brief Static and dynamic matrices & operations
 *  \f$ \mathbf{A} \in \mathbb{R}^{M \times N} \f$
 */
namespace Matrix
{
    /**
     * @class Gauss
     * @brief Gaussian elimination solver
     *  \f$ \mathbf{A}\mathbf{x} = \mathbf{b}, \; \mathbf{A}\mathbf{A}^{-1} = \mathbf{I} \f$
     */
    class Gauss
    {
    public:
        /**
         * @typedef linalg::Matrix::Gauss::Det
         * @brief Determinant via Gaussian elimination
         *  \f$ \det(\mathbf{A}) = (-1)^s \prod_{k=0}^{n-1} U_{k,k} \f$
         * @return d = det(A) (0.0 if singular)
         */
        static double Det(double *a, std::size_t n) noexcept;

        /**
         * @typedef linalg::Matrix::Gauss::Inv
         * @brief Gauss-Jordan inverse
         *  \f$ [\mathbf{A} \mid \mathbf{I}] \longrightarrow [\mathbf{I} \mid \mathbf{A}^{-1}] \f$
         * @return true if invertible
         */
        static bool Inv(double *a, double *inv, std::size_t n) noexcept;

        /**
         * @typedef linalg::Matrix::Gauss::Solve
         * @brief Solve the system Ax = b
         *  \f$ \mathbf{A}\mathbf{x} = \mathbf{b} \Rightarrow \mathbf{x} = \mathbf{A}^{-1}\mathbf{b} \f$
         * @return true if solved
         */
        static bool Solve(double *mat, double *rhs, double *sol, std::size_t n) noexcept;
    };

    template <std::size_t M = 0, std::size_t N = M>
    struct Matrix;

    #if defined(VECTOR_HMATH_STATIC)
    /**
     * @struct Matrix<M, N>
     * @brief Static M x N matrix
     *  \f$ \mathbf{A} \in \mathbb{R}^{M \times N}, \; A_{r,c} = \mathrm{data}[r \cdot N + c] \f$
     */
    template <std::size_t M, std::size_t N>
    struct Matrix {
        static_assert(M > 0 && N > 0, "Matrix dimensions M and N must be > 0!");

        using value_type = double; ///< Element value type.
        static constexpr std::size_t rows = M;
        static constexpr std::size_t cols = N;
        std::array<double, M * N> data{};

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::Matrix()
         * @brief Create a zero matrix
         *  \f$ A_{r,c} = 0 \f$
         * @return A = 0
         */
        constexpr Matrix() noexcept = default;

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::Matrix(double)
         * @brief Create a constant matrix filled with val
         *  \f$ A_{r,c} = \mathrm{val} \f$
         * @return A(r, c) = val
         */
        explicit Matrix(double val) noexcept { data.fill(val); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::Matrix(const std::array<double, M * N>&)
         * @brief Copy from std::array 1D
         *  \f$ A_{r,c} = a_{r \cdot N + c} \f$
         * @return A = a
         */
        explicit constexpr Matrix(const std::array<double, M * N> &a) noexcept : data(a) {}

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::Matrix(std::initializer_list<double>)
         * @brief Create from a 1D list
         *  \f$ \mathrm{data}_k = \mathrm{list}_k \f$
         * @return A = list
         */
        explicit Matrix(std::initializer_list<double> list) noexcept {
            std::copy_n(list.begin(), std::min(list.size(), M * N), data.begin());
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::Matrix(std::initializer_list<std::initializer_list<double>>)
         * @brief Create from a 2D row-major list
         *  \f$ A_{r,c} = \mathrm{list}_{r,c} \f$
         * @return A = list2D
         */
        Matrix(std::initializer_list<std::initializer_list<double>> list) noexcept {
            std::size_t r = 0;
            for (const auto &row : list) {
                if (r >= M) break;
                std::copy_n(row.begin(), std::min(row.size(), N), data.begin() + r * N);
                ++r;
            }
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::rowCount
         * @brief Get the number of rows M
         *  \f$ \mathrm{rows}(\mathbf{A}) = M \f$
         * @return rows = M
         */
        constexpr std::size_t rowCount() const noexcept { return M; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::colCount
         * @brief Get the number of columns N
         *  \f$ \mathrm{cols}(\mathbf{A}) = N \f$
         * @return cols = N
         */
        constexpr std::size_t colCount() const noexcept { return N; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::m
         * @brief Get the number of rows M
         *  \f$ m = M \f$
         * @return m = M
         */
        constexpr std::size_t m() const noexcept { return M; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::n
         * @brief Get the number of columns N
         *  \f$ n = N \f$
         * @return n = N
         */
        constexpr std::size_t n() const noexcept { return N; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::empty
         * @brief Check whether empty
         *  \f$ M, N > 0 \f$
         * @return false
         */
        constexpr bool empty() const noexcept { return false; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::begin
         * @brief Iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Iterator to beginning
         */
        constexpr auto begin() noexcept { return data.begin(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::end
         * @brief Iterator past the last element
         *  \f$ \mathrm{it}_{M \cdot N} \f$
         * @return Iterator to end
         */
        constexpr auto end() noexcept { return data.end(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::begin const
         * @brief Const iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        constexpr auto begin() const noexcept { return data.begin(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::end const
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_{M \cdot N} \f$
         * @return Const iterator to end
         */
        constexpr auto end() const noexcept { return data.end(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::cbegin
         * @brief Const iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        constexpr auto cbegin() const noexcept { return data.cbegin(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::cend
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_{M \cdot N} \f$
         * @return Const iterator to end
         */
        constexpr auto cend() const noexcept { return data.cend(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::isSquare
         * @brief Check whether the matrix is square
         *  \f$ M = N \f$
         * @return M == N
         */
        constexpr bool isSquare() const noexcept { return M == N; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator()
         * @brief Access A(r, c)
         *  \f$ A_{r,c} \f$
         * @return &A(r, c)
         */
        double& operator()(std::size_t r, std::size_t c) noexcept { return data[r * N + c]; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator() const
         * @brief Read A(r, c)
         *  \f$ A_{r,c} \f$
         * @return A(r, c)
         */
        double operator()(std::size_t r, std::size_t c) const noexcept { return data[r * N + c]; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator+()
         * @brief Unary plus of the matrix
         *  \f$ \mathbf{R} = +\mathbf{A} \f$
         * @return R = +A
         */
        Matrix operator+() const noexcept { return *this; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator-()
         * @brief Negate the matrix
         *  \f$ R_{r,c} = -A_{r,c} \f$
         * @return R = -A
         */
        Matrix operator-() const noexcept { Matrix r; std::transform(data.begin(), data.end(), r.data.begin(), std::negate<>{}); return r; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator+
         * @brief Add two matrices
         *  \f$ R_{r,c} = A_{r,c} + O_{r,c} \f$
         * @return R = A + O
         */
        Matrix operator+(const Matrix &o) const noexcept { Matrix r; std::transform(data.begin(), data.end(), o.data.begin(), r.data.begin(), std::plus<>{}); return r; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator-
         * @brief Subtract two matrices
         *  \f$ R_{r,c} = A_{r,c} - O_{r,c} \f$
         * @return R = A - O
         */
        Matrix operator-(const Matrix &o) const noexcept { Matrix r; std::transform(data.begin(), data.end(), o.data.begin(), r.data.begin(), std::minus<>{}); return r; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator*(double)
         * @brief Scalar multiplication by s
         *  \f$ R_{r,c} = s \cdot A_{r,c} \f$
         * @return R = A * s
         */
        Matrix operator*(double s) const noexcept { Matrix r; std::transform(data.begin(), data.end(), r.data.begin(), [s](double x) { return x * s; }); return r; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator/(double)
         * @brief Scalar division by s
         *  \f$ R_{r,c} = \frac{A_{r,c}}{s} \f$
         * @return R = A / s
         * @return NaN if s == 0
         */
        Matrix operator/(double s) const noexcept {
            Matrix r;
            if (s == 0.0) r.data.fill(std::numeric_limits<double>::quiet_NaN());
            else std::transform(data.begin(), data.end(), r.data.begin(), [s](double x) { return x / s; });
            return r;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator+=
         * @brief Add-assign matrix o
         *  \f$ A_{r,c} \leftarrow A_{r,c} + O_{r,c} \f$
         * @return *this (A += O)
         */
        Matrix& operator+=(const Matrix &o) noexcept { std::transform(data.begin(), data.end(), o.data.begin(), data.begin(), std::plus<>{}); return *this; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator-=
         * @brief Subtract-assign matrix o
         *  \f$ A_{r,c} \leftarrow A_{r,c} - O_{r,c} \f$
         * @return *this (A -= O)
         */
        Matrix& operator-=(const Matrix &o) noexcept { std::transform(data.begin(), data.end(), o.data.begin(), data.begin(), std::minus<>{}); return *this; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator*=
         * @brief Multiply-assign by scalar s
         *  \f$ A_{r,c} \leftarrow A_{r,c} \cdot s \f$
         * @return *this (A *= s)
         */
        Matrix& operator*=(double s) noexcept { std::transform(data.begin(), data.end(), data.begin(), [s](double x) { return x * s; }); return *this; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator/=
         * @brief Divide-assign by scalar s
         *  \f$ A_{r,c} \leftarrow \frac{A_{r,c}}{s} \f$
         * @return *this (A /= s, NaN if s == 0)
         */
        Matrix& operator/=(double s) noexcept {
            if (s == 0.0) data.fill(std::numeric_limits<double>::quiet_NaN());
            else std::transform(data.begin(), data.end(), data.begin(), [s](double x) { return x / s; });
            return *this;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator*(const Vector<N>&)
         * @brief Matrix-vector product
         *  \f$ y_i = \sum_{j=0}^{N-1} A_{i,j} v_j \f$
         * @return y = A * v
         */
        ::linalg::Vector::Vector<M> operator*(const ::linalg::Vector::Vector<N> &v) const noexcept {
            ::linalg::Vector::Vector<M> res;
            for (std::size_t i = 0; i < M; ++i)
                res[i] = std::inner_product(data.begin() + i * N, data.begin() + (i + 1) * N, v.v.begin(), 0.0);
            return res;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::operator*(const Matrix<N, P>&)
         * @brief Matrix-matrix product
         *  \f$ C_{i,j} = \sum_{k=0}^{N-1} A_{i,k} O_{k,j} \f$
         * @return C = A * O
         */
        template <std::size_t P>
        Matrix<M, P> operator*(const Matrix<N, P> &o) const noexcept {
            Matrix<M, P> res;
            for (std::size_t i = 0; i < M; ++i)
                for (std::size_t k = 0; k < N; ++k) {
                    const double aik = (*this)(i, k);
                    for (std::size_t j = 0; j < P; ++j) res(i, j) += aik * o(k, j);
                }
            return res;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::transpose
         * @brief Matrix transpose
         *  \f$ (\mathbf{A}^\top)_{j,i} = A_{i,j} \f$
         * @return R = A^T
         */
        Matrix<N, M> transpose() const noexcept {
            Matrix<N, M> res;
            for (std::size_t i = 0; i < M; ++i)
                for (std::size_t j = 0; j < N; ++j) res(j, i) = (*this)(i, j);
            return res;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::trace
         * @brief Trace of a square matrix
         *  \f$ \mathrm{tr}(\mathbf{A}) = \sum_{i=0}^{M-1} A_{i,i} \f$
         * @return tr = tr(A)
         */
        double trace() const noexcept {
            static_assert(M == N, "trace() requires square matrix (M == N)");
            double sum = 0.0;
            for (std::size_t i = 0; i < M; ++i) sum += (*this)(i, i);
            return sum;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::determinant
         * @brief Determinant of a square matrix
         *  \f$ \det(\mathbf{A}) = \mathrm{Gauss::Det}(\mathbf{A}, M) \f$
         * @return d = det(A) (0.0 if singular)
         */
        double determinant() const noexcept {
            static_assert(M == N, "determinant() requires square matrix (M == N)");
            auto a = data;
            return Gauss::Det(a.data(), M);
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::inverse
         * @brief Inverse of a square matrix
         *  \f$ \mathbf{A}^{-1} : \; \mathbf{A}\mathbf{A}^{-1} = \mathbf{I}_M \f$
         * @return inv = A^-1 (0 if singular)
         */
        Matrix inverse() const noexcept {
            static_assert(M == N, "inverse() requires square matrix (M == N)");
            auto a = data;
            Matrix inv;
            return Gauss::Inv(a.data(), inv.data.data(), M) ? inv : zero();
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::print
         * @brief Print the matrix to a stream
         *  \f$ \mathrm{Matrix}\langle M, N \rangle\,[[\dots]; [\dots]] \f$
         * @return void
         */
        void print(std::ostream &os) const {
            os << "Matrix<" << M << ", " << N << "> [";
            for (std::size_t r = 0; r < M; ++r) {
                os << (r ? "; [" : "[");
                for (std::size_t c = 0; c < N; ++c) os << (c ? ", " : "") << (*this)(r, c);
                os << "]";
            }
            os << "]";
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::toString
         * @brief Convert to string
         *  \f$ s = \mathrm{str}(\mathbf{A}) \f$
         * @return "Matrix<M, N> [[...]; [...]]"
         */
        std::string toString() const { std::ostringstream oss; print(oss); return oss.str(); }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::zero
         * @brief Create a zero matrix
         *  \f$ \mathbf{0}_{M \times N} \f$
         * @return A = 0
         */
        static constexpr Matrix zero() noexcept { return Matrix{}; }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::identity
         * @brief Create the identity matrix
         *  \f$ I_{i,j} = \delta_{i,j} \f$
         * @return A = I_M
         */
        static Matrix identity() noexcept {
            static_assert(M == N, "identity() requires square matrix (M == N)");
            Matrix res;
            for (std::size_t i = 0; i < M; ++i) res(i, i) = 1.0;
            return res;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::diag(std::initializer_list<double>)
         * @brief Create a diagonal matrix from a list
         *  \f$ D_{i,i} = d_i \f$
         * @return D = diag(d)
         */
        static Matrix diag(std::initializer_list<double> d) noexcept {
            static_assert(M == N, "diag() requires square matrix (M == N)");
            Matrix res;
            std::size_t i = 0;
            for (double val : d) {
                if (i >= M) break;
                res(i, i) = val;
                ++i;
            }
            return res;
        }

        /**
         * @typedef linalg::Matrix::Matrix<M, N>::diag(const Vector<M>&)
         * @brief Create a diagonal matrix from vector d
         *  \f$ D = \mathrm{diag}(d_0, \dots, d_{M-1}) \f$
         * @return D = diag(d)
         */
        static Matrix diag(const ::linalg::Vector::Vector<M> &d) noexcept {
            static_assert(M == N, "diag() requires square matrix (M == N)");
            Matrix res;
            for (std::size_t i = 0; i < M; ++i) res(i, i) = d[i];
            return res;
        }
    };
    #endif

    #if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @struct Matrix<0, 0>
     * @brief Dynamic m x n matrix
     *  \f$ \mathbf{A} \in \mathbb{R}^{r \times c}, \; A_{i,j} = \mathrm{data}[i \cdot c + j] \f$
     */
    template <> struct Matrix<0, 0> {
        using value_type = double; ///< Element value type.
        std::size_t rows{0};
        std::size_t cols{0};
        std::vector<double> data;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix()
         * @brief Create an empty 0 x 0 matrix
         *  \f$ \mathbf{A} \in \mathbb{R}^{0 \times 0} \f$
         * @return rows = 0, cols = 0
         */
        Matrix() = default;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix(Int)
         * @brief Create a zero square matrix of size dim x dim
         *  \f$ \mathbf{A} = \mathbf{0}_{\mathrm{dim} \times \mathrm{dim}} \f$
         * @return A = 0 (throw if dim < 0)
         */
        template <typename Int, std::enable_if_t<std::is_integral_v<Int> && !std::is_same_v<Int, bool>, int> = 0>
        explicit Matrix(Int dim) {
            if constexpr (std::is_signed_v<Int>) {
                if (dim < 0) throw std::invalid_argument("linalg::Matrix: Can't adjust below zero");
            }
            rows = cols = static_cast<std::size_t>(dim);
            data.assign(rows * cols, 0.0);
        }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix(IntR, IntC, double)
         * @brief Create an r x c matrix filled with val
         *  \f$ A_{i,j} = \mathrm{val} \f$
         * @return A(i, j) = val (throw if r < 0 || c < 0)
         */
        template <typename IntR, typename IntC,
                  std::enable_if_t<std::is_integral_v<IntR> && !std::is_same_v<IntR, bool> &&
                                   std::is_integral_v<IntC> && !std::is_same_v<IntC, bool>, int> = 0>
        Matrix(IntR r, IntC c, double val = 0.0) {
            if constexpr (std::is_signed_v<IntR>) {
                if (r < 0) throw std::invalid_argument("linalg::Matrix: r can't adjust below zero");
            }
            if constexpr (std::is_signed_v<IntC>) {
                if (c < 0) throw std::invalid_argument("linalg::Matrix: c can't adjust below zero");
            }
            rows = static_cast<std::size_t>(r);
            cols = static_cast<std::size_t>(c);
            data.assign(rows * cols, val);
        }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix(std::initializer_list<std::initializer_list<double>>)
         * @brief Create from a 2D list
         *  \f$ A_{i,j} = \mathrm{list}_{i,j} \f$
         * @return A = list2D
         */
        Matrix(std::initializer_list<std::initializer_list<double>> list);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix(std::initializer_list<double>, std::size_t, std::size_t)
         * @brief Create an r x c matrix from a 1D list
         *  \f$ A_{i,j} = \mathrm{list}_{i \cdot c + j} \f$
         * @return A = list (r x c)
         */
        Matrix(std::initializer_list<double> list, std::size_t r, std::size_t c);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::Matrix(const std::vector<double>&, std::size_t, std::size_t)
         * @brief Create an r x c matrix from a 1D vector
         *  \f$ A_{i,j} = \mathrm{vals}_{i \cdot c + j} \f$
         * @return A = vals (r x c)
         */
        Matrix(const std::vector<double> &vals, std::size_t r, std::size_t c);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::rowCount
         * @brief Get the number of rows
         *  \f$ r = \mathrm{rows} \f$
         * @return rows
         */
        std::size_t rowCount() const noexcept { return rows; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::colCount
         * @brief Get the number of columns
         *  \f$ c = \mathrm{cols} \f$
         * @return cols
         */
        std::size_t colCount() const noexcept { return cols; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::m
         * @brief Get the number of rows
         *  \f$ m = \mathrm{rows} \f$
         * @return m = rows
         */
        std::size_t m() const noexcept { return rows; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::n
         * @brief Get the number of columns
         *  \f$ n = \mathrm{cols} \f$
         * @return n = cols
         */
        std::size_t n() const noexcept { return cols; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::empty
         * @brief Check whether empty
         *  \f$ \mathrm{rows} = 0 \lor \mathrm{cols} = 0 \f$
         * @return rows == 0 || cols == 0
         */
        bool empty() const noexcept { return rows == 0 || cols == 0 || data.empty(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::begin
         * @brief Iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Iterator to beginning
         */
        auto begin() noexcept { return data.begin(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::end
         * @brief Iterator past the last element
         *  \f$ \mathrm{it}_{r \cdot c} \f$
         * @return Iterator to end
         */
        auto end() noexcept { return data.end(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::begin const
         * @brief Const iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        auto begin() const noexcept { return data.begin(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::end const
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_{r \cdot c} \f$
         * @return Const iterator to end
         */
        auto end() const noexcept { return data.end(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::cbegin
         * @brief Const iterator to the first element (row-major)
         *  \f$ \mathrm{it}_0 \f$
         * @return Const iterator to beginning
         */
        auto cbegin() const noexcept { return data.cbegin(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::cend
         * @brief Const iterator past the last element
         *  \f$ \mathrm{it}_{r \cdot c} \f$
         * @return Const iterator to end
         */
        auto cend() const noexcept { return data.cend(); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::isSquare
         * @brief Check whether the matrix is square
         *  \f$ \mathrm{rows} = \mathrm{cols} \f$
         * @return rows == cols
         */
        bool isSquare() const noexcept { return rows == cols; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::resize
         * @brief Resize to r x c
         *  \f$ \mathbf{A} \mapsto [\mathrm{val}]_{r \times c} \f$
         * @return void
         */
        void resize(std::size_t r, std::size_t c, double val = 0.0);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::at
         * @brief Access A(r, c) (bounds-checked)
         *  \f$ A_{r,c} \f$
         * @return &A(r, c)
         */
        double& at(std::size_t r, std::size_t c);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::at const
         * @brief Read A(r, c) (bounds-checked)
         *  \f$ A_{r,c} \f$
         * @return A(r, c)
         */
        double at(std::size_t r, std::size_t c) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator()
         * @brief Access A(r, c)
         *  \f$ A_{r,c} = \mathbf{A}.\mathrm{at}(r, c) \f$
         * @return &A(r, c)
         */
        double& operator()(std::size_t r, std::size_t c) { return at(r, c); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator() const
         * @brief Read A(r, c)
         *  \f$ A_{r,c} = \mathbf{A}.\mathrm{at}(r, c) \f$
         * @return A(r, c)
         */
        double operator()(std::size_t r, std::size_t c) const { return at(r, c); }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator+()
         * @brief Unary plus of the matrix
         *  \f$ \mathbf{R} = +\mathbf{A} \f$
         * @return R = +A
         */
        Matrix operator+() const { return *this; }

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator-()
         * @brief Negate the matrix
         *  \f$ R_{r,c} = -A_{r,c} \f$
         * @return R = -A
         */
        Matrix operator-() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator+
         * @brief Add two matrices
         *  \f$ R_{r,c} = A_{r,c} + O_{r,c} \f$
         * @return R = A + O
         */
        Matrix operator+(const Matrix &o) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator-
         * @brief Subtract two matrices
         *  \f$ R_{r,c} = A_{r,c} - O_{r,c} \f$
         * @return R = A - O
         */
        Matrix operator-(const Matrix &o) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator*(double)
         * @brief Scalar multiplication by s
         *  \f$ R_{r,c} = s \cdot A_{r,c} \f$
         * @return R = A * s
         */
        Matrix operator*(double s) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator/(double)
         * @brief Scalar division by s
         *  \f$ R_{r,c} = \frac{A_{r,c}}{s} \f$
         * @return R = A / s
         * @return NaN if s == 0
         */
        Matrix operator/(double s) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator*(const Vector<0>&)
         * @brief Matrix-vector product
         *  \f$ y_i = \sum_{j=0}^{c-1} A_{i,j} v_j \f$
         * @return y = A * v
         */
        ::linalg::Vector::Vector<0> operator*(const ::linalg::Vector::Vector<0> &v) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator*(const Matrix&)
         * @brief Matrix-matrix product
         *  \f$ C_{i,j} = \sum_{k=0}^{\mathrm{cols}-1} A_{i,k} O_{k,j} \f$
         * @return C = A * O
         */
        Matrix operator*(const Matrix &o) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator+=
         * @brief Add-assign matrix o
         *  \f$ A_{r,c} \leftarrow A_{r,c} + O_{r,c} \f$
         * @return *this (A += O)
         */
        Matrix& operator+=(const Matrix &o);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator-=
         * @brief Subtract-assign matrix o
         *  \f$ A_{r,c} \leftarrow A_{r,c} - O_{r,c} \f$
         * @return *this (A -= O)
         */
        Matrix& operator-=(const Matrix &o);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator*=
         * @brief Multiply-assign by scalar s
         *  \f$ A_{r,c} \leftarrow A_{r,c} \cdot s \f$
         * @return *this (A *= s)
         */
        Matrix& operator*=(double s);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::operator/=
         * @brief Divide-assign by scalar s
         *  \f$ A_{r,c} \leftarrow \frac{A_{r,c}}{s} \f$
         * @return *this (A /= s, NaN if s == 0)
         */
        Matrix& operator/=(double s);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::trace
         * @brief Trace of a square matrix
         *  \f$ \mathrm{tr}(\mathbf{A}) = \sum_{i=0}^{n-1} A_{i,i} \f$
         * @return tr = tr(A)
         */
        double trace() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::determinant
         * @brief Determinant of a square matrix
         *  \f$ \det(\mathbf{A}) \f$
         * @return d = det(A) (0.0 if invalid/singular)
         */
        double determinant() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::transpose
         * @brief Matrix transpose
         *  \f$ (\mathbf{A}^\top)_{j,i} = A_{i,j} \f$
         * @return R = A^T
         */
        Matrix transpose() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::inverse
         * @brief Inverse of a square matrix
         *  \f$ \mathbf{A}^{-1} : \; \mathbf{A}\mathbf{A}^{-1} = \mathbf{I} \f$
         * @return inv = A^-1 (zero if singular)
         */
        Matrix inverse() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::print
         * @brief Print the matrix to a stream
         *  \f$ \mathrm{Matrix}(r, c)\,[[\dots]; [\dots]] \f$
         * @return void
         */
        void print(std::ostream &os) const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::toString
         * @brief Convert to string
         *  \f$ s = \mathrm{str}(\mathbf{A}) \f$
         * @return "Matrix(r, c) [[...]; [...]]"
         */
        std::string toString() const;

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::zero
         * @brief Create an r x c zero matrix
         *  \f$ \mathbf{0}_{r \times c'} \f$
         * @return A = 0 (r x c)
         */
        static Matrix zero(std::size_t r = 0, std::size_t c = 0);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::identity
         * @brief Create the identity matrix dim x dim
         *  \f$ I_{i,j} = \delta_{i,j} \f$
         * @return A = I_dim
         */
        static Matrix identity(std::size_t dim = 0);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::diag(const std::vector<double>&)
         * @brief Create a diagonal matrix from vector d
         *  \f$ \mathbf{D} = \mathrm{diag}(d_0, \dots, d_{n-1}) \f$
         * @return D = diag(d)
         */
        static Matrix diag(const std::vector<double> &d);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::diag(std::initializer_list<double>)
         * @brief Create a diagonal matrix from a list d
         *  \f$ \mathbf{D} = \mathrm{diag}(d_0, \dots, d_{n-1}) \f$
         * @return D = diag(d)
         */
        static Matrix diag(std::initializer_list<double> d);

        /**
         * @typedef linalg::Matrix::Matrix<0, 0>::diag(const Vector<0>&)
         * @brief Create a diagonal matrix from Vector<0> d
         *  \f$ \mathbf{D} = \mathrm{diag}(d_0, \dots, d_{n-1}) \f$
         * @return D = diag(d)
         */
        static Matrix diag(const ::linalg::Vector::Vector<0> &d);
    };

    template <typename Int, std::enable_if_t<std::is_integral_v<Int> && !std::is_same_v<Int, bool>, int> = 0>
    Matrix(Int) -> Matrix<0, 0>;
    template <typename IntR, typename IntC,
              std::enable_if_t<std::is_integral_v<IntR> && !std::is_same_v<IntR, bool> &&
                               std::is_integral_v<IntC> && !std::is_same_v<IntC, bool>, int> = 0>
    Matrix(IntR, IntC, double = 0.0) -> Matrix<0, 0>;
    Matrix(std::initializer_list<std::initializer_list<double>>) -> Matrix<0, 0>;
    Matrix(std::initializer_list<double>, std::size_t, std::size_t) -> Matrix<0, 0>;
    Matrix(const std::vector<double>&, std::size_t, std::size_t) -> Matrix<0, 0>;

    using matrix_mxn = Matrix<0, 0>;
    #endif

    #if defined(VECTOR_HMATH_STATIC)
    template <std::size_t M, std::size_t N = M>
    using StaticMatrix = Matrix<M, N>;
    #endif

    /**
     * @typedef linalg::Matrix::operator<<
     * @brief Print the matrix to a stream
     *  \f$ \mathrm{os} \leftarrow \mathbf{m} \f$
     * @return os
     */
    template <std::size_t M, std::size_t N>
    inline std::ostream& operator<<(std::ostream &os, const Matrix<M, N> &m) { m.print(os); return os; }

    /**
     * @typedef linalg::Matrix::operator*(double, const Matrix<M, N>&)
     * @brief Left-multiply matrix by s
     *  \f$ \mathbf{R} = s \cdot \mathbf{m} \f$
     * @return R = s * m
     */
    template <std::size_t M, std::size_t N>
    inline Matrix<M, N> operator*(double s, const Matrix<M, N> &m) { return m * s; }

    /**
     * @typedef linalg::Matrix::transposeH
     * @brief Matrix transpose H
     *  \f$ \mathbf{H}^\top \f$
     * @return H^T
     */
    template <std::size_t M, std::size_t N>
    inline auto transposeH(const Matrix<M, N> &H) { return H.transpose(); }

    #if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @class IMatrixOp
     * @brief Interface for square-matrix operations
     *  \f$ \{\mathrm{tr}(\mathbf{M}), \; \mathbf{M}^{-1}, \; \det(\mathbf{M})\} \f$
     */
    class IMatrixOp {
    public:
        /**
         * @typedef linalg::Matrix::IMatrixOp::~IMatrixOp
         * @brief Virtual destructor
         *  \f$ \mathrm{destructor}(\mathrm{IMatrixOp}) \f$
         * @return void
         */
        virtual ~IMatrixOp() = default;

        /**
         * @typedef linalg::Matrix::IMatrixOp::trace
         * @brief Trace of matrix M
         *  \f$ \mathrm{tr}(\mathbf{M}) = \sum_i M_{i,i} \f$
         * @return tr = tr(M)
         */
        virtual double trace(const matrix_mxn &M) const = 0;

        /**
         * @typedef linalg::Matrix::IMatrixOp::inverse
         * @brief Inverse of matrix M
         *  \f$ \mathbf{M}^{-1} : \; \mathbf{M}\mathbf{M}^{-1} = \mathbf{I} \f$
         * @return inv = M^-1
         */
        virtual matrix_mxn inverse(const matrix_mxn &M) const = 0;

        /**
         * @typedef linalg::Matrix::IMatrixOp::determinant
         * @brief Determinant of matrix M
         *  \f$ \det(\mathbf{M}) \f$
         * @return d = det(M)
         */
        virtual double determinant(const matrix_mxn &M) const = 0;
    };

    /**
     * @class MatrixOps
     * @brief Square-matrix operations implementation
     *  \f$ \mathrm{tr}(\mathbf{M}), \; \mathbf{M}^{-1}, \; \det(\mathbf{M}), \; \ln|2\pi\mathbf{S}| \f$
     */
    class MatrixOps : public IMatrixOp {
    public:
        /**
         * @typedef linalg::Matrix::MatrixOps::MatrixOps()
         * @brief Construct a MatrixOps object
         *  \f$ \mathrm{MatrixOps}() \f$
         * @return MatrixOps()
         */
        MatrixOps() = default;

        /**
         * @typedef linalg::Matrix::MatrixOps::trace(const matrix_mxn&)
         * @brief Trace of dynamic matrix M
         *  \f$ \mathrm{tr}(\mathbf{M}) = \sum_i M_{i,i} \f$
         * @return tr = tr(M)
         */
        double trace(const matrix_mxn &M) const override;

        /**
         * @typedef linalg::Matrix::MatrixOps::inverse(const matrix_mxn&)
         * @brief Inverse of dynamic matrix M
         *  \f$ \mathbf{M}^{-1} \f$
         * @return inv = M^-1
         */
        matrix_mxn inverse(const matrix_mxn &M) const override;

        /**
         * @typedef linalg::Matrix::MatrixOps::determinant(const matrix_mxn&)
         * @brief Determinant of dynamic matrix M
         *  \f$ \det(\mathbf{M}) \f$
         * @return d = det(M)
         */
        double determinant(const matrix_mxn &M) const override;

        /**
         * @typedef linalg::Matrix::MatrixOps::logDet2PiS(const matrix_mxn&)
         * @brief Compute ln|2*pi*S| (dynamic)
         *  \f$ \ln|2\pi\mathbf{S}| = M \ln(2\pi) + \ln(\max(\det(\mathbf{S}), 10^{-12})) \f$
         * @return val = ln|2*pi*S|
         */
        double logDet2PiS(const matrix_mxn &S) const;

        #if defined(VECTOR_HMATH_STATIC)
        /**
         * @typedef linalg::Matrix::MatrixOps::trace<N>
         * @brief Trace of static matrix M
         *  \f$ \mathrm{tr}(\mathbf{M}) = \sum_{i=0}^{N-1} M_{i,i} \f$
         * @return tr = tr(M)
         */
        template <std::size_t N, std::enable_if_t<(N > 0), int> = 0>
        static double trace(const StaticMatrix<N, N> &M) noexcept { return M.trace(); }

        /**
         * @typedef linalg::Matrix::MatrixOps::inverse<N>
         * @brief Inverse of static matrix M
         *  \f$ \mathbf{M}^{-1} \f$
         * @return inv = M^-1 (0 if singular)
         */
        template <std::size_t N, std::enable_if_t<(N > 0), int> = 0>
        static StaticMatrix<N, N> inverse(const StaticMatrix<N, N> &M) noexcept { return M.inverse(); }

        /**
         * @typedef linalg::Matrix::MatrixOps::determinant<N>
         * @brief Determinant of static matrix M
         *  \f$ \det(\mathbf{M}) \f$
         * @return d = det(M)
         */
        template <std::size_t N, std::enable_if_t<(N > 0), int> = 0>
        static double determinant(const StaticMatrix<N, N> &M) noexcept { return M.determinant(); }

        /**
         * @typedef linalg::Matrix::MatrixOps::logDet2PiS<M>
         * @brief Compute ln|2*pi*S| (static)
         *  \f$ \ln|2\pi\mathbf{S}| = M \ln(2\pi) + \ln(\max(\det(\mathbf{S}), 10^{-12})) \f$
         * @return val = ln|2*pi*S|
         */
        template <std::size_t M, std::enable_if_t<(M > 0), int> = 0>
        static double logDet2PiS(const StaticMatrix<M, M> &S) noexcept {
            double detS = S.determinant();
            if (!std::isfinite(detS) || detS <= 0.0) detS = 1e-12;
            return static_cast<double>(M) * std::log(2 * M_PI) + std::log(detS);
        }
        #endif

    };

    using matrix_ops = MatrixOps;  ///< Alias for class MatrixOps.
    #endif
} // namespace Matrix

    #if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @typedef linalg::solve(const linalg::Matrix::matrix_mxn&, const linalg::Vector::vector_m&, linalg::Vector::vector_m&)
     * @brief Solve the system Ax = b (dynamic)
     *  \f$ \mathbf{A}\mathbf{x} = \mathbf{b} \Rightarrow \mathbf{x} = \mathbf{A}^{-1}\mathbf{b} \f$
     * @return true if solved
     */
    bool solve(const ::linalg::Matrix::matrix_mxn &A,
               const ::linalg::Vector::vector_m &b,
               ::linalg::Vector::vector_m &x);
    #endif

    #if defined(VECTOR_HMATH_STATIC)
    /**
     * @typedef linalg::solve<N>
     * @brief Solve the system Ax = b (static)
     *  \f$ \mathbf{A}\mathbf{x} = \mathbf{b}, \; \mathbf{A} \in \mathbb{R}^{N \times N} \f$
     * @return true if solved
     */
    template <std::size_t N, std::enable_if_t<(N > 0), int> = 0>
    inline bool solve(const ::linalg::Matrix::StaticMatrix<N, N> &A,
                      const ::linalg::Vector::StaticVector<N> &b,
                      ::linalg::Vector::StaticVector<N> &x) noexcept {
        auto mat = A.data;
        auto rhs = b.v;
        ::linalg::Vector::StaticVector<N> sol;
        if (!::linalg::Matrix::Gauss::Solve(mat.data(), rhs.data(), sol.v.data(), N)) return false;
        x = sol;
        return true;
    }
    #endif

} // namespace linalg

/**
 * @namespace geometry
 * @brief Angular wrapping, vector angle geometry, and shortest angular difference
 *  \f$ \operatorname{wrap}_{[0, 2\pi)}(\psi), \; \theta(\mathbf{a}, \mathbf{b}), \; \Delta\psi(\psi_1, \psi_2) \f$
 */
namespace geometry
{
    /**
     * @typedef geometry::wrapAngle2Pi
     * @brief Wrap angle in radians into \f$ [0, 2\pi) \f$
     *  \f$ \operatorname{wrap}_{[0, 2\pi)}(\psi) \in [0, 2\pi) \f$
     * @return Wrapped angle in [0, 2*pi) (0.0 if non-finite)
     */
    inline double wrapAngle2Pi(double psi) noexcept {
        if (!std::isfinite(psi)) return 0.0;
        constexpr double TWO_PI = 2.0 * M_PI;
        double wrapped = std::fmod(psi, TWO_PI);
        if (wrapped < 0.0) wrapped += TWO_PI;
        if (wrapped >= TWO_PI) wrapped -= TWO_PI;
        return (wrapped == 0.0) ? 0.0 : wrapped;
    }

    /**
     * @typedef geometry::tryAngleBetween
     * @brief Numerically scale-safe angle between two vectors using Kahan's half-angle formula
     *  \f$ \theta = 2 \operatorname{atan2}\!\left(\|\hat{\mathbf{a}} - \hat{\mathbf{b}}\|_2, \, \|\hat{\mathbf{a}} + \hat{\mathbf{b}}\|_2\right) \in [0, \pi] \f$
     * @return true if valid angle computed and written to angleOut, false otherwise
     */
    template <std::size_t M>
    inline bool tryAngleBetween(const ::linalg::Vector::Vector<M> &a,
                                const ::linalg::Vector::Vector<M> &b,
                                double &angleOut,
                                double minNorm = 0.0)
    {
        angleOut = 0.0;
        if constexpr (M == 0) {
            if (a.size() != b.size()) {
                throw std::invalid_argument("geometry::tryAngleBetween: dimension mismatch");
            }
        }

        const std::size_t dim = (M == 0) ? a.size() : M;
        if (dim == 0 || !std::isfinite(minNorm) || minNorm < 0.0) {
            return false;
        }

        double maxA = 0.0;
        double maxB = 0.0;
        for (std::size_t i = 0; i < dim; ++i) {
            if (!std::isfinite(a[i]) || !std::isfinite(b[i])) {
                return false;
            }
            const double absA = std::abs(a[i]);
            const double absB = std::abs(b[i]);
            if (absA > maxA) maxA = absA;
            if (absB > maxB) maxB = absB;
        }
        if (maxA == 0.0 || maxB == 0.0) {
            return false;
        }

        double sumSqA = 0.0;
        double sumSqB = 0.0;
        for (std::size_t i = 0; i < dim; ++i) {
            const double sa = a[i] / maxA;
            const double sb = b[i] / maxB;
            sumSqA += sa * sa;
            sumSqB += sb * sb;
        }

        const double rootA = std::sqrt(sumSqA);
        const double rootB = std::sqrt(sumSqB);
        if (!std::isfinite(rootA) || !std::isfinite(rootB) || rootA <= 0.0 || rootB <= 0.0) {
            return false;
        }
        if (minNorm > 0.0) {
            const double normA = maxA * rootA;
            const double normB = maxB * rootB;
            if ((std::isfinite(normA) && normA < minNorm) ||
                (std::isfinite(normB) && normB < minNorm)) {
                return false;
            }
        }

        double diffSq = 0.0;
        double sumSq = 0.0;
        for (std::size_t i = 0; i < dim; ++i) {
            const double ua = (a[i] / maxA) / rootA;
            const double ub = (b[i] / maxB) / rootB;
            const double d = ua - ub;
            const double s = ua + ub;
            diffSq += d * d;
            sumSq += s * s;
        }

        const double theta = 2.0 * std::atan2(std::sqrt(diffSq), std::sqrt(sumSq));
        if (!std::isfinite(theta)) {
            angleOut = 0.0;
            return false;
        }
        angleOut = std::clamp(theta, 0.0, M_PI);
        return true;
    }

    /**
     * @typedef geometry::angleBetween
     * @brief Compute angle in radians between two vectors in \f$ [0, \pi] \f$
     *  \f$ \theta = \arccos\!\left(\frac{\mathbf{a} \cdot \mathbf{b}}{\|\mathbf{a}\|_2 \|\mathbf{b}\|_2}\right) \in [0, \pi] \f$
     * @return Angle in [0, pi] (NaN if vectors are degenerate, non-finite, or below minNorm)
     */
    template <std::size_t M>
    inline double angleBetween(const ::linalg::Vector::Vector<M> &a,
                               const ::linalg::Vector::Vector<M> &b,
                               double minNorm = 0.0)
    {
        double theta = 0.0;
        return tryAngleBetween(a, b, theta, minNorm)
                   ? theta
                   : std::numeric_limits<double>::quiet_NaN();
    }

    /**
     * @typedef geometry::shortestAngleDiff
     * @brief Compute shortest signed angular difference from \f$ \psi_1 \f$ to \f$ \psi_2 \f$
     *  \f$ \Delta\psi = \operatorname{atan2}(\sin(\psi_2 - \psi_1), \cos(\psi_2 - \psi_1)) \in (-\pi, \pi] \f$
     * @return Signed angular difference in (-pi, pi] (0.0 if non-finite)
     */
    inline double shortestAngleDiff(double psi1, double psi2) noexcept {
        if (!std::isfinite(psi1) || !std::isfinite(psi2)) {
            return 0.0;
        }
        const double d = psi2 - psi1;
        if (!std::isfinite(d)) {
            return 0.0;
        }
        double diff = std::atan2(std::sin(d), std::cos(d));
        if (diff <= -M_PI) {
            diff = M_PI;
        }
        return (diff == 0.0) ? 0.0 : diff;
    }
} // namespace geometry

/**
 * @namespace interpolation
 * @brief Linear vector, scalar, speed, angle blending, and smoothstep interpolation
 *  \f$ (1 - w)a + wb, \; 3u^2 - 2u^3 \f$
 */
namespace interpolation
{
    /**
     * @typedef interpolation::blendVector
     * @brief Linearly blend two vectors with clamped weight \f$ w \in [0, 1] \f$
     *  \f$ \mathbf{r} = (1 - w)\mathbf{a} + w\mathbf{b}, \; w = \mathrm{clamp}(\mathrm{weight}, 0, 1) \f$
     * @return Blended vector (throws std::invalid_argument on dynamic dimension mismatch)
     */
    template <std::size_t M>
    inline ::linalg::Vector::Vector<M> blendVector(const ::linalg::Vector::Vector<M> &a,
                                                   const ::linalg::Vector::Vector<M> &b,
                                                   double weight)
    {
        std::size_t dim = M;
        if constexpr (M == 0) {
            if (a.size() != b.size()) {
                throw std::invalid_argument("interpolation::blendVector: dimension mismatch");
            }
            dim = a.size();
        }

        const double w = std::isfinite(weight) ? std::clamp(weight, 0.0, 1.0) : 0.0;
        if (w == 0.0) return a;
        if (w == 1.0) return b;

        const double oneMinusW = 1.0 - w;
        if constexpr (M == 0) {
            ::linalg::Vector::Vector<M> res(dim, 0.0);
            for (std::size_t i = 0; i < dim; ++i) {
                res[i] = oneMinusW * a[i] + w * b[i];
            }
            return res;
        } else {
            ::linalg::Vector::Vector<M> res{};
            for (std::size_t i = 0; i < M; ++i) {
                res[i] = oneMinusW * a[i] + w * b[i];
            }
            return res;
        }
    }

    /**
     * @typedef interpolation::blendVectors
     * @brief Compute normalized weighted average of N vectors
     *  \f$ \mathbf{r} = \frac{\sum_{k : w_k > 0} w_k \mathbf{v}_k}{\sum_{k : w_k > 0} w_k} \f$
     * @return Weighted average vector (zero/empty on invalid inputs, zero of same dim if total positive weight <= 0; throws on dynamic dim mismatch)
     */
    template <std::size_t M>
    inline ::linalg::Vector::Vector<M> blendVectors(const std::vector<::linalg::Vector::Vector<M>> &vectors,
                                                    const std::vector<double> &weights)
    {
        if (vectors.empty() || vectors.size() != weights.size()) {
            return ::linalg::Vector::Vector<M>{};
        }

        std::size_t dim = M;
        if constexpr (M == 0) {
            dim = vectors[0].size();
            for (std::size_t k = 1; k < vectors.size(); ++k) {
                if (vectors[k].size() != dim) {
                    throw std::invalid_argument("interpolation::blendVectors: dimension mismatch");
                }
            }
        }

        double maxW = 0.0;
        std::size_t activeCount = 0;
        std::size_t lastActiveIdx = 0;
        for (std::size_t k = 0; k < weights.size(); ++k) {
            const double wk = weights[k];
            if (std::isfinite(wk) && wk > 0.0) {
                if (wk > maxW) maxW = wk;
                ++activeCount;
                lastActiveIdx = k;
            }
        }

        auto makeZero = [dim]() -> ::linalg::Vector::Vector<M> {
            if constexpr (M == 0) {
                return ::linalg::Vector::Vector<M>(dim, 0.0);
            } else {
                return ::linalg::Vector::Vector<M>::zero();
            }
        };

        if (activeCount == 0 || maxW <= 0.0) {
            return makeZero();
        }
        if (activeCount == 1) {
            return vectors[lastActiveIdx];
        }

        double sumScaled = 0.0;
        for (double wk : weights) {
            if (std::isfinite(wk) && wk > 0.0) {
                sumScaled += (wk / maxW);
            }
        }
        if (!std::isfinite(sumScaled) || sumScaled <= 0.0) {
            return makeZero();
        }

        ::linalg::Vector::Vector<M> res = makeZero();
        for (std::size_t k = 0; k < vectors.size(); ++k) {
            const double wk = weights[k];
            if (!std::isfinite(wk) || wk <= 0.0) continue;
            const double alpha = (wk / maxW) / sumScaled;
            for (std::size_t i = 0; i < dim; ++i) {
                res[i] += alpha * vectors[k][i];
            }
        }
        return res;
    }

    /**
     * @typedef interpolation::blendScalar
     * @brief Linearly blend two scalars with clamped weight \f$ w \in [0, 1] \f$ and zero-weight endpoint isolation
     *  \f$ r = (1 - w)a + wb, \; w = \mathrm{clamp}(\mathrm{weight}, 0, 1) \f$
     * @return Blended scalar (NaN if weight is non-finite or any active endpoint is non-finite)
     */
    inline double blendScalar(double a, double b, double weight) noexcept {
        if (!std::isfinite(weight)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double w = std::clamp(weight, 0.0, 1.0);
        if (w == 0.0) return std::isfinite(a) ? a : std::numeric_limits<double>::quiet_NaN();
        if (w == 1.0) return std::isfinite(b) ? b : std::numeric_limits<double>::quiet_NaN();
        if (!std::isfinite(a) || !std::isfinite(b)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return (1.0 - w) * a + w * b;
    }

    /**
     * @typedef interpolation::blendSpeed
     * @brief Non-negative weighted speed blend
     *  \f$ s = (1 - w)s_1 + ws_2, \; s_1 \ge 0, \; s_2 \ge 0 \f$
     * @return Non-negative blended speed
     */
    inline double blendSpeed(double v1, double v2, double weight) noexcept {
        const double s1 = (std::isfinite(v1) && v1 >= 0.0) ? v1 : 0.0;
        const double s2 = (std::isfinite(v2) && v2 >= 0.0) ? v2 : s1;
        const double w  = std::isfinite(weight) ? std::clamp(weight, 0.0, 1.0) : 0.0;
        return (1.0 - w) * s1 + w * s2;
    }

    /**
     * @typedef interpolation::lerpAngle
     * @brief Interpolate along shortest angular arc and wrap result into \f$ [0, 2\pi) \f$
     *  \f$ \psi = \operatorname{wrap}_{[0, 2\pi)}\!\left(\psi_1 + w \cdot \Delta\psi(\psi_1, \psi_2)\right) \f$
     * @return Interpolated wrapped angle in [0, 2*pi) (0.0 if both inputs are non-finite)
     */
    inline double lerpAngle(double psi1, double psi2, double weight) noexcept {
        const bool ok1 = std::isfinite(psi1);
        const bool ok2 = std::isfinite(psi2);
        if (!ok1 && !ok2) return 0.0;
        if (!ok1) return ::geometry::wrapAngle2Pi(psi2);
        if (!ok2) return ::geometry::wrapAngle2Pi(psi1);
        const double w = std::isfinite(weight) ? std::clamp(weight, 0.0, 1.0) : 0.0;
        if (w == 0.0) return ::geometry::wrapAngle2Pi(psi1);
        if (w == 1.0) return ::geometry::wrapAngle2Pi(psi2);
        return ::geometry::wrapAngle2Pi(psi1 + w * ::geometry::shortestAngleDiff(psi1, psi2));
    }

    /**
     * @typedef interpolation::smoothstep
     * @brief Cubic Hermite smoothstep interpolation over \f$ [\mathrm{edge0}, \mathrm{edge1}] \f$
     *  \f$ S(u) = 3u^2 - 2u^3, \; u = \mathrm{clamp}\!\left(\frac{x - \mathrm{edge0}}{\mathrm{edge1} - \mathrm{edge0}}, 0, 1\right) \f$
     * @return Smoothly interpolated value in [0, 1] (NaN if any input is non-finite)
     */
    inline double smoothstep(double x, double edge0, double edge1) noexcept {
        if (!std::isfinite(x) || !std::isfinite(edge0) || !std::isfinite(edge1)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        if (edge1 <= edge0) {
            return (x <= edge0) ? 0.0 : 1.0;
        }
        if (x <= edge0) return 0.0;
        if (x >= edge1) return 1.0;
        const double span = edge1 - edge0;
        const double u = std::isfinite(span)
                             ? std::clamp((x - edge0) / span, 0.0, 1.0)
                             : std::clamp((0.5 * x - 0.5 * edge0) / (0.5 * edge1 - 0.5 * edge0), 0.0, 1.0);
        return u * u * (3.0 - 2.0 * u);
    }
} // namespace interpolation

/**
 * @namespace calculus
 * @brief Numerical differentiation, gradients, differentials, limits, and integration
 *  \f$ \frac{df}{dx}, \; \nabla f, \; \lim_{x \to x_0} f(x), \; \int_a^b f(x)\,dx \f$
 */
namespace calculus
{
    /**
     * @enum DiffOrder
     * @brief Finite-difference stencil order for numerical differentiation
     *  \f$ O(h^2) \text{ (Central2) or } O(h^4) \text{ (Central4)} \f$
     */
    enum class DiffOrder : int {
        Central2 = 2,
        Central4 = 4
    };

    /**
     * @typedef calculus::derivative(Func&&, double, double, DiffOrder)
     * @brief Numerical central-difference derivative of scalar function \f$ f(x) \f$
     *  \f$ f'(x) \approx \frac{f(x + h) - f(x - h)}{2h} \quad \text{or} \quad \frac{f(x - 2h) - 8f(x - h) + 8f(x + h) - f(x + 2h)}{12h} \f$
     * @return Estimated derivative f'(x) (NaN on invalid step/inputs or non-finite samples)
     */
    template <typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, double>, int> = 0>
    inline double derivative(Func &&f,
                             double x,
                             double h = 1.0e-6,
                             DiffOrder order = DiffOrder::Central2)
    {
        if (!std::isfinite(x) || !std::isfinite(h) || h <= 0.0) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        switch (order) {
            case DiffOrder::Central2: {
                const double xp = x + h;
                const double xm = x - h;
                const double dx = xp - xm;
                if (!std::isfinite(xp) || !std::isfinite(xm) || !std::isfinite(dx) || dx <= 0.0) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double fp = static_cast<double>(f(xp));
                const double fm = static_cast<double>(f(xm));
                if (!std::isfinite(fp) || !std::isfinite(fm)) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double res = (fp - fm) / dx;
                return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
            }
            case DiffOrder::Central4: {
                const double denom = 12.0 * h;
                if (!std::isfinite(denom) || denom <= 0.0) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double xp1 = x + h;
                const double xm1 = x - h;
                const double xp2 = x + 2.0 * h;
                const double xm2 = x - 2.0 * h;
                if (!std::isfinite(xp1) || !std::isfinite(xm1) ||
                    !std::isfinite(xp2) || !std::isfinite(xm2) ||
                    !(xp1 > x && xm1 < x && xp2 > xp1 && xm2 < xm1)) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double f_m2 = static_cast<double>(f(xm2));
                const double f_m1 = static_cast<double>(f(xm1));
                const double f_p1 = static_cast<double>(f(xp1));
                const double f_p2 = static_cast<double>(f(xp2));
                if (!std::isfinite(f_m2) || !std::isfinite(f_m1) ||
                    !std::isfinite(f_p1) || !std::isfinite(f_p2)) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double res = (f_m2 - 8.0 * f_m1 + 8.0 * f_p1 - f_p2) / denom;
                return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
            }
            default:
                return std::numeric_limits<double>::quiet_NaN();
        }
    }

    /**
     * @typedef calculus::derivativeAdaptive
     * @brief Numerical central-difference derivative with roundoff/truncation-balanced step size
     *  \f$ h = \varepsilon^{1/3}\max(1, |x|) \text{ (Central2)}, \quad h = \varepsilon^{1/5}\max(1, |x|) \text{ (Central4)} \f$
     * @return Estimated derivative f'(x) (NaN on invalid inputs)
     */
    template <typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, double>, int> = 0>
    inline double derivativeAdaptive(Func &&f,
                                     double x,
                                     DiffOrder order = DiffOrder::Central2)
    {
        if (!std::isfinite(x)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double eps = std::numeric_limits<double>::epsilon();
        const double scale = std::max(1.0, std::abs(x));
        const double h = (order == DiffOrder::Central4)
                             ? (std::pow(eps, 0.2) * scale)
                             : (std::cbrt(eps) * scale);
        return derivative(f, x, h, order);
    }

    /**
     * @typedef calculus::derivative(double, double, double)
     * @brief Discrete backward finite-difference derivative for scalar samples
     *  \f$ \frac{dy}{dt} \approx \frac{y_1 - y_0}{\Delta t} \f$
     * @return Rate (y1 - y0) / dt (NaN if dt <= 0 or inputs non-finite)
     */
    inline double derivative(double y1, double y0, double dt) noexcept {
        if (!std::isfinite(y1) || !std::isfinite(y0) || !std::isfinite(dt) || dt <= 0.0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double res = (y1 - y0) / dt;
        return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
    }

    /**
     * @typedef calculus::derivative(const linalg::Vector::Vector<M>&, const linalg::Vector::Vector<M>&, double)
     * @brief Element-wise discrete finite-difference derivative for vectors
     *  \f$ \left(\frac{d\mathbf{y}}{dt}\right)_i \approx \frac{y_{1,i} - y_{0,i}}{\Delta t} \f$
     * @return Vector of component rates (throws std::invalid_argument on dynamic dimension mismatch)
     */
    template <std::size_t M>
    inline ::linalg::Vector::Vector<M> derivative(
        const ::linalg::Vector::Vector<M> &y1,
        const ::linalg::Vector::Vector<M> &y0,
        double dt)
    {
        std::size_t dim = M;
        if constexpr (M == 0) {
            if (y1.size() != y0.size()) {
                throw std::invalid_argument("calculus::derivative: dimension mismatch");
            }
            dim = y1.size();
        }

        auto makeVec = [dim]() -> ::linalg::Vector::Vector<M> {
            if constexpr (M == 0) {
                return ::linalg::Vector::Vector<M>(dim, 0.0);
            } else {
                return ::linalg::Vector::Vector<M>::zero();
            }
        };

        ::linalg::Vector::Vector<M> res = makeVec();
        if (!std::isfinite(dt) || dt <= 0.0) {
            std::fill(res.begin(), res.end(), std::numeric_limits<double>::quiet_NaN());
            return res;
        }
        for (std::size_t i = 0; i < dim; ++i) {
            res[i] = derivative(y1[i], y0[i], dt);
        }
        return res;
    }

    /**
     * @typedef calculus::gradient
     * @brief Central-difference gradient of scalar-valued multivariable function \f$ f(\mathbf{x}) \f$
     *  \f$ (\nabla f(\mathbf{x}))_i \approx \frac{f(\mathbf{x} + h\mathbf{e}_i) - f(\mathbf{x} - h\mathbf{e}_i)}{2h} \f$
     * @return Gradient vector (throws std::invalid_argument if M == 0 and x is empty; NaN elements on invalid h or non-finite inputs)
     */
    template <std::size_t M,
              typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, const ::linalg::Vector::Vector<M>&>, int> = 0>
    inline ::linalg::Vector::Vector<M> gradient(
        Func &&f,
        const ::linalg::Vector::Vector<M> &x,
        double h = 1.0e-6)
    {
        std::size_t dim = M;
        if constexpr (M == 0) {
            if (x.empty()) {
                throw std::invalid_argument("calculus::gradient: empty vector");
            }
            dim = x.size();
        }

        ::linalg::Vector::Vector<M> grad = [&]() {
            if constexpr (M == 0) {
                return ::linalg::Vector::Vector<M>(dim, 0.0);
            } else {
                return ::linalg::Vector::Vector<M>::zero();
            }
        }();

        const bool allFinite = std::all_of(x.begin(), x.end(), [](double v) { return std::isfinite(v); });
        if (!allFinite || !std::isfinite(h) || h <= 0.0) {
            std::fill(grad.begin(), grad.end(), std::numeric_limits<double>::quiet_NaN());
            return grad;
        }

        ::linalg::Vector::Vector<M> work = x;
        for (std::size_t i = 0; i < dim; ++i) {
            const double xi = x[i];
            const double xp = xi + h;
            const double xm = xi - h;
            const double dx = xp - xm;
            if (!std::isfinite(xp) || !std::isfinite(xm) || !std::isfinite(dx) || dx <= 0.0) {
                grad[i] = std::numeric_limits<double>::quiet_NaN();
                continue;
            }
            work[i] = xp;
            const double fp = static_cast<double>(f(work));
            work[i] = xm;
            const double fm = static_cast<double>(f(work));
            work[i] = xi;
            if (!std::isfinite(fp) || !std::isfinite(fm)) {
                grad[i] = std::numeric_limits<double>::quiet_NaN();
            } else {
                const double g = (fp - fm) / dx;
                grad[i] = std::isfinite(g) ? g : std::numeric_limits<double>::quiet_NaN();
            }
        }
        return grad;
    }

    /**
     * @typedef calculus::differential(Func&&, double, double, double)
     * @brief First-order scalar differential \f$ df = f'(x)\,dx \f$
     *  \f$ df = f'(x) \, dx \f$
     * @return Estimated differential df (NaN on non-finite derivative or dx)
     */
    template <typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, double>, int> = 0>
    inline double differential(Func &&f, double x, double dx, double h = 1.0e-6) {
        const double dfdx = derivative(std::forward<Func>(f), x, h);
        if (!std::isfinite(dfdx) || !std::isfinite(dx)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const double res = dfdx * dx;
        return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
    }

    /**
     * @typedef calculus::differential(Func&&, const linalg::Vector::Vector<M>&, const linalg::Vector::Vector<M>&, double)
     * @brief First-order total differential \f$ df = \nabla f(\mathbf{x}) \cdot d\mathbf{x} \f$
     *  \f$ df = \sum_{i=0}^{M-1} \frac{\partial f}{\partial x_i} \, dx_i \f$
     * @return Total differential df (throws std::invalid_argument on dynamic mismatch/empty; NaN if any component non-finite)
     */
    template <std::size_t M,
              typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, const ::linalg::Vector::Vector<M>&>, int> = 0>
    inline double differential(Func &&f,
                               const ::linalg::Vector::Vector<M> &x,
                               const ::linalg::Vector::Vector<M> &dx,
                               double h = 1.0e-6)
    {
        if constexpr (M == 0) {
            if (x.empty() || x.size() != dx.size()) {
                throw std::invalid_argument("calculus::differential: dimension mismatch or empty vector");
            }
        }
        const auto grad = gradient(std::forward<Func>(f), x, h);
        const std::size_t dim = (M == 0) ? x.size() : M;
        for (std::size_t i = 0; i < dim; ++i) {
            if (!std::isfinite(dx[i]) || !std::isfinite(grad[i])) {
                return std::numeric_limits<double>::quiet_NaN();
            }
        }
        const double res = grad.dot(dx);
        return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
    }

    /**
     * @enum LimitSide
     * @brief Direction selector for numerical limit evaluation
     *  \f$ x \to x_0, \; x \to x_0^-, \; x \to x_0^+ \f$
     */
    enum class LimitSide : std::uint8_t {
        TwoSided = 0,
        Left     = 1,
        Right    = 2
    };

    /**
     * @typedef calculus::limit
     * @brief Numerical limit via geometric step halving without evaluating \f$ f(x_0) \f$
     *  \f$ L = \lim_{x \to x_0^{\pm}} f(x) \f$
     * @return Converged limit value (NaN if divergent, oscillatory, discontinuous across sides, or invalid arguments)
     */
    template <typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, double>, int> = 0>
    inline double limit(Func &&f,
                        double x0,
                        LimitSide side = LimitSide::TwoSided,
                        double h0 = 1.0e-2,
                        double tol = 1.0e-9,
                        int maxSteps = 40)
    {
        if (!std::isfinite(x0) || !std::isfinite(h0) || h0 <= 0.0 ||
            !std::isfinite(tol) || tol <= 0.0 || maxSteps <= 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        auto evalOneSided = [&](double sign) -> double {
            double h = h0;
            double yPrev = 0.0;
            bool hasPrev = false;
            int stableCount = 0;

            for (int k = 0; k < maxSteps; ++k) {
                const double xk = x0 + sign * h;
                if (!std::isfinite(xk) || xk == x0) {
                    break;
                }

                const double yk = static_cast<double>(f(xk));
                if (!std::isfinite(yk)) {
                    stableCount = 0;
                    hasPrev = false;
                    h *= 0.5;
                    continue;
                }

                if (hasPrev) {
                    const double scale = std::max(1.0, std::abs(yk));
                    if (std::abs(yk - yPrev) <= tol * scale) {
                        ++stableCount;
                    } else {
                        stableCount = 0;
                    }
                }
                yPrev = yk;
                hasPrev = true;

                if (k >= 3 && stableCount >= 2) {
                    const double xProbe = x0 + sign * 0.7 * h;
                    if (!std::isfinite(xProbe) || xProbe == x0) {
                        break;
                    }
                    const double yProbe = static_cast<double>(f(xProbe));
                    if (std::isfinite(yProbe) &&
                        std::abs(yProbe - yk) <= 10.0 * tol * std::max(1.0, std::abs(yk))) {
                        return yk;
                    }
                }

                h *= 0.5;
            }
            return std::numeric_limits<double>::quiet_NaN();
        };

        switch (side) {
            case LimitSide::Left:
                return evalOneSided(-1.0);
            case LimitSide::Right:
                return evalOneSided(1.0);
            case LimitSide::TwoSided: {
                const double L = evalOneSided(-1.0);
                const double R = evalOneSided(1.0);
                if (!std::isfinite(L) || !std::isfinite(R)) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double scale = std::max({1.0, std::abs(L), std::abs(R)});
                if (std::abs(R - L) > 10.0 * tol * scale) {
                    return std::numeric_limits<double>::quiet_NaN();
                }
                const double mid = 0.5 * L + 0.5 * R;
                return std::isfinite(mid) ? mid : std::numeric_limits<double>::quiet_NaN();
            }
            default:
                return std::numeric_limits<double>::quiet_NaN();
        }
    }

    /**
     * @typedef calculus::integral
     * @brief Definite integral via composite Simpson's rule
     *  \f$ \int_a^b f(x)\,dx \approx \frac{h}{3}\left[f(a) + f(b) + 4\sum_{i\text{ odd}} f(x_i) + 2\sum_{i\text{ even}} f(x_i)\right] \f$
     * @return Estimated definite integral (0.0 if a == b; NaN on non-finite bounds or integrand samples)
     */
    template <typename Func,
              std::enable_if_t<std::is_invocable_r_v<double, Func&, double>, int> = 0>
    inline double integral(Func &&f,
                           double a,
                           double b,
                           std::size_t panels = 1000)
    {
        if (!std::isfinite(a) || !std::isfinite(b)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        if (a == b) {
            return 0.0;
        }

        double sign = 1.0;
        if (a > b) {
            std::swap(a, b);
            sign = -1.0;
        }

        if (panels < 2) {
            panels = 2;
        } else if (panels % 2 != 0) {
            if (panels == std::numeric_limits<std::size_t>::max()) {
                --panels;
            } else {
                ++panels;
            }
        }

        const double h = (b - a) / static_cast<double>(panels);
        if (!std::isfinite(h) || h <= 0.0) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        const double fa = static_cast<double>(f(a));
        const double fb = static_cast<double>(f(b));
        if (!std::isfinite(fa) || !std::isfinite(fb)) {
            return std::numeric_limits<double>::quiet_NaN();
        }

        double sum = fa + fb;
        for (std::size_t i = 1; i < panels; ++i) {
            const double xi = a + static_cast<double>(i) * h;
            const double fi = static_cast<double>(f(xi));
            if (!std::isfinite(fi)) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            sum += ((i % 2 == 0) ? 2.0 : 4.0) * fi;
        }

        const double res = sign * (h / 3.0) * sum;
        return std::isfinite(res) ? res : std::numeric_limits<double>::quiet_NaN();
    }
} // namespace calculus

/**
 * @namespace series
 * @brief Sigma summation, product notation, and finite range utilities
 *  \f$ \sum x_i, \; \prod x_i, \; \max \{ x \in R : \mathrm{isfinite}(x) \land x < c \} \f$
 */
namespace series
{
    namespace detail
    {
        template <typename T, typename = void>
        struct is_iterable : std::false_type {};

        template <typename T>
        struct is_iterable<T, std::void_t<
            decltype(std::begin(std::declval<const T&>())),
            decltype(std::end(std::declval<const T&>()))
        >> : std::true_type {};

        template <typename T, bool = is_iterable<T>::value>
        struct range_elem { using type = void; };

        template <typename T>
        struct range_elem<T, true> {
            using type = std::decay_t<decltype(*std::begin(std::declval<const T&>()))>;
        };

        template <typename T>
        using range_elem_t = typename range_elem<T>::type;

        template <typename T>
        inline constexpr bool is_arithmetic_range_v =
            is_iterable<T>::value &&
            std::is_arithmetic_v<range_elem_t<T>> &&
            !std::is_same_v<range_elem_t<T>, bool>;

        template <typename T>
        inline constexpr bool is_nested_arithmetic_range_v =
            is_iterable<T>::value &&
            !std::is_arithmetic_v<range_elem_t<T>> &&
            is_arithmetic_range_v<range_elem_t<T>>;

        template <typename Iter, typename Sent, typename = void>
        struct is_arithmetic_iterator_pair : std::false_type {};

        template <typename Iter, typename Sent>
        struct is_arithmetic_iterator_pair<Iter, Sent, std::void_t<
            decltype(++std::declval<Iter&>()),
            decltype(*std::declval<Iter&>()),
            decltype(std::declval<Iter&>() != std::declval<Sent&>())
        >> : std::bool_constant<
            std::is_arithmetic_v<std::decay_t<decltype(*std::declval<Iter&>())>> &&
            !std::is_same_v<std::decay_t<decltype(*std::declval<Iter&>())>, bool>
        > {};
    } // namespace detail

    /**
     * @typedef series::sigmaSum(const std::vector<T>&, Func)
     * @brief Sigma summation via function f
     *  \f$ S = \sum_{x \in \mathrm{data}} f(x) \f$
     * @return S = sum(f(x))
     */
    template <typename T, typename Func>
    inline double sigmaSum(const std::vector<T> &data, Func f) {
        return std::accumulate(data.begin(), data.end(), 0.0,
            [&f](double acc, const T &item) { return acc + f(item); });
    }

    /**
     * @typedef series::sigmaSum(const std::vector<T>&)
     * @brief Sigma summation of elements
     *  \f$ S = \sum_{x \in \mathrm{data}} x \f$
     * @return S = sum(x)
     */
    template <typename T>
    inline double sigmaSum(const std::vector<T> &data) {
        return std::accumulate(data.begin(), data.end(), 0.0);
    }

    /**
     * @typedef series::productPi(const std::vector<T>&, Func)
     * @brief Pi product via function f
     *  \f$ P = \prod_{x \in \mathrm{data}} f(x) \f$
     * @return P = prod(f(x)) (1.0 if empty)
     */
    template <typename T, typename Func>
    inline double productPi(const std::vector<T> &data, Func f) {
        return data.empty() ? 1.0 : std::accumulate(data.begin(), data.end(), 1.0,
            [&f](double acc, const T &item) { return acc * f(item); });
    }

    /**
     * @typedef series::productPi(const std::vector<T>&)
     * @brief Pi product of elements
     *  \f$ P = \prod_{x \in \mathrm{data}} x \f$
     * @return P = prod(x) (1.0 if empty)
     */
    template <typename T>
    inline double productPi(const std::vector<T> &data) {
        return data.empty() ? 1.0 : std::accumulate(data.begin(), data.end(), 1.0, std::multiplies<double>());
    }

    /**
     * @typedef series::maxFinite(Iter, Sent, double, double)
     * @brief Maximum finite element strictly below upperCutoff in an iterator range
     *  \f$ \max \{ x \in [\mathrm{first}, \mathrm{last}) : \mathrm{isfinite}(x) \land x < \mathrm{upperCutoff} \} \f$
     * @return Maximum matching element (emptyFallback if none found)
     */
    template <typename Iter,
              typename Sent,
              std::enable_if_t<detail::is_arithmetic_iterator_pair<Iter, Sent>::value, int> = 0>
    inline double maxFinite(
        Iter first,
        Sent last,
        double upperCutoff = std::numeric_limits<double>::infinity(),
        double emptyFallback = std::numeric_limits<double>::quiet_NaN())
    {
        bool found = false;
        double best = emptyFallback;
        for (; first != last; ++first) {
            const double val = static_cast<double>(*first);
            if (std::isfinite(val) && val < upperCutoff) {
                if (!found || val > best) {
                    best = val;
                    found = true;
                }
            }
        }
        return found ? best : emptyFallback;
    }

    /**
     * @typedef series::maxFinite(const Range&, double, double)
     * @brief Maximum finite element strictly below upperCutoff in a 1D range
     *  \f$ \max \{ x \in \mathrm{range} : \mathrm{isfinite}(x) \land x < \mathrm{upperCutoff} \} \f$
     * @return Maximum matching element (emptyFallback if none found)
     */
    template <typename Range,
              std::enable_if_t<detail::is_arithmetic_range_v<Range>, int> = 0>
    inline double maxFinite(
        const Range &range,
        double upperCutoff = std::numeric_limits<double>::infinity(),
        double emptyFallback = std::numeric_limits<double>::quiet_NaN())
    {
        return maxFinite(std::begin(range), std::end(range), upperCutoff, emptyFallback);
    }

    /**
     * @typedef series::maxFinite(const Range2D&, double, double)
     * @brief Maximum finite element strictly below upperCutoff in a 2D nested range
     *  \f$ \max \{ x_{i,j} \in \mathrm{range2d} : \mathrm{isfinite}(x_{i,j}) \land x_{i,j} < \mathrm{upperCutoff} \} \f$
     * @return Maximum matching element (emptyFallback if none found)
     */
    template <typename Range2D,
              std::enable_if_t<detail::is_nested_arithmetic_range_v<Range2D>, int> = 0>
    inline double maxFinite(
        const Range2D &range2d,
        double upperCutoff = std::numeric_limits<double>::infinity(),
        double emptyFallback = std::numeric_limits<double>::quiet_NaN())
    {
        bool found = false;
        double best = emptyFallback;
        for (const auto &row : range2d) {
            for (const auto &elem : row) {
                const double val = static_cast<double>(elem);
                if (std::isfinite(val) && val < upperCutoff) {
                    if (!found || val > best) {
                        best = val;
                        found = true;
                    }
                }
            }
        }
        return found ? best : emptyFallback;
    }
} // namespace series

/**
 * @namespace probability
 * @brief Total log-likelihood, multivariate Gaussian distribution, and statistical distances
 *  \f$ \ell = \sum \ln p(x_i), \; d^2 = \boldsymbol{\nu}^\top \mathbf{S}^{-1} \boldsymbol{\nu}, \; \mathcal{N}(\boldsymbol{\nu}; \mathbf{0}, \mathbf{S}) \f$
 */
namespace probability
{
    /**
     * @typedef probability::logLikelihood
     * @brief Total log-likelihood
     *  \f$ \ell = \sum_{x \in \mathrm{data}} \ln(\max(p(x), 10^{-15})) \f$
     * @return l = sum(ln(max(p, 1e-15)))
     */
    template <typename T, typename ProbFunc>
    inline double logLikelihood(const std::vector<T> &data, ProbFunc p) {
        return std::accumulate(data.begin(), data.end(), 0.0,
            [&p](double acc, const T &item) { return acc + std::log(std::max(p(item), 1e-15)); });
    }

    #if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @class Gaussian
     * @brief Multivariate Gaussian model
     *  \f$ p(\boldsymbol{\nu}) = \frac{1}{\sqrt{|2\pi\mathbf{S}|}}\exp\!\left(-\frac{1}{2}\boldsymbol{\nu}^\top\mathbf{S}^{-1}\boldsymbol{\nu}\right) \f$
     */
    class Gaussian {
    public:
        /**
         * @typedef probability::Gaussian::Gaussian()
         * @brief Create a default Gaussian
         *  \f$ \mathrm{Gaussian}() \f$
         * @return Gaussian()
         */
        Gaussian() = default;

        /**
         * @typedef probability::Gaussian::Gaussian(const linalg::Matrix::MatrixOps&)
         * @brief Create a Gaussian with the given MatrixOps
         *  \f$ \mathrm{m\_ops} = \mathrm{ops} \f$
         * @return m_ops = ops
         */
        explicit Gaussian(const ::linalg::Matrix::MatrixOps &ops);

        /**
         * @typedef probability::Gaussian::Mahalanobis(const linalg::Vector::vector_m&, const linalg::Matrix::matrix_mxn&)
         * @brief Mahalanobis distance (dynamic)
         *  \f$ d^2 = \boldsymbol{\nu}^\top \mathbf{S}^{-1} \boldsymbol{\nu} \f$
         * @return d2 = nu^T * S^-1 * nu (+inf if singular)
         */
        double Mahalanobis(const ::linalg::Vector::vector_m &nu,
                           const ::linalg::Matrix::matrix_mxn &S) const;

        /**
         * @typedef probability::Gaussian::compute(const linalg::Vector::vector_m&, const linalg::Matrix::matrix_mxn&)
         * @brief PDF (dynamic)
         *  \f$ p(\boldsymbol{\nu}) = \exp\!\left(-\frac{1}{2}\left(d^2 + m\ln(2\pi) + \ln|\mathbf{S}|\right)\right) \f$
         * @return p(nu) (0.0 if detS <= 0)
         */
        double compute(const ::linalg::Vector::vector_m &nu,
                       const ::linalg::Matrix::matrix_mxn &S) const;

        /**
         * @typedef probability::Gaussian::logLikelihood(const linalg::Vector::vector_m&, const linalg::Matrix::matrix_mxn&)
         * @brief Log-likelihood (dynamic)
         *  \f$ \ell(\boldsymbol{\nu}) = -\frac{1}{2} d^2 - \frac{1}{2}\ln|2\pi\mathbf{S}| \f$
         * @return l(nu) (-inf if singular)
         */
        double logLikelihood(const ::linalg::Vector::vector_m &nu,
                             const ::linalg::Matrix::matrix_mxn &S) const;

        #if defined(VECTOR_HMATH_STATIC)
        /**
         * @typedef probability::Gaussian::Mahalanobis<M>
         * @brief Mahalanobis distance (static)
         *  \f$ d^2 = \boldsymbol{\nu}^\top \mathbf{S}^{-1} \boldsymbol{\nu} \f$
         * @return d2 = nu^T * S^-1 * nu (+inf if singular)
         */
        template <std::size_t M, std::enable_if_t<(M > 0), int> = 0>
        double Mahalanobis(const ::linalg::Vector::StaticVector<M> &nu,
                           const ::linalg::Matrix::StaticMatrix<M, M> &S) const noexcept {
            ::linalg::Vector::StaticVector<M> sol;
            return ::linalg::solve<M>(S, nu, sol)
                       ? nu.dot(sol)
                       : std::numeric_limits<double>::infinity();
        }

        /**
         * @typedef probability::Gaussian::compute<M>
         * @brief PDF (static)
         *  \f$ p(\boldsymbol{\nu}) = \exp\!\left(-\frac{1}{2}\left(d^2 + M\ln(2\pi) + \ln|\mathbf{S}|\right)\right) \f$
         * @return p(nu) (0.0 if detS <= 0)
         */
        template <std::size_t M, std::enable_if_t<(M > 0), int> = 0>
        double compute(const ::linalg::Vector::StaticVector<M> &nu,
                       const ::linalg::Matrix::StaticMatrix<M, M> &S) const noexcept {
            const double detS = S.determinant();
            if (!std::isfinite(detS) || detS <= 0.0) return 0.0;
            const double d2 = Mahalanobis(nu, S);
            if (!std::isfinite(d2)) return 0.0;
            const double logPdf = -0.5 * (d2 + static_cast<double>(M) * std::log(2 * M_PI) + std::log(detS));
            return std::isfinite(logPdf) ? std::exp(logPdf) : 0.0;
        }

        /**
         * @typedef probability::Gaussian::logLikelihood<M>
         * @brief Log-likelihood (static)
         *  \f$ \ell(\boldsymbol{\nu}) = -\frac{1}{2} d^2 - \frac{1}{2}\ln|2\pi\mathbf{S}| \f$
         * @return l(nu) = -0.5 * d2 - 0.5 * ln|2*pi*S|
         */
        template <std::size_t M, std::enable_if_t<(M > 0), int> = 0>
        double logLikelihood(const ::linalg::Vector::StaticVector<M> &nu,
                             const ::linalg::Matrix::StaticMatrix<M, M> &S) const noexcept {
            return -0.5 * Mahalanobis(nu, S) - 0.5 * m_ops.logDet2PiS(S);
        }
        #endif

    private:
        ::linalg::Matrix::MatrixOps m_ops{}; ///< Matrix helper object.
    };
    #endif // VECTOR_HMATH_DYNAMIC
} // namespace probability

/**
 * @namespace estimation
 * @brief Kalman gain, Covariance Intersection fusion, and constant-velocity kinematic extrapolation
 *  \f$ \mathbf{K} = \mathbf{P}\mathbf{H}^\top\mathbf{S}^{-1}, \; P_{\mathrm{fused}}^{-1} = \sum \omega_i P_i^{-1}, \; \mathbf{p}(t + \Delta t) = \mathbf{p}(t) + \mathbf{v}(t)\,\Delta t \f$
 */
namespace estimation
{
    #if defined(VECTOR_HMATH_DYNAMIC)
    /**
     * @typedef estimation::kalmanGain(const linalg::Matrix::matrix_mxn&, const linalg::Matrix::matrix_mxn&, const linalg::Matrix::matrix_mxn&)
     * @brief Kalman gain matrix (dynamic)
     *  \f$ \mathbf{K} = \mathbf{P}\mathbf{H}^\top\mathbf{S}^{-1} \f$
     * @return K = P * H^T * S^-1 (zero matrix if S is singular; throws if dimensions mismatch)
     */
    ::linalg::Matrix::matrix_mxn kalmanGain(const ::linalg::Matrix::matrix_mxn &P,
                                            const ::linalg::Matrix::matrix_mxn &H,
                                            const ::linalg::Matrix::matrix_mxn &S);

    /**
     * @typedef estimation::covarianceIntersection(const std::vector<double>&, const std::vector<linalg::Vector::vector_m>&, const std::vector<linalg::Matrix::matrix_mxn>&)
     * @brief General N-source Covariance Intersection (CI) fusion (dynamic)
     *  \f$ P_{\mathrm{fused}}^{-1} = \sum_{i=1}^{N} \omega_i P_i^{-1}, \quad
     *      \hat{\mathbf{x}}_{\mathrm{fused}} = P_{\mathrm{fused}} \sum_{i=1}^{N} \omega_i P_i^{-1} \hat{\mathbf{x}}_i \f$
     * @return Pair {x_fused, P_fused}
     */
    std::pair<::linalg::Vector::vector_m, ::linalg::Matrix::matrix_mxn> covarianceIntersection(
        const std::vector<double>                        &omegas,
        const std::vector<::linalg::Vector::vector_m>    &xs,
        const std::vector<::linalg::Matrix::matrix_mxn>  &Ps);
    #endif // VECTOR_HMATH_DYNAMIC

    #if defined(VECTOR_HMATH_STATIC)
    /**
     * @typedef estimation::kalmanGain<M, N>
     * @brief Kalman gain matrix (static)
     *  \f$ \mathbf{K} = \mathbf{P}\mathbf{H}^\top\mathbf{S}^{-1}, \; \mathbf{P} \in \mathbb{R}^{M \times M}, \; \mathbf{H} \in \mathbb{R}^{N \times M}, \; \mathbf{S} \in \mathbb{R}^{N \times N} \f$
     * @return K = P * H^T * S^-1 (M x N; zero matrix if S is singular)
     */
    template <std::size_t M, std::size_t N, std::enable_if_t<(M > 0 && N > 0), int> = 0>
    inline ::linalg::Matrix::StaticMatrix<M, N> kalmanGain(
        const ::linalg::Matrix::StaticMatrix<M, M> &P,
        const ::linalg::Matrix::StaticMatrix<N, M> &H,
        const ::linalg::Matrix::StaticMatrix<N, N> &S) noexcept
    {
        return P * H.transpose() * S.inverse();
    }

    /**
     * @typedef estimation::covarianceIntersection<M>
     * @brief General N-source Covariance Intersection (CI) fusion (static)
     *  \f$ P_{\mathrm{fused}}^{-1} = \sum_{i=1}^{N} \omega_i P_i^{-1}, \quad
     *      \hat{\mathbf{x}}_{\mathrm{fused}} = P_{\mathrm{fused}} \sum_{i=1}^{N} \omega_i P_i^{-1} \hat{\mathbf{x}}_i \f$
     * @return Pair {x_fused, P_fused}
     */
    template <std::size_t M, std::enable_if_t<(M > 0), int> = 0>
    inline std::pair<::linalg::Vector::StaticVector<M>, ::linalg::Matrix::StaticMatrix<M, M>>
    covarianceIntersection(const std::vector<double>                                 &omegas,
                           const std::vector<::linalg::Vector::StaticVector<M>>      &xs,
                           const std::vector<::linalg::Matrix::StaticMatrix<M, M>>   &Ps) noexcept {
        const std::size_t n = omegas.size();
        if (n == 0 || xs.size() != n || Ps.size() != n) {
            return {::linalg::Vector::StaticVector<M>::zero(),
                    ::linalg::Matrix::StaticMatrix<M, M>::zero()};
        }

        auto fallback = [&]() {
            ::linalg::Vector::StaticVector<M> x_fb = ::linalg::Vector::StaticVector<M>::zero();
            ::linalg::Matrix::StaticMatrix<M, M> P_fb = ::linalg::Matrix::StaticMatrix<M, M>::zero();
            for (std::size_t i = 0; i < n; ++i) {
                x_fb += xs[i] * omegas[i];
                P_fb += Ps[i] * omegas[i];
            }
            return std::make_pair(x_fb, P_fb);
        };

        ::linalg::Matrix::StaticMatrix<M, M> P_fused_inv = ::linalg::Matrix::StaticMatrix<M, M>::zero();
        ::linalg::Vector::StaticVector<M> info_sum = ::linalg::Vector::StaticVector<M>::zero();

        for (std::size_t i = 0; i < n; ++i) {
            ::linalg::Matrix::StaticMatrix<M, M> P_i_inv = Ps[i].inverse();
            if (P_i_inv.determinant() == 0.0) {
                return fallback();
            }
            P_fused_inv += P_i_inv * omegas[i];
            info_sum += (P_i_inv * xs[i]) * omegas[i];
        }

        ::linalg::Matrix::StaticMatrix<M, M> P_fused = P_fused_inv.inverse();
        if (P_fused.determinant() == 0.0) {
            return fallback();
        }

        ::linalg::Vector::StaticVector<M> x_fused = P_fused * info_sum;
        P_fused = (P_fused + P_fused.transpose()) * 0.5;
        return {x_fused, P_fused};
    }
    #endif // VECTOR_HMATH_STATIC

    /**
     * @typedef estimation::cvExtrapolate(const linalg::Vector::Vector<D>&, const linalg::Vector::Vector<D>&, double)
     * @brief Constant-velocity kinematic extrapolation of split position and velocity vectors
     *  \f$ \mathbf{p}(t + \Delta t) = \mathbf{p}(t) + \mathbf{v}(t)\,\Delta t \f$
     * @return Extrapolated position vector (returns pos if dt non-finite; throws on dynamic dimension mismatch)
     */
    template <std::size_t D>
    inline ::linalg::Vector::Vector<D> cvExtrapolate(
        const ::linalg::Vector::Vector<D> &pos,
        const ::linalg::Vector::Vector<D> &vel,
        double dt)
    {
        if constexpr (D == 0) {
            if (pos.size() != vel.size()) {
                throw std::invalid_argument("estimation::cvExtrapolate: dimension mismatch");
            }
        }
        if (!std::isfinite(dt)) {
            return pos;
        }
        ::linalg::Vector::Vector<D> res = pos;
        const std::size_t dim = (D == 0) ? pos.size() : D;
        for (std::size_t i = 0; i < dim; ++i) {
            res[i] += vel[i] * dt;
        }
        return res;
    }

    /**
     * @typedef estimation::cvExtrapolate(const linalg::Vector::Vector<N>&, double)
     * @brief Constant-velocity kinematic extrapolation of stacked \f$ [\mathbf{p}; \mathbf{v}] \f$ state vector
     *  \f$ \mathbf{p}(t + \Delta t) = \mathbf{p}(t) + \mathbf{v}(t)\,\Delta t \f$
     * @return Extrapolated stacked state vector (returns state if dt non-finite; throws if dynamic size empty/odd)
     */
    template <std::size_t N,
              std::enable_if_t<(N == 0 || (N >= 2 && N % 2 == 0)), int> = 0>
    inline ::linalg::Vector::Vector<N> cvExtrapolate(
        const ::linalg::Vector::Vector<N> &state,
        double dt)
    {
        if constexpr (N == 0) {
            if (state.empty() || (state.size() % 2 != 0)) {
                throw std::invalid_argument("estimation::cvExtrapolate: state dimension must be non-empty and even");
            }
        }
        if (!std::isfinite(dt)) {
            return state;
        }
        ::linalg::Vector::Vector<N> res = state;
        const std::size_t half = (N == 0) ? (state.size() / 2) : (N / 2);
        for (std::size_t i = 0; i < half; ++i) {
            res[i] += res[i + half] * dt;
        }
        return res;
    }
} // namespace estimation

/**
 * @namespace optimization
 * @brief Bipartite assignment and combinatorial optimization
 *  \f$ \min_{\pi} \sum_{i} c_{i,\pi(i)} \f$
 */
namespace optimization
{
    /**
     * @struct AuctionConfig
     * @brief Configuration parameters for Bertsekas Forward Auction assignment
     *  \f$ v_{ij} = (C_{\max} + \mathrm{costOffset}) - c_{ij}, \; \varepsilon = \frac{\mathrm{epsilonNumerator}}{N + 1} \f$
     */
    struct AuctionConfig {
        double costOffset       = 10.0;                                    ///< Offset added to max finite cost to form benefit ceiling.
        double epsilonNumerator = 0.05;                                    ///< Bid increment numerator divided by (N + 1).
        int    maxIterations    = 100;                                     ///< Maximum auction bidding rounds.
        double costInf          = std::numeric_limits<double>::infinity(); ///< Gating cutoff for infeasible associations.
    };

    /**
     * @typedef optimization::forwardAuction
     * @brief Solve minimum-cost bipartite assignment via Bertsekas Forward Auction
     *  \f$ \min_{\pi} \sum_{i} c_{i,\pi(i)} \quad \text{via} \quad \max \sum_{i} \left((C_{\max} + \delta) - c_{i,\pi(i)}\right) \f$
     * @return Vector of size N mapping each row i to assigned column index or -1 if unassigned (empty on empty/jagged input)
     */
    std::vector<int> forwardAuction(const std::vector<std::vector<double>> &costMatrix,
                                    const AuctionConfig &config = AuctionConfig{});
} // namespace optimization

#endif // HMATH_H
