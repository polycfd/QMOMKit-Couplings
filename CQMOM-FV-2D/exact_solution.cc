#include "exact_solution.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace cqmom_transport
{

namespace
{

constexpr double infinity = std::numeric_limits<double>::infinity();
constexpr double pi = 3.14159265358979323846;

// The integrals int_lower^upper xi^k N(xi; mean, width^2) dxi, k = 0, ..., count - 1, of a normal distribution of velocities over [lower, upper].
// With z = (xi - mean) / width, the integrals P_i of z^i over the standard normal density phi follow from P_0, P_1 and an integration by parts: P_i =
// a^{i-1} phi(a) - b^{i-1} phi(b) + (i - 1) P_{i-2}, where a and b are the bounds in z. The binomial expansion of xi^k = (mean + width z)^k then
// gives the integrals in xi.
std::vector<double> normal_moments_over(const double mean, const double width, const double lower, const double upper, const std::size_t count)
{
    const double a = (lower - mean) / width;
    const double b = (upper - mean) / width;
    const auto density = [](const double z) { return std::isinf(z) ? 0.0 : std::exp(-0.5 * z * z) / std::sqrt(2.0 * pi); };
    // The upper tail Q(z) = int_z^inf phi, evaluated so that a difference of two tails does not lose digits on either side of the mean.
    const auto upper_tail = [](const double z) { return 0.5 * std::erfc(z / std::sqrt(2.0)); };
    std::vector<double> standard(count, 0.0);
    if (a >= 0.0)
    {
        standard[0] = upper_tail(a) - upper_tail(b);
    }
    else if (b <= 0.0)
    {
        standard[0] = upper_tail(-b) - upper_tail(-a);
    }
    else
    {
        standard[0] = 1.0 - upper_tail(b) - upper_tail(-a);
    }
    if (count > 1)
    {
        standard[1] = density(a) - density(b);
    }
    for (std::size_t i = 2; i < count; ++i)
    {
        const double at_a = std::isinf(a) ? 0.0 : std::pow(a, static_cast<double>(i - 1)) * density(a);
        const double at_b = std::isinf(b) ? 0.0 : std::pow(b, static_cast<double>(i - 1)) * density(b);
        standard[i] = at_a - at_b + static_cast<double>(i - 1) * standard[i - 2];
    }

    std::vector<double> moments(count, 0.0);
    for (std::size_t k = 0; k < count; ++k)
    {
        double binomial = 1.0;
        for (std::size_t i = 0; i <= k; ++i)
        {
            moments[k] += binomial * std::pow(mean, static_cast<double>(k - i)) * std::pow(width, static_cast<double>(i)) * standard[i];
            binomial = binomial * static_cast<double>(k - i) / static_cast<double>(i + 1);
        }
    }
    return moments;
}

// The moments int xi^k n dxi, k = 0, ..., count - 1, of one velocity component xi, averaged over every cell [i h, (i + 1) h] along one direction of
// the periodic unit square, for a group of particles that fills [start, end] in this direction at t = 0 with the density one and whose velocities xi
// are normally distributed.
//
// Every particle keeps its velocity, so at time t the particles at the position s are those that started at s - xi t, which lies in [start, end] for
// xi in [(s - end) / t, (s - start) / t]. The moments at s are the integrals of the normal distribution over this interval, and a composite
// Gauss-Legendre rule averages them over the cell. The copies of [start, end] shifted by whole domain lengths add their particles.
std::vector<std::vector<double>> moments_along(const double start, const double end, const double mean, const double width, const double time,
                                               const Mesh& mesh, const std::size_t count)
{
    std::vector<std::vector<double>> moments(mesh.cells_per_side, std::vector<double>(count, 0.0));
    const std::vector<double> all_velocities = normal_moments_over(mean, width, -infinity, infinity, count);

    // A composite four-point Gauss-Legendre rule over eight sub-intervals of each cell.
    const double gauss_points[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
    const double gauss_weights[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
    const std::size_t sub_intervals = 8;
    const double sub_width = mesh.h / static_cast<double>(sub_intervals);
    // Beyond twelve standard deviations, the normal distribution holds a fraction of the particles below 1e-32, far below the rounding error of the
    // moments.
    const double slowest = mean - 12.0 * width;
    const double fastest = mean + 12.0 * width;

    for (std::size_t i = 0; i < mesh.cells_per_side; ++i)
    {
        const double lower = static_cast<double>(i) * mesh.h;
        if (time == 0.0)
        {
            // At t = 0, the particles fill [start, end] with all their velocities.
            double covered = 0.0;
            for (const double shift : {-1.0, 0.0, 1.0})
            {
                covered += std::max(0.0, std::min(end + shift, lower + mesh.h) - std::max(start + shift, lower));
            }
            for (std::size_t k = 0; k < count; ++k)
            {
                moments[i][k] = all_velocities[k] * covered / mesh.h;
            }
            continue;
        }
        for (std::size_t s = 0; s < sub_intervals; ++s)
        {
            for (std::size_t g = 0; g < 4; ++g)
            {
                const double position = lower + sub_width * (static_cast<double>(s) + 0.5 * (1.0 + gauss_points[g]));
                const double weight = 0.5 * gauss_weights[g] / static_cast<double>(sub_intervals);
                const long first = static_cast<long>(std::floor(position - end - time * fastest));
                const long last = static_cast<long>(std::ceil(position - start - time * slowest));
                for (long image = first; image <= last; ++image)
                {
                    const double shift = static_cast<double>(image);
                    const double slowest_here = std::max((position - end - shift) / time, slowest);
                    const double fastest_here = std::min((position - start - shift) / time, fastest);
                    if (slowest_here >= fastest_here)
                    {
                        continue;
                    }
                    const std::vector<double> part = normal_moments_over(mean, width, slowest_here, fastest_here, count);
                    for (std::size_t k = 0; k < count; ++k)
                    {
                        moments[i][k] += weight * part[k];
                    }
                }
            }
        }
    }
    return moments;
}

} // namespace

std::vector<std::vector<double>> exact_moments(const Problem& problem, const Mesh& mesh, const double time, const MomentExponents& exponents)
{
    std::size_t count_u = 0;
    std::size_t count_v = 0;
    for (const std::vector<std::size_t>& exponent : exponents)
    {
        count_u = std::max(count_u, exponent[0] + 1);
        count_v = std::max(count_v, exponent[1] + 1);
    }

    std::vector<std::vector<double>> moments(mesh.cells, std::vector<double>(exponents.size(), 0.0));
    for (const Population& population : problem.populations)
    {
        // The velocity components u and v are independent, and so are the positions in x and y, so M_{k,l} is the product of the moments of u
        // along x and those of v along y.
        const std::vector<std::vector<double>> along_x =
            moments_along(population.x_min, population.x_max, population.u, population.width, time, mesh, count_u);
        const std::vector<std::vector<double>> along_y =
            moments_along(population.y_min, population.y_max, population.v, population.width, time, mesh, count_v);
        for (std::size_t cell = 0; cell < mesh.cells; ++cell)
        {
            const std::size_t column = cell % mesh.cells_per_side;
            const std::size_t row = cell / mesh.cells_per_side;
            for (std::size_t m = 0; m < exponents.size(); ++m)
            {
                moments[cell][m] += population.density * along_x[column][exponents[m][0]] * along_y[row][exponents[m][1]];
            }
        }
    }
    return moments;
}

} // namespace cqmom_transport
