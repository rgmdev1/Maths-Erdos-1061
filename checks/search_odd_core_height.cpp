// List primitive odd friendly pairs up to X with a squarefull part exceeding Y.
// Repetitions between the two possible starting members are removed by Python.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <vector>

using Integer = std::uint64_t;
using Wide = __uint128_t;
constexpr Integer max_height = 1000000000000000ULL;

Integer integer_sqrt(Integer n) {
    Integer lo = 0, hi = n;
    while (lo < hi) {
        Integer mid = lo + (hi - lo + 1) / 2;
        if (mid <= n / mid) lo = mid;
        else hi = mid - 1;
    }
    return lo;
}

std::vector<unsigned> odd_primes(Integer limit) {
    std::vector<bool> composite(limit + 1);
    std::vector<unsigned> primes;
    for (Integer p = 3; p <= limit; p += 2) {
        if (composite[p]) continue;
        primes.push_back(static_cast<unsigned>(p));
        if (p <= limit / p)
            for (Integer j = p * p; j <= limit; j += 2 * p) composite[j] = true;
    }
    return primes;
}

Wide wide_gcd(Wide a, Wide b) {
    while (b) {
        const Wide r = a % b;
        a = b;
        b = r;
    }
    return a;
}

class HeightSearch {
    struct Cofactor {
        Integer sigma = 1;
        std::vector<Integer> primes;
    };

    const Integer height, cutoff;
    const std::vector<unsigned> primes;
    std::vector<Cofactor> small;
    std::vector<Integer> core_primes;
    Integer kernels = 0, members = 0, retained = 0;

    Cofactor squarefree_data(Integer h) const {
        Cofactor result;
        for (Integer p : primes) {
            if (p > h / p) break;
            if (h % p != 0) continue;
            h /= p;
            if (h % p == 0) return {0, {}};
            result.primes.push_back(p);
            result.sigma *= p + 1;
        }
        if (h > 1) {
            result.primes.push_back(h);
            result.sigma *= h + 1;
        }
        return result;
    }

    Integer prime_factor(Integer d) const {
        for (Integer p : primes) {
            if (p > d / p) break;
            if (d % p == 0) return p;
        }
        return d;
    }

    // The partner is fixed * h, where (fixed,h)=1 and I(h)=num/den in lowest terms.
    void inverse(Integer n, Integer fixed, Integer num, Integer den,
                 Integer min_prime, Integer known_factor = 0) const {
        const Integer limit = height / fixed;
        if (den > limit || den % 2 == 0 || std::gcd(den, fixed) != 1 || num < den) return;
        if (num == den) {
            if (fixed != n) std::cout << std::min(n, fixed) << ' ' << std::max(n, fixed) << '\n';
            return;
        }

        auto choose = [&](Integer p, Integer next_min) {
            if (p < min_prime || p > limit || fixed % p == 0) return;
            Integer rest = den;
            while (rest % p == 0) rest /= p;
            const Integer required = den / rest;
            unsigned forbidden = 0;
            for (Integer value = n; value % p == 0; value /= p) ++forbidden;
            Integer power = 1, sigma = 1;
            for (unsigned e = 1; power <= (limit / rest) / p; ++e) {
                power *= p;
                sigma = sigma * p + 1;
                if (power < required || e == forbidden) continue;
                Wide a = Wide(num) * (power / required), b = Wide(rest) * sigma;
                const Wide g = wide_gcd(a, b);
                a /= g;
                b /= g;
                // The harmonic sum bounds I(h) by 1+log(height), below 64.
                if (b <= limit / power && b <= a && a <= 64 * b)
                    inverse(n, fixed * power, static_cast<Integer>(a),
                            static_cast<Integer>(b), next_min);
            }
        };

        if (den > 1) {
            choose(known_factor ? known_factor : prime_factor(den), min_prime);
        } else {
            // An odd remaining factor of integer index >= 2 has a prime <= 47
            // at these heights. Enumerate its least prime, so the branches are disjoint.
            for (Integer p : primes) {
                if (p > 47 || p > limit) break;
                choose(p, p + 1);
            }
        }
    }

    void check(Integer core, Integer sigma_core, Integer radical, Integer h,
               const Cofactor& extra) {
        if (!extra.sigma || std::gcd(radical, h) != 1) return;
        ++members;
        const Integer n = core * h, sigma = sigma_core * extra.sigma;
        const Integer g = std::gcd(n, sigma), den = n / g, rad_n = radical * h;
        const Integer additional = rad_n / std::gcd(rad_n, g);
        if (den > height / additional) return;
        ++retained;
        Integer p = 0;
        for (auto q : core_primes) if (den % q == 0) p = q;
        for (auto q : extra.primes) if (den % q == 0) p = q;
        inverse(n, 1, sigma / g, den, 3, p);
    }

    void visit(Integer core, Integer sigma, Integer radical, std::size_t start) {
        const Integer limit = height / core;
        if (core > cutoff) {
            ++kernels;
            for (Integer h = 1; h <= limit; h += 2) {
                if (h < small.size()) check(core, sigma, radical, h, small[h]);
                else check(core, sigma, radical, h, squarefree_data(h));
            }
        }
        for (std::size_t j = start; j < primes.size(); ++j) {
            const Integer p = primes[j];
            if (p > limit / p) break;
            Integer power = p * p, sum = power + p + 1;
            core_primes.push_back(p);
            for (;;) {
                visit(core * power, sigma * sum, radical * p, j + 1);
                if (power > limit / p) break;
                power *= p;
                sum = sum * p + 1;
            }
            core_primes.pop_back();
        }
    }

public:
    HeightSearch(Integer x, Integer y)
        : height(x), cutoff(y), primes(odd_primes(std::max(Integer(47), integer_sqrt(x)))),
          small(1 + std::min(x / y, integer_sqrt(x))) {
        for (Integer h = 1; h < small.size(); h += 2) small[h] = squarefree_data(h);
    }
    void run() {
        visit(1, 1, 1, 0);
        std::cerr << "Large cores " << kernels << ", odd members " << members
                  << ", retained " << retained << '\n';
    }
};

Integer positive_integer(std::string_view arg) {
    Integer n = 0;
    auto [end, error] = std::from_chars(arg.data(), arg.data() + arg.size(), n);
    if (error != std::errc{} || end != arg.data() + arg.size() || !n)
        throw std::invalid_argument("expected a positive integer");
    return n;
}

int main(int argc, char** argv) {
    try {
        if (argc != 3) throw std::invalid_argument("usage: search_odd_core_height HEIGHT CORE_LIMIT");
        const auto x = positive_integer(argv[1]), y = positive_integer(argv[2]);
        if (x > max_height) throw std::invalid_argument("supported height is at most 10^15");
        HeightSearch(x, y).run();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
