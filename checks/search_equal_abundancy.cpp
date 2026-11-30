// Exhaustively test I(a) = I(b) = I(a+b) for a <= b and a+b <= limit.
#include <algorithm>
#include <charconv>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string_view>
#include <vector>

std::vector<unsigned> divisor_sums(unsigned limit) {
    // For the supported limit, sigma(n) <= n(1 + log n) fits in 32 bits.
    std::vector<unsigned> sigma(limit + 1, 1);
    std::vector<unsigned> primes;
    for (unsigned p = 2; p <= limit / p; ++p) {
        if (std::none_of(primes.begin(), primes.end(),
                         [p](unsigned q) { return p % q == 0; })) {
            primes.push_back(p);
        }
    }

    constexpr unsigned block = 32768;
    std::vector<unsigned> remainder(block);
    for (unsigned low = 1; low <= limit; low += block) {
        const unsigned high = std::min(limit, low + block - 1);
        std::iota(remainder.begin(), remainder.begin() + (high - low + 1), low);
        for (unsigned p : primes) {
            if (p * p > high) break;
            const unsigned first = (low + p - 1) / p * p;
            for (unsigned n = first; n <= high; n += p) {
                unsigned& residual = remainder[n - low];
                unsigned power_sum = 1;
                do {
                    residual /= p;
                    power_sum = p * power_sum + 1;
                } while (residual % p == 0);
                sigma[n] *= power_sum;
            }
        }
        for (unsigned n = low; n <= high; ++n) {
            if (remainder[n - low] > 1) sigma[n] *= 1 + remainder[n - low];
        }
    }
    return sigma;
}

int main(int argc, char** argv) {
    unsigned limit = 0;
    if (argc == 2) {
        const std::string_view arg(argv[1]);
        const auto end = arg.data() + arg.size();
        const auto parsed = std::from_chars(arg.data(), end, limit);
        if (parsed.ec != std::errc{} || parsed.ptr != end) limit = 0;
    }
    if (limit == 0 || limit > 100000000) {
        std::cerr << "Supply a maximum sum between 1 and 100000000.\n";
        return 2;
    }

    const auto sigma = divisor_sums(limit);
    std::uint64_t tested = 0;
    std::uint64_t hits = 0;
    for (unsigned c = 2; c <= limit; ++c) {
        const unsigned h = std::gcd(c, sigma[c]);
        const unsigned d = c / h;
        const unsigned t = sigma[c] / h;
        // I(c) = t/d in lowest terms, so d must divide both summands.
        for (unsigned j = 1; j <= h / 2; ++j) {
            ++tested;
            const unsigned a = j * d;
            if (sigma[a] == j * t && sigma[c - a] == (h - j) * t) {
                std::cout << "witness " << a << ' ' << c - a << ' ' << c << '\n';
                ++hits;
            }
        }
    }
    std::cout << "Maximum sum " << limit << ", candidate decompositions " << tested
              << ", equal-abundancy triples " << hits << '\n';
}
