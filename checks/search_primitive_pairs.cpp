// Enumerate candidate primitive friendly pairs for the height search in Section 4.
// Each output row contains two integers and their common index in lowest terms.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string_view>
#include <tuple>
#include <vector>

using Integer = std::uint64_t;
constexpr Integer max_limit = 1000000000000ULL;

struct Pattern {
    Integer p, q, base, sigma, max_cofactor;
};
struct Record {
    Integer denominator, numerator, n;
    auto fields() const { return std::tie(denominator, numerator, n); }
    bool operator<(const Record& other) const { return fields() < other.fields(); }
    bool operator==(const Record& other) const { return fields() == other.fields(); }
};

unsigned threshold(unsigned p) {
    // These are the exponent bounds used by search_abundancy_by_factors.py.
    switch (p) {
    case 2: return 18;
    case 3: return 12;
    case 5: return 9;
    case 7: return 6;
    case 11: return 4;
    case 13: return 3;
    default: return 1;
    }
}

unsigned integer_sqrt(Integer n) {
    Integer low = 0, high = n;
    while (low < high) {
        const Integer mid = low + (high - low + 1) / 2;
        if (mid <= n / mid) low = mid;
        else high = mid - 1;
    }
    return static_cast<unsigned>(low);
}

std::vector<Pattern> patterns(Integer limit, const std::vector<unsigned>& primes,
                              const std::vector<bool>& is_prime) {
    std::vector<Pattern> result;
    for (Integer p : primes) {
        if (p * p > limit) break;
        Integer pe = 1, sigma_p = 1;
        for (unsigned i = 0; i <= threshold(p); ++i) {
            pe *= p;
            sigma_p = p * sigma_p + 1;
        }
        while (pe <= limit) {
            const Integer bound = limit / pe;
            const auto append = [&](Integer q, Integer power, Integer sum) {
                result.push_back({p, q, pe * power, sigma_p * sum, bound / power});
            };
            // A first power contributes q+1. For higher powers test the full sum.
            const Integer last = std::min(bound, Integer(is_prime.size() - 1));
            for (Integer q = p - 1; q <= last; q += p) {
                if (is_prime[q]) append(q, q, q + 1);
            }
            for (Integer q : primes) {
                if (q * q > bound) break;
                if (q == p) continue;
                Integer power = q * q, sum = power + q + 1;
                while (true) {
                    if (sum % p == 0) append(q, power, sum);
                    if (power > bound / q) break;
                    power *= q;
                    sum = sum * q + 1;
                }
            }
            if (pe > limit / p) break;
            pe *= p;
            sigma_p = p * sigma_p + 1;
        }
    }
    // Every cofactor block then visits just the patterns that can reach it.
    std::sort(result.begin(), result.end(), [](const Pattern& a, const Pattern& b) {
        return a.max_cofactor > b.max_cofactor;
    });
    return result;
}

struct Block {
    std::vector<unsigned> remainder, radical;
    std::vector<Integer> sigma;
    Block(Integer low, Integer high, const std::vector<unsigned>& primes)
        : remainder(high - low + 1), radical(remainder.size(), 1), sigma(remainder.size(), 1) {
        std::iota(remainder.begin(), remainder.end(), unsigned(low));
        for (Integer p : primes) {
            if (p * p > high) break;
            for (Integer n = (low + p - 1) / p * p; n <= high; n += p) {
                const auto i = n - low;
                Integer sum = 1;
                do {
                    remainder[i] /= p;
                    sum = sum * p + 1;
                } while (remainder[i] % p == 0);
                radical[i] *= p;
                sigma[i] *= sum;
            }
        }
        for (std::size_t i = 0; i < remainder.size(); ++i) {
            if (remainder[i] > 1) {
                radical[i] *= remainder[i];
                sigma[i] *= Integer(remainder[i]) + 1;
            }
        }
    }
};

bool no_identical_prime_powers(Integer a, Integer b) {
    Integer shared = std::gcd(a, b);
    const Integer u = a / shared, v = b / shared;
    // Every shared prime must occur in the reduced part of one entry.
    while (shared > 1) {
        const Integer before = shared;
        shared /= std::gcd(shared, u);
        shared /= std::gcd(shared, v);
        if (shared == before) return false;
    }
    return true;
}

struct Bucket {
    // Temporary files bound RAM. Equality is tested on both exact integers.
    std::FILE* file = nullptr;
    std::size_t count = 0;
    ~Bucket() { if (file) std::fclose(file); }
    void add(const Record& r) {
        if (!file) file = std::tmpfile();
        if (!file || std::fwrite(&r, sizeof(r), 1, file) != 1)
            throw std::runtime_error("Could not write a temporary search file");
        ++count;
    }
    std::vector<Record> sorted_unique() {
        std::vector<Record> data(count);
        if (!count) return data;
        if (std::fflush(file) != 0 || std::fseek(file, 0, SEEK_SET) != 0 ||
            std::fread(data.data(), sizeof(Record), count, file) != count)
            throw std::runtime_error("Could not read a temporary search file");
        std::sort(data.begin(), data.end());
        data.erase(std::unique(data.begin(), data.end()), data.end());
        return data;
    }
};

void search(Integer limit) {
    const unsigned largest_prime = integer_sqrt(2 * limit);
    std::vector<bool> is_prime(largest_prime + 1, true);
    is_prime[0] = is_prime[1] = false;
    std::vector<unsigned> primes;
    for (Integer p = 2; p <= largest_prime; ++p) {
        if (!is_prime[p]) continue;
        primes.push_back(p);
        for (Integer k = p * p; k <= largest_prime; k += p) is_prime[k] = false;
    }
    const auto choices = patterns(limit, primes, is_prime);
    const Integer max_cofactor = choices.empty() ? 0 : choices.front().max_cofactor;
    constexpr unsigned block_size = 262144;
    std::array<Bucket, 64> buckets;
    Integer generated = 0, kept = 0;
    for (Integer low = 1; low <= max_cofactor; low += block_size) {
        const Integer high = std::min(max_cofactor, low + block_size - 1);
        const Block block(low, high, primes);
        for (const Pattern& entry : choices) {
            if (entry.max_cofactor < low) break;
            const Integer end = std::min(high, entry.max_cofactor);
            for (Integer h = low; h <= end; ++h) {
                if (h % entry.p == 0 || h % entry.q == 0) continue;
                ++generated;
                const Integer n = entry.base * h, sum = entry.sigma * block.sigma[h - low];
                const Integer g = std::gcd(n, sum), d = n / g;
                const Integer radical = entry.p * entry.q * block.radical[h - low];
                // The partner is divisible by d and needs an extra copy of
                // each prime at which d already contains the full power in n.
                const Integer forced = radical / std::gcd(radical, g);
                if (forced > limit / d) continue;
                ++kept;
                const Integer t = sum / g;
                buckets[(d ^ (t >> 2) ^ (d >> 6)) % buckets.size()].add({d, t, n});
            }
        }
    }
    Integer unique = 0, raw_pairs = 0, survivors = 0;
    for (auto& bucket : buckets) {
        const auto data = bucket.sorted_unique();
        unique += data.size();
        for (std::size_t i = 0, j; i < data.size(); i = j) {
            j = i + 1;
            while (j < data.size() && data[j].denominator == data[i].denominator &&
                   data[j].numerator == data[i].numerator) ++j;
            for (std::size_t a = i; a < j; ++a) {
                for (std::size_t b = a + 1; b < j; ++b) {
                    ++raw_pairs;
                    if (!no_identical_prime_powers(data[a].n, data[b].n)) continue;
                    ++survivors;
                    std::cout << data[a].n << ' ' << data[b].n << ' '
                              << data[a].numerator << ' ' << data[a].denominator << '\n';
                }
            }
        }
    }
    std::cerr << "Bound " << limit << ", generated " << generated << ", retained " << kept
              << ", distinct entries " << unique << ", friendly pairs " << raw_pairs
              << ", essential pairs " << survivors << '\n';
}

int main(int argc, char** argv) {
    Integer limit = 0;
    if (argc == 2) {
        const std::string_view arg(argv[1]);
        const auto end = arg.data() + arg.size();
        const auto parsed = std::from_chars(arg.data(), end, limit);
        if (parsed.ec != std::errc{} || parsed.ptr != end) limit = 0;
    }
    if (limit < 2 || limit > max_limit) {
        std::cerr << "Supply a bound between 2 and 1000000000000.\n";
        return 2;
    }
    try { search(limit); }
    catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; }
}
