#include <cstdint>
#include <exception>
#include <iostream>
#include <limits>
#include <numeric>
#include <pthread.h>
#include <set>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

namespace {

using i64 = std::int64_t;
constexpr i64 NO_PRIME_LIMIT = std::numeric_limits<i64>::max();

bool is_prime(i64 n) {
    if (n < 2 || n % 2 == 0) return n == 2;
    if (n % 3 == 0) return n == 3;
    for (i64 d = 5; d <= n / d; d += 6) {
        if (n % d == 0 || n % (d + 2) == 0) return false;
    }
    return true;
}

i64 sum_from(i64 value, i64 last_prime, i64 prime_limit) {
    // The largest prime where two choices differ has different valuations in their products.
    // No prime beyond the limit is admitted, so there the value is already the whole sum.
    if (prime_limit <= last_prime) return value;
    i64 sum = value;
    const auto add_single_power = [&](i64 divisor) {
        const i64 p = divisor + 2;
        if (p > last_prime && p <= prime_limit && is_prime(p)) {
            sum += sum_from(value / divisor * p, p, prime_limit);
        }
    };

    // The next local denominator must divide value, since later numerator primes are larger.
    i64 odd_part = value;
    while (odd_part % 2 == 0) odd_part /= 2;
    for (i64 d = 1; d <= odd_part / d && odd_part / d + 2 > last_prime; d += 2) {
        if (odd_part % d != 0) continue;
        add_single_power(d);
        if (d != odd_part / d) add_single_power(odd_part / d);
    }

    for (i64 d = last_prime + last_prime % 2; d < prime_limit && d <= value / d; d += 2) {
        const i64 p = d + 1;
        if (value % (d * d) == 0 && is_prime(p)) {
            sum += sum_from(value / (d * d) * p * p, p, prime_limit);
        }
    }
    return sum;
}

struct Branch {
    i64 value, prime_limit;
    i64 sum = 0;
    pthread_t thread{};
    bool started = false;
};

// pthread_create takes a pointer to a function with C language linkage. The braced form keeps the
// definition static, so the anonymous namespace still hides it; extern "C" static is ill-formed.
extern "C" {
static void* evaluate_branch(void* argument) {
    auto& branch = *static_cast<Branch*>(argument);
    branch.sum = sum_from(branch.value, 3, branch.prime_limit);
    return nullptr;
}
}

i64 distinct_sum(i64 numerator, i64 denominator = 1, i64 prime_limit = NO_PRIME_LIMIT) {
    if (numerator <= 0 || denominator <= 0 || 4 % denominator != 0) {
        throw std::invalid_argument("Expected a positive multiple of one quarter");
    }
    std::vector<Branch> branches;
    const auto split_at_three = [&](i64 value) {
        branches.push_back({value, prime_limit});
        if (prime_limit >= 3) {
            branches.push_back({3 * value, prime_limit});
            if (value % 4 == 0) branches.push_back({value / 4 * 9, prime_limit});
        }
    };
    // At 2 the only defined local factors are 1 and 4. Odd primes cannot clear a factor of 2.
    // The denominator divides 4, so dividing it into the 4 first is exact and cannot overflow early.
    if (prime_limit >= 2) split_at_three(numerator * (4 / denominator));
    if (numerator % denominator == 0) split_at_three(numerator / denominator);

    for (auto& branch : branches) {
        if (&branch != &branches.back() && pthread_create(&branch.thread, nullptr, evaluate_branch, &branch) == 0) {
            branch.started = true;
        } else {
            evaluate_branch(&branch);
        }
    }
    i64 sum = 0;
    for (const auto& branch : branches) {
        if (branch.started && pthread_join(branch.thread, nullptr) != 0) std::terminate();
        sum += branch.sum;
    }
    return sum;
}

std::vector<std::pair<int, int>> small_convolution_values() {
    constexpr int RADICAL = 2 * 3 * 5 * 7;
    constexpr int LIMIT = RADICAL * RADICAL;
    std::vector<std::pair<int, int>> entries;
    for (int n = 1; n <= LIMIT; ++n) {
        if (LIMIT % n != 0) continue;
        int f = 0;
        for (int k = 1; k <= n; ++k) {
            if (std::gcd(k, n) == 1) ++f;
        }
        // Inverting phi(n) = sum_{d|n} f(d) gives the original Mobius convolution.
        for (const auto& [d, fd] : entries) {
            if (n % d == 0) f -= fd;
        }
        entries.emplace_back(n, f);
    }
    return entries;
}

void self_test() {
    if (distinct_sum(1, 4) != 16 || distinct_sum(1) != 208) {
        throw std::runtime_error("Published example failed");
    }
    const auto entries = small_convolution_values();
    for (const int denominator : {1, 2, 4}) {
        for (const int numerator : {1, 2, 3, 4, 5, 7, 12, 40'320}) {
            std::set<i64> values;
            for (const auto& [n, f] : entries) {
                const i64 top = static_cast<i64>(numerator) * n;
                const i64 bottom = static_cast<i64>(denominator) * f;
                if (bottom != 0 && top % bottom == 0) values.insert(top / bottom);
            }
            if (distinct_sum(numerator, denominator, 7) != std::accumulate(values.begin(), values.end(), i64{0})) {
                throw std::runtime_error("Direct convolution check failed");
            }
        }
    }
    constexpr i64 r = 40'320;
    if (distinct_sum(r) != sum_from(r, 2, NO_PRIME_LIMIT) + sum_from(4 * r, 2, NO_PRIME_LIMIT)) {
        throw std::runtime_error("Serial and parallel totals differ");
    }
    std::cout << "All checks passed.\n";
}

}

int main(int argc, char* argv[]) {
    if (argc == 2 && std::string_view(argv[1]) == "--self-test") {
        self_test();
    } else if (argc == 1) {
        std::cout << distinct_sum(40'320) << '\n';
    } else {
        std::cerr << "Usage: Euler1021 [--self-test]\n";
        return 1;
    }
    return 0;
}
