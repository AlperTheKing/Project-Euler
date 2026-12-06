#include <array>
#include <cstddef>
#include <iostream>
#include <numeric>
#include <string_view>

namespace {

constexpr int SCALE = 25;
constexpr int MAX_LENGTH = 25;
using Counts = std::array<int, MAX_LENGTH + 1>;

void count_prefixes(int product, int sum, int size, int minimum, Counts& counts) {
    if (product > SCALE) {
        const int denominator = product - SCALE;
        for (int ones = 0; size + ones + 1 <= MAX_LENGTH; ++ones) {
            // The last entry x satisfies (product - SCALE) * x = SCALE * (sum + ones).
            const int numerator = SCALE * (sum + ones);
            if (numerator >= minimum * denominator && numerator % denominator == 0) {
                ++counts[static_cast<std::size_t>(size + ones + 1)];
            }
        }
    }

    // Dividing the tuple equation by its largest entry bounds the prefix product by SCALE * k.
    for (int factor = minimum; factor <= SCALE * MAX_LENGTH / product; ++factor) {
        count_prefixes(product * factor, sum + factor, size + 1, factor, counts);
    }
}

void count_factorizations(int remaining, int minimum, int sum_left, int size, Counts& counts) {
    const int ones = sum_left - remaining;
    const int length = size + 1 + ones;
    if (ones >= 0 && length >= 2 && length <= MAX_LENGTH) {
        ++counts[static_cast<std::size_t>(length)];
    }
    for (int factor = minimum; factor * factor <= remaining; ++factor) {
        if (remaining % factor == 0) {
            count_factorizations(remaining / factor, factor, sum_left - factor, size + 1, counts);
        }
    }
}

bool self_test(const Counts& counts) {
    // For the first k-1 entries, T <= P + k - 2 since a + b <= ab + 1.
    // Thus x = SCALE * T / (P - SCALE) <= SCALE * (SCALE + k - 1), as P >= SCALE + 1.
    constexpr int max_prefix_sum = SCALE * MAX_LENGTH + MAX_LENGTH - 2;
    constexpr int max_last = SCALE * (SCALE + MAX_LENGTH - 1);
    Counts expected{};
    for (int sum = 2; sum <= max_prefix_sum + max_last; ++sum) {
        count_factorizations(SCALE * sum, 2, sum, 0, expected);
    }
    return counts[2] == 3 && counts == expected;
}

}

int main(int argc, char* argv[]) {
    const bool check = argc == 2 && std::string_view(argv[1]) == "--self-test";
    if (argc != 1 && !check) {
        std::cerr << "Usage: Euler1022 [--self-test]\n";
        return 1;
    }
    Counts counts{};
    count_prefixes(1, 0, 0, 2, counts);
    if (check) {
        if (!self_test(counts)) {
            std::cerr << "Silver tuple count mismatch.\n";
            return 1;
        }
        std::cout << "All checks passed.\n";
    } else {
        std::cout << std::accumulate(counts.begin(), counts.end(), 0) << '\n';
    }
    return 0;
}
