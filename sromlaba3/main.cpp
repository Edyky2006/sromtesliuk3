#include <iostream>
#include <array>
#include <cstdint>
#include <string>
#include <stdexcept>
#include <chrono>
#include <random>
#include <iomanip>
#include <vector>
#include <x86intrin.h>

using namespace std;

class GF2m {
public:
    static constexpr size_t M = 293;
    static constexpr size_t WORDS = 5;

    GF2m() {
        blocks.fill(0);
    }

    explicit GF2m(uint64_t val) {
        blocks.fill(0);
        blocks[0] = val;
    }

    static GF2m zero() {
        return GF2m(0);
    }

    static GF2m one() {
        return GF2m(1);
    }

    bool operator==(const GF2m& other) const {
        return blocks == other.blocks;
    }

    bool operator!=(const GF2m& other) const {
        return blocks != other.blocks;
    }

    GF2m operator+(const GF2m& other) const {
        GF2m res;
        for (size_t i = 0; i < WORDS; ++i) {
            res.blocks[i] = blocks[i] ^ other.blocks[i];
        }
        return res;
    }

    GF2m& operator+=(const GF2m& other) {
        for (size_t i = 0; i < WORDS; ++i) {
            blocks[i] ^= other.blocks[i];
        }
        return *this;
    }

    static GF2m fromString(const string& binStr) {
        if (binStr.size() > M) {
            throw invalid_argument("string more than 293!");
        }

        GF2m res;
        size_t len = binStr.size();

        for (size_t i = 0; i < len; ++i) {
            char c = binStr[len - 1 - i];
            if (c == '1') {
                res.blocks[i / 64] |= (1ULL << (i % 64));
            } else if (c != '0') {
                throw invalid_argument("Only '0' and '1'!");
            }
        }
        return res;
    }

    string toString() const {
        string res;

        for (int i = M - 1; i >= 0; --i) {
            uint64_t bit = (blocks[i / 64] >> (i % 64)) & 1ULL;
            res.push_back(bit ? '1' : '0');
        }
        return res;
    }

    // **********************mul**********************************
    GF2m operator*(const GF2m& other) const {
        GF2m res;
        GF2m temp = *this;

        for (size_t i = 0; i < M; ++i) {
            if ((other.blocks[i / 64] >> (i % 64)) & 1ULL) {
                res += temp;
            }
            temp.mulByX();
        }
        return res;
    }

    // **********************square*******************************
    GF2m square() const {
        array<uint64_t, 10> prod{};

        for (size_t i = 0; i < M; ++i) {
            if ((blocks[i / 64] >> (i % 64)) & 1ULL) {
                size_t pos = 2 * i;
                prod[pos / 64] |= (1ULL << (pos % 64));
            }
        }

        return reduce(prod);
    }

    // **********************trace********************************
    int trace() const {
        GF2m res = *this;
        GF2m temp = *this;

        for (size_t i = 1; i < M; ++i) {
            temp = temp.square();
            res += temp;
        }

        return static_cast<int>(res.blocks[0] & 1ULL);
    }

    // **********************exp**********************************
    GF2m pow(const GF2m& exp) const {
        GF2m res = one();

        for (int i = M - 1; i >= 0; --i) {
            res = res.square();
            if ((exp.blocks[i / 64] >> (i % 64)) & 1ULL) {
                res = res * (*this);
            }
        }
        return res;
    }

    GF2m pow(uint64_t exp) const {
        return pow(GF2m(exp));
    }

    GF2m inverse() const {
        if (*this == zero()) {
            throw invalid_argument("Inverse of zero does not exist!");
        }
        static const GF2m invExp = fromString(string(M - 1, '1') + "0");
        return pow(invExp);
    }

    static GF2m fromHex(const string& hexStr) {
        size_t start = 0;
        if (hexStr.size() >= 2 && hexStr[0] == '0' && (hexStr[1] == 'x' || hexStr[1] == 'X')) {
            start = 2;
        }

        GF2m res;
        size_t len = hexStr.size() - start;

        for (size_t i = 0; i < len; ++i) {
            char c = hexStr[hexStr.size() - 1 - i];
            uint64_t val = 0;

            if (c >= '0' && c <= '9')      val = c - '0';
            else if (c >= 'a' && c <= 'f') val = c - 'a' + 10;
            else if (c >= 'A' && c <= 'F') val = c - 'A' + 10;
            else throw invalid_argument("Invalid hex character!");

            for (size_t b = 0; b < 4; ++b) {
                if ((val >> b) & 1ULL) {
                    size_t bitPos = i * 4 + b;
                    if (bitPos >= M) {
                        throw invalid_argument("Hex value more than M!");
                    }
                    res.blocks[bitPos / 64] |= (1ULL << (bitPos % 64));
                }
            }
        }
        return res;
    }

    string toHex() const {
        static const char* digits = "0123456789ABCDEF";
        size_t hexLen = (M + 3) / 4;
        string res;
        res.reserve(hexLen);

        for (int i = static_cast<int>(hexLen) - 1; i >= 0; --i) {
            uint64_t nibble = 0;
            for (int b = 0; b < 4; ++b) {
                size_t bitPos = static_cast<size_t>(i) * 4 + b;
                if (bitPos < M && ((blocks[bitPos / 64] >> (bitPos % 64)) & 1ULL)) {
                    nibble |= (1ULL << b);
                }
            }
            res.push_back(digits[nibble]);
        }
        return res;
    }


private:
    array<uint64_t, WORDS> blocks;

    // **********************mul**********************************

    static constexpr uint64_t REDUCE_MASK = (1ULL << 11) | (1ULL << 6) | (1ULL << 1) | 1ULL;

    void mulByX() {
        bool hasTopBit = (blocks[4] >> 36) & 1ULL;

        for (size_t i = WORDS - 1; i > 0; --i) {
            blocks[i] = (blocks[i] << 1) | (blocks[i - 1] >> 63);
        }
        blocks[0] <<= 1;

        if (hasTopBit) {
            blocks[4] &= ~(1ULL << 37);
            blocks[0] ^= REDUCE_MASK;
        }
    }

    // **********************reduce*******************************
    static GF2m reduce(array<uint64_t, 10>& prod) {
        for (int i = 2 * M - 2; i >= static_cast<int>(M); --i) {
            if ((prod[i / 64] >> (i % 64)) & 1ULL) {
                int shift = i - M;

                prod[i / 64] ^= (1ULL << (i % 64));
                prod[(shift + 11) / 64] ^= (1ULL << ((shift + 11) % 64));
                prod[(shift + 6) / 64]  ^= (1ULL << ((shift + 6) % 64));
                prod[(shift + 1) / 64]  ^= (1ULL << ((shift + 1) % 64));
                prod[shift / 64]        ^= (1ULL << (shift % 64));
            }
        }

        GF2m res;
        for (size_t i = 0; i < WORDS; ++i) {
            res.blocks[i] = prod[i];
        }
        return res;
    }
};


void check(const string& name, bool condition) {
    cout << name << "? " << (condition ? "Yes" : "No") << "\n";
}

void testAddition() {
    cout << "=== 1. Addition ===\n";
    GF2m a = GF2m::fromString("1101");
    GF2m b = GF2m::fromString("1011");
    GF2m c = a + b;

    cout << "toString() size: " << c.toString().size() << " bit\n";
    cout << "a     = ..." << a.toString().substr(285) << "\n";
    cout << "b     = ..." << b.toString().substr(285) << "\n";
    cout << "a + b = ..." << c.toString().substr(285) << "\n";

    check("a + a == 0", (a + a) == GF2m::zero());
    check("a + b == b + a", (a + b) == (b + a));
    cout << "\n";
}

void testMultiplicationAndReduction() {
    cout << "=== 2. Multiplication & Reduction ===\n";
    GF2m a = GF2m::fromString("101");
    GF2m b = GF2m::fromString("11");
    GF2m c = GF2m::fromString("1101" + string(100, '0') + "101");
    GF2m prod1 = a * b;

    cout << "a     = ..." << a.toString().substr(275) << "\n";
    cout << "b     = ..." << b.toString().substr(275) << "\n";
    cout << "a * b = ..." << prod1.toString().substr(275) << "\n";

    GF2m x292 = GF2m::fromString("1" + string(292, '0'));
    GF2m x    = GF2m::fromString("10");
    GF2m prod2 = x292 * x;
    GF2m expected = GF2m::fromString("100001000011");

    check("x^292 * x reduction OK", prod2 == expected);
    check("a * b == b * a", (a * b) == (b * a));
    check("x^292 * 1 == x^292", (x292 * GF2m::one()) == x292);

    check("B)) (a + b) * c == b * c + c * a", ((a + b) * c) == ((b * c) + (c * a)));
    cout << "\n";
}

void testSquaring() {
    cout << "=== 3. Square ===\n";
    GF2m s1 = GF2m::fromString("1" + string(200, '0') + "101101");
    GF2m s2 = GF2m::fromString("11001" + string(150, '0') + "11");

    check("s1.square() == s1 * s1", s1.square() == (s1 * s1));
    check("(s1 + s2)^2 == s1^2 + s2^2", (s1 + s2).square() == (s1.square() + s2.square()));
    cout << "\n";
}

void testTrace() {
    cout << "=== 4. Trace ===\n";
    GF2m s1 = GF2m::fromString("1" + string(200, '0') + "101101");
    GF2m s2 = GF2m::fromString("11001" + string(150, '0') + "11");

    check("Tr(0) == 0", GF2m::zero().trace() == 0);
    check("Tr(1) == 1", GF2m::one().trace() == 1);
    check("Tr(s1 + s2) == Tr(s1) ^ Tr(s2)", (s1 + s2).trace() == (s1.trace() ^ s2.trace()));
    check("Tr(s1^2) == Tr(s1)", s1.square().trace() == s1.trace());
    cout << "Tr(s1) = " << s1.trace() << "\n";
    cout << "\n";
}

void testPow() {
    cout << "=== 5. exp ===\n";
    GF2m d = GF2m::fromString("1" + string(200, '0') + "101101");
    GF2m maxExp = GF2m::fromString(string(GF2m::M, '1'));

    check("d^0 == 1", d.pow(0) == GF2m::one());
    check("d^1 == d", d.pow(1) == d);
    check("d^2 == d.square()", d.pow(2) == d.square());
    check("d^3 == d * d * d", d.pow(3) == (d * d * d));

    check("d^(2^293 - 1) == 1", d.pow(maxExp) == GF2m::one());
    cout << "\n";
}

void testInverse() {
    cout << "=== 6. Inverse ===\n";
    GF2m d = GF2m::fromString("1" + string(200, '0') + "101101");
    GF2m d_inv = d.inverse();

    check("d * d^(-1) == 1", (d * d_inv) == GF2m::one());
    check("(d^(-1))^(-1) == d", d_inv.inverse() == d);
    check("1^(-1) == 1", GF2m::one().inverse() == GF2m::one());
    cout << "\n";
}

GF2m randomGF2m(mt19937_64& rng) {
    string s;
    s.reserve(GF2m::M);
    for (size_t i = 0; i < GF2m::M; ++i) {
        s.push_back((rng() & 1ULL) ? '1' : '0');
    }
    GF2m res = GF2m::fromString(s);
    return (res == GF2m::zero()) ? GF2m::one() : res;
}

template <typename Func>
void benchmarkOp(const string& name, size_t iterations, Func func) {

    auto tStart = chrono::high_resolution_clock::now();
    uint64_t cStart = __rdtsc();

    for (size_t i = 0; i < iterations; ++i) {
        func(i);
    }

    uint64_t cEnd = __rdtsc();
    auto tEnd = chrono::high_resolution_clock::now();

    double avgNs = chrono::duration<double, nano>(tEnd - tStart).count() / iterations;
    double avgCycles = static_cast<double>(cEnd - cStart) / iterations;

    cout << left << setw(22) << name
         << right << setw(12) << iterations
         << setw(16) << fixed << setprecision(1) << avgNs
         << setw(16) << fixed << setprecision(1) << avgCycles << "\n";
}

void runBenchmarks() {
    cout << "=== Benchmarks ===\n";

    mt19937_64 rng(42);
    constexpr size_t POOL = 256;
    vector<GF2m> A(POOL), B(POOL), E(POOL);
    for (size_t i = 0; i < POOL; ++i) {
        A[i] = randomGF2m(rng);
        B[i] = randomGF2m(rng);
        E[i] = randomGF2m(rng);
    }

    GF2m sink;
    int traceSink = 0;

    cout << left << setw(22) << "Operation"
         << right << setw(12) << "Iterations"
         << setw(16) << "Avg Time (ns)"
         << setw(16) << "Avg Cycles" << "\n";
    cout << string(66, '-') << "\n";

    benchmarkOp("Addition (a + b)", 1000000, [&](size_t i) {
        sink += A[i & 255] + B[i & 255];
    });

    benchmarkOp("Squaring (a^2)", 100000, [&](size_t i) {
        sink += A[i & 255].square();
    });

    benchmarkOp("Multiplication (a*b)", 50000, [&](size_t i) {
        sink += A[i & 255] * B[i & 255];
    });

    benchmarkOp("Trace Tr(a)", 1000, [&](size_t i) {
        traceSink ^= A[i & 255].trace();
    });

    benchmarkOp("Pow (a^e)", 200, [&](size_t i) {
        sink += A[i & 255].pow(E[i & 255]);
    });

    benchmarkOp("Inverse (a^-1)", 200, [&](size_t i) {
        sink += A[i & 255].inverse();
    });

    volatile int keepTrace = traceSink;
    volatile bool keepSink = (sink == GF2m::zero());

}

void testForTestL2() {
    GF2m a = GF2m::fromHex("1FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"); // A
    GF2m b = GF2m::fromHex("10000000000000000000000000000000000000000000000000000000000000000000000000"); // B
    GF2m n = GF2m::fromHex("1FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"); // N

    cout << "A      = " << a.toHex() << "\n";
    cout << "B      = " << b.toHex() << "\n";
    cout << "N      = " << n.toHex() << "\n\n";

    cout << "A + B  = " << (a + b).toHex() << "\n";
    cout << "A * B  = " << (a * b).toHex() << "\n";
    cout << "A^2    = " << a.square().toHex() << "\n";
    cout << "A^(-1) = " << a.inverse().toHex() << "\n";
    cout << "A^N    = " << a.pow(n).toHex() << "\n\n";
    cout << "Tr(A) = " << a.trace() << "\n";

}

int main() {
    testAddition();
    testMultiplicationAndReduction();
    testSquaring();
    testTrace();
    testPow();
    testInverse();

    runBenchmarks();

    testForTestL2();

     return 0;

}
