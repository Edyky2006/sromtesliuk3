#include <iostream>
#include <array>
#include <cstdint>
#include <string>

using namespace std;

class GF2m {
public:
    static constexpr size_t M = 283;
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
            throw invalid_argument("string more than 283!");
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
        r   es.push_back(bit ? '1' : '0');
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



private:
    array<uint64_t, WORDS> blocks;

    // **********************mul**********************************

    static constexpr uint64_t REDUCE_MASK = (1ULL << 26) | (1ULL << 9) | (1ULL << 1) | 1ULL;

    void mulByX() {
        bool hasTopBit = (blocks[4] >> 26) & 1ULL;

        for (size_t i = WORDS - 1; i > 0; --i) {
            blocks[i] = (blocks[i] << 1) | (blocks[i - 1] >> 63);
        }
        blocks[0] <<= 1;

        if (hasTopBit) {
            blocks[4] &= ~(1ULL << 27);
            blocks[0] ^= REDUCE_MASK;
        }
    }



};
