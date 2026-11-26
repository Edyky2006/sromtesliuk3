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
        array<uint64_t, 9> prod{};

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

    // **********************reduce*******************************
    static GF2m reduce(array<uint64_t, 9>& prod) {
        for (int i = 2 * M - 2; i >= static_cast<int>(M); --i) {
            if ((prod[i / 64] >> (i % 64)) & 1ULL) {
                int shift = i - M;

                prod[i / 64] ^= (1ULL << (i % 64));
                prod[(shift + 26) / 64] ^= (1ULL << ((shift + 26) % 64));
                prod[(shift + 9) / 64]  ^= (1ULL << ((shift + 9) % 64));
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
