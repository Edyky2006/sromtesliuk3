#include <iostream>
#include <array>
#include <cstdint>
#include <string>

using namespace std;

class GF2m {
private:
    array<uint64_t, WORDS> blocks;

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



};
