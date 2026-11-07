// Hash Arrow UTF-8 buffers without materializing billions of Python strings.
#include <openssl/sha.h>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

static thread_local std::string error;
extern "C" const char* hash_error() { return error.c_str(); }
extern "C" int hash_batch(const void* offsets, int wide, uint64_t first,
                         const unsigned char* data, uint64_t data_size,
                         uint64_t count, const unsigned char* table,
                         unsigned char* a20, unsigned char* a10) {
    try {
        std::string native, reduced;
        auto offset = [&](uint64_t i) -> int64_t {
            return wide ? static_cast<const int64_t*>(offsets)[i]
                        : static_cast<const int32_t*>(offsets)[i];
        };
        for (uint64_t i = 0; i < count; ++i) {
            int64_t start = offset(first+i), end = offset(first+i+1);
            if (start < 0 || end < start || uint64_t(end) > data_size)
                throw std::runtime_error("Invalid Arrow string offsets");
            native.assign(reinterpret_cast<const char*>(data+start), end-start);
            for (char& c : native) {
                auto b = static_cast<unsigned char>(c);
                if (b > 127 || b == ' ' || (b >= 9 && b <= 13))
                    throw std::runtime_error("Whitespace or non-ASCII protein sequence");
                if (c >= 'a' && c <= 'z') c -= 'a'-'A';
            }
            if (!native.empty() && native.back() == '*') native.pop_back();
            if (native.empty()) throw std::runtime_error("Empty normalized protein sequence");
            SHA256(reinterpret_cast<const unsigned char*>(native.data()), native.size(), a20+32*i);
            reduced.resize(native.size());
            for (size_t j = 0; j < native.size(); ++j)
                reduced[j] = table[static_cast<unsigned char>(native[j])];
            SHA256(reinterpret_cast<const unsigned char*>(reduced.data()), reduced.size(), a10+32*i);
        }
        return 0;
    } catch (const std::exception& e) { error=e.what(); return -1; }
}

#ifdef BINARY_TO_HEX
// Binary digest shards become lowercase hex for LC_ALL=C GNU sort.
int main() {
    std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
    constexpr size_t N=32768;
    std::vector<unsigned char> input(32*N);
    std::vector<char> output(65*N);
    const char* digits="0123456789abcdef";
    while (std::cin.read(reinterpret_cast<char*>(input.data()), input.size()) || std::cin.gcount()) {
        size_t bytes=std::cin.gcount();
        if (bytes%32) { std::cerr << "Truncated binary SHA-256 input\n"; return 1; }
        for (size_t i=0; i<bytes/32; ++i) {
            for (size_t j=0; j<32; ++j) {
                output[65*i+2*j]=digits[input[32*i+j]>>4];
                output[65*i+2*j+1]=digits[input[32*i+j]&15];
            }
            output[65*i+64]='\n';
        }
        std::cout.write(output.data(),65*(bytes/32));
        if (!std::cout) return 1;
    }
    return std::cin.bad() ? 1 : 0;
}
#endif
