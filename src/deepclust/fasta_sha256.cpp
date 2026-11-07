// Stream FASTA to NR-compatible SHA-256 hex lines for a supplied translation table.
#include <openssl/sha.h>
#include <array>
#include <cctype>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) { try {
    if (argc != 3) throw std::runtime_error("Usage: fasta_sha256 TABLE_HEX COUNTS_JSON");
    std::string table_hex = argv[1];
    if (table_hex.size() != 512) throw std::runtime_error("Expected 256-byte translation table");
    std::array<unsigned char, 256> table{};
    for (size_t i = 0; i < table.size(); ++i)
        table[i] = std::stoul(table_hex.substr(i * 2, 2), nullptr, 16);
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    std::string line, sequence;
    bool header = false;
    uint64_t records = 0;
    auto emit = [&] {
        if (!sequence.empty() && sequence.back() == '*') sequence.pop_back();
        if (sequence.empty()) throw std::runtime_error("Empty normalized FASTA sequence");
        for (char& c : sequence) c = table[static_cast<unsigned char>(c)];
        unsigned char digest[SHA256_DIGEST_LENGTH];
        SHA256(reinterpret_cast<const unsigned char*>(sequence.data()), sequence.size(), digest);
        static const char* hex = "0123456789abcdef";
        char output[65];
        for (size_t i = 0; i < sizeof(digest); ++i) {
            output[2*i] = hex[digest[i] >> 4]; output[2*i+1] = hex[digest[i] & 15];
        }
        output[64] = '\n'; std::cout.write(output, sizeof(output));
        if (!std::cout) throw std::runtime_error("Hash output failed");
        sequence.clear(); ++records;
        if (records % 10000000 == 0) std::cerr << "Hashed " << records << " proteins\n";
    };
    while (std::getline(std::cin, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (header) emit();
            header = true;
        } else {
            if (!header) throw std::runtime_error("Sequence before first FASTA header");
            for (unsigned char c : line) {
                if (c > 127 || std::isspace(c)) throw std::runtime_error("Non-ASCII or whitespace in sequence");
                sequence += static_cast<char>(std::toupper(c));
            }
        }
    }
    if (std::cin.bad()) throw std::runtime_error("FASTA input read failed");
    if (header) emit();
    if (!records) throw std::runtime_error("No FASTA records");
    std::cout.flush();
    if (!std::cout) throw std::runtime_error("Hash output flush failed");
    std::ofstream receipt(argv[2]); receipt << "{\"sequences\":" << records << "}\n";
    receipt.close();
    if (!receipt) throw std::runtime_error("Cannot save sequence count");
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; } }
