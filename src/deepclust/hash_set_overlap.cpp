// Merge a sorted gzip SHA-256 hex list with a sorted 32-byte binary reference.
#include <openssl/evp.h>
#include <zlib.h>
#include <array>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

using Hash = std::array<unsigned char, 32>;
int main(int argc, char** argv) { try {
    if (argc != 5 && argc != 6) throw std::runtime_error("Usage: hash_set_overlap LIST.gz|- REFERENCE.bin RESULT.json PROGRESS.json [REFERENCE_ONLY.txt|-]");
    bool plain_stdin=std::string(argv[1])=="-";
    gzFile input = plain_stdin ? nullptr : gzopen(argv[1], "rb");
    if (!plain_stdin && !input) throw std::runtime_error("Cannot open gzip list");
    if (input) gzbuffer(input, 8 << 20);
    FILE* missing=argc==6 ? (std::string(argv[5])=="-" ? stdout : fopen(argv[5],"wb")) : nullptr;
    if (argc==6 && !missing) throw std::runtime_error("Cannot open reference-only output");
    if (missing) setvbuf(missing,nullptr,_IOFBF,1<<20);
    FILE* reference = fopen(argv[2], "rb");
    if (!reference) throw std::runtime_error("Cannot open binary reference");
    std::vector<char> ref_buffer(16 << 20);
    setvbuf(reference, ref_buffer.data(), _IOFBF, ref_buffer.size());
    uint64_t queries = 0, refs = 0, common = 0, written = 0;
    Hash ref{}, previous_ref{}, previous_query{};
    auto emit_missing = [&]() {
        if (!missing) return;
        const char* hex="0123456789abcdef"; char line[65];
        for (size_t i=0;i<32;++i) {line[2*i]=hex[ref[i]>>4];line[2*i+1]=hex[ref[i]&15];}
        line[64]='\n';
        if (fwrite(line,1,sizeof(line),missing)!=sizeof(line)) throw std::runtime_error("Reference-only output write failed");
        ++written;
    };
    auto next_ref = [&]() {
        size_t n = fread(ref.data(), 1, ref.size(), reference);
        if (!n) {
            if (ferror(reference)) throw std::runtime_error("Reference read failed");
            return false;
        }
        if (n != ref.size()) throw std::runtime_error("Truncated reference hash");
        if (refs && !(previous_ref < ref)) throw std::runtime_error("Reference is not sorted unique");
        previous_ref = ref; ++refs; return true;
    };
    bool have_ref = next_ref();
    EVP_MD_CTX* sha = EVP_MD_CTX_new();
    if (!sha || EVP_DigestInit_ex(sha, EVP_sha256(), nullptr) != 1)
        throw std::runtime_error("Cannot initialize text checksum");
    std::vector<unsigned char> buffer(65 * 65536);
    std::array<unsigned char,256> hex;hex.fill(255);
    for (int i=0;i<10;++i)hex['0'+i]=i;
    for (int i=0;i<6;++i)hex['a'+i]=10+i;
    auto progress = [&]() {
        std::string temporary = std::string(argv[4]) + ".tmp";
        std::ofstream out(temporary);
        out << "{\"query_hashes_processed\":" << queries << ",\"reference_hashes_read\":" << refs
            << ",\"common_so_far\":" << common << "}\n";
        out.close();
        if (!out || std::rename(temporary.c_str(), argv[4])) throw std::runtime_error("Cannot save progress");
    };
    uint64_t next_progress = 10000000;
    while (true) {
        int n = plain_stdin ? int(fread(buffer.data(),1,buffer.size(),stdin)) : gzread(input, buffer.data(), buffer.size());
        if (n < 0) throw std::runtime_error("Gzip decoding/CRC failed");
        if (plain_stdin && ferror(stdin)) throw std::runtime_error("Query input read failed");
        if (!n) break;
        if (n % 65) throw std::runtime_error("Hash list contains truncated or non-65-byte rows");
        if (EVP_DigestUpdate(sha, buffer.data(), n) != 1) throw std::runtime_error("Checksum update failed");
        for (int offset = 0; offset < n; offset += 65) {
            auto p = buffer.data() + offset;
            if (p[64] != '\n') throw std::runtime_error("Missing hash newline");
            Hash query;
            unsigned char invalid=0;
            for (size_t i = 0; i < query.size(); ++i) {
                unsigned char high=hex[p[2*i]],low=hex[p[2*i+1]];
                invalid|=high|low;query[i]=(high<<4)|low;
            }
            if (invalid&0xf0) throw std::runtime_error("Non-lowercase SHA-256 hex");
            if (queries && !(previous_query < query)) throw std::runtime_error("Query list is not sorted unique");
            previous_query = query; ++queries;
            while (have_ref && ref < query) {emit_missing();have_ref = next_ref();}
            if (have_ref && ref == query) { ++common; have_ref = next_ref(); }
        }
        if (queries >= next_progress) { progress(); next_progress += 10000000; }
    }
    if (input && gzclose(input) != Z_OK) throw std::runtime_error("Gzip close failed");
    while (have_ref) {emit_missing();have_ref = next_ref();}
    if (missing) {
        if (written!=refs-common) throw std::runtime_error("Reference-only output count mismatch");
        if (fflush(missing)) throw std::runtime_error("Reference-only output flush failed");
        if (missing!=stdout && fclose(missing)) throw std::runtime_error("Reference-only output close failed");
    }
    fclose(reference);
    unsigned char digest[EVP_MAX_MD_SIZE]; unsigned int digest_size;
    if (EVP_DigestFinal_ex(sha, digest, &digest_size) != 1) throw std::runtime_error("Checksum finalization failed");
    EVP_MD_CTX_free(sha);
    std::string checksum; const char* digits = "0123456789abcdef";
    for (unsigned int i = 0; i < digest_size; ++i) { checksum += digits[digest[i] >> 4]; checksum += digits[digest[i] & 15]; }
    progress();
    std::ofstream out(argv[3]);
    out << "{\"query_unique_hashes\":" << queries << ",\"reference_unique_hashes\":" << refs
        << ",\"common\":" << common << ",\"query_only\":" << queries-common
        << ",\"reference_only\":" << refs-common << ",\"union\":" << queries+refs-common
        << ",\"query_text_sha256\":\"" << checksum << "\"}\n";
    out.close(); if (!out) throw std::runtime_error("Cannot write result");
    return 0;
} catch (const std::exception& e) { std::cerr << e.what() << '\n'; return 1; } }
