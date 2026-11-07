// Pass FASTA unchanged to stdout while building its uncompressed-offset FAI.
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char **argv) {
  try {
    if (argc != 3) throw std::runtime_error("Usage: fasta_fai_tee OUTPUT.fai HEARTBEAT_SECONDS");
    const double heartbeat = std::stod(argv[2]);
    if (heartbeat <= 0) throw std::runtime_error("Heartbeat must be positive");
    std::ios::sync_with_stdio(false); std::cin.tie(nullptr);
    std::ofstream index(argv[1]);
    if (!index) throw std::runtime_error("Cannot open FAI output");
    std::string line, name;
    uint64_t position=0, offset=0, length=0, bases=0, width=0, previous_bases=0, previous_width=0, records=0;
    auto last=std::chrono::steady_clock::now();
    auto finish = [&]() {
      if (name.empty()) return;
      if (!length) throw std::runtime_error("Empty FASTA sequence: " + name);
      index << name << '\t' << length << '\t' << offset << '\t' << bases << '\t' << width << '\n';
      ++records;
    };
    while (std::getline(std::cin, line)) {
      bool newline=!std::cin.eof();
      uint64_t bytes=line.size()+(newline ? 1 : 0);
      size_t content=line.size();
      if (content && line.back()=='\r') --content;
      if (!content) throw std::runtime_error("Blank FASTA lines are unsupported");
      if (line[0]=='>') {
        finish();
        name=line.substr(1,content-1);
        auto space=name.find_first_of(" \t");
        if (space!=std::string::npos) name.resize(space);
        if (name.empty()) throw std::runtime_error("Empty FASTA identifier");
        offset=position+bytes; length=0; bases=0; width=0; previous_bases=0; previous_width=0;
      } else {
        if (name.empty()) throw std::runtime_error("Sequence before FASTA header");
        if (length && (previous_bases!=bases || previous_width!=width))
          throw std::runtime_error("Irregular FASTA wrapping: " + name);
        if (!length) { bases=content; width=bytes; }
        if (content>bases) throw std::runtime_error("FASTA line longer than first line: " + name);
        for (size_t i=0; i<content; ++i) {
          char c=line[i];
          if (!((c>='A' && c<='Z') || (c>='a' && c<='z') || c=='*' || c=='-' || c=='.'))
            throw std::runtime_error("Invalid FASTA sequence character: " + name);
        }
        length+=content; previous_bases=content; previous_width=bytes;
      }
      std::cout.write(line.data(),line.size());
      if (newline) std::cout.put('\n');
      if (!std::cout) throw std::runtime_error("FASTA output pipe failed");
      position+=bytes;
      auto current=std::chrono::steady_clock::now();
      if (std::chrono::duration<double>(current-last).count()>=heartbeat) {
        std::cerr << "{\"stage\":\"fasta_index_stream\",\"records\":" << records
                  << ",\"uncompressed_bytes\":" << position << "}" << std::endl;
        last=current;
      }
    }
    if (std::cin.bad()) throw std::runtime_error("FASTA input read failed");
    finish(); index.close(); std::cout.flush();
    if (!records || !index || !std::cout) throw std::runtime_error("Incomplete FASTA/index output");
    std::cerr << "{\"stage\":\"fasta_index_complete\",\"records\":" << records
              << ",\"uncompressed_bytes\":" << position << "}" << std::endl;
    return 0;
  } catch (const std::exception &error) {
    std::cerr << error.what() << std::endl;
    return 1;
  }
}
