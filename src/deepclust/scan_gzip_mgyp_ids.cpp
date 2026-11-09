// Stream an official MGYP TSV once, preserving every exact matching source row.
#include <zlib.h>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

int main(int argc,char**argv) {
 try {
  if(argc!=6)throw std::runtime_error("Usage: scan_gzip_mgyp_ids INPUT_GZIP NUMERIC_IDS OUTPUT_TSV RECEIPT_JSON PROGRESS_SECONDS");
  double interval=std::stod(argv[5]);if(interval<=0)throw std::runtime_error("Progress interval must be positive");
  std::unordered_set<uint64_t> wanted,found;std::ifstream ids(argv[2]);std::string line;
  if(!ids)throw std::runtime_error("Cannot read ID input");
  while(std::getline(ids,line)){if(line.empty())continue;size_t end=0;auto id=std::stoull(line,&end);if(end!=line.size())throw std::runtime_error("Invalid numeric ID");wanted.insert(id);}
  if(wanted.empty())throw std::runtime_error("No requested IDs");
  gzFile input=gzopen(argv[1],"rb");if(!input)throw std::runtime_error("Cannot open gzip input");gzbuffer(input,1<<20);
  std::string temporary=std::string(argv[3])+".partial";std::ofstream out(temporary,std::ios::binary);if(!out)throw std::runtime_error("Cannot create output");
  uint64_t rows=0,matches=0,bytes=0;auto started=std::chrono::steady_clock::now(),last=started;
  auto consume=[&](const std::string &record){
   if(record.empty())return;
   if(record.size()<17||record.compare(0,4,"MGYP")||record[16]!='\t')throw std::runtime_error("Invalid MGYP source row");
   uint64_t id=0;for(size_t i=4;i<16;++i){if(record[i]<'0'||record[i]>'9')throw std::runtime_error("Invalid MGYP source accession");id=id*10+(record[i]-'0');}
   ++rows;if(wanted.count(id)){out<<record<<'\n';++matches;found.insert(id);}
  };
  std::vector<char> buffer(1<<20);std::string carry;
  for(;;){
   int count=gzread(input,buffer.data(),buffer.size());if(count<0){int error=0;throw std::runtime_error(gzerror(input,&error));}if(!count)break;bytes+=count;
   size_t start=0;for(size_t i=0;i<static_cast<size_t>(count);++i)if(buffer[i]=='\n'){
    carry.append(buffer.data()+start,i-start);consume(carry);carry.clear();start=i+1;
   }carry.append(buffer.data()+start,count-start);
   auto current=std::chrono::steady_clock::now();if(std::chrono::duration<double>(current-last).count()>=interval){
    std::cerr<<"{\"stage\":\"scanning\",\"rows\":"<<rows<<",\"found_ids\":"<<found.size()<<",\"uncompressed_bytes\":"<<bytes<<"}"<<std::endl;last=current;
   }
  }
  if(!carry.empty())consume(carry);if(gzclose(input)!=Z_OK)throw std::runtime_error("Gzip validation failed");
  out.flush();if(!out)throw std::runtime_error("Output write failed");out.close();std::filesystem::rename(temporary,argv[3]);
  std::string receipt_tmp=std::string(argv[4])+".partial";std::ofstream receipt(receipt_tmp);
  receipt<<"{\"input\":"<<std::quoted(argv[1])<<",\"input_bytes\":"<<std::filesystem::file_size(argv[1])<<",\"requested_ids\":"<<wanted.size()<<",\"scanned_rows\":"<<rows<<",\"uncompressed_bytes\":"<<bytes<<",\"matched_rows\":"<<matches<<",\"matched_unique_ids\":"<<found.size()<<",\"elapsed_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count()<<"}\n";
  receipt.flush();if(!receipt)throw std::runtime_error("Receipt write failed");receipt.close();std::filesystem::rename(receipt_tmp,argv[4]);return 0;
 }catch(const std::exception&error){std::cerr<<error.what()<<std::endl;return 1;}
}
