// Count and checksum the original FASTA stream without retaining an uncompressed copy.
#include <openssl/evp.h>
#include <array>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

std::string hex_digest(const unsigned char* data, unsigned int size) {
    std::ostringstream out;
    for (unsigned int i=0;i<size;++i) out<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(data[i]);
    return out.str();
}
int main(int argc,char** argv) {try {
    if(argc!=3) throw std::runtime_error("Usage: fasta_stream_audit REPORT.json FIRST_RECORDS.faa");
    EVP_MD_CTX* md5=EVP_MD_CTX_new();
    if(!md5||EVP_DigestInit_ex(md5,EVP_md5(),nullptr)!=1)throw std::runtime_error("Cannot initialize MD5");
    std::vector<unsigned char> buffer(8<<20);
    std::array<uint64_t,256> symbols{};
    uint64_t bytes=0,records=0,residues=0,next_report=uint64_t(8)<<30;
    bool start=true,header=false;
    std::ofstream probes(argv[2],std::ios::binary);
    if(!probes)throw std::runtime_error("Cannot write validation FASTA");
    auto progress=[&](const std::string& digest,bool complete){
        std::string temporary=std::string(argv[1])+".tmp";
        std::ofstream out(temporary);
        out<<"{\"complete\":"<<(complete?"true":"false")<<",\"uncompressed_bytes\":"<<bytes<<",\"records\":"<<records<<",\"sequence_symbols\":"<<residues<<",\"stop_symbols\":"<<symbols['*'];
        if(complete)out<<",\"md5\":\""<<digest<<"\"";
        out<<"}\n";out.close();
        if(!out||std::rename(temporary.c_str(),argv[1]))throw std::runtime_error("Cannot publish audit progress");
    };
    while(size_t size=std::fread(buffer.data(),1,buffer.size(),stdin)) {
        if(EVP_DigestUpdate(md5,buffer.data(),size)!=1)throw std::runtime_error("MD5 update failed");
        bytes+=size;
        for(size_t i=0;i<size;++i){
            unsigned char c=buffer[i];
            if(start&&c=='>'){++records;header=true;}
            if(records>=1&&records<=10)probes.put(char(c));
            if(c=='\n'){start=true;header=false;continue;}
            if(!header&&c!='\r'&&c!=' '&&c!='\t'){
                if(records==0)throw std::runtime_error("Sequence data before first FASTA header");
                ++residues;++symbols[c];
            }
            start=false;
        }
        if(bytes>=next_report){progress("",false);next_report+=uint64_t(8)<<30;}
    }
    if(std::ferror(stdin))throw std::runtime_error("Input stream read failed");
    unsigned char digest[EVP_MAX_MD_SIZE];unsigned int size=0;
    if(EVP_DigestFinal_ex(md5,digest,&size)!=1)throw std::runtime_error("MD5 finalization failed");
    EVP_MD_CTX_free(md5);probes.close();
    if(records==0||!probes)throw std::runtime_error("Empty FASTA or validation output failed");
    progress(hex_digest(digest,size),true);
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
