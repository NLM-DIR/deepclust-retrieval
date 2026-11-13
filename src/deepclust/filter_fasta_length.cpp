// Stream explicit whole-record exclusions without changing retained sequences.
#include <zlib.h>
#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc,char** argv) {try {
    if(argc!=4)throw std::runtime_error("Usage: filter_fasta_length LENGTH_LIMIT REPORT.json EXCLUDED.tsv.gz");
    size_t parsed=0;uint64_t limit=std::stoull(argv[1],&parsed);
    if(parsed!=std::string(argv[1]).size()||!limit||argv[1][0]=='-')throw std::runtime_error("Invalid length limit");
    std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
    gzFile excluded=nullptr;
    if(std::string(argv[3])!="-"){excluded=gzopen(argv[3],"wb1");if(!excluded)throw std::runtime_error("Cannot create exclusion report");gzbuffer(excluded,1<<20);}
    const std::string columns="oid\taccession\toriginal_length\treason\n";
    if(excluded && gzwrite(excluded,columns.data(),columns.size())!=int(columns.size()))throw std::runtime_error("Exclusion write failed");
    uint64_t input=0,kept=0,rejected=0;
    std::string header,sequence,line;
    auto record=[&](){
        if(header.empty())return;
        if(sequence.empty())throw std::runtime_error("Empty input sequence");
        uint64_t n=sequence.size();auto id=header.substr(0,header.find_first_of(" \t"));
        if(n>limit){
            std::string reason="length_exceeds_limit";
            std::string row=std::to_string(input)+'\t'+id+'\t'+std::to_string(n)+'\t'+reason+'\n';
            if(excluded && gzwrite(excluded,row.data(),row.size())!=int(row.size()))throw std::runtime_error("Exclusion write failed");
            ++rejected;
        }else{
            std::cout<<'>'<<header<<'\n'<<sequence<<'\n';++kept;
        }
        ++input;
    };
    while(std::getline(std::cin,line)){
        if(!line.empty()&&line.back()=='\r')line.pop_back();
        if(line.empty())continue;
        if(line.front()=='>'){
            record();header=line.substr(1);sequence.clear();
            if(header.empty()||std::isspace(static_cast<unsigned char>(header.front())))throw std::runtime_error("Missing FASTA identifier");
        }else{
            if(header.empty())throw std::runtime_error("Sequence before FASTA header");
            for(unsigned char c:line)if(std::isspace(c)||c>127)throw std::runtime_error("Invalid sequence byte; no implicit normalization");
            sequence+=line;
        }
    }
    if(std::cin.bad())throw std::runtime_error("FASTA input read failed");record();std::cout.flush();
    if(!std::cout)throw std::runtime_error("Filtered FASTA write failed");
    if(excluded && gzclose(excluded)!=Z_OK)throw std::runtime_error("Exclusion close failed");
    std::string partial=std::string(argv[2])+".tmp";std::ofstream report(partial);
    report<<"{\"complete\":true,\"input_records\":"<<input<<",\"retained_records\":"<<kept
        <<",\"excluded_records\":"<<rejected<<",\"length_limit\":"<<limit<<"}\n";
    report.close();if(!report||std::rename(partial.c_str(),argv[2]))throw std::runtime_error("Cannot publish QC report");
    return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
