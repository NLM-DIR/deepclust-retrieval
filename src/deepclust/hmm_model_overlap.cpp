// Exact accession/model intersections from normalized HMMER hits.tsv.
// Build: g++ -O3 -std=c++17 hmm_model_overlap.cpp -lz -o hmm_model_overlap
// Usage: hmm_model_overlap HITS_TSV MODEL_HMM OUTPUT_DIRECTORY EXPECTED_ROWS [--counts-only]
// Outputs contain exact model sets, multiplicity 1..N,
// and only multi-model proteins. No sequence equivalence is inferred.
// --counts-only includes singleton model sets and omits the accession gzip.
// model_totals.tsv always reports deduplicated per-model protein counts.
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
#include <zlib.h>

using Mask = std::pair<uint64_t,uint64_t>;
static bool has(Mask m, size_t i) { return i<64 ? (m.first>>i)&1 : (m.second>>(i-64))&1; }
static std::string labels(Mask mask, const std::vector<std::string>& models) {
    std::string s;
    for(size_t i=0;i<models.size();++i) if(has(mask,i)) { if(!s.empty())s+=';';s+=models[i]; }
    return s;
}
static std::ofstream output(const std::filesystem::path& root,const char* name) {
    std::ofstream s(root/name);s.exceptions(std::ios::badbit|std::ios::failbit);return s;
}
int main(int argc,char** argv) try {
    if(argc!=5 && argc!=6)throw std::runtime_error("Expected HITS_TSV MODEL_HMM OUTPUT_DIRECTORY EXPECTED_ROWS [--counts-only]");
    const bool counts_only=argc==6;
    if(counts_only && std::string(argv[5])!="--counts-only")throw std::runtime_error("Unknown option");
    const auto expected=std::stoull(argv[4]);
    std::ifstream hmm(argv[2]);if(!hmm)throw std::runtime_error("Cannot read model library");
    std::vector<std::string> models;std::unordered_map<std::string_view,size_t> model_ids;
    std::string line;
    while(std::getline(hmm,line))if(line.rfind("NAME ",0)==0){std::istringstream s(line);std::string tag,name;s>>tag>>name;models.push_back(name);}
    if(models.empty()||models.size()>128)throw std::runtime_error("Expected 1..128 models");
    for(size_t i=0;i<models.size();++i)if(!model_ids.emplace(models[i],i).second)throw std::runtime_error("Duplicate model name");
    std::ifstream hits(argv[1]);if(!hits)throw std::runtime_error("Cannot read hits");
    std::getline(hits,line);
    if(line.rfind("shard\ttarget\ttarget_accession\tmodel\t",0)!=0)throw std::runtime_error("Unexpected input header");
    std::unordered_map<std::string,Mask> proteins;
    proteins.reserve(expected);
    uint64_t rows=0,pairs=0;
    while(std::getline(hits,line)) {
        size_t a=line.find('\t'),b=line.find('\t',a+1),c=line.find('\t',b+1),d=line.find('\t',c+1);
        if(a==std::string::npos||b==std::string::npos||c==std::string::npos||d==std::string::npos||b==a+1)throw std::runtime_error("Malformed row");
        auto it=model_ids.find(std::string_view(line.data()+c+1,d-c-1));
        if(it==model_ids.end())throw std::runtime_error("Unknown model");
        auto& mask=proteins[line.substr(a+1,b-a-1)];size_t i=it->second;
        if(!has(mask,i)){++pairs;if(i<64)mask.first|=uint64_t(1)<<i;else mask.second|=uint64_t(1)<<(i-64);}
        if(++rows%10000000==0)std::cerr<<"rows="<<rows<<" unique_proteins="<<proteins.size()<<"\n";
    }
    if(hits.bad()||rows!=expected)throw std::runtime_error("Input incomplete or unexpected row count");
    std::filesystem::path root(argv[3]);
    if(!std::filesystem::create_directory(root))throw std::runtime_error("Output directory must not already exist");
    std::map<Mask,uint64_t> groups;std::vector<uint64_t> multiplicity(models.size()+1);
    gzFile gz=counts_only ? nullptr : gzopen((root/"multi_model_proteins.tsv.gz").c_str(),"wb1");if(!counts_only && !gz)throw std::runtime_error("Cannot open gzip output");
    if(gz)gzbuffer(gz,1<<20);std::string buffer=counts_only ? "" : "protein_id\tmodel_count\tmodels\n";
    uint64_t written=0;
    for(const auto& entry:proteins){
        const auto mask=entry.second;size_t n=__builtin_popcountll(mask.first)+__builtin_popcountll(mask.second);
        ++multiplicity[n];++groups[mask];
        if(n>1){if(!counts_only)buffer+=entry.first+'\t'+std::to_string(n)+'\t'+labels(mask,models)+'\n';++written;}
        if(buffer.size()>=1<<20){if(gzwrite(gz,buffer.data(),buffer.size())!=int(buffer.size()))throw std::runtime_error("Gzip write failed");buffer.clear();}
    }
    if(!buffer.empty()&&gzwrite(gz,buffer.data(),buffer.size())!=int(buffer.size()))throw std::runtime_error("Gzip write failed");
    if(gz && gzclose(gz)!=Z_OK)throw std::runtime_error("Gzip close failed");
    auto sets=output(root,"model_sets.tsv");sets<<"model_count\tproteins\tmodels\n";
    std::vector<uint64_t> totals(models.size());
    for(const auto& entry:groups){auto mask=entry.first;auto count=entry.second;std::vector<size_t> ids;
        for(size_t i=0;i<models.size();++i)if(has(mask,i))ids.push_back(i);
        for(auto i:ids)totals[i]+=count;
        if(counts_only || ids.size()>1)sets<<ids.size()<<'\t'<<count<<'\t'<<labels(mask,models)<<'\n';
    }
    auto total_file=output(root,"model_totals.tsv");total_file<<"model\tunique_proteins\n";
    for(size_t i=0;i<models.size();++i)total_file<<models[i]<<'\t'<<totals[i]<<'\n';
    auto hist=output(root,"multiplicity.tsv");hist<<"distinct_models\tunique_proteins\n";
    for(size_t n=models.size();n>0;--n)hist<<n<<'\t'<<multiplicity[n]<<'\n';
    auto receipt=output(root,"counts.json");receipt<<"{\"input_rows\":"<<rows<<",\"model_count\":"<<models.size()<<",\"unique_proteins\":"<<proteins.size()<<",\"unique_protein_model_pairs\":"<<pairs<<",\"duplicate_protein_model_rows\":"<<rows-pairs<<",\"single_model_proteins\":"<<multiplicity[1]<<",\"multi_model_proteins\":"<<written<<"}\n";
    std::cerr<<"complete rows="<<rows<<" unique_proteins="<<proteins.size()<<" multi_model_proteins="<<written<<"\n";
} catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
