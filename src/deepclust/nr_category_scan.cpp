// Indexed membership and defline-aware NR classification; no protein FASTA retained.
#include <openssl/evp.h>
#include <openssl/sha.h>
#include <zlib.h>
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>
#include <fcntl.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
namespace fs=std::filesystem;
using Hash=std::array<unsigned char,32>;
std::string hex(const Hash& h){const char* digits="0123456789abcdef";std::string s(64,'0');for(size_t i=0;i<32;i++){s[2*i]=digits[h[i]>>4];s[2*i+1]=digits[h[i]&15];}return s;}
void json_file(const fs::path& p,const std::string& s){auto tmp=p.string()+".partial";std::ofstream f(tmp);f<<s<<'\n';f.close();if(!f||rename(tmp.c_str(),p.c_str()))throw std::runtime_error("Cannot save "+p.string());}
uint32_t prefix(const Hash& h,int bits){return ((uint32_t(h[0])<<24)|(uint32_t(h[1])<<16)|(uint32_t(h[2])<<8)|h[3])>>(32-bits);}
struct Map {
 int fd=-1;size_t size=0;void* data=MAP_FAILED;
 Map(const fs::path& p,bool write=false){fd=open(p.c_str(),write?O_RDWR:O_RDONLY);if(fd<0)throw std::runtime_error("Cannot open "+p.string());struct stat s{};if(fstat(fd,&s)||!s.st_size)throw std::runtime_error("Empty mapped file");size=s.st_size;data=mmap(nullptr,size,PROT_READ|(write?PROT_WRITE:0),MAP_SHARED,fd,0);if(data==MAP_FAILED)throw std::runtime_error("mmap failed");}
 ~Map(){if(data!=MAP_FAILED)munmap(data,size);if(fd>=0)close(fd);}
};
void build(const fs::path& dir,int bits){
 fs::create_directories(dir);std::vector<uint64_t> starts((1u<<bits)+1);uint32_t next=0;uint64_t count=0;Hash previous{};
 FILE* out=fopen((dir/"hashes.bin").c_str(),"wb");if(!out)throw std::runtime_error("Cannot create hash index");
 auto sha=EVP_MD_CTX_new();EVP_DigestInit_ex(sha,EVP_sha256(),nullptr);
 std::array<unsigned char,256> lut;lut.fill(255);for(int i=0;i<10;i++)lut['0'+i]=i;for(int i=0;i<6;i++)lut['a'+i]=10+i;
 std::vector<unsigned char> buffer(65*65536);
 while(true){size_t n=fread(buffer.data(),1,buffer.size(),stdin);if(ferror(stdin))throw std::runtime_error("Hash input read failed");if(!n)break;if(n%65)throw std::runtime_error("Truncated hash input");EVP_DigestUpdate(sha,buffer.data(),n);
  for(size_t pos=0;pos<n;pos+=65){Hash h;unsigned char invalid=0;for(size_t j=0;j<32;j++){auto a=lut[buffer[pos+2*j]],b=lut[buffer[pos+2*j+1]];invalid|=a|b;h[j]=(a<<4)|b;}if((invalid&240)||buffer[pos+64]!='\n')throw std::runtime_error("Malformed hash input");if(count&&!(previous<h))throw std::runtime_error("Hash input is not sorted unique");uint32_t p=prefix(h,bits);while(next<=p)starts[next++]=count;if(fwrite(h.data(),32,1,out)!=1)throw std::runtime_error("Hash index write failed");previous=h;++count;}
 }
 if(!count||fclose(out))throw std::runtime_error("Empty/failed hash index");while(next<starts.size())starts[next++]=count;
 std::ofstream offsets(dir/"prefix.u64",std::ios::binary);offsets.write(reinterpret_cast<char*>(starts.data()),starts.size()*8);offsets.close();if(!offsets)throw std::runtime_error("Prefix write failed");
 Hash digest{};unsigned int len;EVP_DigestFinal_ex(sha,digest.data(),&len);EVP_MD_CTX_free(sha);
 json_file(dir/"build.json","{\"unique_hashes\":"+std::to_string(count)+",\"text_sha256\":\""+hex(digest)+"\"}");
}
struct Index {
 Map hashes,offsets;const Hash* values;const uint64_t* starts;uint64_t count;int bits;
 Index(const fs::path& dir,int b):hashes(dir/"hashes.bin"),offsets(dir/"prefix.u64"),bits(b){
  if(hashes.size%32||offsets.size!=8*((1ull<<bits)+1))throw std::runtime_error("Index size mismatch");count=hashes.size/32;values=static_cast<Hash*>(hashes.data);starts=static_cast<uint64_t*>(offsets.data);if(starts[0]||starts[1u<<bits]!=count)throw std::runtime_error("Index offsets mismatch");
 }
 uint64_t find(const Hash& h){auto p=prefix(h,bits);uint64_t lo=starts[p],hi=starts[p+1];if(hi>count||lo>hi)throw std::runtime_error("Invalid index range");while(lo<hi){auto mid=lo+(hi-lo)/2;if(values[mid]<h)lo=mid+1;else hi=mid;}return lo<count&&values[lo]==h?lo:UINT64_MAX;}
};
std::vector<std::string> fields(const std::string& s){std::vector<std::string> a;size_t p=0;while(true){auto q=s.find('\t',p);a.push_back(s.substr(p,q==s.npos?s.npos:q-p));if(q==s.npos)break;p=q+1;}return a;}
std::vector<uint64_t> taxids(const std::string& s){if(s.empty()||s=="N/A"||s=="0")return {};std::vector<uint64_t> ids;uint64_t value=0;bool digits=false;for(unsigned char c:s){if(c>='0'&&c<='9'){value=value*10+c-'0';digits=true;}else if(c==';'||c==','||c==' '){if(digits){ids.push_back(value);value=0;digits=false;}}else throw std::runtime_error("Invalid taxid list: "+s);}if(digits)ids.push_back(value);return ids;}
struct Deflines {
 FILE* input;char* buffer=nullptr;size_t capacity=0;std::vector<std::string> row;bool present=false;
 explicit Deflines(int fd){input=fdopen(fd,"r");if(!input)throw std::runtime_error("Cannot open defline pipe");next();}
 void next(){ssize_t n=getline(&buffer,&capacity,input);if(n<0){if(ferror(input))throw std::runtime_error("Defline read failed");present=false;return;}if(!n||buffer[n-1]!='\n')throw std::runtime_error("Truncated defline");std::string s(buffer,n-1);row=fields(s);if(row.size()!=4)throw std::runtime_error("Expected OID/accession/taxid/leaf-taxids");present=true;}
 uint64_t oid()const{return std::stoull(row[0]);}
 ~Deflines(){free(buffer);fclose(input);}
};
void scan(const fs::path& index_dir,int bits,const fs::path& taxonomy_file,const fs::path& mask_file,int fd,const fs::path& output,uint64_t every){
 Index index(index_dir,bits);Map taxonomy(taxonomy_file),masks(mask_file,true);if(masks.size!=index.count)throw std::runtime_error("Match-mask size mismatch");auto categories=static_cast<unsigned char*>(taxonomy.data);auto matched=static_cast<unsigned char*>(masks.data);
 Deflines defs(fd);fs::create_directories(output);gzFile outside=gzopen((output/"outside.tsv.gz.partial").c_str(),"wb1");if(!outside)throw std::runtime_error("Cannot create output");gzbuffer(outside,8<<20);
 std::ofstream stop_audit(output/"decoded_stops.tsv.partial");stop_audit<<"oid\tprotein_accession\tencoded_stop_bytes\tnormalized_length\n";
 uint64_t records=0,headers=0,found=0,rows=0,missing_taxids=0,stop_bytes=0,stop_records=0;std::string line;
 auto stats=[&](const std::string& name){json_file(output/name,"{\"sequence_records\":"+std::to_string(records)+",\"defline_rows\":"+std::to_string(headers)+",\"input_matching_sequence_records\":"+std::to_string(found)+",\"outside_hash_category_rows\":"+std::to_string(rows)+",\"unmapped_taxid_references\":"+std::to_string(missing_taxids)+",\"blast_stop_bytes_decoded\":"+std::to_string(stop_bytes)+",\"sequence_records_with_decoded_stops\":"+std::to_string(stop_records)+"}");};
 while(std::getline(std::cin,line)){
  auto tab=line.find('\t');if(tab==line.npos)throw std::runtime_error("Malformed sequence row");uint64_t oid=std::stoull(line.substr(0,tab));if(oid!=records)throw std::runtime_error("Sequence OIDs are not consecutive from zero");std::string seq=line.substr(tab+1);uint64_t decoded=0;
  // BLAST %s can render the extended-AA stop symbol as 0xff, while %f
  // renders '*'. Decode that representation before the normal A20 rules.
  for(size_t i=0;i<seq.size();++i){char& c=seq[i];unsigned char x=c;if(x==255){c='*';++decoded;}else if(x>127||x==' '||(x>=9&&x<=13))throw std::runtime_error("Invalid sequence byte "+std::to_string(x)+" at OID "+std::to_string(oid)+" offset "+std::to_string(i));if(c>='a'&&c<='z')c-='a'-'A';}
  stop_bytes+=decoded;if(decoded)++stop_records;if(!seq.empty()&&seq.back()=='*')seq.pop_back();if(seq.empty())throw std::runtime_error("Empty normalized sequence");
  Hash hash;SHA256(reinterpret_cast<const unsigned char*>(seq.data()),seq.size(),hash.data());auto position=index.find(hash);if(position!=UINT64_MAX)++found;
  if(!defs.present||defs.oid()!=oid)throw std::runtime_error("Sequence and defline OIDs disagree");
  std::map<unsigned char,std::pair<std::string,uint64_t>> best;std::set<std::string> decoded_accessions;
  while(defs.present&&defs.oid()==oid){
   ++headers;auto accession=defs.row[1];if(accession.empty()||accession=="N/A")throw std::runtime_error("Defline has no accession");if(decoded)decoded_accessions.insert(accession);auto ids=taxids(defs.row[3]);if(ids.empty())ids=taxids(defs.row[2]);if(ids.empty())ids.push_back(0);
   for(auto taxid:ids){unsigned char category=taxid<taxonomy.size?categories[taxid]:0;if(!taxid||taxid>=taxonomy.size)++missing_taxids;if(category>7)throw std::runtime_error("Classification code exceeds mask width");auto candidate=std::make_pair(accession,taxid);auto it=best.find(category);if(it==best.end()||candidate<it->second)best[category]=candidate;}
   defs.next();
  }
  for(const auto& accession:decoded_accessions)stop_audit<<oid<<'\t'<<accession<<'\t'<<decoded<<'\t'<<seq.size()<<'\n';
  for(auto& [category,rep]:best){
   if(position!=UINT64_MAX)__atomic_fetch_or(matched+position,static_cast<unsigned char>(1u<<category),__ATOMIC_RELAXED);
   else{std::string row=hex(hash)+'\t'+std::to_string(category)+'\t'+rep.first+'\t'+std::to_string(rep.second)+'\n';if(gzwrite(outside,row.data(),row.size())!=int(row.size()))throw std::runtime_error("Output write failed");++rows;}
  }
  ++records;if(records%every==0)stats("progress.json");
 }
 if(std::cin.bad()||defs.present)throw std::runtime_error("Truncated sequence stream or extra deflines");if(gzclose(outside)!=Z_OK)throw std::runtime_error("Output close failed");stop_audit.close();if(!stop_audit)throw std::runtime_error("Stop audit write failed");if(msync(masks.data,masks.size,MS_SYNC))throw std::runtime_error("Mask sync failed");stats("scan.json");
}
void summarize(const fs::path& file,const fs::path& output){Map masks(file);auto p=static_cast<unsigned char*>(masks.data);std::array<uint64_t,256> hist{};for(size_t i=0;i<masks.size;i++)++hist[p[i]];std::string json="{\"input_hashes\":"+std::to_string(masks.size)+",\"found\":"+std::to_string(masks.size-hist[0])+",\"absent\":"+std::to_string(hist[0])+",\"mask_histogram\":[";for(size_t i=0;i<256;i++){if(i)json+=',';json+=std::to_string(hist[i]);}json+="]}";json_file(output,json);}
int main(int argc,char** argv){try{std::ios::sync_with_stdio(false);std::cin.tie(nullptr);
 if(argc==4&&std::string(argv[1])=="build"){int bits=std::stoi(argv[3]);if(bits<1||bits>24)throw std::runtime_error("Prefix bits must be 1..24");build(argv[2],bits);}
 else if(argc==9&&std::string(argv[1])=="scan")scan(argv[2],std::stoi(argv[3]),argv[4],argv[5],std::stoi(argv[6]),argv[7],std::stoull(argv[8]));
 else if(argc==4&&std::string(argv[1])=="summarize")summarize(argv[2],argv[3]);
 else throw std::runtime_error("Usage: build INDEX BITS | scan INDEX BITS TAXONOMY MASK FD OUTPUT PROGRESS_EVERY | summarize MASK OUTPUT");return 0;
}catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}}
