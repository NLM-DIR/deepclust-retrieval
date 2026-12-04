#include <zlib.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <stdexcept>
int main(int argc,char**argv){try{
 if(argc!=4)throw std::runtime_error("Usage: compare_nr_a20 deepclust.gz output.partial counts.partial");
 if(std::cin.peek()==std::char_traits<char>::eof())throw std::runtime_error("No NR input rows; refusing empty comparison");
 gzFile db=gzopen(argv[1],"rb"),out=gzopen(argv[2],"wb");if(!db||!out)throw std::runtime_error("Cannot open input/output");
 gzbuffer(db,1048576);gzbuffer(out,1048576);char buf[128];std::string ref,prevref,prevrow,prevhash;bool refok=false;unsigned long long nrrows=0,nrhashes=0,absentrows=0,absenthashes=0,baseline=0;
 auto nextref=[&](){if(!gzgets(db,buf,sizeof buf)){int e;gzerror(db,&e);if(e!=Z_OK&&e!=Z_STREAM_END)throw std::runtime_error("DeepClust gzip read failure");refok=false;return;}std::string s(buf);if(s.size()!=65||s.back()!='\n')throw std::runtime_error("Invalid DeepClust hash row");s.pop_back();if(!prevref.empty()&&s<=prevref)throw std::runtime_error("DeepClust hashes not sorted unique");prevref=ref=s;refok=true;++baseline;};
 nextref();std::string row;
 while(std::getline(std::cin,row)){if(row.size()<66||row[64]!='\t')throw std::runtime_error("Invalid NR row");if(!prevrow.empty()&&row<=prevrow)throw std::runtime_error("NR input not sorted unique");prevrow=row;std::string h=row.substr(0,64);if(h.find_first_not_of("0123456789abcdef")!=std::string::npos)throw std::runtime_error("Invalid NR digest");bool fresh=h!=prevhash;if(fresh){++nrhashes;prevhash=h;while(refok&&ref<h)nextref();}++nrrows;if(!refok||ref!=h){if(fresh)++absenthashes;++absentrows;row+='\n';if(gzwrite(out,row.data(),row.size())!=(int)row.size())throw std::runtime_error("Output gzip error");}}
 if(std::cin.bad())throw std::runtime_error("NR input error");while(refok)nextref();if(gzclose(db)!=Z_OK||gzclose(out)!=Z_OK)throw std::runtime_error("gzip close failed");
 FILE*f=fopen(argv[3],"w");if(!f)throw std::runtime_error("Cannot write counts");fprintf(f,"{\"nr_distinct_hashes\":%llu,\"nr_unique_hash_accession_rows\":%llu,\"absent_hashes\":%llu,\"absent_hash_accession_rows\":%llu,\"deepclust_hashes_read\":%llu}\n",nrhashes,nrrows,absenthashes,absentrows,baseline);if(fclose(f))throw std::runtime_error("Cannot finish counts");return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 1;}}
