// Stream a sorted MGYP assembly TSV into SQLite, preserving complete source rows.
#include <sqlite3.h>
#include <zlib.h>
#include <openssl/evp.h>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

struct Digest {
    EVP_MD_CTX* ctx=EVP_MD_CTX_new();
    Digest(){EVP_DigestInit_ex(ctx,EVP_sha256(),nullptr);}
    ~Digest(){EVP_MD_CTX_free(ctx);}
    void add(const std::string& s){EVP_DigestUpdate(ctx,s.data(),s.size());}
    std::string finish(){unsigned char b[32];unsigned n;EVP_DigestFinal_ex(ctx,b,&n);std::ostringstream o;for(unsigned i=0;i<n;i++)o<<std::hex<<std::setw(2)<<std::setfill('0')<<unsigned(b[i]);return o.str();}
};
void sql(sqlite3* db,const std::string& s){char* e=nullptr;if(sqlite3_exec(db,s.c_str(),nullptr,nullptr,&e)!=SQLITE_OK){std::string m=e?e:"SQLite error";sqlite3_free(e);throw std::runtime_error(m);}}
sqlite3_stmt* prepare(sqlite3* db,const char* s){sqlite3_stmt* p=nullptr;if(sqlite3_prepare_v2(db,s,-1,&p,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(db));return p;}
long long scalar(sqlite3* db,const char* s){auto p=prepare(db,s);if(sqlite3_step(p)!=SQLITE_ROW)throw std::runtime_error(sqlite3_errmsg(db));auto n=sqlite3_column_int64(p,0);sqlite3_finalize(p);return n;}
bool digits(const std::string& s){return !s.empty()&&s.find_first_not_of("0123456789")==std::string::npos;}
int main(int argc,char** argv){
 try {
    if(argc!=7)throw std::runtime_error("input.gz database status.json expected_rows cache_kib commit_rows required");
    const std::string input=argv[1],database=argv[2],status=argv[3];
    const long long expected=std::stoll(argv[4]),cache=std::stoll(argv[5]),chunk=std::stoll(argv[6]);
    if(expected<1||cache<1||chunk<1)throw std::runtime_error("Invalid controls");
    sqlite3* db=nullptr;if(sqlite3_open(database.c_str(),&db)!=SQLITE_OK)throw std::runtime_error("Cannot open database");
    sql(db,"PRAGMA page_size=32768; PRAGMA journal_mode=DELETE; PRAGMA synchronous=NORMAL; PRAGMA temp_store=MEMORY; PRAGMA cache_size=-"+std::to_string(cache));
    sql(db,"CREATE TABLE IF NOT EXISTS protein_assemblies(protein_id INTEGER PRIMARY KEY,assembly_accessions TEXT NOT NULL); CREATE TABLE IF NOT EXISTS progress(singleton INTEGER PRIMARY KEY CHECK(singleton=1),rows INTEGER NOT NULL); INSERT OR IGNORE INTO progress VALUES(1,0)");
    const auto resume=scalar(db,"SELECT rows FROM progress WHERE singleton=1");
    auto insert=prepare(db,"INSERT INTO protein_assemblies VALUES(?,?)");
    long long rows=0,previous=-1,na=0;Digest source_digest;
    const auto start=std::chrono::steady_clock::now();
    auto report=[&](const std::string& stage,const std::string& digest=""){
      std::ofstream out(status+".partial");out<<"{\"stage\":\""<<stage<<"\",\"rows\":"<<rows<<",\"expected_rows\":"<<expected<<",\"NA_tokens\":"<<na<<",\"resumed_after_rows\":"<<resume<<",\"elapsed_seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<",\"content_sha256\":\""<<digest<<"\"}\n";out.close();if(std::rename((status+".partial").c_str(),status.c_str()))throw std::runtime_error("Status rename failed");
    };
    auto consume=[&](const std::string& line){
      if(line.size()<18||line.substr(0,4)!="MGYP"||line[16]!='\t'||!digits(line.substr(4,12)))throw std::runtime_error("Invalid MGYP row at "+std::to_string(rows+1));
      const auto id=std::stoll(line.substr(4,12));if(id<=previous)throw std::runtime_error("Duplicate or unsorted MGYP at "+std::to_string(rows+1));previous=id;
      std::string values=line.substr(17);size_t pos=0;
      do {auto end=values.find(';',pos);auto token=values.substr(pos,end==std::string::npos?end:end-pos);if(token=="NA")na++;else if(token.substr(0,3)!="ERZ"||!digits(token.substr(3)))throw std::runtime_error("Invalid assembly token at "+std::to_string(rows+1));if(end==std::string::npos)break;pos=end+1;}while(true);
      source_digest.add(line);source_digest.add("\n");++rows;
      if(rows<=resume)return;
      sqlite3_bind_int64(insert,1,id);sqlite3_bind_text(insert,2,values.data(),values.size(),SQLITE_TRANSIENT);
      if(sqlite3_step(insert)!=SQLITE_DONE)throw std::runtime_error(sqlite3_errmsg(db));sqlite3_reset(insert);sqlite3_clear_bindings(insert);
      if(rows%chunk==0){sql(db,"UPDATE progress SET rows="+std::to_string(rows)+" WHERE singleton=1; COMMIT; BEGIN IMMEDIATE");report("loading");}
    };
    gzFile in=gzopen(input.c_str(),"rb");if(!in)throw std::runtime_error("Cannot open gzip");gzbuffer(in,4*1024*1024);
    std::vector<char> buffer(4*1024*1024);std::string pending;int n;sql(db,"BEGIN IMMEDIATE");report("loading");
    while((n=gzread(in,buffer.data(),buffer.size()))>0){pending.append(buffer.data(),n);size_t begin=0,end;while((end=pending.find('\n',begin))!=std::string::npos){consume(pending.substr(begin,end-begin));begin=end+1;}pending.erase(0,begin);}
    if(n<0){int code;throw std::runtime_error(gzerror(in,&code));}if(gzclose(in)!=Z_OK)throw std::runtime_error("Gzip close/CRC failure");
    if(!pending.empty())throw std::runtime_error("Incomplete final TSV line");if(rows!=expected)throw std::runtime_error("Source row count differs from expected");
    sql(db,"UPDATE progress SET rows="+std::to_string(rows)+" WHERE singleton=1; COMMIT");sqlite3_finalize(insert);
    const auto source_sha=source_digest.finish();report("validating",source_sha);
    Digest table_digest;long long checked=0;auto select=prepare(db,"SELECT protein_id,assembly_accessions FROM protein_assemblies ORDER BY protein_id");int code;
    while((code=sqlite3_step(select))==SQLITE_ROW){char id[32];std::snprintf(id,sizeof(id),"MGYP%012lld\t",sqlite3_column_int64(select,0));table_digest.add(id);table_digest.add(reinterpret_cast<const char*>(sqlite3_column_text(select,1)));table_digest.add("\n");checked++;}
    if(code!=SQLITE_DONE)throw std::runtime_error(sqlite3_errmsg(db));sqlite3_finalize(select);
    if(checked!=rows||table_digest.finish()!=source_sha)throw std::runtime_error("Full table readback differs from source");
    sql(db,"PRAGMA optimize");sqlite3_close(db);report("complete",source_sha);std::cout<<"Validated "<<rows<<" rows\n";
 }catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 1;}
}
