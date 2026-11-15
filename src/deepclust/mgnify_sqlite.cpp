// Import sorted scaffold and protein-contig Parquet tables into one SQLite file.
#include <arrow/api.h>
#include <arrow/io/api.h>
#include <parquet/arrow/reader.h>
#include <sqlite3.h>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>
#include <sys/resource.h>

template<class T>T ok(arrow::Result<T> r){if(!r.ok())throw std::runtime_error(r.status().ToString());return std::move(r).ValueOrDie();}
void ok(arrow::Status s){if(!s.ok())throw std::runtime_error(s.ToString());}
void sql(sqlite3*db,const std::string&s){char*error=nullptr;if(sqlite3_exec(db,s.c_str(),nullptr,nullptr,&error)!=SQLITE_OK){std::string message=error?error:sqlite3_errmsg(db);sqlite3_free(error);throw std::runtime_error(message);}}
std::unique_ptr<parquet::arrow::FileReader> open_parquet(const std::string&path,int batch){
 auto file=ok(arrow::io::ReadableFile::Open(path));parquet::ArrowReaderProperties properties;
 properties.set_pre_buffer(false);properties.set_use_threads(false);properties.set_batch_size(batch);
 parquet::arrow::FileReaderBuilder builder;ok(builder.Open(file));builder.properties(properties);return ok(builder.Build());
}
void bind_text(sqlite3_stmt*stmt,int pos,const std::shared_ptr<arrow::Array>&column,int64_t row){
 if(column->IsNull(row)){sqlite3_bind_null(stmt,pos);return;}
 auto text=std::static_pointer_cast<arrow::StringArray>(column)->GetView(row);
 sqlite3_bind_text(stmt,pos,text.data(),int(text.size()),SQLITE_TRANSIENT);
}

int main(int argc,char**argv){
 if(argc!=11){std::cerr<<"SCAFFOLDS LINKS OUTPUT_DB STATUS MIN_CONTIG MAX_CONTIG BATCH_ROWS PAGE_SIZE CACHE_KIB PROGRESS_SECONDS\n";return 2;}
 sqlite3*db=nullptr;sqlite3_stmt*stmt=nullptr;
 std::string output=argv[3],status=argv[4],stage="starting";
 uint64_t scaffold_rows=0,link_rows=0,unique_links=0;auto start=std::chrono::steady_clock::now(),last=start;
 auto report=[&](const char*state){
  struct rusage usage;getrusage(RUSAGE_SELF,&usage);
  std::string value="{\"state\":\""+std::string(state)+"\",\"stage\":\""+stage+"\",\"scaffolds\":"+std::to_string(scaffold_rows)+
   ",\"source_links\":"+std::to_string(link_rows)+",\"unique_links\":"+std::to_string(unique_links)+
   ",\"duplicate_links_removed\":"+std::to_string(link_rows-unique_links)+",\"database_bytes\":"+
   std::to_string(std::filesystem::exists(output)?std::filesystem::file_size(output):0)+
   ",\"peak_rss_bytes\":"+std::to_string(uint64_t(usage.ru_maxrss)*1024)+",\"seconds\":"+
   std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count())+"}";
  {std::ofstream f(status+".tmp");f.exceptions(std::ios::failbit|std::ios::badbit);f<<value<<'\n';}
  std::filesystem::rename(status+".tmp",status);std::cout<<value<<std::endl;
 };
 try{
  int64_t minimum=std::stoll(argv[5]),maximum=std::stoll(argv[6]);int batch_size=std::stoi(argv[7]);
  int page_size=std::stoi(argv[8]),cache_kib=std::stoi(argv[9]),progress=std::stoi(argv[10]);
  if(minimum<0||maximum<minimum||batch_size<1||cache_kib<1||progress<1)throw std::runtime_error("Invalid parameters");
  if(std::filesystem::exists(output))throw std::runtime_error("Refusing to overwrite SQLite output");
  if(sqlite3_open_v2(output.c_str(),&db,SQLITE_OPEN_READWRITE|SQLITE_OPEN_CREATE|SQLITE_OPEN_NOMUTEX,nullptr)!=SQLITE_OK)throw std::runtime_error("Cannot open SQLite");
  sql(db,"PRAGMA page_size="+std::to_string(page_size));sql(db,"PRAGMA cache_size=-"+std::to_string(cache_kib));
  sql(db,"PRAGMA journal_mode=DELETE");sql(db,"PRAGMA synchronous=NORMAL");sql(db,"PRAGMA temp_store=MEMORY");
  sql(db,"CREATE TABLE scaffolds(contig_id INTEGER PRIMARY KEY,contig_name TEXT,contig_length INTEGER,assembly_accession TEXT,pipeline_version REAL)");
  sql(db,"CREATE TABLE links(protein_id INTEGER NOT NULL,contig_id INTEGER NOT NULL,PRIMARY KEY(protein_id,contig_id)) WITHOUT ROWID");
  std::vector<uint64_t> present((uint64_t(maximum-minimum)+64)/64,0);
  for(int which=0;which<2;++which){
   stage=which?"links":"scaffolds";report("loading");
   auto reader=open_parquet(argv[which+1],batch_size);
   std::shared_ptr<arrow::Schema> schema;ok(reader->GetSchema(&schema));
   std::vector<std::string> names=which?std::vector<std::string>{"protein_id","contig_id"}:
     std::vector<std::string>{"contig_id","contig_name","contig_length","assembly_accession","pipeline_version"};
   if(schema->field_names()!=names)throw std::runtime_error("Unexpected source column order");
   std::string insert=which?"INSERT INTO links VALUES(?,?)":"INSERT INTO scaffolds VALUES(?,?,?,?,?)";
   if(sqlite3_prepare_v2(db,insert.c_str(),-1,&stmt,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(db));
   auto stream=ok(reader->GetRecordBatchReader());std::shared_ptr<arrow::RecordBatch> batch;
   int64_t previous_id=-1,previous_contig=-1;
   while(true){
    ok(stream->ReadNext(&batch));if(!batch)break;
    sql(db,"BEGIN IMMEDIATE");
    auto ids=std::dynamic_pointer_cast<arrow::Int64Array>(batch->column(0));
    auto contigs=which?std::dynamic_pointer_cast<arrow::Int64Array>(batch->column(1)):ids;
    if(!ids||!contigs||ids->null_count()||contigs->null_count())throw std::runtime_error("Invalid key columns");
    for(int64_t i=0;i<batch->num_rows();++i){
     int64_t id=ids->Value(i),contig=contigs->Value(i);
     if(id<0||contig<minimum||contig>maximum)throw std::runtime_error("Key outside validated range");
     uint64_t offset=uint64_t(contig-minimum),mask=uint64_t(1)<<(offset%64);
     if(which){
      if(id<previous_id||(id==previous_id&&contig<previous_contig))throw std::runtime_error("Unsorted protein links");
      ++link_rows;
      if(id==previous_id&&contig==previous_contig)continue;
      if(!(present[offset/64]&mask))throw std::runtime_error("Link references absent scaffold");
      sqlite3_bind_int64(stmt,1,id);sqlite3_bind_int64(stmt,2,contig);
     }else{
      if(id<=previous_id)throw std::runtime_error("Scaffolds not strictly sorted and unique");
      sqlite3_bind_int64(stmt,1,id);bind_text(stmt,2,batch->column(1),i);
      if(batch->column(2)->IsNull(i))sqlite3_bind_null(stmt,3);
      else sqlite3_bind_int64(stmt,3,std::static_pointer_cast<arrow::Int64Array>(batch->column(2))->Value(i));
      bind_text(stmt,4,batch->column(3),i);
      auto versions=batch->column(4);
      if(versions->IsNull(i))sqlite3_bind_null(stmt,5);
      else{
       double value=versions->type_id()==arrow::Type::FLOAT?std::static_pointer_cast<arrow::FloatArray>(versions)->Value(i):
         std::static_pointer_cast<arrow::DoubleArray>(versions)->Value(i);
       // SQLite otherwise converts NaN to NULL; retain its distinction as text.
       if(std::isnan(value))sqlite3_bind_text(stmt,5,"NaN",3,SQLITE_STATIC);
       else sqlite3_bind_double(stmt,5,value);
      }
     }
     if(sqlite3_step(stmt)!=SQLITE_DONE)throw std::runtime_error(sqlite3_errmsg(db));
     if(sqlite3_changes(db)!=1)throw std::runtime_error("Unexpected SQLite insertion count");
     sqlite3_reset(stmt);sqlite3_clear_bindings(stmt);
     if(which)++unique_links;else{++scaffold_rows;present[offset/64]|=mask;}
     previous_id=id;previous_contig=contig;
    }
    sql(db,"COMMIT");
    auto current=std::chrono::steady_clock::now();
    if(std::chrono::duration<double>(current-last).count()>=progress){report("loading");last=current;}
   }
   sqlite3_finalize(stmt);stmt=nullptr;report("loading");
  }
  uint64_t count=0;for(auto word:present)count+=__builtin_popcountll(word);
  if(count!=scaffold_rows)throw std::runtime_error("Scaffold bitmap count mismatch");
  stage="quick_check";report("validating");
  if(sqlite3_prepare_v2(db,"PRAGMA quick_check",-1,&stmt,nullptr)!=SQLITE_OK)throw std::runtime_error(sqlite3_errmsg(db));
  if(sqlite3_step(stmt)!=SQLITE_ROW||std::string(reinterpret_cast<const char*>(sqlite3_column_text(stmt,0)))!="ok"||sqlite3_step(stmt)!=SQLITE_DONE)
   throw std::runtime_error("SQLite quick_check failed");
  sqlite3_finalize(stmt);stmt=nullptr;
  if(sqlite3_close(db)!=SQLITE_OK)throw std::runtime_error("SQLite close failed");db=nullptr;
  stage="complete";report("complete");return 0;
 }catch(std::exception const&error){
  std::cerr<<error.what()<<'\n';if(stmt)sqlite3_finalize(stmt);if(db)sqlite3_close(db);
  try{report("failed");}catch(...){}return 1;
 }
}
