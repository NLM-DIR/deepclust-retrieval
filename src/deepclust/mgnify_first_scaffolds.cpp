// First-occurrence scaffold extraction: one ordered source scan, one presence bit/ID.
#include <arrow/api.h>
#include <arrow/compute/api.h>
#include <arrow/compute/initialize.h>
#include <arrow/io/api.h>
#include <arrow/util/thread_pool.h>
#include <parquet/arrow/reader.h>
#include <parquet/arrow/writer.h>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <vector>
#include <sys/resource.h>
#include <sys/file.h>
#include <fcntl.h>
#include <unistd.h>

template<class T> T check(arrow::Result<T> r) {
    if(!r.ok()) throw std::runtime_error(r.status().ToString());
    return std::move(r).ValueOrDie();
}
void check(arrow::Status s) {if(!s.ok()) throw std::runtime_error(s.ToString());}

int main(int argc,char**argv) {
    // All runtime settings are supplied by the caller/configuration.
    if(argc!=12 && argc!=13) {
        std::cerr<<"INPUT OUTPUT STATUS MIN_ID MAX_ID THREADS BATCH_ROWS OUTPUT_GROUP_ROWS ZSTD_LEVEL PROGRESS_SECONDS SOURCE_GROUP_LIMIT(0=all) [PROTEIN_LINKS_OUTPUT]\n";
        return 2;
    }
    std::string output=argv[2], status=argv[3], partial=output+".partial";
    std::string links=argc==13?argv[12]:"", links_partial=links+".partial";
    int lock=-1;
    uint64_t rows=0, emitted=0, batches=0, bitmap_bytes=0;
    auto start=std::chrono::steady_clock::now(), last=start;
    auto report=[&](const char*state) {
        struct rusage usage;getrusage(RUSAGE_SELF,&usage);
        std::string json="{\"state\":\""+std::string(state)+"\",\"source_rows_processed\":"+std::to_string(rows)+
            ",\"unique_scaffolds_written\":"+std::to_string(emitted)+
            ",\"duplicate_rows_skipped\":"+std::to_string(rows-emitted)+
            ",\"protein_link_rows_written\":"+std::to_string(links.empty()?0:rows)+
            ",\"batches\":"+std::to_string(batches)+",\"bitmap_bytes\":"+std::to_string(bitmap_bytes)+
            ",\"peak_rss_bytes\":"+std::to_string(uint64_t(usage.ru_maxrss)*1024)+
            ",\"output_bytes\":"+std::to_string(std::filesystem::exists(partial)?std::filesystem::file_size(partial):
                (std::filesystem::exists(output)?std::filesystem::file_size(output):0))+
            ",\"seconds\":"+std::to_string(std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count())+"}";
        {std::ofstream out(status+".tmp");out.exceptions(std::ios::failbit|std::ios::badbit);out<<json<<'\n';}
        std::filesystem::rename(status+".tmp",status);std::cout<<json<<std::endl;
    };
    try {
        const int64_t minimum=std::stoll(argv[4]),maximum=std::stoll(argv[5]);
        int threads=std::stoi(argv[6]), batch_rows=std::stoi(argv[7]), output_rows=std::stoi(argv[8]);
        int compression=std::stoi(argv[9]), interval=std::stoi(argv[10]), limit=std::stoi(argv[11]);
        if(minimum<0 || maximum<minimum || threads<1 || batch_rows<1 || output_rows<1 || interval<1 || limit<0)
            throw std::runtime_error("Invalid configuration");
        lock=open((output+".lock").c_str(),O_CREAT|O_RDWR,0664);
        if(lock<0 || flock(lock,LOCK_EX|LOCK_NB)) throw std::runtime_error("Build is already locked");
        if(std::filesystem::exists(output)||std::filesystem::exists(partial)||
           (!links.empty() && (std::filesystem::exists(links)||std::filesystem::exists(links_partial))))
            throw std::runtime_error("Output/partial already exists; explicit cleanup required");
        check(arrow::SetCpuThreadPoolCapacity(threads));check(arrow::compute::Initialize());
        std::vector<uint64_t> seen((uint64_t(maximum-minimum)+64)/64,0);
        bitmap_bytes=seen.size()*sizeof(uint64_t);
        auto input=check(arrow::io::ReadableFile::Open(argv[1]));
        parquet::ArrowReaderProperties reader_properties;
        // Arrow defaults to caching requested file ranges. Do not retain a whole
        // release's compressed columns during a sequential multi-billion-row scan.
        reader_properties.set_pre_buffer(false);
        parquet::arrow::FileReaderBuilder reader_builder;
        check(reader_builder.Open(input));reader_builder.properties(reader_properties);
        auto reader=check(reader_builder.Build());
        reader->set_use_threads(threads>1);reader->set_batch_size(batch_rows);
        std::shared_ptr<arrow::Schema> schema;check(reader->GetSchema(&schema));
        std::vector<int> columns;
        for(auto name:{"contig_id","contig_name","contig_length","assembly_accession","pipeline_version"}) {
            int column=schema->GetFieldIndex(name);if(column<0)throw std::runtime_error("Missing source field");
            columns.push_back(column);
        }
        if(!links.empty()) {
            int protein_column=schema->GetFieldIndex("protein_id");
            if(protein_column<0||schema->field(protein_column)->type()->id()!=arrow::Type::INT64)
                throw std::runtime_error("protein_id must be int64");
            columns.push_back(protein_column);
        }
        if(schema->field(columns[0])->type()->id()!=arrow::Type::INT64)throw std::runtime_error("contig_id must be int64");
        int group_count=reader->num_row_groups();
        if(limit>group_count)throw std::runtime_error("Source group limit exceeds source");
        if(limit)group_count=limit;
        std::vector<int> groups(group_count);std::iota(groups.begin(),groups.end(),0);
        auto stream=check(reader->GetRecordBatchReader(groups,columns));
        // Parquet returns selected fields in source order, independent of requested order.
        int id_column=stream->schema()->GetFieldIndex("contig_id");
        int protein_column=stream->schema()->GetFieldIndex("protein_id");
        std::vector<int> scaffold_columns;
        std::vector<std::shared_ptr<arrow::Field>> scaffold_fields;
        for(auto name:{"contig_id","contig_name","contig_length","assembly_accession","pipeline_version"}) {
            int column=stream->schema()->GetFieldIndex(name);scaffold_columns.push_back(column);
            scaffold_fields.push_back(stream->schema()->field(column));
        }
        auto sink=check(arrow::io::FileOutputStream::Open(partial));
        parquet::WriterProperties::Builder properties;
        properties.compression(parquet::Compression::ZSTD)->compression_level(compression)->disable_dictionary()
            ->max_row_group_length(output_rows);
        properties.encoding("contig_id",parquet::Encoding::DELTA_BINARY_PACKED);
        properties.encoding("contig_name",parquet::Encoding::DELTA_BYTE_ARRAY);
        properties.encoding("contig_length",parquet::Encoding::DELTA_BINARY_PACKED);
        properties.encoding("assembly_accession",parquet::Encoding::DELTA_BYTE_ARRAY);
        parquet::ArrowWriterProperties::Builder arrow_properties;
        arrow_properties.store_schema()->set_use_threads(threads>1);
        auto writer=check(parquet::arrow::FileWriter::Open(*arrow::schema(scaffold_fields),arrow::default_memory_pool(),sink,
                         properties.build(),arrow_properties.build()));
        std::shared_ptr<arrow::io::FileOutputStream> link_sink;
        std::unique_ptr<parquet::arrow::FileWriter> link_writer;
        if(!links.empty()) {
            link_sink=check(arrow::io::FileOutputStream::Open(links_partial));
            parquet::WriterProperties::Builder link_properties;
            link_properties.compression(parquet::Compression::ZSTD)->compression_level(compression)
                ->disable_dictionary()->max_row_group_length(output_rows)->encoding(parquet::Encoding::DELTA_BINARY_PACKED);
            auto link_schema=arrow::schema({stream->schema()->field(protein_column),stream->schema()->field(id_column)});
            link_writer=check(parquet::arrow::FileWriter::Open(*link_schema,arrow::default_memory_pool(),link_sink,
                              link_properties.build(),arrow_properties.build()));
        }
        std::shared_ptr<arrow::RecordBatch> batch;
        report("scanning");
        while(true) {
            check(stream->ReadNext(&batch));if(!batch)break;
            auto ids=std::static_pointer_cast<arrow::Int64Array>(batch->column(id_column));
            if(ids->null_count())throw std::runtime_error("Null contig ID");
            if(link_writer) {
                auto proteins=std::static_pointer_cast<arrow::Int64Array>(batch->column(protein_column));
                if(proteins->null_count())throw std::runtime_error("Null protein ID");
                for(int64_t i=0;i<proteins->length();++i)if(proteins->Value(i)<0)throw std::runtime_error("Negative protein ID");
                check(link_writer->WriteRecordBatch(*check(batch->SelectColumns({protein_column,id_column}))));
            }
            arrow::UInt32Builder positions;check(positions.Reserve(batch->num_rows()));
            for(int64_t i=0;i<ids->length();++i) {
                int64_t value=ids->Value(i);
                if(value<minimum||value>maximum)throw std::runtime_error("Contig ID outside configured footer range");
                uint64_t offset=uint64_t(value-minimum),mask=uint64_t(1)<<(offset%64);
                auto& word=seen[offset/64];
                if(!(word&mask)){word|=mask;positions.UnsafeAppend(uint32_t(i));}
            }
            auto selected=check(positions.Finish());
            if(selected->length()) {
                auto scaffold_batch=check(batch->SelectColumns(scaffold_columns));
                auto filtered=check(arrow::compute::Take(arrow::Datum(scaffold_batch),arrow::Datum(selected))).record_batch();
                check(writer->WriteRecordBatch(*filtered));emitted+=selected->length();
            }
            rows+=batch->num_rows();++batches;
            auto current=std::chrono::steady_clock::now();
            if(std::chrono::duration<double>(current-last).count()>=interval){report("scanning");last=current;}
        }
        check(writer->Close());check(sink->Close());
        if(link_writer){check(link_writer->Close());check(link_sink->Close());
            if(uint64_t(link_writer->metadata()->num_rows())!=rows)throw std::runtime_error("Protein link row count disagreement");}
        uint64_t unique=0;for(auto word:seen)unique+=__builtin_popcountll(word);
        if(unique!=emitted || uint64_t(writer->metadata()->num_rows())!=emitted)
            throw std::runtime_error("Bitmap/output row count disagreement");
        std::filesystem::rename(partial,output);
        if(link_writer)std::filesystem::rename(links_partial,links);
        report("complete");close(lock);return 0;
    } catch(std::exception const&error) {
        std::cerr<<error.what()<<'\n';try{report("failed");}catch(...){}
        if(lock>=0)close(lock);return 1;
    }
}
