// Streaming reduction of accession-ordered STAT batches. Only one run is open per worker.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <deque>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>
using namespace std;
using i64 = int64_t;
using u32 = uint32_t;

struct Array {
    const uint8_t *valid;
    const void *values;
    const char *text;
    i64 offset;
    bool missing(i64 i) const {
        i += offset;
        return valid && !(valid[i/8] & (1 << (i%8)));
    }
    template<class T> T get(i64 i) const {return static_cast<const T*>(values)[i+offset];}
    string_view str(i64 i) const {
        if (missing(i)) return {};
        auto start=get<int32_t>(i);
        return {text+start, size_t(get<int32_t>(i+1)-start)};
    }
};
struct Raw {
    u32 tax, local_position; // local run ordinal in upper 24 bits, position/status in lower 8
    i64 count;
    double fraction;
};
static_assert(sizeof(Raw)==24);
struct Value {
    int tax;
    i64 count, total;
    string_view rank, name;
    int nulls;
    bool same(const Value& v) const {
        return count==v.count && total==v.total && rank==v.rank && name==v.name && nulls==v.nulls;
    }
};
struct Group {
    ofstream out;
    vector<Raw> buffer;
    vector<pair<i64,int>> positive;
    i64 total=0, usable=0, retained=0, passed=0, rows=0;
    long double mass=0;
    int k=0;
    void flush() {
        out.write(reinterpret_cast<const char*>(buffer.data()),buffer.size()*sizeof(Raw));
        buffer.clear();
    }
    void emit(u32 id,bool invalid) {
        const u32 base=id<<8;
        if (invalid || !total) {
            // Null taxon sorts last. Code 0 is empty, 255 is invalid.
            buffer.push_back({0,base+(invalid?255u:0u),0,0.0});
            ++rows;
        } else {
            auto& v=positive;
            if (v.size()>size_t(k)) {
                nth_element(v.begin(),v.begin()+k,v.end());
                v.resize(k);
            }
            sort(v.begin(),v.end());
            i64 denom=0;
            for(auto p:v) denom-=p.first;
            ++usable;
            mass+=static_cast<long double>(denom)/total;
            passed+=(__int128(denom)*100 >= __int128(total)*95);
            u32 pos=0;
            for(auto p:v) buffer.push_back({u32(p.second),base+(++pos),-p.first,double(-p.first)/denom});
            rows+=pos;
            retained+=pos;
        }
        if (buffer.size()>=65536) flush();
        positive.clear();
        total=0;
    }
};
struct Worker {
    const uint8_t *lineage;
    int n;
    string prefix, acc;
    ofstream ids;
    vector<int> index;
    unordered_map<int,int> unknown;
    vector<Value> records;
    deque<string> saved;
    array<Group,4> groups;
    bool invalid=false;
    u32 runs=0;
    i64 duplicates=0, bad=0, outside=0, missing=0;
    Worker(const uint8_t* map,int size,const int* limits,const char* dest):
        lineage(map),n(size),prefix(dest),index(size,-1) {
        ids.exceptions(ios::failbit|ios::badbit);
        ids.open(prefix+".ids");
        for(int i=0;i<4;++i) {
            auto& g=groups[i];g.k=limits[i];
            g.out.exceptions(ios::failbit|ios::badbit);
            g.out.open(prefix+"."+to_string(i)+".bin",ios::binary);
        }
    }
    void finish() {
        if (acc.empty()) return;
        if (runs>=16777216) throw runtime_error("worker needs a smaller accession range");
        ids<<acc<<'\n';
        if(invalid) ++bad;
        for(auto& g:groups) g.emit(runs,invalid);
        ++runs;
        for(const auto& v:records) if (v.tax<n) index[v.tax]=-1;
        records.clear();unknown.clear();saved.clear();invalid=false;
    }
    void consume(const Array* a,i64 size) {
        for(i64 i=0;i<size;++i) {
            auto key=a[0].str(i);
            if (key!=acc) {
                if (key.empty() || key<acc) throw runtime_error("accession order");
                finish();
                acc.assign(key);
            } else if (key.empty()) throw runtime_error("empty accession");
            int t=a[1].get<int32_t>(i);
            i64 c=a[4].get<i64>(i);
            if(a[1].missing(i)||a[4].missing(i)||t<=0||c<0) {invalid=true;continue;}
            Value v{t,c,a[5].missing(i)?0:a[5].get<i64>(i),a[2].str(i),a[3].str(i),
                    a[2].missing(i)+2*a[3].missing(i)+4*a[5].missing(i)};
            int& slot=t<n?index[t]:unknown.try_emplace(t,-1).first->second;
            if(slot>=0) {
                if(!records[slot].same(v)) invalid=true;
                else ++duplicates;
                continue;
            }
            slot=records.size();records.push_back(v);
            if (!c) continue;
            int group=t<n?lineage[t]:0;
            if(group<1 || group>4) {
                if (group==0) ++missing; else ++outside;
                continue;
            }
            auto& g=groups[group-1];
            if(g.total>numeric_limits<i64>::max()-c) throw overflow_error("self_count sum");
            g.total+=c;g.positive.emplace_back(-c,t);
        }
        // Borrowed Arrow string buffers expire on return. Retain only the open run.
        deque<string> hold;
        for(auto& v:records) {
            hold.emplace_back(v.rank);v.rank=hold.back();
            hold.emplace_back(v.name);v.name=hold.back();
        }
        saved.swap(hold);
    }
    void close(i64* counts,double* mass) {
        finish();ids.close();
        counts[0]=runs;counts[1]=bad;counts[2]=duplicates;counts[3]=outside;counts[4]=missing;
        for(int i=0;i<4;++i) {
            auto& g=groups[i];g.flush();g.out.close();
            counts[5+4*i]=g.rows;counts[6+4*i]=g.usable;
            counts[7+4*i]=g.retained;counts[8+4*i]=g.passed;
            mass[i]=g.mass;
        }
    }
};
static thread_local string error;
extern "C" {
const char* failure(){return error.c_str();}
Worker* create(const uint8_t* map,int size,const int* limits,const char* dest) {
    try{return new Worker(map,size,limits,dest);}
    catch(const exception& e){error=e.what();return nullptr;}
}
int feed(Worker* w,const Array* a,i64 size) {
    try{w->consume(a,size);return 0;}
    catch(const exception& e){error=e.what();return -1;}
}
int close_worker(Worker* w,i64* stats,double* mass){
    try{w->close(stats,mass);delete w;return 0;}
    catch(const exception& e){error=e.what();delete w;return -1;}
}
}

// Per-shard histogram and validation in original accession order. A profile
// may span any number of input buffers, so retain the last run's state.
#include <cmath>
struct Check {
    i64 next=0, ok=0, bad=0, rows=0;
    i64 last_count=0;
    int last_tax=0, position=0;
    double sum=0;
    void finish() const {
        if(position && std::abs(sum-1)>1e-12)
            throw runtime_error("fractions do not sum to one");
    }
    void update(const Raw* buf, i64 size, const uint8_t* map, int ntax, int group, int k, i64* counts) {
        for(i64 i=0;i<size;++i) {
            const Raw& r=buf[i];
            int pos=r.local_position&255;
            i64 run=r.local_position>>8;
            if (run==next) {
                finish();++next;position=0;sum=0;
                if (pos==1) ++ok;
                if (pos==255) ++bad;
            } else if(run!=next-1 || !position) throw runtime_error("run ID order");
            if(!r.tax) {
                if(position || (pos!=0 && pos!=255) || r.count || r.fraction)
                    throw runtime_error("invalid sentinel");
            } else {
                if(r.tax>=u32(ntax) || map[r.tax]!=group || pos!=position+1 || pos>k
                        || r.count<=0 || !(r.fraction>0 && r.fraction<=1))
                    throw runtime_error("invalid posting");
                if(position && (last_count<r.count || (last_count==r.count && last_tax>=int(r.tax))))
                    throw runtime_error("incorrect rank");
                last_count=r.count;last_tax=r.tax;position=pos;sum+=r.fraction;
            }
            ++counts[r.tax];++rows;
        }
    }
};
extern "C" {
Check* checker() {return new Check;}
int check_chunk(Check* state,const Raw* buf,i64 size,const uint8_t* map,int ntax,int g,int k,i64* h){
    try{state->update(buf,size,map,ntax,g,k,h);return 0;}
    catch(const exception& e){error=e.what();return -1;}
}
int check_end(Check* state,i64* numbers){
    try{
        state->finish();
        numbers[0]=state->next;numbers[1]=state->ok;numbers[2]=state->bad;numbers[3]=state->rows;
        delete state;return 0;
    }catch(const exception& e){error=e.what();delete state;return -1;}
}
// A counting sort preserves ascending accession order within each taxon.
// The top byte of the sort key holds the position, including sentinel codes.
int scatter(const Raw* src,i64 n,Raw* dst,i64* cursor,const i64* ends,int ntax,u32 base){
    for(i64 i=0;i<n;++i) {
        Raw row=src[i];
        u32 t=row.tax;
        if(t>=u32(ntax) || t>=16777216 || cursor[t]>=ends[t])return -1;
        row.tax |= (row.local_position&255)<<24;
        row.local_position = base + (row.local_position>>8);
        dst[cursor[t]++]=row;
    }
    return 0;
}
}
