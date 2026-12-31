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
struct Value {
    int tax;
    i64 count, total;
    string_view rank, name;
    int nulls;
    bool same(const Value& v) const {
        return count==v.count && total==v.total && rank==v.rank && name==v.name && nulls==v.nulls;
    }
};

// A worker retains only the open accession between Arrow batches. The Python
// side copies finished vectors before the next call invalidates the pointers.
struct Output {
    vector<int32_t> offset{0}, tax;
    vector<i64> count, sum;
    vector<pair<i64,int>> hits;
    int limit;
    void clear() {
        offset.resize(1); tax.clear(); count.clear(); sum.clear();
    }
    void emit(bool invalid) {
        if(invalid) hits.clear();
        if(hits.size()>size_t(limit)) {
            nth_element(hits.begin(),hits.begin()+limit,hits.end());
            hits.resize(limit);
        }
        sort(hits.begin(),hits.end()); // Negative count then original TaxID.
        i64 total=0;
        for(auto [neg,t]:hits) {
            if(total>numeric_limits<i64>::max()+neg) throw overflow_error("count sum");
            total-=neg;
            tax.push_back(t); count.push_back(-neg);
        }
        if(count.size()>INT32_MAX) throw overflow_error("list offsets");
        offset.push_back(count.size());
        sum.push_back(total);
        hits.clear();
    }
};

struct View {
    const int32_t *offset, *tax;
    const i64 *count, *sum;
};
struct Block {
    i64 rows;
    const int32_t *offset;
    const char* names;
    const uint8_t* invalid;
    View group[5];
};
struct Reducer {
    const uint8_t* lineage;
    int n;
    string acc, names;
    vector<int32_t> offsets{0};
    vector<uint8_t> invalids;
    vector<int> index;
    unordered_map<int,int> unknown;
    vector<Value> records;
    deque<string> saved;
    array<Output,5> groups;
    bool invalid=false;
    i64 duplicates=0, outside=0, missing=0;
    Reducer(const uint8_t* map,int size,const int* limits):lineage(map),n(size),index(size,-1) {
        for(int i=0;i<5;++i) groups[i].limit=limits[i];
    }
    void finish() {
        if(acc.empty()) return;
        names+=acc;
        if(names.size()>INT32_MAX) throw overflow_error("accession offsets");
        offsets.push_back(names.size());
        invalids.push_back(invalid);
        for(auto& g:groups) g.emit(invalid);
        for(const auto& v:records) if(v.tax<n) index[v.tax]=-1;
        records.clear(); unknown.clear(); saved.clear(); invalid=false;
    }
    void consume(const Array* a,i64 size,Block& block) {
        offsets.resize(1); names.clear(); invalids.clear();
        for(auto& g:groups) g.clear();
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
            groups[0].hits.emplace_back(-c,t); // Include even unresolved taxa globally.
            int root=t<n?lineage[t]:0;
            if(root>0 && root<=4) groups[root].hits.emplace_back(-c,t);
            else if(root==0) ++missing;
            else ++outside;
        }
        if(!a) finish();
        deque<string> hold;
        for(auto& v:records) {
            hold.emplace_back(v.rank);v.rank=hold.back();
            hold.emplace_back(v.name);v.name=hold.back();
        }
        saved.swap(hold);
        block.rows=invalids.size();
        block.offset=offsets.data(); block.names=names.data(); block.invalid=invalids.data();
        for(int i=0;i<5;++i) {
            auto& g=groups[i];
            block.group[i]={g.offset.data(),g.tax.data(),g.count.data(),g.sum.data()};
        }
    }
};
static thread_local string error;
extern "C" {
const char* failure(){return error.c_str();}
Reducer* create(const uint8_t* map,int n,const int* limits) {
    try{return new Reducer(map,n,limits);}
    catch(const exception& e){error=e.what();return nullptr;}
}
int feed(Reducer* w,const Array* a,i64 size,Block* b) {
    try{w->consume(a,size,*b);return 0;}
    catch(const exception& e){error=e.what();return -1;}
}
void release(Reducer* w,i64* stats) {
    stats[0]=w->duplicates;stats[1]=w->outside;stats[2]=w->missing;
    delete w;
}
}
