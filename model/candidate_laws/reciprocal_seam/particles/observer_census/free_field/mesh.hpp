#pragma once
// Extract the chart of observer 0 using only the reporting core.
// Face zero denotes censored data. It is never a physical face.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;
using Id = uint32_t;
using U64 = uint64_t;
using Byte = uint8_t;
constexpr Id missing=UINT32_MAX;
struct Arc { Id other,dart; };

void check(bool ok,const char* reason){
    if(!ok) throw runtime_error(reason);
}
template<class T> vector<T> readfile(const string &path,size_t n){
    ifstream f(path,ios::binary);
    vector<T> v(n);
    check(bool(f.read(reinterpret_cast<char*>(v.data()),n*sizeof(T))) && f.peek()==EOF,"array size");
    return v;
}
template<class T> void save(const string &path,const vector<T>&v){
    ofstream f(path,ios::binary);
    check(bool(f.write(reinterpret_cast<const char*>(v.data()),v.size()*sizeof(T))),"write failed");
}
struct Partition {
    vector<int> v;
    Partition(Id n):v(n,-1){}
    Id get(Id x){
        Id a=x;
        while(v[a]>=0) a=v[a];
        while(x!=a){Id y=v[x];v[x]=a;x=y;}
        return a;
    }
    void join(Id a,Id b){
        a=get(a); b=get(b);
        if(a==b)return;
        if(v[a]>v[b])swap(a,b);
        v[a]+=v[b];v[b]=a;
    }
};
