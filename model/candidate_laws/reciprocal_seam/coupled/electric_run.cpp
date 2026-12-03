// Sharp electric pointers on the actual settled primary comparisons and booked
// sibling exchanges. All measurements here share a single reference and shot.
#include <algorithm>
#include <array>
#include <memory>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#ifdef __APPLE__
#include <CommonCrypto/CommonDigest.h>
#else
#include <openssl/sha.h>
#endif

using Id = uint32_t;
using Word = uint64_t;
using Row = std::array<uint8_t,48>;
using Neighbours = std::array<Id,3>;
using Slots = std::array<uint8_t,3>;
using Electric = std::array<int8_t,8>;
constexpr Id exterior = UINT32_MAX;
constexpr int8_t absent = -128;

template<typename T>
class FileMap {
    T *ptr;
    size_t bytes;
public:
    FileMap(const std::string &name, size_t count, bool output=false): bytes(count*sizeof(T)){
        int fd=open(name.c_str(),output ? O_CREAT|O_EXCL|O_RDWR : O_RDONLY,0644);
        if(fd<0) throw std::runtime_error(name+": "+strerror(errno));
        struct stat statbuf;
        if((output && ftruncate(fd,bytes)!=0) || fstat(fd,&statbuf)!=0 || size_t(statbuf.st_size)!=bytes){
            close(fd);throw std::runtime_error("Incorrect file size: "+name);
        }
        void *p=mmap(nullptr,bytes,output?PROT_READ|PROT_WRITE:PROT_READ,output?MAP_SHARED:MAP_PRIVATE,fd,0);
        close(fd);
        if(p==MAP_FAILED) throw std::runtime_error("Cannot map "+name);
        ptr=static_cast<T*>(p);
    }
    FileMap(const FileMap&)=delete;
    ~FileMap(){munmap(ptr,bytes);}
    T& operator[](Id i) const{return ptr[i];}
    void flush(){if(msync(ptr,bytes,MS_SYNC)!=0)throw std::runtime_error("Cannot flush electric output");}
};

void little64(uint8_t *target, Word value){
    for(unsigned j=0;j<8;++j)target[j]=uint8_t(value>>(8*j));
}

// The label, including its NUL terminator, and little-endian tuple are identical
// to electric.sharp_readings. The hash uses the two stable native offset keys.
template<size_t N>
uint8_t draw(const char (&domain)[N], Word seed, Word shot, Word a, Word b){
    std::array<uint8_t,N+32> input;
    memcpy(input.data(),domain,N);
    little64(input.data()+N,seed);little64(input.data()+N+8,shot);
    little64(input.data()+N+16,a);little64(input.data()+N+24,b);
    std::array<uint8_t,32> result;
#ifdef __APPLE__
    CC_SHA256(input.data(),input.size(),result.data());
#else
    SHA256(input.data(),input.size(),result.data());
#endif
    return result[0];
}

int8_t single_charge(Word seed, Word shot, Word key, const std::array<int,7>& charge){
    // A separate basis read of the data half of the maximally entangled
    // five-level preparation. Its five outcomes are equiprobable.
    for(Word trial=0;;++trial){
        uint8_t byte=draw("reciprocal-seam-electric-stock",seed,shot,key,trial);
        if(byte<255) return charge[1+byte%5];
    }
}

int main(int argc, char**argv) try {
    if(argc!=8)throw std::runtime_error("usage: electric_run geometry owners keys|implicit seed shot charges.bin output");
    const std::string folder=std::string(argv[1])+"/";
    const Word count=std::stoull(argv[2]), seed=std::stoull(argv[4]), shot=std::stoull(argv[5]);
    if(count==0 || count>=exterior)throw std::runtime_error("Unsupported owner count");
    uint16_t one=1;
    if(*reinterpret_cast<uint8_t*>(&one)!=1)throw std::runtime_error("Little-endian arrays required");
    const Id n=static_cast<Id>(count);
    FileMap<Row> rows(folder+"rows.u8",n);
    FileMap<Neighbours> neighbours(folder+"neighbors.u32",n);
    FileMap<Slots> reverse(folder+"reverse.u8",n);
    FileMap<Electric> output(argv[7],n,true);
    std::unique_ptr<FileMap<Word>> keys;
    if(std::string(argv[3])!="implicit") keys=std::make_unique<FileMap<Word>>(argv[3],n);
    auto key=[&](Id i){return keys?(*keys)[i]:Word(i);};
    std::array<int,7> charge;
    std::ifstream calibrated(argv[6],std::ios::binary);
    for(auto& q:charge){q=static_cast<int8_t>(calibrated.get());}
    if(!calibrated || calibrated.peek()!=EOF || charge[4]!=0 || charge[5]!=charge[6] || charge[0]!=0)
        throw std::runtime_error("Unexpected seven-stock electric calibration");
    Word strict_ends=0, moving_strict_ends=0, quiet_ends=0, abstentions=0, booked=0, charged_bookings=0;
    for(Id owner=0;owner<n;++owner){
        const Row& material=rows[owner];
        Electric& r=output[owner];
        r.fill(absent);
        if(material[0]>2 || (keys && owner && key(owner-1)>=key(owner)))
            throw std::runtime_error("Invalid preparation or native address ordering");
        r[5]=material[0]==1?single_charge(seed,shot,key(owner),charge):charge[material[0]==2?6:0];
        r[6]=r[5];
        unsigned strict_slots=0;
        for(unsigned s=0;s<3;++s){
            Id peer=neighbours[owner][s];unsigned back=reverse[owner][s];
            uint8_t receipt=material[4+s];
            if(peer==exterior){
                if(receipt!=255)throw std::runtime_error("Exterior seam has a material receipt");
                continue;
            }
            if(peer>=n || peer==owner || back>=3 || neighbours[peer][back]!=owner || reverse[peer][back]!=s)
                throw std::runtime_error("Nonreciprocal native seam");
            uint8_t other=rows[peer][4+back];
            unsigned status=receipt>>4, left=receipt&3, right=(receipt>>2)&3;
            bool enrolled=(material[7]&(1u<<s)) && (rows[peer][7]&(1u<<back));
            if((other>>4)!=status || (other&3)!=right || ((other>>2)&3)!=left || status>3 || status==2
               || enrolled!=(status!=3))throw std::runtime_error("Material endpoints disagree");
            if(status==3){++abstentions;continue;}
            if(status==0){r[s]=0;++quiet_ends;continue;}
            if(++strict_slots>1 || left!=material[0] || !((left==0 && right==2)||(left==2 && right==0)))
                throw std::runtime_error("Invalid strict formation");
            ++strict_ends;
            Word a=key(owner),b=key(peer);
            unsigned outcome=(draw("reciprocal-seam-electric",seed,shot,std::min(a,b),std::max(a,b))&1) ^ (a>b);
            int before=charge[left==2?6:0];
            int after=charge[outcome?4:5]; // sorted weak charge alternatives, lower first
            r[s]=after-before;r[6]=after;
            moving_strict_ends+=(r[s]!=0);
        }
    }
    for(Id owner=0;owner<n;++owner){
        const Row& row=rows[owner];
        int divergence=0;
        for(unsigned s=0;s<3;++s){
            int8_t flux=output[owner][s];
            if(flux==absent)continue;
            Id peer=neighbours[owner][s];unsigned t=reverse[owner][s];
            if(output[peer][t]!=-flux)throw std::runtime_error("Electric copies disagree");
            divergence+=flux;
        }
        if(divergence!=output[owner][6]-output[owner][5])throw std::runtime_error("Primary Gauss residual changed");
        if(row[22]!=1)continue;
        unsigned s=row[23];
        if(s>=3)throw std::runtime_error("Invalid booked slot");
        Id peer=neighbours[owner][s];unsigned t=reverse[owner][s];
        Electric& a=output[owner];Electric& b=output[peer];
        if(a[7]!=absent || b[7]!=absent || a[s]==absent || b[t]==absent || b[t]!=-a[s])
            throw std::runtime_error("Booked exchange not reciprocal or not exclusive");
        int transferred=b[6]-a[6];
        a[3]=a[s]+transferred;b[3]=b[t]-transferred;
        a[4]=a[3]-transferred;b[4]=b[3]+transferred;
        if(a[4]!=a[s] || b[4]!=b[t] || a[3]!=-b[3])throw std::runtime_error("Booked Gauss or inverse mismatch");
        a[7]=s;b[7]=t;
        ++booked;charged_bookings+=(transferred!=0);
    }
    if((strict_ends|moving_strict_ends|quiet_ends|abstentions)&1)throw std::runtime_error("Unpaired counts");
    output.flush();
    std::cout<<"{\"strict_seams\":"<<strict_ends/2<<",\"nonzero_strict_seams\":"<<moving_strict_ends/2
             <<",\"quiet_seams\":"<<quiet_ends/2<<",\"abstained_seams\":"<<abstentions/2
             <<",\"booked_swaps\":"<<booked<<",\"nonzero_booked_transfers\":"<<charged_bookings<<"}\n";
    return 0;
} catch(const std::exception& e){std::cerr<<"electric_run: "<<e.what()<<"\n";return 1;}
