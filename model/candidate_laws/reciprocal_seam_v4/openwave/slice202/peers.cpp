// An independent outward breadth-first traversal. Resolve ties by the first
// native slot at the receiver, exactly as in its previous-version union.
#define main registered_primary_main
#include "coupled/coupled_run.cpp"
#undef main
#include <string>
#include <thread>

void histories(const std::string &dir, const std::string &out) {
    const Id n=std::size_t(std::ifstream(dir+"/core-mask.u8",std::ios::ate|std::ios::binary).tellg());
    if (!n || n>300000000) throw std::runtime_error("Unsupported owner count");
    auto keys=static_cast<const Key*>(mapped(dir+"/keys.u64", Key(n)*sizeof(Key)));
    auto links=static_cast<const Neighbours*>(mapped(dir+"/neighbors.u32", Key(n)*sizeof(Neighbours)));
    auto rows=static_cast<const Byte*>(mapped(dir+"/rows.u8",Key(n)*width));
    auto core=static_cast<const Byte*>(mapped(dir+"/core-mask.u8",n));
    const std::vector<Key> targets{1597151118,1597151106,1597151119,1597151113,1565594273,1565594284,1565594275};
    auto locate=[&](Key k) -> Id {
        Id i=std::lower_bound(keys,keys+n,k)-keys;
        if (i>=n || keys[i]!=k || !core[i]) throw std::runtime_error("Receiver absent");
        return i;
    };
    auto measure=[&](Key home){
        Id root=locate(home),first_halo=missing;
        std::vector<Id> distance(n,missing), queue;
        queue.reserve(n);
        queue.push_back(root);
        distance[root]=0;
        std::vector<Byte> ingress(n,255);
        ingress[root]=3;
        for (size_t j=0; j<queue.size(); ++j) {
            Id i=queue[j],d=distance[i];
            if (d>=first_halo) break;
            const Byte *row=rows+Key(i)*width;
            if (row[47]!=1) throw std::runtime_error("Uncertified");
            for (unsigned s=0; s<3; ++s) if ((row[4+s]>>4)!=3) {
                Id y=links[i][s];
                if (y>=n) throw std::runtime_error("Missing peer");
                if (!core[y]) {first_halo=std::min(first_halo,d+1);continue;}
                if (distance[y]!=missing) continue;
                queue.push_back(y);
                distance[y]=d+1;
                ingress[y]=i==root?Byte(s):ingress[i];
            }
        }
        std::string stem=out+"/"+std::to_string(home);
        std::ofstream journal(stem+".bin",std::ios::binary), counts(stem+".tsv"), receipts(stem+".csv");
        if (first_halo==missing) throw std::runtime_error("No horizon");
        std::vector<std::array<Id,12>> hist(first_halo);
        for (Id i=0;i<n;++i) {
            Id d=distance[i];
            if (d>=first_halo) continue;
            unsigned phase=rows[Key(i)*width];
            if (phase>2 || ingress[i]>3) throw std::runtime_error("Reading");
            Byte code=Byte(4*ingress[i]+phase);
            ++hist[d][3*ingress[i]+phase];
            journal.write(reinterpret_cast<const char*>(keys+i),8);
            journal.write(reinterpret_cast<const char*>(&d),4);
            journal.put(char(code));
        }
        for(Id d=0; d<first_halo; ++d){
            counts<<d;
            for (auto val:hist[d]) counts<<'\t'<<val;
            counts<<'\n';
        }
        for (Key k:targets) {
            Id i=locate(k);
            if(distance[i]>=first_halo) throw std::runtime_error("No shared receipt");
            receipts<<home<<','<<k<<','<<distance[i]<<','<<int(ingress[i])<<','<<int(rows[Key(i)*width])<<'\n';
        }
        journal.close(); counts.close(); receipts.close();
        if (!journal || !counts || !receipts) throw std::runtime_error("Output failed");
    };
    std::vector<std::thread> pool;
    for (Key k:targets) pool.emplace_back(measure,k);
    for (auto &t:pool) t.join();
}

int main(int argc,char **argv){
    if (argc!=3) return 1;
    histories(argv[1],argv[2]);
}
