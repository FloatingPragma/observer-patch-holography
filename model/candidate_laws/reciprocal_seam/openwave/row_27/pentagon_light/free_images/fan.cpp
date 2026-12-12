// First moments of the registered c2 magnetic signal on an enrolled fan.
// Rows are concentric graph rings. Each sector has r sites on ring r.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

using Vec = std::vector<double>;

int main(int argc, char **argv) {
    if (argc != 5) return 1;
    int m = std::atoi(argv[1]), r = std::atoi(argv[2]);
    int b = std::atoi(argv[3]), steps = std::atoi(argv[4]);
    if ((m != 5 && m != 6) || b <= 0 || b >= r || r > 512 ||
        steps < 1 || steps > 4000) return 2;
    // A walk that touches ring R and ends by r+1 needs >= 2(R-r)-1 steps.
    const int R = r + steps / 2 + 3;
    const auto base = [m](int k){ return 1 + m * (k*(k-1)/2); };
    const auto at = [&](int k, int j){ return k ? base(k)+(j+m*k)%(m*k) : 0; };
    Vec f(base(R+1)), old(f.size());
    f[at(r,b)] = old[at(r,b)] = 1.0;
    std::cout << std::setprecision(17);
    // At t=0 the circulation amplitude f=1 gives B=0. The observed
    // magnetic sequence 3(f_n-f_{n-1}) obeys the same second order rule.
    for (int n=1; n<=steps; ++n) {
        double sum = 0;
        for(int j=0; j<m; ++j) sum+=f[at(1,j)];
        old[0] = 4*f[0]/3 - old[0] + (6.0/m)*sum/9;
        const int stop = std::min({R-1,r+n,r+1+steps-n});
        for (int k=1; k<=stop; ++k) {
            for (int l=0; l<m; ++l) {
                int i=base(k)+l*k, j=base(k-1)+l*(k-1), h=base(k+1)+l*(k+1);
                double s = f[at(k,l*k-1)] + f[at(k,l*k+1)] + f[at(k-1,l*(k-1))]
                         + f[at(k+1,l*(k+1)-1)] + f[h] + f[h+1];
                old[i] = 4*f[i]/3 - old[i] + s/9;
                for(int y=1; y<k-1; ++y) {
                    double near=f[i+y-1]+f[i+y+1]+f[j+y-1]+f[j+y]+f[h+y]+f[h+y+1];
                    old[i+y]=4*f[i+y]/3-old[i+y]+near/9;
                }
                if(k>1) {
                    int t=i+k-1;
                    double near=f[t-1]+f[at(k,(l+1)*k)]+f[j+k-2]+f[at(k-1,(l+1)*(k-1))]
                               +f[h+k-1]+f[h+k];
                    old[t]=4*f[t]/3-old[t]+near/9;
                }
            }
        }
        std::swap(f,old);
#ifdef MAGNETIC
        // Directly propagate the magnetic field after the first electric write.
        if (n == 1) {
            for (size_t i = 0; i < f.size(); ++i) {
                f[i] = 3*(f[i]-old[i]);
                old[i] = 0;
            }
        }
#endif
        for(int l=2; l<=m-3; ++l) {
            // Coordinates (r-y,y) at sector l. Sides begin at the first
            // outgoing spoke and turn counterclockwise through six ports.
            auto cell=[&](int x,int y) {
                int i=at(x+y,l*(x+y)+y);
#ifdef MAGNETIC
                std::cout << f[i] << ' ';
#else
                std::cout << 3*(f[i]-old[i]) << ' ';
#endif
            };
            int x=b,y=r-b;
            cell(x,y);cell(x+1,y);cell(x,y+1);cell(x-1,y+1);
            cell(x-1,y);cell(x,y-1);cell(x+1,y-1);
        }
        std::cout << '\n';
    }
}
