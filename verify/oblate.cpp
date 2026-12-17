#include <algorithm>
#include <cassert>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
#ifndef MESH
#define MESH 8
#endif
constexpr Int grid=MESH, unit=1024, scale=Int(1)<<28;
constexpr Int base=scale/(grid*grid);

struct Angular {
    std::vector<Int> diag, square;
    Angular(Int focus,Int mode,int parity,Int limit) {
        Int force=focus*focus*(unit/(grid*grid));
        for (Int degree=mode+parity; ; degree+=2) {
            Int den=(2*degree-1)*(2*degree+3);
            Int num=2*(degree*(degree+1)+mode*mode-1);
            Int value=degree*(degree+1)*unit+force*num/den;
            diag.push_back(value);
            Int link=0;
            if (degree>=mode+2) {
                Wide numerator=Wide(force)*force*(degree*degree-mode*mode)*((degree-1)*(degree-1)-mode*mode);
                Int denominator=(2*degree-3)*(2*degree-1)*(2*degree-1)*(2*degree+1);
                link=Int(numerator/denominator);
            }
            square.push_back(link);
            if ((degree+2)*(degree+3)*unit>=limit+force/2) {
                diag.back()-=force/2;
                break;
            }
        }
    }

    int count(Int energy) const {
        Int pivot=diag[0]-energy;
        if (!pivot) pivot=-1;
        int sum=pivot<0;
        for (size_t index=1; index<diag.size(); ++index) {
            pivot=diag[index]-energy-square[index]/pivot-1;
            if (!pivot) pivot=-1;
            sum+=pivot<0;
        }
        return sum;
    }

    int lower(Int energy, int rank) const {
        Int low=0,high=energy;
        while (high-low>8) {
            Int mid=(high+low)/2;
            if (count(mid)<=rank) low=mid;
            else high=mid;
        }
        return int(low);
    }
};

struct Counts {
    std::vector<Int> dir,neu;
    Int focus;
    explicit Counts(int size,Int focal) : dir(size+1),neu(size+1),focus(focal) {}

    template<bool upper>
    void radial(Int lambda,Int mode,int parity) {
        Int square=focus*focus;
        Int factor=(mode*mode-1)*square;
        Int prev=0,link=0,pivot=1,total=0;
        bool fixed=parity;
        Int term=lambda*(scale/unit);
        Int last=base-(term-(mode*mode-1)*scale)/square;
        Int product=factor*(scale/256);
        for (Int node=1; node<Int(dir.size()); ++node) {
            Int denom=square+node*node;
            Int scaled=product/denom*256;
            Int end=base-(term-scaled)/denom;
            Int pad=3+256/(denom-2*node+1);
            Int pot=std::max(last,end)+pad;
            if (!upper) {
                pot=std::min(last,end)-pad;
                if (lambda*denom>2*factor*unit && lambda*(denom-2*node+1)<2*factor*unit)
                    pot=std::min(pot,base-Int(Wide(term)*term/(4*Wide(factor)*scale))-3);
            }
            last=end;
            if (!upper && pot<-scale) {
                neu[node]+=(mode?2:1)*total;
                fixed=true;
                continue;
            }
            Int mass;
            if (upper) {
                pot=std::max(pot,-scale/4);
                pot=std::min(pot,base);
                mass=(pot+1+3*pot*pot/(32*scale))/6+1;
            } else mass=pot/6-1;
            Int diagonal=scale-2*mass;
            Int next=scale+mass;
            if (!upper && pot>0) {
                Int bubble=pot*pot/(48*scale);
                diagonal-=bubble;
                next+=bubble;
            }
            if (!fixed) {
                Int reduction=0;
                if (link) reduction=link*link/pivot;
                pivot=prev+diagonal-reduction+(upper?-1:1);
                if (!pivot) pivot=upper?-1:1;
                total+=pivot<0;
            }
            if (upper) dir[node]+=(mode?2:1)*total;
            else {
                Int final=diagonal-node*scale/denom;
                if (!fixed) final-=next*next/pivot-1;
                neu[node]+=(mode?2:1)*(total+(final<0));
            }
            prev=diagonal;
            link=fixed?0:next;
            fixed=false;
        }
    }

    void evaluate() {
        Int length=Int(dir.size())-1;
        Int major=length*length+focus*focus;
        for (Int mode=0;mode*mode*grid*grid<major;++mode) {
            Int limit=major*(unit/(grid*grid))+(mode*mode*unit*focus*focus)/major+1;
            for (int parity=0;parity<=1;++parity) {
                Angular block(focus,mode,parity,limit);
                int size=block.count(limit);
                for (int index=0;index<size;++index) {
                    Int value=block.lower(limit,index);
                    value=std::max(value,mode*grid<=focus?2*mode*focus*(unit/grid):mode*mode*unit+focus*focus*(unit/(grid*grid)));
                    radial<true>(value,mode,parity);
                    if (focus>=grid) {
                        Int upper=0,high=limit;
                        while (high-upper>8) {
                            Int mid=(upper+high)/2;
                            Int pivot=block.diag[0]-mid+1;
                            if (block.diag.size()==1) pivot+=focus*focus*(unit/(2*grid*grid));
                            if (!pivot) pivot=1;
                            int rank=pivot<0;
                            for (size_t row=1;row<block.diag.size();++row) {
                                pivot=block.diag[row]-mid+2-block.square[row]/pivot;
                                if (row+1==block.diag.size()) pivot+=focus*focus*(unit/(2*grid*grid));
                                if (!pivot) pivot=1;
                                rank+=pivot<0;
                            }
                            if (rank>index) high=mid;
                            else upper=mid;
                        }
                        if (high<limit) radial<false>(high,mode,parity);
                    }
                }
            }
        }
    }
};

Int ball(Int node) {
    constexpr Int size=Int(1)<<20;
    Int count=0;
    for (Int degree=0;degree*grid<node;++degree) {
        Int pivot=degree*size+1;
        for (Int rank=degree+1;rank*grid<node*2+20*grid;++rank) {
            pivot=(2*rank+1)*size-node*node*(size/grid)*(size/grid)/pivot+1;
            if (!pivot) pivot=1;
            count+=(2*degree+1)*(pivot<0);
        }
    }
    return count;
}

Int needed=0;
bool strip(Int left,Int right,const Counts& small,const Counts& large,Int cap,const std::vector<Int>& sphere) {
    for (Int node=2*grid; node*node+left*left<cap; ++node) {
        Int dn=large.dir[node+1];
        Int nn=std::max(small.neu[node],sphere[node]);
        if (node*node+left*left>=5*grid*grid) nn=std::max<Int>(3,nn);
        Int low=(node*node+left*left)*node*2;
        Int high=((node+1)*(node+1)+right*right)*(node+1)*2;
        bool goodD=dn*9*355*grid*grid*grid<=low*113;
        bool goodN=nn*9*314159*grid*grid*grid>=high*100000;
        if (!goodD || !goodN) {
            if (right-left>1) {
                Int middle=(left+right)/2;
                Counts mid(int(small.dir.size())-1,middle);
                mid.evaluate();
                ++needed;
                return strip(left,middle,small,mid,cap,sphere) && strip(middle,right,mid,large,cap,sphere);
            }
            std::printf("FAIL f=%" PRId64 " b=%" PRId64 " D=%" PRId64 " N=%" PRId64
                        " goodD=%d goodN=%d\n",left,node,dn,nn,goodD,goodN);
            return false;
        }
    }
    return true;
}

int main(int argc,char** argv) {
    if (argc!=3) return 2;
    Int size=std::atoi(argv[1])*grid, step=std::atoi(argv[2]);
    if (size>512*grid || step<1 || step>grid*4 || size%step) return 2;
    std::vector<Int> sphere(size+1);
    for (Int node=2*grid;node<=size;++node) sphere[node]=ball(node);
    Counts small(int(size),0);
    for (Int left=0;left<size;left+=step) {
        int length=1;
        while (Int(length)*length+left*left<size*size) ++length;
        Counts large(length,left+step);
        large.evaluate();
        ++needed;
        if (!strip(left,left+step,small,large,size*size,sphere)) return 1;
        small=std::move(large);
        if ((left+step)%(grid*10)==0) {
            std::printf("through %" PRId64 " evaluated %" PRId64 "\n",(left+step)/grid,needed);
            std::fflush(stdout);
        }
    }
    std::printf("PASS oblate major <= %" PRId64 "\n",size/grid);
}
