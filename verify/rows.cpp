#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

using Int = std::int64_t;
constexpr Int unit = Int(1) << 24;
constexpr Int pi = 52707178;
Int mul(Int left, Int right) { return left * right / unit; }
Int divq(Int left, Int right) { return left * unit / right; }
Int root(Int value) {
    if (value <= 0) return 0;
    Int target = value * unit;
    Int test = Int(1) << ((65 - __builtin_clzll(target)) / 2);
    while (true) {
        Int next = (test + target / test) / 2;
        if (test <= next) return test;
        test = next;
    }
}

struct Mesh {
    int count;
    std::vector<Int> sine;
    Mesh(int size) : count(size), sine(size+1) {
        for (int index=0; index<=size; ++index) {
            Int arg = pi * index / (2*size);
            Int square = mul(arg,arg), term=arg, sum=arg;
            for (int order=2; order<=16; order+=2) {
                term = -mul(term,square) / (order*(order+1));
                sum += term;
            }
            sine[index] = mul(sum,sum);
        }
    }
};

struct Actions {
    const Mesh& mesh;
    bool upper;
    std::vector<Int> radial, angular, factor;
    Actions(const Mesh& grid,bool direction) : mesh(grid),upper(direction),radial(grid.count),angular(grid.count),factor(grid.count) {}
    void prepare(Int radius,Int small,Int large,Int order) {
        Int ratio = divq(order,radius) + !upper;
        Int square = mul(ratio,ratio) + !upper;
        Int speed = mul(small,small) + !upper;
        Int shape = mul(large,large) + upper;
        Int centrifugal = mul(square,speed) + !upper;
        for (int index=0; index<mesh.count; ++index) {
            int node = index+upper;
            Int pos = unit*node/mesh.count;
            Int radial_square = mul(pos,pos) + upper;
            Int denominator = unit - mul(speed,unit-radial_square) - !upper;
            if (radial_square<=square || denominator<=1) {
                radial[index]=0;
                factor[index]=unit;
            } else {
                radial[index]=unit-divq(square,radial_square)-!upper;
                factor[index]=std::min<Int>(Int(1)<<36,divq(unit,denominator)+!upper);
                if (factor[index]==(Int(1)<<36) && !upper) radial[index]=0;
            }
            Int sn = std::clamp<Int>(mesh.sine[node]+(upper?64:-64),0,unit);
            if (sn==0) angular[index]=unit;
            else angular[index]=mul(std::max<Int>(0,unit-shape),unit-sn)+divq(mul(centrifugal,unit-sn)+!upper,sn)+!upper*2;
        }
    }
    Int yvalue(Int level) const {
        Int sum=0;
        for (int index=mesh.count-1; index>=0; --index) {
            Int rad = radial[index]-mul(level,factor[index])-!upper;
            if (rad<=0) break;
            sum+=root(rad)+upper;
        }
        return sum/mesh.count+upper;
    }
    Int xvalue(Int target,Int& maxlevel) const {
        Int lo=0,hi=maxlevel;
        while (hi-lo>unit/4096) {
            Int mid=(hi+lo)/2;
            if (yvalue(mid)>=target) lo=mid;
            else hi=mid;
        }
        maxlevel=hi;
        Int level=upper?hi:lo;
        Int sum=0;
        for (int index=0; index<mesh.count; ++index) {
            if (level>angular[index]) sum+=root(level-angular[index])+upper;
        }
        return sum/mesh.count+upper;
    }
};

struct Cell {Int small,large,left,right;};
Int tested=0;
bool bridge=false;
Int ball(Int radius,Int order) {
    Int count=0;
    for (Int degree=order; degree*unit<radius; ++degree) {
        Int pivot=degree*unit+1;
        for (Int index=degree+1; index<=48; ++index) {
            pivot=(2*index+1)*unit-radius*radius/pivot+1;
            if (!pivot) pivot=1;
            count+=pivot<0;
        }
    }
    return count;
}

Int check(Cell cell,const Mesh& grid,bool upper) {
    Int radius=upper?cell.large:cell.small;
    Int reciprocal_min=divq(cell.left,cell.large);
    Int reciprocal_max=divq(cell.right,cell.small)+1;
    Actions graph(grid,upper);
    Int sum=0;
    if (bridge) {
        Actions other(grid,true);
        for (Int mode=0; mode*unit<cell.large; ++mode) {
            Int shift=mode?16:-5;
            other.prepare(cell.large,cell.left,cell.right,mode*unit);
            Int high=divq(mul(other.yvalue(0),cell.large)+1,pi)+1;
            Int occ=divq(mode*unit,cell.large);
            Int level=unit-mul(occ,occ);
            Int full=other.xvalue(0,level);
            Int low=0,inner=0;
            if (mode*unit<cell.small) {
                graph.prepare(cell.small,cell.right,cell.left,mode*unit);
                low=divq(mul(graph.yvalue(0),cell.small),pi+1);
                Int target=divq((pi+1)*(50-shift)/100+1,cell.small)+1;
                if (target<=graph.yvalue(0)) {
                    inner=graph.xvalue(target,level);
                    inner=std::max<Int>(0,inner-2*mul(std::max<Int>(0,high-unit*(50-shift)/100),reciprocal_max)-2);
                }
            }
            Int outer=full-2*mul(low,reciprocal_min);
            Int low_int=(low*100+(50+shift)*unit)/(100*unit);
            Int high_int=(high*100+(50+shift)*unit)/(100*unit);
            Int error=std::max(std::abs(low_int*unit-high),std::abs(high_int*unit-low));
            error=std::min(error,unit*66/100+1);
            sum+=(mode?2:1)*(((50+shift)*inner-(50-shift)*outer)/200-mul(mul(error,error)+1,reciprocal_max)-3);
        }
        return sum-unit*13/10;
    }
    for (Int mode=0; mode*unit<radius; ++mode) {
        Int saved=sum;
        if (upper) graph.prepare(radius,cell.left,cell.right,mode*unit);
        else graph.prepare(radius,cell.right,cell.left,mode*unit);
        Int height=graph.yvalue(0);
        Int maxlevel=unit;
        Int shift=upper?(mode?33:40):(mode?16:-5);
        for (Int row=1; ; ++row) {
            Int target=divq((pi+!upper)*(100*row-shift-50*!upper)/100+!upper,radius)+!upper;
            if (target>height) break;
            Int width=graph.xvalue(target,maxlevel);
            Int gain=width+((upper?105:0)-2*shift)*(upper || shift>0 ? reciprocal_max : reciprocal_min)/100;
            if (upper) {
                gain+=2;
                if (reciprocal_min) {
                    Int numerator=100*divq(width,reciprocal_min)+100+(5-2*shift)*unit;
                    constexpr Int denominator=100*unit;
                    Int number=1+numerator/denominator-(numerator%denominator<0);
                    gain=std::min(gain,number*reciprocal_max);
                }
            } else {
                Int number=(100*divq(width,reciprocal_max)-2*shift*unit+100*unit-1)/(100*unit);
                gain=std::max(gain-2,number*reciprocal_min);
            }
            sum+=(mode?2:1)*gain;
        }
        if (!upper && mode==0) {
            Int modes=std::max<Int>(1,divq(2*unit,pi+1)/reciprocal_max);
            sum=std::max(sum,std::max(modes*reciprocal_min,divq(2*unit,pi+1)-reciprocal_max));
        }
        if (!upper && radius<16*unit) sum=std::max(sum,saved+(mode?2:1)*ball(radius,mode)*reciprocal_min);
    }
    if (upper) return mul(cell.small,cell.small)*2*unit/(9*(pi+1))-sum;
    return sum-divq(mul(cell.large,cell.large)+1,9*pi)*2-3;
}

bool split(Cell cell,const Mesh& grid,bool upper,int depth) {
    ++tested;
    Int gap=check(cell,grid,upper);
    if (gap>=0) return true;
    if (!depth) {
        std::printf("FAIL %s b=%" PRId64 ":%" PRId64 " v=%" PRId64 ":%" PRId64
                    " gap=%" PRId64 " tested=%" PRId64 "\n",
                    upper?"D":"N",cell.small,cell.large,cell.left,cell.right,gap,tested);
        return false;
    }
    Cell left=cell,right=cell;
    if ((cell.large-cell.small)*unit>(cell.right-cell.left)*cell.small) left.large=right.small=(cell.small+cell.large)/2;
    else left.right=right.left=(cell.left+cell.right)/2;
    return split(left,grid,upper,depth-1) && split(right,grid,upper,depth-1);
}

int main(int argc,char** argv) {
    if (argc!=6) return 2;
    bool upper=argv[1][0]=='D';
    bridge=argv[1][0]=='B';
    int size=std::atoi(argv[2]);
    int end=std::atoi(argv[4]);
    Mesh grid(size);
    for (int axis=std::atoi(argv[3]); axis<end; ++axis) {
        if (!split({axis*unit,(axis+1)*unit,0,unit},grid,upper,std::atoi(argv[5]))) return 1;
        if (axis<12 || axis%5==4) {
            std::printf("%s through %d cells %" PRId64 "\n",upper?"D":"N",axis+1,tested);
            std::fflush(stdout);
        }
    }
}
