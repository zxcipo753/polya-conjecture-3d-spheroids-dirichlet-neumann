#include <cinttypes>
#define PHASE_LIBRARY
#include "phase.cpp"

Range impedance_bounds(Box box) {
    auto& first=box.first;
    auto& tube=box.tube;
    auto& last=box.last;
    Int length=first.hi<=unit/2?unit:divq(unit-first.hi,first.hi);
    if (length<unit/256) return {0,0};
    bool full=first.lo>=unit/4;
    if (full) length=divq(unit-first.hi,first.hi);
    Int step=length/32;
    Int lower=0,upper=0;
    for (int index=32; index>=1; --index) {
        Int left=index*step, right=left-step;
        Int low_time=divq(step,mul(unit-mul(tube.lo,unit+right),root(unit-mul(first.lo,unit+right))+1)+1);
        Int denom=mul(unit-mul(tube.hi,unit+left)-1,root(std::max<Int>(0,unit-mul(first.hi,unit+left)-1)));
        Int high_time=denom>0?divq(step,denom)+1:100*unit;
        if (full) {
            Int begin=unit*(32-index)/32, end=begin+unit/32;
            left=mul(divq(unit-first.lo,first.lo)+1,unit-mul(begin,begin))+1;
            right=mul(length,unit-mul(end,end));
            Int low_d=unit-mul(tube.hi,unit+left)-1;
            Int high_d=unit-mul(tube.lo,unit+right);
            low_time=divq(divq(2*root(unit-first.hi),first.hi),high_d)/32;
            high_time=low_d>0?(divq(divq(2*(root(unit-first.lo)+1),first.lo)+1,low_d)/32+1):100*unit;
        }
        Int low_pot=std::max<Int>(0,mul(right,unit-mul(last.hi,unit+left)-1));
        Int high_pot=mul(left,unit-mul(last.lo,unit+right))+1;
        Int short_time=divq(low_time,unit+mul(mul(low_time,low_time)+1,high_pot)+1);
        if (high_time>unit/2) lower=std::min(root(low_pot),forbidden_step(lower,low_pot,short_time));
        else lower=std::min(forbidden_step(lower,low_pot,high_time),forbidden_step(lower,low_pot,short_time));
        lower=std::max<Int>(0,lower-16);
        if (index==32) upper=short_time?divq(unit,short_time)+1:0;
        else if (upper) {
            Int alt=high_time>unit/2?root(high_pot)+1:forbidden_step(upper,high_pot,high_time);
            upper=std::max(alt,forbidden_step(upper,high_pot,short_time))+upper/unit+10;
        }
    }
    return {lower,upper};
}

Range obphase(Box box, int steps) {
    Range start=impedance_bounds(box);
    Ray high{unit,start.lo},low{unit,start.hi};
    if (start.hi==0) low={0,unit};
    else if (start.hi>unit) low={divq(unit,start.hi),unit};
    Int arc_lo=0,arc_hi=0;
    Int step=unit/steps;
    Range result{-pi,pi};
    Int high_lift=0,low_lift=0;
    for (Int pos=0;pos<unit*5/2;pos+=step) {
        Int left=mul(pos,pos), right=mul(pos+step,pos+step);
        auto& first=box.first;
        auto& tube=box.tube;
        auto& last=box.last;
        Int aff_lo=unit+mul(pos<unit?first.hi:first.lo,left-unit)-1;
        Int aff_hi=unit+mul(pos<unit?first.lo:first.hi,right-unit)+1;
        Int tube_lo=unit+mul(pos<unit?tube.hi:tube.lo,left-unit)-1;
        Int tube_hi=unit+mul(pos<unit?tube.lo:tube.hi,right-unit)+1;
        Int last_lo=std::max<Int>(0,unit+mul(pos<unit?last.hi:last.lo,left-unit)-1);
        Int last_hi=unit+mul(pos<unit?last.lo:last.hi,right-unit)+1;
        Int time_lo=divq(2*mul(pos,step),mul(root(aff_hi)+1,tube_hi)+1);
        Int time_hi=divq(2*step,tube_lo)+1;
        if (pos>=unit) time_hi=divq(2*mul(pos+step,step),mul(root(aff_lo),tube_lo))+1;
        else if (aff_lo>0 && mul(root(aff_lo),tube_lo)) time_hi=std::min(time_hi,divq(2*mul(pos+step,step),mul(root(aff_lo),tube_lo))+1);
        Int pot_lo=mul(left,last_lo),pot_hi=mul(right,last_hi)+1;
        Int bound=mul(mul(time_hi,pot_hi)+1,time_hi)+1;
        if (bound>unit/4) return result;
        low.propagate(time_lo,pot_lo,-1);
        high.propagate(divq(time_hi,unit-bound/2-1)+1,pot_hi,1);
        if (high.height<0 && high.flux<0) {high_lift+=pi;high.height=-high.height;high.flux=-high.flux;}
        if (low.height<0 && low.flux<0) {low_lift+=pi;low.height=-low.height;low.flux=-low.flux;}
        arc_lo+=mul(time_lo,root(pot_lo));
        arc_hi+=mul(time_hi,root(pot_hi)+1)+1;
        if (pos+step<unit || (pos+step)%(unit/8)) continue;
        Int pot_end=mul(right,unit+mul(last.lo,right-unit));
        Int pmin=root(pot_end),pmax=root(pot_hi)+1;
        Int peak=divq(mul(mul(tube_hi,root(aff_hi)+1)+1,unit+mul(last.hi,2*right-unit)+1)+1,4*mul(pot_end,pmin))+1;
        Int high_ray=high.flux<0?mul(pmin,high.height):mul(pmax,high.height)+1;
        Int low_ray=low.flux<0?mul(pmax,low.height)+1:mul(pmin,low.height);
        if (low_ray<=0 || high_ray<=0) continue;
        Int upper=angle(high_ray,high.flux)+60-arc_lo+high_lift;
        upper+=divq(mul(peak,mul(high.flux,high.flux)),mul(high_ray,high_ray)+mul(high.flux,high.flux))+10;
        Int bottom=divq(mul(mul(tube_lo,root(aff_lo)),unit+mul(last.lo,2*right-unit)),4*(mul(pot_hi,pmax)+1));
        upper=std::min(upper,angle(high_ray,high.flux+mul(bottom,high_ray))+60-arc_lo+5*peak/6+high_lift);
        Int lower=angle(low_ray,low.flux+mul(peak,low_ray)+1)-60-arc_hi+low_lift;
        result.hi=std::min(result.hi,upper);
        result.lo=std::max(result.lo,lower);
    }
    return result;
}

int order,lower_target,upper_target;
bool check(Box box,int depth) {
    auto& first=box.first;
    auto& tube=box.tube;
    auto& last=box.last;
    first.lo=std::max({first.lo,tube.lo,last.lo});
    last.lo=std::max(tube.lo,last.lo);
    last.hi=std::min(first.hi,last.hi);
    tube.hi=std::min(tube.hi,last.hi);
    if (first.lo>first.hi || last.lo>last.hi || tube.lo>tube.hi) return true;
    Int cube=order*order*mul(mul(tube.lo,tube.lo),tube.lo);
    if (cube>4*(unit-tube.lo) || mul(cube,std::max<Int>(0,first.lo-tube.hi))>4*(mul(unit-tube.lo,last.hi-tube.lo)+1)) return true;
    ++attempts;
    Range result{-pi,pi};
    if (tube.hi<unit) {
        for (int steps=128;steps<=2048;steps*=2) {
            result=obphase(box,steps);
            Int slack=std::min(result.lo-pi*lower_target/1000-2,pi*upper_target/1000-result.hi);
            if (slack>=0) { ++count;return true; }
            if (depth>0 && (slack<-30*unit/steps || steps>=512)) break;
        }
    }
    if (!depth) {
        std::printf("FAIL %d attempts %d: %" PRId64 " %" PRId64 " %" PRId64
                    " to %" PRId64 " %" PRId64 " %" PRId64
                    " phases %" PRId64 " %" PRId64 "\n",
                    count,attempts,first.lo,tube.lo,last.lo,first.hi,tube.hi,last.hi,
                    result.lo*1000/pi,result.hi*1000/pi);
        return false;
    }
    Range* split=&tube;
    if (first.hi-first.lo>split->hi-split->lo) split=&first;
    if (last.hi-last.lo>split->hi-split->lo) split=&last;
    Int mid=(split->lo+split->hi)/2,end=split->hi;
    split->hi=mid;
    if (!check(box,depth-1)) return false;
    split->lo=mid;
    split->hi=end;
    return check(box,depth-1);
}

int main(int argc,char** argv) {
    if (argc<4) return 2;
    order=std::atoi(argv[1]);
    lower_target=std::atoi(argv[2]);
    upper_target=std::atoi(argv[3]);
    Int cap=argc>4?unit*std::atoi(argv[4])/1000+1:unit;
    if (!check({{0,cap},{0,unit},{0,unit}},argc>5?std::atoi(argv[5]):24)) return 1;
    std::printf("PASS %d %d\n",count,attempts);
}
