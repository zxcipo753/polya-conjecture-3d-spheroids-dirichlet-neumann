#include <algorithm>
#include <cinttypes>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cassert>

using Int = std::int64_t;
constexpr Int unit = Int(1) << 26;
constexpr Int pi = 210828714;
Int mul(Int left, Int right) { return left * right / unit; }
Int divq(Int left, Int right) { return left * unit / right; }
Int root(Int value) {
    if (!value) return 0;
    Int target = value * unit;
    Int test = Int(1) << ((65 - __builtin_clzll(target)) / 2);
    while (true) {
        Int next = (test + target / test) / 2;
        if (test <= next) return test;
        test = next;
    }
}

Int angle(Int vertical, Int horizontal) {
    if (horizontal < 0) return pi - angle(vertical, -horizontal);
    if (vertical > horizontal) return pi / 2 - angle(horizontal, vertical);
    Int ratio = divq(vertical, horizontal);
    bool swap = ratio > unit * 2 / 5;
    if (swap) ratio = divq(unit - ratio, unit + ratio);
    Int square = mul(ratio,ratio), value = 0;
    for (int index = 21; index >= 1; index -= 2) value = unit / index - mul(square,value);
    value = mul(ratio,value);
    return swap ? pi / 4 - value : value;
}

struct Range { Int lo, hi; };
struct Box { Range first, tube, last; };

Int forbidden_step(Int value, Int potential, Int time) {
    return divq(value + mul(time, potential), unit + mul(time, value));
}

Range impedance(Box box, int steps) {
    Int length = 2 * unit;
    if (box.tube.hi) length = std::min(length, divq(unit - box.tube.hi,box.tube.hi));
    Int step = length / (steps / 4 + 1);
    Int lower = 0, upper = 4 * unit;
    if (box.tube.lo >= unit / 4) {
        Int end = divq(unit - box.tube.lo,box.tube.lo) + 1;
        Int arg = end;
        if (box.last.lo) arg = std::min(arg, divq(unit - box.last.lo,2 * box.last.lo) + 1);
        upper = root(mul(arg,unit - mul(box.last.lo,unit + arg)) + 4) + 1;
    }
    for (int index = steps / 4; index >= 1; --index) {
        Int left = index * step, right = left - step;
        Int low_time = divq(step,mul(unit - mul(box.tube.lo,unit + right),root(unit - mul(box.first.lo,unit + right)) + 1) + 1);
        Int denom = mul(unit - mul(box.tube.hi,unit + left) - 1, root(std::max<Int>(0,unit - mul(box.first.hi,unit + left) - 1)));
        Int high_time = denom > 0 ? divq(step,denom)+1 : 100 * unit;
        Int low_pot = std::max<Int>(0,mul(right,unit - mul(box.last.hi,unit + left) - 1));
        Int high_pot = mul(left,unit - mul(box.last.lo,unit + right)) + 1;
        Int short_time = divq(low_time,unit + mul(mul(low_time,low_time)+1,high_pot)+1);
        if (high_time >= unit || mul(mul(high_time,high_time),high_pot) >= unit / 2) {
            lower = std::min(root(low_pot),forbidden_step(lower,low_pot,short_time));
            upper = std::max(root(high_pot)+1,forbidden_step(upper,high_pot,short_time));
        } else {
            lower = std::min(forbidden_step(lower,low_pot,high_time),forbidden_step(lower,low_pot,short_time));
            upper = std::max(forbidden_step(upper,high_pot,high_time),forbidden_step(upper,high_pot,short_time));
        }
        lower = std::max<Int>(0,lower-16);
        upper += 16;
    }
    return {lower,upper};
}

struct Ray {
    Int height, flux;
    void propagate(Int time, Int potential, int direction) {
        Int new_height = height + mul(time,flux);
        Int new_flux = flux - mul(mul(time,potential),height);
        Int scale = std::max(std::abs(new_height),std::abs(new_flux));
        assert(scale >= unit / 4096 && std::abs(height) <= 2 * unit);
        height = divq(new_height,scale) + (new_flux >= 0 ? direction : -direction) * (4 + 6 * unit / scale);
        flux = divq(new_flux,scale) - (new_height >= 0 ? direction : -direction) * (4 + 6 * unit / scale);
    }
};

Range phases(Box box, int steps) {
    Range initial = impedance(box,steps);
    Int start = box.tube.hi > unit * 7 / 8 ? unit / 32 : 0;
    if (start) {
        Int potential = mul(start,start);
        initial.lo = -root(mul(potential,unit-mul(box.last.lo,unit-potential))+1) / 14 - 1;
    }
    Ray high{unit,initial.lo}, low{unit,initial.hi};
    Int arc_low = 0, arc_high = 2 * start;
    Int step = unit / steps;
    Range result{-pi,pi};
    for (Int pos = start; pos < unit * 3 / 2; pos += step) {
        Int left = mul(pos,pos), right = mul(pos+step,pos+step);
        Int top = unit - mul(box.first.lo,unit-right);
        Int bottom = std::max(left,unit - mul(box.first.hi,unit-left) - 1);
        Int tube_low = std::max(left,unit - mul(box.tube.hi,unit-left)-1);
        Int tube_high = unit - mul(box.tube.lo,unit-right);
        Int last_low = std::max(left,unit - mul(box.last.hi,unit-left)-1);
        Int last_high = unit - mul(box.last.lo,unit-right);
        if (pos >= unit) {
            top = unit + mul(box.first.hi,right-unit)+1;
            bottom = unit + mul(box.first.lo,left-unit);
            tube_low = unit + mul(box.tube.lo,left-unit);
            tube_high = unit + mul(box.tube.hi,right-unit)+1;
            last_low = unit + mul(box.last.lo,left-unit);
            last_high = unit + mul(box.last.hi,right-unit)+1;
        }
        Int time_low = divq(right-left,mul(tube_high,root(top)+1)+1);
        Int time_high = divq(right-left,mul(tube_low,root(bottom)))+1;
        assert(time_high <= 64 * unit);
        Int pot_low = mul(left,last_low), pot_high = mul(right,last_high)+1;
        Int bound = mul(mul(time_high,pot_high)+1,time_high)+1;
        if (bound > unit/2) return {-pi,pi};
        low.propagate(time_low,pot_low,-1);
        Int longer = divq(time_high,unit - bound / 2 - 1)+1;
        assert(mul(mul(longer,pot_high)+1,longer)+1 < unit);
        high.propagate(longer,pot_high,1);
        if (high.height < 0 || low.height < 0) return result;
        arc_low += mul(time_low,root(pot_low));
        Int add = mul(time_high,root(pot_high)+1)+1;
        arc_high += pos < unit ? std::min(2 * step,add) : add;
        if (pos + step < unit || (pos+step) % (unit/8)) continue;
        Int pot_end = mul(right,unit+mul(box.last.lo,right-unit));
        Int pmin = root(pot_end), pmax = root(pot_high)+1;
        Int peak = divq(mul(mul(tube_high,root(top)+1)+1,unit+mul(box.last.hi,2*right-unit)+1)+1,4*mul(pot_end,pmin))+1;
        Int high_ray = mul(pmax,high.height)+1;
        if (high.flux < 0) high_ray = mul(pmin,high.height);
        Int low_ray = mul(pmin,low.height);
        if (low.flux < 0) low_ray = mul(pmax,low.height)+1;
        Int upper = angle(high_ray, high.flux) + 50 - arc_low;
        upper += divq(mul(peak,mul(high.flux,high.flux)),mul(high_ray,high_ray)+mul(high.flux,high.flux))+10;
        Int lower = angle(low_ray,low.flux+mul(peak,low_ray)+1) - 50 - arc_high - peak / 7;
        result.hi = std::min(result.hi,upper);
        result.lo = std::max(result.lo,lower);
    }
    return result;
}

int count = 0, attempts = 0, limit = 0;
bool verify(Box box, int mode, int depth) {
    auto& first = box.first;
    auto& tube = box.tube;
    auto& last = box.last;
    if (mode == 1) last = tube;
    first.hi = std::min(first.hi,std::min(last.hi,tube.hi));
    last.lo = std::max(first.lo,last.lo);
    last.hi = std::min(tube.hi,last.hi);
    tube.lo = std::max(tube.lo,last.lo);
    if (first.lo > first.hi || last.lo > last.hi || tube.lo > tube.hi) return true;
    if (mode == 0 && mul(mul(tube.lo,tube.lo),tube.lo) > 4*(unit-tube.lo)) return true;
    if (mode == 0 && mul(mul(mul(tube.lo,tube.lo),tube.lo),std::max<Int>(0,tube.lo-first.hi)) > 4*(mul(unit-tube.lo,tube.hi-last.lo)+1)) return true;
    ++attempts;
    int steps = 128;
    Range result = phases(box,steps);
    Int target_lo = mode ? -pi/20 : pi * 16 / 100 + 2;
    Int target_hi = mode ? pi * 40 / 100 : pi * 33 / 100;
    while (result.lo < target_lo || result.hi > target_hi) {
        if (steps >= 2048 || (depth < limit && (steps >= 512 || std::min(result.lo-target_lo,target_hi-result.hi) < -24*unit/steps))) break;
        steps *= 2;
        result = phases(box,steps);
    }
    if (result.lo >= target_lo && result.hi <= target_hi) {
        ++count;
        return true;
    }
    Range* split = &tube;
    if (first.hi-first.lo > split->hi-split->lo) split = &first;
    if (mode != 1 && last.hi-last.lo > split->hi-split->lo) split = &last;
    if (depth >= limit || split->hi <= split->lo+1) {
        std::printf("FAIL %d %d mode %d: %" PRId64 " %" PRId64 " %" PRId64
                    " to %" PRId64 " %" PRId64 " %" PRId64
                    "  phase %" PRId64 " %" PRId64 " per mille\n",
                    count,attempts,mode,first.lo,tube.lo,last.lo,first.hi,tube.hi,last.hi,
                    1000*result.lo/pi,1000*result.hi/pi);
        return false;
    }
    Int mid = (split->hi+split->lo)/2, end = split->hi;
    split->hi = mid;
    if (!verify(box,mode,depth+1)) return false;
    split->lo = mid;
    split->hi = end;
    return verify(box,mode,depth+1);
}

#ifndef PHASE_LIBRARY
int main(int argc,char** argv) {
    int mode = argc>1 ? std::atoi(argv[1]) : 0;
    limit = argc>2 ? std::atoi(argv[2]) : 24;
    if (!verify({{0,unit},{mode==2?unit:0,unit},{0,unit}},mode,0)) return 1;
    std::printf("PASS mode %d leaves %d attempts %d\n",mode,count,attempts);
    return 0;
}
#endif
