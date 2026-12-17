from fractions import Fraction as Rat
from math import isqrt

precision=10**9
axis=512
pi_lo=Rat(314159,100000)
pi_hi=Rat(314160,100000)

def floor_scaled(value):
    return value.numerator*precision//value.denominator

def sqrt_lo(value):
    return Rat(isqrt(value.numerator*precision**2//value.denominator),precision)

def sqrt_hi(value):
    return sqrt_lo(value)+Rat(2,precision)

def cube_hi(value):
    lo=0
    hi=precision
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**3*value.denominator >= precision**3*value.numerator:
            hi=mid
        else:
            lo=mid
    assert hi**3*value.denominator >= precision**3*value.numerator
    return Rat(hi,precision)

def atan_bounds(value):
    if value>1:
        low,high=atan_bounds(1/value)
        return pi_lo/2-high,pi_hi/2-low
    if value>Rat(1,2):
        low,high=atan_bounds((1-value)/(1+value))
        return pi_lo/4-high,pi_hi/4-low
    arg=floor_scaled(value)
    term=arg
    total=arg
    for index in range(3,32,2):
        term=(-term*arg*arg)//precision**2
        total+=term//index
    return Rat(total-100,precision),Rat(total+100,precision)

def log_bounds(value):
    assert 1<=value<=7
    arg=floor_scaled((value-1)/(value+1))
    term=arg
    total=arg
    for index in range(3,82,2):
        term=term*arg*arg//precision**2
        total+=term//index
    return Rat(2*total-1000,precision),Rat(2*total+1000,precision)

def left_phase():
    mesh=64
    for percent,coefficient in [(6,160),(10,180),(35,285),(40,310),(50,340),(60,440),(100,510)]:
        ceiling=Rat(percent,100)
        for index in range(mesh):
            low=Rat(index,mesh)
            high=Rat(index+1,mesh)
            speed=1 if low<=ceiling else sqrt_hi(sqrt_hi(ceiling/low))
            total=0
            for node in range(mesh):
                square=Rat(node,mesh)**2
                rest=1-square
                lower=rest+low*square
                upper=rest+high*square
                shape=5*upper-3+high+high/upper
                drop=(1-speed**2)*low*square/lower
                integrand=(1-drop)*shape-4*drop*(1+low/lower)
                total+=sqrt_hi(rest/lower)*max(0,integrand)
            assert speed*total/(4*mesh)<=pi_lo*Rat(coefficient,2000),(percent,index)
    print('PASS oblate left phase')

def check(index,steps):
    low=Rat(index,steps)
    high=Rat(index+1,steps)
    lower=axis*sqrt_lo(1-high*high)
    focus=axis*sqrt_hi(1-low*low)
    minor=axis*high
    num=2*focus+1
    top=Rat(122,100)
    phase=Rat(188,100)*focus+top*(Rat(9,4)*sqrt_hi(focus)+Rat(1,8))
    rounding=(top**2/4+top*3/2+Rat(1,4))*num
    option=0
    if high<=Rat(3,5):
        theta=atan_bounds(minor/lower)[1]
        alpha=2*atan_bounds(axis*low/focus)[0]/pi_hi
        main=(minor*focus+axis**2*theta)/(2*pi_lo)-(low*axis)**2/4-lower**2/8+minor/pi_lo
        weight=num+(4*focus/3+1)*pi_hi*focus/4
        if alpha>0:
            weight=min(weight,num/alpha)
        for cut,logarithm in [(1,624),(2,555),(4,486),(8,416),(16,347)]:
            pad=Rat(285,1000*cut)
            spread=cut*focus/2*(1+Rat(logarithm,100))+Rat(9,2)*sqrt_hi(focus)+Rat(1,4)+(2+pad)*num
            total=main+max(0,Rat(1,4)-alpha/2)*spread
            total+=num*(1+2*pad)/2+weight*(Rat(1,16)+pad/4)
            option=min(option,total)
    gain=-(axis**2*(high+high**2)/2+Rat(9,2)*sqrt_hi(axis))/4
    if Rat(1,8)<=low<Rat(5,16):
        delta=cube_hi((3*pi_hi*axis*high/(2*axis**2))**2)
        assert delta<=low*low
        shape_hi=axis/lower*log_bounds(1/(2*low))[1]+axis/lower*Rat(13863,10000)
        gain=-(axis**2*delta*shape_hi+9*sqrt_hi(axis))/4
    if low>=Rat(5,16):
        minor=axis*low
        shape_lo=1
        if lower>0:
            shape_lo=max(1,axis/focus*log_bounds((axis+lower)/(high*axis))[0])
            shape_hi=min(1/low,axis/lower*log_bounds((axis+focus)/minor)[1])
        else:
            shape_hi=1/low
        tau=5*focus+40
        assert 2*tau<=minor**2
        tail=(tau+Rat(128,100)*sqrt_hi(tau))*log_bounds(2/low)[1]+Rat(375,1000)*tau
        right=minor**2*shape_lo/2-Rat(9,2)*sqrt_hi(axis)-Rat(1,4)-2*axis*high/pi_lo-tail
        grazing=0
        for where,fac in [(Rat(325,1000),Rat(1,4)),(Rat(3,2),Rat(875,10000))]:
            delta=cube_hi((3*pi_hi*where*axis*high/axis**2)**2)
            assert delta<=low*low
            grazing+=fac*(delta*shape_hi*axis**2+9*sqrt_hi(axis))
        shell=cube_hi((3*pi_hi/(2*axis))**2)+2*tau/minor**2
        assert shell<1 and cube_hi((3*pi_hi/(2*axis))**2)<low*low/2
        grazing+=Rat(175,1000)*(axis*(1-sqrt_lo(1-shell))+1)**2
        gain=Rat(175,1000)*right-grazing
    return phase+rounding+option+Rat(2*axis+1,4)+Rat(64,1000)*axis-gain

def flat():
    mesh=16
    scale=2**20
    for left in range(56*mesh):
        harmonic=1
        mode=1
        while mode*(2*mode+3)*mesh**2<=left**2:
            harmonic+=2
            mode+=1
        disk=0
        for order in range(left//mesh+1):
            pivot=2*(order+1)*scale
            for rank in range(order+2,97):
                pivot=2*rank*scale-((left*scale//mesh)**2//pivot)
                if pivot==0:
                    pivot=1
                if pivot<0:
                    disk+=1 if order==0 else 2
        assert 9*314159*mesh**2*max(harmonic,disk)>=4*(left+1)**2*100000,left
    print('PASS flat through 56')

def verify():
    steps=8192
    maximum,at=max((check(index,steps),index) for index in range(steps))
    print('largest upper error times 1000 (rounded up)',-((-maximum*1000)//1),'at strip',at)
    assert maximum<=-70,(at,maximum)
    print('PASS oblate margins through all ratios')

left_phase()
flat()
verify()
