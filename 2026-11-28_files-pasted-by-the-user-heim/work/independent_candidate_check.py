"""Independent finite verification via P(q) / P(q^k), plus rational bounds."""
from fractions import Fraction as F
from math import factorial


def analytic():
    a, u, v, h = F(5, 3), F(5, 4), F(19, 10), F(1, 54)
    assert a*a*v**6*h < F(157, 100)**2
    assert 1-a*a*u**6*h/2 > F(8, 9)
    assert v*v*h < F(1, 4)
    assert 1-(2*h)**2/12 > F(99, 100)
    assert 1/(1-h*h/12) < F(101, 100)
    core = F(22, 25)*sum((-a)**j*u**(2*j+3)/(factorial(j)*(2*j+3)) for j in range(8))
    H, C = F(101, 100), F(99, 100)
    loss = [C/(H+F(1,4))-F(1,30), C/(H+1)-F(1,30),
            C/(H+1)-F(2,30), 4*C/(H+4)-F(2,30)]
    assert all(x>y for x,y in zip(loss, [F(3,4),F(9,20),F(21,50),F(18,25)]))
    def U(x):
        return 1/sum(x**j/factorial(j) for j in range(25))
    def V(c,b):
        return U(c*b*b)*(b/(2*c)+1/(4*c*c*b))
    upper = [V(F(3,4),v), V(F(9,20),F(18,5)), F(8,3)*54**2*U(F(21,50)*54),
             11*54**5*U(F(18,25)*54)]
    limits = [F(102,1000),F(15,1000),F(1,1000),F(1,1000)]
    assert all(x<y for x,y in zip(upper,limits))
    assert core>F(14,100) and F(14,100)-sum(limits)==F(21,1000)
    assert 4769<F(314159,100000)**2*54**2/6-27
    assert F(314160,100000)**2*54**2/6-27+F(1,16)<4770
    print('core', core, 'loss', list(map(str,loss)), 'tails',list(map(float,upper)),flush=True)


def finite():
    last = 5001
    sigma = [0]*(last+1)
    for d in range(1,last+1):
        for s in range(d,last+1,d):
            sigma[s] += d
    p = [1]
    for s in range(1,last+1):
        value,rem = divmod(sum(sigma[j]*p[s-j] for j in range(1,s+1)), s)
        assert rem==0
        p.append(value)
    def det(b,n):
        return b[n]**2-b[n-1]*b[n+1]
    assert all(det(p,n)>0 for n in range(26,last))
    minimum = min((det(p,n),n) for n in range(26,last))
    count = 0
    least = None
    for k in range(29,last+1):
        b = p[:]
        # Forward division by P(q^k). Subtract the finalized coefficient b[i].
        for i in range(last-k+1):
            coeff = b[i]
            for j,d in enumerate(range(i+k,last+1,k),1):
                b[d] -= coeff*p[j]
        if k==29:
            assert det(b,29)==-1858
            continue
        for n in range(k-1,last):
            gap = det(b,n)
            assert gap>0,(k,n,gap)
            count += 1
            if least is None or gap < least[0]:
                least=(gap,k,n)
    assert count==12362878 and minimum==(3052,27) and least==(7271,30,29)
    assert det(p,25)==-2936
    print('ordinary',last-26,'individual',count,'min ordinary',minimum,
          'min individual',least,'witnesses',det(p,25),-1858)


if __name__ == '__main__':
    analytic()
    finite()
