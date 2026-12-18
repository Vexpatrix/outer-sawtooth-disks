"""Christoffel, Mellin, and satellite checks using directed arithmetic."""

import argparse
from fractions import Fraction
from math import gcd

from flint import acb, arb, ctx


def real(r):
    return arb(r.numerator)/r.denominator if isinstance(r, Fraction) else arb(r)


def interval(lo, hi):
    assert lo <= hi
    return real(lo).union(real(hi))


def totients(n):
    table = list(range(n+1))
    for p in range(2, n+1):
        if table[p] == p:
            for k in range(p, n+1, p):
                table[k] -= table[k]//p
    return table


def orbit(epsilon, kicks):
    rotation = acb(0, -epsilon).exp()
    kick = acb(0, -epsilon/2).exp()
    point = acb(0)
    for n in kicks:
        point = rotation*point-n*kick
    center = point/(1-rotation**len(kicks))
    point = center
    values = []
    for n in kicks:
        values.append(point)
        point = rotation*point-n*kick
    assert (point-center).contains(0)
    return values


def christoffel(n, k):
    return [(i+1)*k//n-i*k//n for i in range(n)]


def check_christoffel():
    checked = 0
    for eps in map(arb, ('0.033', '0.061', '0.213', '0.87', '1.15')):
        for n in range(1, min(31, int(float(arb.pi()/eps)))+1):
            for k in range(n):
                if gcd(n, k) != 1:
                    continue
                points = orbit(eps, christoffel(n, k))
                expected = (eps/2).sin()*((n*eps/2).cot())/2
                half_width = (eps/2).cos()/2
                assert all(abs(z.real) < half_width for z in points)
                assert (half_width-abs(points[0].real)-expected).contains(0)
                if n > 1:
                    b = pow(k, -1, n)
                    d = n-b
                    assert (half_width-abs(points[d].real)-expected).contains(0)
                    assert (points[b]-points[0]-(eps/2).sin()/(n*eps/2).sin()*acb(0,(n-2*b)*eps/2).exp()).contains(0)
                checked += 1
    print(f'Christoffel exact profile and radius: {checked} directed spot checks')


def check_floor():
    import sympy as sp
    x = sp.Symbol('x')
    cosine = (1-x*x)/(1+x*x)
    sine = 2*x/(1+x*x)
    # Divide both formulas by pi. Here x = tan(epsilon/2).
    expression = x**3/(2*(1+x*x))*(1/x**2+2*(cosine/sine)**2)-sp.Rational(1,4)
    stated = cosine**2*(1-cosine)*(2-2*cosine+sine*(1-3*cosine))/(4*sine**3*(1+sine))
    assert sp.cancel(expression-stated) == 0
    pi = arb.pi()
    L = 3*arb(2).log()-pi*pi/8
    e = arb('0.005')
    integral = 8*pi*arb(2).log()-pi**3/3
    small = pi/16*(1-e*e/24)**2*(6/pi**2*(integral-4*e)-4*e*(3+(pi/e).log()))
    assert small > arb('.80626')
    assert real(Fraction(10472,10000)) > pi/3
    assert arb('.78578') > pi/4
    phi = totients(629)
    queue = [(Fraction(1, 200), Fraction(10472, 10000))]
    accepted = 0
    lowest = 1.0
    while queue:
        a, b = queue.pop()
        l, u = real(a)/2, real(b)/2
        upper_n = min(629, int(float(pi/(2*u)))+1)
        total = arb(0)
        for n in range(1, upper_n+1):
            t = n*u
            if 2*t < pi:
                total += phi[n]*n*t.cot()**2
        lower = pi/2*l.sin()**2*l.tan()*total
        if lower > arb('.78578'):
            accepted += 1
            lowest = min(lowest, float(lower.lower()))
        else:
            assert b-a > Fraction(1, 10**11)
            m = (a+b)/2
            queue.extend(((a,m), (m,b)))
    print(f'Floor: tail bound {small.str(7)}, {accepted} cells, minimum lower endpoint (rounded) {lowest:.9f}')
    assert L > pi/4


META = 'AABAABABABBABBABAB'


def cyclic_weights():
    rows = []
    for i in range(len(META)):
        terms = []
        a, b = 0, 0
        for j in range(i-1, i-len(META)-1, -1):
            k, following = META[j], META[j+1]
            if k == following:
                terms.append((a, b, 1 if k == 'A' else -1))
            a += k == 'A'
            b += k == 'B'
        rows.append(terms)
    return rows


WEIGHTS = cyclic_weights()


def block_offsets(s, alpha):
    beta, gamma = s*alpha, s*(1-alpha)
    roots = {'A': acb(0,-beta).exp(), 'B': acb(0,-gamma).exp()}
    distance = acb(0, (gamma-beta)/2).exp()/(s/2).sin()
    denom = 1-acb(0,-9*s).exp()
    if denom.contains(0):
        return None
    common = distance/denom
    if not common.is_finite():
        return None
    angles = {(a,b): acb(0,-s*(b+(a-b)*alpha)).exp()
              for a,b in {(a,b) for row in WEIGHTS for a,b,_ in row}}
    offsets = [common*sum(sign*angles[a,b] for a,b,sign in row) for row in WEIGHTS]
    return offsets, roots


def satellite_lower(s, alpha, right_half):
    data = block_offsets(s, alpha)
    if data is None:
        return arb('nan')  # subdivide in the existence proof, pay zero in the integral
    offsets, roots = data
    end = acb(0,-s*(1-alpha)).exp()
    r0 = (s/2).cot()/2
    m2 = r0 + (s*(alpha-arb('0.5'))).cos()/(s/2).sin()
    lower = m2-max(abs(e).upper() for e in offsets)
    terms = [lower]
    for letter, delta in zip(META, offsets):
        if letter == 'A':
            terms.append(r0+delta.real)
            if right_half:
                terms.append(r0-(end*delta).real)
        elif not right_half:
            terms.append(r0-(end/roots['A']*delta).real)
    if not all(v.is_finite() for v in terms):
        return arb('nan')
    return min(v.lower() for v in terms)


def certify_satellite_box():
    a = Fraction
    queue = [(a('1.63'), a('1.70'), a('0.4'), a('0.5')),
             (a('1.63'), a('1.70'), a('0.5'), a('0.6'))]
    accepted = 0
    min_bound = 1.
    while queue:
        l, r, d, u = queue.pop()
        low = satellite_lower(interval(l,r), interval(d,u), d >= a('.5'))
        if low.is_finite() and low > arb('.0056'):
            accepted += 1
            min_bound = min(min_bound, float(low))
        elif r-l > u-d:
            assert r-l > a('1e-7')
            m = (l+r)/2
            queue.extend(((l,m,d,u), (m,r,d,u)))
        else:
            assert u-d > a('1e-7')
            m = (u+d)/2
            queue.extend(((l,r,d,m), (l,r,m,u)))
    print(f'Satellite existence box: {accepted} directed cells, minimum lower endpoint in sine units (rounded) {min_bound:.7f}')


def check_expansion():
    checked = 0
    boundary = []
    for n in range(2,33):
        for b in range(n):
            if not 2*n <= 5*b <= 3*n or gcd(n,b) != 1:
                continue
            base = christoffel(n,pow(b,-1,n))
            words = {'A':base[:b], 'B':base[b:]}
            kicks = sum((words[letter] for letter in META),[])
            assert len(kicks) == 9*n
            assert not any(len(kicks)%i == 0 and kicks == kicks[:i]*(len(kicks)//i) for i in range(1,len(kicks)))
            s = arb('1.665')
            epsilon = s/n
            # Row 2 applies only to d = n-b < b. Equality belongs to B.
            right_half = n-b < b
            if 2*b == n:
                assert not right_half
                boundary.append((n,b))
            lower = satellite_lower(s,arb(b)/n,right_half)
            half_width = (epsilon/2).cos()/2
            actual = orbit(epsilon,kicks)
            assert lower > arb(".0056")
            assert all((half_width-abs(z.real))/(epsilon/2).sin() > lower-arb('1e-40') for z in actual)
            checked += 1
    assert boundary == [(2,1)] and checked == 67
    print(f'{checked} direct expanded satellite words checked in the existence box')


def satellite_integral(n):
    a = Fraction
    assert n > 0 and n % 2 == 0  # no cell straddles alpha=1/2
    assert not satellite_lower(4*arb.pi()/9,arb('0.4'),False).is_finite()
    ds, db = a('.55')/n, a('.6')/n
    coeff = 27/(2*arb.pi())
    mass = arb(0)
    positive = 0
    for i in range(n):
        l = a('1.35')+i*ds
        r = l+ds
        s = interval(l, r)
        s2 = real((r**3-l**3)/3)
        for j in range(n):
            d = a('.2')+j*db
            u = d+db
            low = satellite_lower(s, interval(d,u), d >= a('.5'))
            if low.is_finite() and low > 0:
                mass += coeff*s2*real(db)*low**2
                positive += 1
    print(f'Satellite integral lower bound on {n}x{n} grid: {mass.str(12)} ({positive} positive cells)', flush=True)
    return mass


def omega_constant():
    rho = acb.zeta_zero(1)
    assert acb.zeta_zero(2).imag > arb('19.25')
    z = rho-1
    # x cot(x/2) = 2 - 4 sum_{n>=1} zeta(2n)*(x/(2*pi))**(2n).
    # The coefficients at x=pi decay geometrically. Squaring gives exact
    # convolution intervals, followed by a geometric remainder estimate.
    n = 140
    u = [arb(2)]+[-4*arb(2*k).zeta()/4**k for k in range(1,n+1)]
    f = [sum(u[j]*u[k-j] for j in range(k+1)) for k in range(n+1)]
    total = sum(f[k]/(z+2*k) for k in range(n+1))
    # |coefficient(f,k)| <= 64*(k+1)/4**k and |z+2k| > k for k > n.
    tail = arb(0, arb(256)/4**n)
    transform = acb(arb.pi().log())*z
    transform = transform.exp()*(total+acb(tail,tail))
    from flint import acb_series
    slope = acb_series([rho, acb(1)], prec=2).zeta()[1]
    assert abs(slope) > 0 and abs(transform) > 0
    residue = arb.pi()/16 * abs(z.zeta()*transform/slope)
    assert residue > arb('0.00262289') and residue < arb('0.00262290')
    print(f'Omega constant: {residue.str(17)}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--integral', type=int, default=0)
    args = parser.parse_args()
    ctx.prec = 192
    if args.integral:
        assert args.integral % 2 == 0
        satellite_integral(args.integral)
    else:
        check_christoffel()
        check_floor()
        omega_constant()
        certify_satellite_box()
        check_expansion()
