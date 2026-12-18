"""Run the checks in this directory with Python assertions enabled."""
if not __debug__:
    raise RuntimeError("Please use Python without -O")
import charts, islands

def check_parity():
    from sympy import symbols, cancel, pi, cot, limit, zeta, log, Rational, totient, divisors
    # Write x = 2^(-w). The even indicator removes the zero exponent.
    x=symbols('x')
    local=(1-x/2)/(1-x)
    assert cancel((local-1)/local-x/(2-x))==0
    assert (x/(2-x)).subs(x,Rational(1,2))==Rational(1,3)
    # Multiplication by sum_{j>=1} 2^(-j) (2^j)^(-w) as a coefficient identity.
    for n in range(1,1025):
        coeff=sum(totient(n//d) for d in divisors(n) if d>1 and (d & (d-1))==0)
        assert coeff==(totient(n) if n%2==0 else 0)
    z=symbols('z',positive=True)
    kernel=limit(2*cot(z/2)+z-pi-4/z,z,0)
    euler=limit(z/(2**z-1),z,0)
    assert kernel==-pi and euler==1/log(2)
    assert pi*kernel*zeta(-1)*euler/(16*zeta(0))==-pi**2/(96*log(2))
    print("Even-denominator factor, first 1024 coefficients and real residue verified.")


charts.check()
check_parity()
islands.ctx.prec=192
islands.check_christoffel()
islands.check_floor()
islands.omega_constant()
islands.certify_satellite_box()
islands.check_expansion()
mass=islands.satellite_integral(440)
assert mass>islands.arb(".00035148")
print("Checks completed.")
